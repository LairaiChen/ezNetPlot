# ezNetPlot | Offline spatial network plots
# Requires ggplot2 >= 3.5.0. Settings & HTML use jsonlite. Hybrid / raster
# output uses ragg. Optional repelled text uses ggrepel. No web server needed.
#
# Quick start with the bundled brain network ----
# Run from the directory containing R, demo and website.
# source("R/ezNetPlot.R", encoding = "UTF-8")
# nodes <- read.csv("demo/brain/brain_nodes.csv")
# edges <- read.csv("demo/brain/brain_edges.csv")
# p <- eznetplot(nodes, edges, node_colour_by = "weighted_pagerank",
#                node_size_by = "degree", colour_percentiles = c(5, 95))
# ez_save(p, "brain.pdf", mode = "vector")
# ez_save_settings(p, "view.json")
# ez_export_measures(p, "measures.csv", c("degree", "weighted_pagerank"))
#
# A node table and an adjacency matrix ----
# nodes <- read.csv("nodes.csv", check.names = FALSE)
# mat <- as.matrix(read.table("network.edge", header = FALSE))
# p <- eznetplot(nodes, mat, ggplot2::aes(fill = module),
#                view = c("axial", "sagittal", "coronal"),
#                edge_curvature = .18, edge_direction = "alternating")
# ez_save(p, "network.pdf", mode = "hybrid", dpi = 600, width = 10, height = 5)
# ez_interactive(p, file = "network.html")
# ez_save_settings(p, "view.json")  # Only the display settings and selected IDs
# edited <- ez_apply(p, "view.json")
#
# Sizing and export examples
# p <- eznetplot(nodes, mat, node_size_by = "betweenness", node_size = 4)
# ez_node_metric(p, "strength") # Named values from the full graph
# p <- ez_apply(p, list(version=1, titleText="Networks", nameAxial="Top",
#            views=c("axial","sagittal"), layoutMode="row", fontView=11,
#            field="module", palette="Lagoon", figWidth=180, figHeight=110))
# ez_save(p,"net.pdf",mode="hybrid",raster_layers="nodes",dpi=600)
# raster_layers accepts "edges", "nodes", "both" or c("edges","nodes").
# ez_save width and height use inches. Settings figWidth and figHeight use mm.
# Use node_colour_by for node fill, node_size_by for diameter.
# Example: node_colour_by = "weighted_pagerank", colour_percentiles = c(2, 98),
#          node_size_by = "degree", size_percentiles = c(0, 95).
# node_size_by accepts numeric columns or measures such as "closeness",
# "strength" and "weighted_pagerank". See .ez_base_metrics for all names.
# Use walk_steps for accessibility. Settings use @ prefixes and walkSteps.
# ez_network_measures(p) returns the full table, and ez_export_measures(p,
# "measures.csv") writes it. Specify metrics, weighted and h to select a subset.
# Node values use all input edges, independent of the display cutoff.
#
# For edge lists use source/target/weight or from/to/value. For other names
# set edge_format = "list" and edge_columns = c("origin","destination","count").
# Set edge_format = "matrix" for matrices with ambiguous column names.
# For nodes alone, omit edges. A BrainNet .node file can be read with
# read.table("network.node", col.names=c("X","Y","Z","group","value","label")).
#
# edge_curvature in [-1,1] is the perpendicular offset of the quadratic
# control point relative to projected chord length. Zero draws straight lines.
# Positive curves turn clockwise from the first endpoint. The direction
# setting can force a sign or alternate it by original edge index. Distance
# scaling multiplies the bend by 3D length / longest original edge length.
# Set vector_edges = FALSE for a raster edge layer in ordinary ggsave().
# ez_save() selects vector, hybrid or raster for one export without mutating p.
# Coordinates default to x/y[/z], case insensitive. For other names use
# coords = c("lon", "lat"). Axial = XY, sagittal = YZ, coronal = XZ.
# Increasing X points right. Multiple views are centred by translation only.
# No jitter, perspective, independent axis stretching or node movement.
#
# The index or id column identifies nodes by default, falling back to row number.
# Set index explicitly for other identifiers. To read a named adjacency matrix,
# use as.matrix(read.csv("edges.csv", row.names=1, check.names=FALSE)).
# ez_save() matches the viewer for unmodified plots. A new theme, layer,
# scale or other ggplot2 edit selects the native ggplot2 layout. You can
# explicitly choose renderer="ggplot" (SVG then uses svglite or Cairo).
# Named matrices match IDs. Unnamed matrices use index 1..N when available,
# otherwise the order of first occurrence. Repeated IDs in long-format data
# must have identical coordinates. Use + facet_wrap(~annotation) for long data.
# For wide data, facet = c("measure1", "measure2") maps columns to fill.
# Node settings in aes() take precedence over the fixed node_* arguments.
# labels selects IDs (or label text). TRUE labels all, NULL labels none.
#
# Edges are undirected. Zero means absent. The diagonal is ignored.
# edge_colour accepts one colour or a named positive/negative colour pair.
# edge_width accepts a constant or c(min, max) scaled by absolute weight.
# As with file import, ordinary 3D tables start in three views. Use view="axial"
# to request just one. Faceted tables start with a single projection.
# Group, size and 2D opacity columns are matched as in the import dialog.
# To bypass automatic mappings, pass mapping = ggplot2::aes().
# Edge opacity is estimated from the full input before thresholding.
# node_alpha_by and edge_alpha_by accept "fixed", "depth" or "length".
# With NULL, 3D coordinates use view depth and 80% fade, and 2D coordinates
# use fixed opacity. Explicit node alpha aesthetics take precedence over NULL.
# Depth follows each rotated view. Edges use midpoint depth. Length uses
# straight-line distance in the input coordinates, averaged over all incident
# edges for nodes. Isolated nodes retain full opacity in length mode.
# node_fade and edge_fade set how much opacity to remove at the far end.
# Example: eznetplot(nodes, mat, node_alpha_by="depth", edge_alpha_by="length")
# Settings: alphaBy="@depth", edgeAlphaBy="@length", nodeFade=.8, edgeFade=.8.
# sparsity is the retained fraction, rounded up, ranked by absolute weight.
# Its denominator is nonzero edges or all N*(N-1)/2 possible edges.
# Ties at the cutoff are included unless ties = "first" (matrix order).


.ez_match_column <- function(columns,keys) {
  clean <- gsub("[^a-z0-9]","",tolower(columns))
  hit <- match(keys,clean,nomatch=0L)
  if (any(hit>0L)) columns[hit[hit>0L][1L]]
}

.ez_edge_columns <- function(columns) {
  from <- .ez_match_column(columns,c("source","from","node1","i","start","sourceid"))
  to <- .ez_match_column(columns,c("target","to","node2","j","end","targetid"))
  if (is.null(from) || is.null(to)) return(NULL)
  weight <- .ez_match_column(columns,c("weight","value","w","strength","r"))
  if (is.null(weight) && length(columns)==3L) weight <- setdiff(columns,c(from,to))
  c(from,to,weight)
}

.ez_list_edges <- function(edges, ids, columns = NULL) {
  edges <- as.data.frame(edges, stringsAsFactors = FALSE)
  if (is.null(columns)) {
    columns <- .ez_edge_columns(names(edges))
    if (is.null(columns)) columns <- names(edges)[seq_len(min(3L,ncol(edges)))]
  }
  if (!length(columns) %in% 2:3 || anyDuplicated(columns) || !all(columns %in% names(edges)))
    stop("Select two distinct endpoint columns and an optional weight column.")
  i <- match(as.character(edges[[columns[1]]]), ids)
  j <- match(as.character(edges[[columns[2]]]), ids)
  w <- if (length(columns) == 3L) edges[[columns[3]]] else rep(1, length(i))
  if (anyNA(i) || anyNA(j)) stop("Edge endpoints must match node IDs.")
  if (!is.numeric(w) || any(!is.finite(w))) stop("Weights must be finite numbers.")
  if (anyDuplicated(paste(pmin(i,j),pmax(i,j)))) stop("Duplicate undirected edge.")
  keep <- i!=j & w!=0
  list(ij=cbind(i[keep],j[keep]),weights=w[keep])
}

# The same quadratic is used by the browser. Use one vectorised grid path
# per edge so curvature does not require a separate ggplot layer per link.
.ez_bends <- function(x,y,u,v,b) {
  list(x=(x+u)/2 - b*(v-y), y=(y+v)/2 + b*(u-x))
}
.ez_extreme <- function(x,c,u) {
  t <- (x-c)/(x-2*c+u)
  t[!is.finite(t)] <- 0
  t <- pmin(1,pmax(0,t))
  x*(1-t)^2 + 2*t*(1-t)*c + u*t^2
}
.ez_edges <- function(data, panel_params, coord, vector_edges=TRUE, edge_dpi=600,
                      na.rm=FALSE) {
  if (!nrow(data)) return(grid::nullGrob())
  bend <- data$ezbend
  gp <- grid::gpar(col=scales::alpha(data$colour,data$alpha),
                   lwd=as.numeric(data$linewidth)*72.27/25.4,
                   lineend="butt",linejoin="round")
  if (!length(bend) || all(bend==0)) {
    z <- coord$transform(data,panel_params)
    result <- grid::segmentsGrob(z$x,z$y,z$xend,z$yend,default.units="npc",gp=gp)
  } else {
    cp <- .ez_bends(data$x,data$y,data$xend,data$yend,as.numeric(bend))
    ctrl <- coord$transform(as.data.frame(cp),panel_params)
    z <- coord$transform(data,panel_params)
    # Sample the exact quadratic at regular intervals as editable polylines.
    t <- seq(0,1,length.out=33)
    bez <- function(x,c,u) as.vector(outer((1-t)^2,x)+outer(2*t*(1-t),c)+outer(t^2,u))
    result <- grid::polylineGrob(bez(z$x,ctrl$x,z$xend),bez(z$y,ctrl$y,z$yend),
                id.lengths=rep.int(length(t),nrow(z)),default.units="npc",gp=gp)
  }
  if (vector_edges) result else grid::gTree(content=result,dpi=edge_dpi,cl="ezEdgeRaster")
}

.ez_capture <- function(content, width, height, dpi) {
  if (!requireNamespace("ragg",quietly=TRUE)) stop("Install ragg for raster output.")
  capture <- ragg::agg_capture(width=width,height=height,units="in",
                              background="transparent",res=dpi)
  on.exit(grDevices::dev.off())
  grid::grid.newpage()
  grid::grid.draw(content)
  capture(native=TRUE)
}
makeContent.ezEdgeRaster <- function(x) {
  w <- grid::convertWidth(grid::unit(1,"npc"),"in",valueOnly=TRUE)
  h <- grid::convertHeight(grid::unit(1,"npc"),"in",valueOnly=TRUE)
  img <- .ez_capture(x$content,w,h,x$dpi)
  grid::setChildren(x,grid::gList(grid::rasterGrob(img,width=1,height=1,
                                                 default.units="npc",interpolate=FALSE)))
}
.ez_geom <- function(...) {
  geom <- ggplot2::ggproto("GeomEzEdges",ggplot2::GeomSegment,
        default_aes=ggplot2::aes(colour="black",linewidth=.3,alpha=NA,ezbend=0),
        draw_panel=.ez_edges)
  ggplot2::layer(geom=geom,position="identity",stat="identity",...)
}

# Measures always use the complete, undirected graph. A weighted link has
# magnitude |w| and path length 1/|w|. The sign is preserved for drawing.
.ez_base_metrics <- c(degree="Degree", clustering="Clustering coefficient",
  local_efficiency="Local efficiency", global_efficiency="Global efficiency",
  closeness="Closeness centrality", betweenness="Betweenness centrality",
  eccentricity="Eccentricity", eigenvector="Eigenvector centrality",
  pagerank="PageRank", subgraph="Subgraph centrality", coreness="K-coreness",
  accessibility="Accessibility")
.ez_metric_names <- local({
  nm <- names(.ez_base_metrics)
  binary <- setNames(.ez_base_metrics,paste0("@",nm))
  weighted <- setNames(paste("Weighted",tolower(.ez_base_metrics)),paste0("@weighted_",nm))
  names(weighted)[1L] <- "@strength"
  weighted[1L] <- "Strength"
  weighted["@weighted_pagerank"] <- "Weighted PageRank"
  weighted["@weighted_coreness"] <- "Weighted K-coreness"
  c(binary,weighted)
})
.ez_metric_label <- function(key,h) {
  nm <- .ez_metric_names[[key]]
  if (key=="@global_efficiency") nm <- "Nodal efficiency"
  if (key=="@weighted_global_efficiency") nm <- "Weighted nodal efficiency"
  if (endsWith(key,"accessibility")) paste0(nm," (h = ",h,")") else nm
}
.ez_h <- function(h) {
  if (!is.numeric(h) || length(h)!=1L || !is.finite(h) || h<1 || h>20 || h!=floor(h))
    stop("Use an integer walk length from 1 to 20.")
  as.integer(h)
}
.ez_metric_key <- function(metric,weighted=NULL) {
  if (!is.character(metric) || anyNA(metric) || !length(metric)) stop("Name a network measure.")
  m <- sub("^@","",metric)
  m[m=="weighted_degree"] <- "strength"
  if (!is.null(weighted)) {
    if (!is.logical(weighted) || anyNA(weighted) || !length(weighted)) stop("Use TRUE or FALSE for weighted.")
    m <- sub("^weighted_","",m)
    m[m=="strength"] <- "degree"
    m <- unlist(lapply(weighted,function(w) if (!w) m else ifelse(m=="degree","strength",paste0("weighted_",m))),use.names=FALSE)
  }
  key <- paste0("@",m)
  bad <- setdiff(key,names(.ez_metric_names))
  if (length(bad)) stop("Unknown network measure: ",paste(bad,collapse=", "))
  unique(key)
}

# Compute diag(exp(A)) for symmetric A with non-negative entries. Scaling
# and squaring avoids amplification of roundoff from small eigenvector entries.
.ez_subgraph <- function(A,bound) {
  shifts <- max(0,ceiling(log2(bound))+2L)
  x <- A/2^shifts
  x2 <- tcrossprod(x)
  x3 <- x %*% x2
  x4 <- tcrossprod(x2)
  # With the maximum row sum at most 1/4, the degree-15 Taylor
  # polynomial is accurate to double precision. Evaluate in blocks of four.
  block <- function(k) {
    a <- x/factorial(k+1) + x2/factorial(k+2) + x3/factorial(k+3)
    diag(a) <- diag(a)+1/factorial(k)
    a
  }
  value <- block(12)
  for (k in c(8,4,0)) value <- block(k)+x4 %*% value
  for (k in seq_len(shifts)) {
    value <- tcrossprod(value)
    if (any(!is.finite(diag(value)))) stop("Subgraph centrality exceeds the numerical range.")
  }
  diag(value)
}

.ez_scores <- function(links,n,keys,h=2L) {
  h <- .ez_h(h)
  i <- as.integer(links$i)+1L
  j <- as.integer(links$j)+1L
  from <- c(i,j)
  to <- c(j,i)
  degree <- tabulate(from,nbins=n)
  a <- abs(as.numeric(links$w))
  peak <- max(c(0,a))
  if (!peak) peak <- 1
  out <- list()
  if ("@degree" %in% keys) out[["@degree"]] <- degree
  if (!length(i)) {
    for (key in keys) out[[key]] <- rep(if (endsWith(key,"pagerank")) 1/n else
      if (endsWith(key,"subgraph")) 1 else 0,n)
    return(out)
  }
  group_sum <- function(x) {
    g <- rowsum(x,from,reorder=FALSE)
    v <- numeric(n)
    v[as.integer(rownames(g))] <- g[,1L]
    v
  }
  if ("@strength" %in% keys) out[["@strength"]] <- group_sum(rep(a,2L))
  if (all(keys %in% names(out))) return(out)
  ix <- split(seq_along(from),factor(from,levels=seq_len(n)))
  adj <- lapply(ix,function(k) to[k])
  for (weighted in c(FALSE,TRUE)) {
    prefix <- if (weighted) "@weighted_" else "@"
    active <- setdiff(keys,names(out))
    active <- active[startsWith(active,"@weighted_")==weighted]
    if (!length(active)) next
    want <- function(k) paste0(prefix,k) %in% active
    w <- if (weighted) rep(a,2L) else rep(1,length(to))
    total <- if (weighted) group_sum(w) else degree
    scale <- if (weighted) peak else 1
    if (want("clustering")) {
      # Onnela triangle intensity with weights scaled by their maximum.
      z <- w/scale
      v <- numeric(n)
      marked <- numeric(n)
      for (u in which(degree>=2)) {
        nb <- adj[[u]]
        marked[nb] <- z[ix[[u]]]
        e <- unlist(ix[nb],use.names=FALSE)
        e <- e[marked[to[e]]>0 & from[e]<to[e]]
        v[u] <- sum((marked[from[e]]*marked[to[e]]*z[e])^(1/3))/choose(degree[u],2)
        marked[nb] <- 0
      }
      out[[paste0(prefix,"clustering")]] <- v
    }
    if (want("coreness")) {
      rest <- total
      shell <- 0
      v <- numeric(n)
      for (step in seq_len(n)) {
        u <- which.min(rest)
        v[u] <- shell <- max(shell,rest[u])
        rest[u] <- Inf
        nb <- adj[[u]]
        rest[nb] <- rest[nb]-w[ix[[u]]]
      }
      out[[paste0(prefix,"coreness")]] <- v
    }
    for (k in c("eigenvector","pagerank")) if (want(k)) {
      page <- k=="pagerank"
      x <- rep(if (page) 1/n else 1,n)
      weights <- if (page) w/total[to] else w/scale
      for (step in seq_len(10000L)) {
        add <- group_sum(x[to]*weights)
        if (page) y <- (.15+.85*sum(x[degree==0]))/n+.85*add else {
          y <- x+add
          y <- y/max(y)
        }
        if (max(abs(y-x))<1e-12) break
        if (step==10000L) stop("Centrality did not converge.")
        x <- y
      }
      if (!page) y[degree==0] <- 0
      out[[paste0(prefix,k)]] <- y
    }
    if (want("accessibility")) {
      # Entropy of the endpoint distribution of an h-step random walk.
      v <- numeric(n)
      prob <- w/total[from]
      for (u in which(degree>0)) {
        p <- numeric(n)
        p[u] <- 1
        for (step in seq_len(h)) {
          e <- unlist(ix[p>0],use.names=FALSE)
          g <- rowsum(p[from[e]]*prob[e],to[e],reorder=FALSE)
          p[] <- 0
          p[as.integer(rownames(g))] <- g[,1L]
        }
        p <- p[p>0]
        v[u] <- exp(-sum(p*log(p)))
      }
      out[[paste0(prefix,"accessibility")]] <- v
    }
    if (want("subgraph")) {
      A <- matrix(0,n,n)
      A[cbind(from,to)] <- w/scale
      out[[paste0(prefix,"subgraph")]] <- .ez_subgraph(A,max(total)/scale)
    }
    path <- c("global_efficiency","closeness","betweenness","eccentricity")
    if (!any(want(c(path,"local_efficiency")))) next
    lengths <- 1/w
    if (any(!is.finite(lengths))) stop("An edge is too small for inverse-weight distances.")
    close <- function(x,y) abs(x-y)<=1e-12*pmax(x,y)
    # BFS / Dijkstra. Record shortest path multiplicities only for Brandes.
    search <- function(src,skip=0L,brandes=FALSE,targets=NULL) {
      d <- rep(Inf,n)
      d[src] <- 0
      queue <- integer(n)
      queue[1L] <- src
      last <- 1L
      if (weighted) pending <- d
      if (brandes) {
        sigma <- numeric(n)
        sigma[src] <- 1
      }
      if (skip) {
        left <- logical(n)
        left[targets] <- TRUE
      }
      for (t in seq_len(n)) {
        if (weighted) {
          u <- which.min(pending)
          if (is.infinite(pending[u])) break
          pending[u] <- Inf
          queue[t] <- u
          last <- t
        } else {
          if (t>last) break
          u <- queue[t]
        }
        if (skip && left[u]) {
          left[u] <- FALSE
          if (!any(left)) break
        }
        e <- ix[[u]]
        nb <- to[e]
        if (!length(nb)) next
        nd <- d[u]+lengths[e]
        improve <- nb!=skip & nd<d[nb]
        if (brandes) {
          tied <- is.finite(d[nb]) & d[u]<d[nb] & close(nd,d[nb])
          sigma[nb[tied]] <- sigma[nb[tied]]+sigma[u]
          improve <- improve & !tied
          sigma[nb[improve]] <- sigma[u]
        }
        fresh <- nb[improve]
        if (length(fresh)) {
          d[fresh] <- nd[improve]
          if (weighted) pending[fresh] <- d[fresh] else {
            queue[last+seq_along(fresh)] <- fresh
            last <- last+length(fresh)
          }
        }
      }
      if (!brandes) return(d)
      delta <- numeric(n)
      if (last>1L) for (t in last:2L) {
        u <- queue[t]
        nb <- adj[[u]]
        prev <- nb[d[nb]<d[u] & close(d[nb]+lengths[ix[[u]]],d[u])]
        delta[prev] <- delta[prev]+sigma[prev]*((1+delta[u])/sigma[u])
      }
      delta[src] <- 0
      list(d=d,delta=delta)
    }
    # Use compiled graph traversals when available. Batches bound the
    # distance workspace even when the input has many thousands of nodes.
    fast <- requireNamespace("igraph",quietly=TRUE) && utils::packageVersion("igraph")>="2.0.0"
    if (fast) {
      graph <- igraph::add_edges(igraph::make_empty_graph(n,directed=FALSE),as.vector(rbind(i,j)))
      len <- if (weighted) 1/a else NA
      if (want("betweenness"))
        out[[paste0(prefix,"betweenness")]] <- if (n<=2L) numeric(n) else
          as.numeric(igraph::betweenness(graph,directed=FALSE,weights=len,normalized=TRUE))
      if (any(want(setdiff(path,"betweenness")))) {
        reach <- eff <- far <- numeric(n)
        for (first in seq.int(1L,n,by=128L)) {
          rows <- seq.int(first,min(n,first+127L))
          z <- igraph::distances(graph,v=rows,weights=len)
          z[!is.finite(z)] <- 0
          if (want("eccentricity")) far[rows] <- apply(z,1L,max)
          if (want("closeness")) {
            total_distance <- rowSums(z)
            reach[rows] <- ifelse(total_distance>0,rowSums(z>0)/total_distance,0)
          }
          if (want("global_efficiency")) {
            z[z==0] <- Inf
            eff[rows] <- rowSums(1/z)/(n-1)
          }
        }
        scores <- list(global_efficiency=eff,closeness=reach,eccentricity=far)
        for (k in names(scores)[want(names(scores))]) out[[paste0(prefix,k)]] <- scores[[k]]
      }
    } else if (any(want(path))) {
      bc <- eff <- far <- reach <- numeric(n)
      brandes <- want("betweenness") && n>2L
      for (src in which(degree>0)) {
        z <- search(src,brandes=brandes)
        if (brandes) {
          bc <- bc+z$delta
          z <- z$d
        }
        z <- z[is.finite(z) & z>0]
        eff[src] <- sum(1/z)/(n-1)
        reach[src] <- length(z)/sum(z)
        far[src] <- max(z)
      }
      if (brandes) bc <- bc/((n-1)*(n-2))
      scores <- list(global_efficiency=eff,closeness=reach,betweenness=bc,eccentricity=far)
      for (k in path[want(path)]) out[[paste0(prefix,k)]] <- scores[[k]]
    }
    if (want("local_efficiency")) {
      # Paths may traverse the entire remaining graph after removing the ego.
      if (fast) {
        v <- igraph::local_efficiency(graph,weights=len,directed=FALSE)
      } else {
        v <- numeric(n)
        for (u in which(degree>=2L)) {
          nb <- adj[[u]]
          for (j0 in seq_len(length(nb)-1L)) {
            targets <- nb[seq.int(j0+1L,length(nb))]
            d <- search(nb[j0],skip=u,targets=targets)
            v[u] <- v[u]+sum(1/d[targets])
          }
          v[u] <- v[u]/choose(length(nb),2)
        }
      }
      out[[paste0(prefix,"local_efficiency")]] <- as.numeric(v)
    }
  }
  if (!all(keys %in% names(out))) stop("Unknown network measure.")
  if (any(!is.finite(unlist(out)))) stop("A network measure exceeds the numerical range.")
  # Roundoff between equivalent nodes must not expand to the full size range.
  lapply(out,function(x) {
    if (diff(range(x))<=1e-12*max(abs(x))) x[] <- x[1L]
    x
  })
}

.ez_metric <- function(links,n,key,h=2L) .ez_scores(links,n,key,h)[[key]]
.ez_steps <- function(p) {
  steps <- attr(p,"nc_settings")$walkSteps
  if (is.null(steps)) steps <- attr(p,"nc_spec")$inputs$walk_steps
  if (is.null(steps)) 2L else steps
}
ez_node_metric <- function(p,metric="degree",weighted=NULL,h=.ez_steps(p)) {
  spec <- attr(p,"nc_spec")
  if (is.null(spec)) stop("Supply a plot created by eznetplot().")
  key <- .ez_metric_key(metric,weighted)
  if (length(key)!=1L) stop("For several measures use ez_network_measures().")
  values <- .ez_metric(spec$full,length(spec$ids),key,h)
  setNames(values,spec$ids)
}
ez_global_efficiency <- function(p,weighted=FALSE) {
  mean(ez_node_metric(p,"global_efficiency",weighted))
}
# Tabulate one row per node. The mean of nodal efficiencies is global efficiency.
ez_network_measures <- function(p,metrics=NULL,weighted=NULL,h=.ez_steps(p)) {
  spec <- attr(p,"nc_spec")
  if (is.null(spec)) stop("Supply a plot created by eznetplot().")
  if (is.null(metrics)) {
    metrics <- names(.ez_base_metrics)
    if (is.null(weighted)) weighted <- c(FALSE,TRUE)
  }
  keys <- .ez_metric_key(metrics,weighted)
  values <- .ez_scores(spec$full,length(spec$ids),keys,h)
  tab <- data.frame(node_id=as.character(spec$ids),stringsAsFactors=FALSE)
  for (key in keys) {
    name <- substring(key,2L)
    v <- values[[key]]
    if (endsWith(name,"accessibility")) name <- paste0(name,"_h",h)
    if (endsWith(name,"global_efficiency")) {
      tab[[sub("global_","nodal_",name)]] <- v
      v <- mean(v)
    }
    tab[[name]] <- v
  }
  tab
}
ez_export_measures <- function(p,file,metrics=NULL,weighted=NULL,h=.ez_steps(p)) {
  tab <- ez_network_measures(p,metrics,weighted,h)
  utils::write.csv(tab,file,row.names=FALSE,fileEncoding="UTF-8")
  invisible(tab)
}


.ez_raster_points <- function(layer,dpi) {
  force(dpi)
  draw <- layer$geom$draw_panel
  geom <- ggplot2::ggproto("GeomEzNodeRaster",layer$geom,
    draw_panel=function(data,panel_params,coord,na.rm=FALSE) {
      content <- draw(data,panel_params,coord,na.rm=na.rm)
      # ggplot's point grob uses panel-native [0,1] units. The capture
      # device has a different native viewport, so transfer in npc instead.
      content$x <- grid::unit(as.numeric(content$x),"npc")
      content$y <- grid::unit(as.numeric(content$y),"npc")
      grid::gTree(content=content,dpi=dpi,cl="ezEdgeRaster")
    })
  ggplot2::ggproto(NULL,layer,geom=geom)
}

# Display thresholds in percentile units. Use the full range if tied
# quantiles would collapse the scale. Raw tables and graph scores stay intact.
.ez_percentiles <- function(x) {
  if (!is.numeric(x) || length(x) != 2L || any(!is.finite(x)) ||
      x[1] < 0 || x[2] > 100 || x[1] >= x[2])
    stop("Supply lower and upper percentiles with 0 <= lower < upper <= 100.")
  as.numeric(x)
}

.ez_clip <- function(values, bounds) {
  if (is.null(values) || !isTRUE(values$numeric) || all(bounds == c(0, 100)))
    return(values)
  x <- as.numeric(values$data)
  if (!any(is.finite(x))) return(values)
  lim <- stats::quantile(x[is.finite(x)], bounds / 100, type = 7, names = FALSE)
  if (lim[1] < lim[2]) values$data <- pmin(pmax(x, lim[1]), lim[2])
  values
}

.ez_settings_defaults <- function(data) {
  n <- length(data$panels)*length(data$defaults$views)
  opacity <- if (data$dim==3L) "@depth" else "@fixed"
  more <- list(titleText=data$title,nameAxial=if (data$dim==2) "XY" else "Axial",
    nameSagittal="Sagittal",nameCoronal="Coronal",nodeMin=.4,walkSteps=2L,
    colourLow=0,colourHigh=100,sizeLow=0,sizeHigh=100,
    figWidth=if (n==1) 150 else 180,figHeight=if(n==1) 150 else if(n>3) 155 else 100,
    fontTitle=13,fontView=10,fontLegend=8,fontLabel=min(72,max(3,round(data$defaults$labelSize*72/25.4,2))),
    layoutMode="auto",showTitle=TRUE,showViews=TRUE,showLegend=TRUE,showLabels=TRUE,
    rasterParts="edges",figureType="pdf",
    alphaBy=if (isTRUE(data$defaults$mappedAlpha)) "@fixed" else opacity,
    edgeAlphaBy=opacity,nodeFade=.8,edgeFade=.8)
  c(data$defaults,more[setdiff(names(more),names(data$defaults))])
}

.ez_cols <- function(mode,count) {
  min(count,switch(mode,row=count,column=1L,two=2L,three=3L,four=4L,
    auto=if (count>6L) 4L else if (count==4L) 2L else min(3L,count)))
}

.ez_format <- function(q,data,s) {
  views <- as.character(s$views)
  captions <- c(Axial=s$nameAxial,Sagittal=s$nameSagittal,Coronal=s$nameCoronal)
  count <- length(views)*length(data$panels)
  cols <- .ez_cols(s$layoutMode,count)
  if (inherits(q$facet,"FacetWrap")) {
    pars <- q$facet$params
    pars$ncol <- min(count,cols)
    pars$nrow <- NULL
    if (length(views)>1L)
      pars$labeller <- ggplot2::labeller(.nc_view=function(v) unname(captions[as.character(v)]))
    original_facet <- q$facet
    q$facet <- ggplot2::ggproto(NULL,original_facet,params=pars)
  }
  if (count==1L && s$showViews) {
    txt <- if (nzchar(data$panels[1])) data$panels[1] else unname(captions[tools::toTitleCase(views)])
    if (nzchar(txt) && inherits(q$facet,"FacetNull")) q <- q + ggplot2::labs(subtitle=txt)
  }
  q + ggplot2::labs(title=if (s$showTitle && nzchar(s$titleText)) s$titleText else NULL) +
    ggplot2::theme(plot.title.position="plot",
      plot.title=ggplot2::element_text(size=s$fontTitle,face="bold",colour="#223849"),
      plot.subtitle=ggplot2::element_text(size=s$fontView,face="bold",colour="#223849",hjust=0),
      strip.text=if (s$showViews) ggplot2::element_text(size=s$fontView,face="bold",colour="#223849",hjust=0) else ggplot2::element_blank(),
      legend.position=if (s$showLegend) "bottom" else "none",
      legend.spacing=grid::unit(2,"pt"),legend.key.size=grid::unit(s$fontLegend*1.5,"pt"),
      legend.text=ggplot2::element_text(size=s$fontLegend),
      legend.title=ggplot2::element_text(size=s$fontLegend,face="bold"),
      legend.box="vertical",legend.margin=ggplot2::margin(1,2,1,2))
}

# Match the browser's export canvas, in PDF points. The actual node and
# link aesthetics come from ggplot_build(), including filtered links and
# rotated coordinates. Keep ggplot2's renderer for user-edited plots.
.ez_signature <- function(p) {
  list(p$data,p$layers,p$mapping,p$theme,p$labels,p$facet,p$coordinates,
       p$scales$scales,p$guides$guides)
}
.ez_stamp <- function(p) {
  attr(p,"ez_unedited") <- .ez_signature(p)
  p
}
.ez_clean <- function(p) {
  !is.null(attr(p,"ez_unedited")) && identical(attr(p,"ez_unedited"),.ez_signature(p))
}

.ez_key_name <- function(k) {
  switch(k,"@id"="Node ID","@degree"="Degree",".nc_value"="Annotation",
         if (nchar(k)<2) k else paste0(toupper(substr(k,1,1)),substring(k,2)))
}
.ez_number <- function(x) format(signif(x,4),scientific=FALSE,trim=TRUE,big.mark=",")

# Emit an ordered set of vector drawing commands. Keeping text separate
# allows hybrid output to rasterise only the requested geometry.
.ez_page <- function(p,data,s,w,h) {
  built <- ggplot2::ggplot_build(p)
  point <- attr(p,"nc_spec")$point_layer
  nd <- built$data[[point]]
  ed <- if (point>1L) built$data[[1L]]
  labels <- if (s$showLabels && !is.null(built$data[[point]])) {
    k <- which(vapply(built$data,function(x) "label" %in% names(x),logical(1)))
    if (length(k)) built$data[[k[1L]]]
  }
  view <- as.character(s$views)
  names <- c(axial=s$nameAxial,sagittal=s$nameSagittal,coronal=s$nameCoronal)
  captions <- unlist(lapply(view,function(v) {
    base <- names[[v]]
    ifelse(!nzchar(data$panels),base,if (length(view)>1L && nzchar(base))
      paste(data$panels,base,sep=" · ") else data$panels)
  }),use.names=FALSE)
  count <- length(captions)
  if (count!=nrow(built$layout$layout)) stop("The ggplot panel layout changed. Use renderer='ggplot'.")
  cols <- .ez_cols(s$layoutMode,count)
  rows <- ceiling(count/cols)
  margin <- min(16,min(w,h)*.05)
  gap <- 8
  cw <- (w-2*margin-gap*(cols-1))/cols
  ink <- "#223849"
  # Measure Arial at its design size to avoid rounding each glyph to a
  # pixel. Fall back to PDF metrics without opening an on-screen device.
  if (requireNamespace("systemfonts",quietly=TRUE) &&
      "weight" %in% names(formals(systemfonts::string_width)) &&
      "Arial" %in% systemfonts::system_fonts()$family) {
    width <- function(x,fs,bold=FALSE) {
      if (!length(x)) return(numeric())
      # Measure each word separately so kerning across spaces does not
      # move labels into a different collision-avoidance position.
      words <- strsplit(paste0(x," ")," ",fixed=TRUE)
      tokens <- unique(c(" ",unlist(words,use.names=FALSE)))
      widths <- systemfonts::string_width(tokens,family="Arial",size=2048,res=72,
        weight=if(bold) "bold" else "normal")*fs/2048
      vapply(words,function(z) sum(widths[match(z,tokens)])+(length(z)-1)*widths[1],numeric(1))
    }
  } else {
    grDevices::pdf(NULL,pointsize=12)
    on.exit(grDevices::dev.off())
    width <- function(x,fs,bold=FALSE)
      suppressWarnings(graphics::strwidth(as.character(x),units="inches",cex=100/12,
        font=if(bold) 2L else 1L))*72/100*fs
  }
  fit <- function(x,limit,fs,bold=FALSE) fs*min(1,limit/max(1,width(x,fs,bold)))
  text <- function(x,y,txt,fs,bold=FALSE,col=ink)
    list(kind="text",x=x,y=y,txt=as.character(txt),fs=fs,bold=bold,col=col)
  dots <- function(x,y,r,fill,alpha=1,stroke=NA_character_,lw=0)
    list(kind="dots",x=x,y=y,r=r,fill=fill,col=stroke,lw=lw,alpha=alpha)
  line <- function(x,y,u,v,col,lw,alpha=1,bend=0)
    list(kind="line",x=x,y=y,u=u,v=v,col=col,lw=lw,alpha=alpha,bend=bend)
  head <- foot <- list()
  top <- margin
  limit <- w-2*margin
  if (s$showTitle && nzchar(s$titleText)) {
    fs <- fit(s$titleText,limit,s$fontTitle,TRUE)
    head[[1]] <- text(margin,margin+fs,s$titleText,fs,TRUE)
    top <- top+fs*1.45+3
  }
  f <- s$fontLegend
  offset <- 0
  nlines <- 0L
  reserve <- function(space) {
    if (space>limit+.01) stop("Increase page width or reduce the legend font.")
    if (!nlines || offset+space>limit) {
      nlines <<- nlines+1L
      offset <<- 0
    }
    x <- margin+offset
    offset <<- offset+space
    x
  }
  key <- function(cmd) {
    cmd$y <- cmd$y+(nlines-1)*f*1.7
    if (cmd$kind=="line") cmd$v <- cmd$v+(nlines-1)*f*1.7
    foot[[length(foot)+1L]] <<- cmd
  }
  word <- function(label) {
    fs <- fit(label,limit-f*1.4,f,TRUE)
    x <- reserve(width(label,fs,TRUE)+f*1.4)
    key(text(x,0,label,fs,TRUE))
  }
  marker <- function(label,col,edge=FALSE) {
    if (limit<=2.7*f) stop("Increase page width or reduce the legend font.")
    fs <- fit(label,limit-2.7*f,f)
    x <- reserve(2.7*f+width(label,fs))
    if (edge) key(line(x,-.34*f,x+f,-.34*f,col,.21*f))
    else key(dots(x+.45*f,-.34*f,.41*f,col))
    key(text(x+1.3*f,0,label,fs))
  }
  if (s$showLegend) {
    display <- attr(p, "ez_display")
    field <- if (is.null(display)) data$fields[[s$field]] else display$colour
    field_title <- if (s$field %in% names(.ez_metric_names))
      .ez_metric_label(s$field, s$walkSteps) else .ez_key_name(s$field)
    vals <- field$data
    which_vals <- which(!is.na(vals) & !duplicated(vals))
    if (length(which_vals)) {
      palette <- data$palette[[s$palette]]
      original <- s$palette=="Original"
      if (field$numeric) which_vals <- which_vals[order(vals[which_vals])]
      n <- length(which_vals)
      if (field$numeric && n>1L) {
        word(field_title)
        stops <- if (original) data$style$fill[which_vals] else palette
        if (length(stops)>24) stops <- stops[1+round((0:23)*(length(stops)-1)/23)]
        ramp <- grDevices::colorRamp(stops,space="rgb")
        rgb <- floor(ramp((0:119)/119)+.5+1e-10)
        colours <- grDevices::rgb(rgb[,1],rgb[,2],rgb[,3],maxColorValue=255)
        lo <- .ez_number(min(vals,na.rm=TRUE))
        hi <- .ez_number(max(vals,na.rm=TRUE))
        left <- width(lo,f)+.6*f
        right <- width(hi,f)+.6*f
        len <- min(11*f,limit-left-right-f)
        if (len<10) stop("Increase page width or reduce the legend font.")
        x <- reserve(left+len+right+f)
        key(text(x,0,lo,f))
        x0 <- x+left+(0:119)*len/120
        key(line(x0,-.34*f,x0+len/120+.15,-.34*f,colours,.88*f))
        key(text(x+left+len+.6*f,0,hi,f))
      } else if (n<=24L) {
        word(field_title)
        colours <- if (original) data$style$fill[which_vals] else if (field$numeric)
          nd$fill[which_vals] else rep_len(palette,n)
        for (j in seq_len(n)) marker(vals[which_vals[j]],colours[j])
      }
    }
    if (s$signed && nrow(nd) && !is.null(ed) && nrow(ed)) {
      marker("Positive",s$positive,TRUE)
      marker("Negative",s$negative,TRUE)
    }
    if (!s$sizeBy %in% c("@fixed","@plot")) {
      sizes <- if (is.null(display)) data$fields[[s$sizeBy]]$data else display$size$data
      # Reuse the trained size scale for computed metrics such as
      # betweenness. The full graph was already traversed by ez_apply().
      if (is.null(sizes)) sizes <- built$plot$scales$get_scales("size")$get_limits()
      r <- if (any(is.finite(sizes))) range(sizes,finite=TRUE) else c(0,0)
      if (diff(r)>0) {
        title <- if (s$sizeBy %in% names(.ez_metric_names)) .ez_metric_label(s$sizeBy,s$walkSteps) else .ez_key_name(s$sizeBy)
        word(title)
        lo <- .ez_number(r[1]); hi <- .ez_number(r[2])
        x <- reserve(width(lo,f)+width(hi,f)+5*f)
        x1 <- x+width(lo,f)+2.7*f
        key(dots(x+.5*f,-.34*f,.52*f*s$nodeMin,"#597889"))
        key(text(x+1.3*f,0,lo,f))
        key(dots(x1,-.34*f,.52*f,"#597889"))
        key(text(x1+.85*f,0,hi,f))
      }
    }
  }
  below <- if (nlines) nlines*f*1.7+5 else 0
  foot <- lapply(foot,function(cmd) {
    baseline <- h-margin-2-(nlines-1L)*f*1.7
    cmd$y <- cmd$y+baseline
    if (cmd$kind=="line") cmd$v <- cmd$v+baseline
    cmd
  })
  rh <- (h-margin-below-top-(rows-1)*gap)/rows
  caption <- if (s$showViews && any(nzchar(captions))) s$fontView*1.4+3 else 0
  ph <- rh-caption
  if (cw<30 || ph<30) stop("Enlarge the page or reduce the number of panels or font sizes.")
  pt <- 72/25.4
  pad <- min(min(cw,ph)*.2,pt*(3.9+max(0,s$size-3)*.38))
  panels <- vector("list",count)
  for (k in seq_len(count)) {
    left <- margin+((k-1)%%cols)*(cw+gap)
    y0 <- top+floor((k-1)/cols)*(rh+gap)
    if (caption && nzchar(captions[k])) {
      fs <- fit(captions[k],cw,s$fontView,TRUE)
      head[[length(head)+1L]] <- text(left,y0+fs,captions[k],fs,TRUE)
    }
    nodes <- nd[nd$PANEL==k,,drop=FALSE]
    links <- if (!is.null(ed)) ed[ed$PANEL==k,,drop=FALSE]
    xr <- range(nodes$x); yr <- range(nodes$y)
    if (!is.null(links) && any(links$ezbend!=0)) {
      cp <- with(links,.ez_bends(x,y,xend,yend,ezbend))
      xr <- range(xr,.ez_extreme(links$x,cp$x,links$xend))
      yr <- range(yr,.ez_extreme(links$y,cp$y,links$yend))
    }
    scale <- min((cw-2*pad)/max(diff(xr),1e-9),(ph-2*pad)/max(diff(yr),1e-9))
    px <- function(x) (x-mean(xr))*scale+cw/2
    py <- function(y) (mean(yr)-y)*scale+ph/2
    edge <- if (!is.null(links) && nrow(links)) with(links,
      line(px(x),py(y),px(xend),py(yend),as.character(colour),.75*pt*as.numeric(linewidth),
           as.numeric(alpha),as.numeric(ezbend)))
    ord <- if (s$alphaBy=="@depth" && s$nodeFade>0) order(nodes$alpha) else seq_len(nrow(nodes))
    nodes$size[!is.finite(nodes$size)] <- 0
    nodes$stroke[!is.finite(nodes$stroke)] <- 0
    nodes$alpha[!is.finite(nodes$alpha)] <- 0
    radii <- pt*(.38*nodes$size+.22*nodes$stroke)
    points <- with(nodes[ord,,drop=FALSE],dots(px(x),py(y),radii[ord],as.character(fill),
      as.numeric(alpha),as.character(colour),stroke*.5*pt))
    words <- list()
    if (!is.null(labels)) {
      lab <- labels[labels$PANEL==k,,drop=FALSE]
      ids <- which(!is.na(lab$label) & nzchar(lab$label))
      fs <- s$fontLabel
      taken <- matrix(0,length(ids),4)
      attempts <- if (s$repel && length(ids)<=1000) 0:15 else 0
      widths <- width(lab$label[ids],fs)
      for (m in seq_along(ids)) {
        i <- ids[m]
        str <- as.character(lab$label[i])
        tw <- widths[m]
        for (j in attempts) {
          theta <- -pi/2+j*pi/4
          d <- radii[i]+fs*.32+if(j>=8) fs*1.6 else 0
          x <- max(1,min(cw-tw-1,px(lab$x[i])+cos(theta)*(d+tw/2)-tw/2))
          y <- max(fs,min(ph-2,py(lab$y[i])+sin(theta)*(d+fs/2)+fs*.37))
          if (!j) best <- c(x,y)
          if (length(attempts)>1 && m>1) {
            box <- taken[seq_len(m-1L),,drop=FALSE]
            if (any(x<box[,3]&x+tw>box[,1]&y-fs<box[,4]&y>box[,2])) next
          }
          best <- c(x,y)
          break
        }
        taken[m,] <- c(best[1]-1,best[2]-fs-1,best[1]+tw+1,best[2]+1)
        words[[m]] <- text(best[1],best[2],str,fs,FALSE,"#1E3443")
      }
    }
    panels[[k]] <- list(x=left,y=y0+caption,w=cw,h=ph,edge=edge,points=points,words=words)
  }
  list(w=w,h=h,head=head,panels=panels,foot=foot)
}


# A common set of point coordinates feeds vector SVG, the PDF device and
# ragg. Each hybrid panel is composited once and its labels are drawn last.
.ez_write <- function(page,file,ext,mode,dpi,layers) {
  svg <- ext=="svg"
  quartz_pdf <- ext=="pdf" && isTRUE(capabilities("aqua"))
  out <- character()
  fmt <- function(x) formatC(x,format="f",digits=4,decimal.mark=".")
  esc <- function(x) gsub(">","&gt;",gsub("<","&lt;",gsub("&","&amp;",x,fixed=TRUE),fixed=TRUE),fixed=TRUE)
  emit <- function(x) out <<- c(out,paste0(x,collapse="\n"))
  if (svg) emit(paste0('<svg xmlns="http://www.w3.org/2000/svg" width="',fmt(page$w),
    'pt" height="',fmt(page$h),'pt" viewBox="0 0 ',fmt(page$w),' ',fmt(page$h),'">'))
  draw <- function(g,ox=0,oy=0,to_svg=svg) {
    if (is.null(g)) return(invisible(NULL))
    x <- ox+g$x
    y <- oy+g$y
    if (g$kind=="text") {
      if (to_svg) emit(paste0('<text x="',fmt(x),'" y="',fmt(y),
        '" font-family="Arial, sans-serif" font-size="',fmt(g$fs),
        '" font-weight="',if(g$bold) 700 else 400,'" fill="',g$col,'">',esc(g$txt),'</text>'))
      else grid::grid.text(g$txt,x,y,default.units="native",just=c("left","bottom"),
        gp=grid::gpar(fontsize=g$fs,fontface=if(g$bold) "bold" else "plain",col=g$col))
      return(invisible(NULL))
    }
    if (g$kind=="dots") {
      use <- which(is.finite(g$r)&g$r>0&g$alpha>0)
      if (!length(use)) return(invisible(NULL))
      if (to_svg) {
        fill <- ifelse(is.na(g$fill),"none",.nc_hex(g$fill))
        stroke <- ifelse(is.na(g$col)|g$lw==0,"none",.nc_hex(g$col))
        emit(paste0('<circle cx="',fmt(x),'" cy="',fmt(y),'" r="',fmt(g$r),'" fill="',fill,
          '" stroke="',stroke,'" stroke-width="',fmt(g$lw),'" opacity="',g$alpha,'"/>')[use])
      } else {
        fill <- scales::alpha(g$fill,g$alpha)
        border <- scales::alpha(g$col,g$alpha)
        border[g$lw==0] <- NA
        grid::grid.circle(x[use],y[use],r=grid::unit(g$r[use],"bigpts"),default.units="native",
          gp=grid::gpar(fill=fill[use],col=border[use],lwd=g$lw[use]*96/72))
      }
      return(invisible(NULL))
    }
    u <- ox+g$u
    v <- oy+g$v
    ctrl <- .ez_bends(x,y,u,v,-g$bend)
    if (to_svg) {
      path <- ifelse(g$bend!=0,paste0('Q',fmt(ctrl$x),' ',fmt(ctrl$y),' '),'L')
      emit(paste0('<path d="M',fmt(x),' ',fmt(y),path,fmt(u),' ',fmt(v),
                  '" fill="none" stroke="',g$col,'" stroke-width="',fmt(g$lw),
                  '" stroke-opacity="',g$alpha,'"/>')[g$lw>0 & g$alpha>0])
    } else {
      col <- scales::alpha(g$col,g$alpha)
      col[g$lw<=0] <- NA
      gp <- grid::gpar(col=col,lwd=g$lw*96/72,lineend="butt",linejoin="round")
      if (all(g$bend==0)) grid::grid.segments(x,y,u,v,default.units="native",gp=gp)
      else {
        t <- seq(0,1,length.out=33)
        bez <- function(a,b,c) as.vector(outer((1-t)^2,a)+outer(2*t*(1-t),b)+outer(t^2,c))
        grid::grid.polyline(bez(x,ctrl$x,u),bez(y,ctrl$y,v),
          id.lengths=rep.int(length(t),length(x)),default.units="native",gp=gp)
      }
    }
    invisible(NULL)
  }
  start <- function(w,h) {
    grid::grid.newpage()
    grid::pushViewport(grid::viewport(xscale=c(0,w),yscale=c(h,0)))
  }
  # Use an isolated device so the caller's active graphics device is restored.
  bitmap <- function(w,h,paint,white=FALSE,path=NULL) {
    if (!requireNamespace("ragg",quietly=TRUE)) stop("Install ragg for raster output.")
    dim <- floor(c(w,h)*dpi/72+.5)
    if (min(dim)<1 || prod(dim)>9e7 || max(dim)>16384)
      stop("This raster is too large. Choose a lower DPI or smaller page.")
    bg <- if (white) "white" else "transparent"
    if (svg && !requireNamespace("jsonlite",quietly=TRUE)) stop("Install jsonlite for hybrid SVG.")
    if (svg) {
      path <- tempfile(fileext=".png")
      on.exit(unlink(path),add=TRUE)
    }
    if (!is.null(path)) ragg::agg_png(path,dim[1],dim[2],res=dpi,background=bg)
    else grab <- ragg::agg_capture(dim[1],dim[2],res=dpi,background=bg)
    id <- grDevices::dev.cur()
    tryCatch({
      start(w,h)
      paint()
      if (is.null(path)) pixels <- grab(native=TRUE)
    },finally=grDevices::dev.off(id))
    if (svg) return(jsonlite::base64_enc(readBin(path,"raw",n=file.size(path))))
    if (is.null(path)) pixels
  }
  image <- function(img,x,y,w,h) {
    if (svg) emit(paste0('<image x="',fmt(x),'" y="',fmt(y),'" width="',fmt(w),'" height="',fmt(h),
      '" preserveAspectRatio="none" href="data:image/png;base64,',gsub("[\r\n]","",img),'"/>'))
    else {
      if (quartz_pdf) {
        # Quartz embeds PDF images from the bottom up. A nativeRaster
        # stores complete pixel rows consecutively, unlike an R matrix.
        a <- attributes(img)
        dim(img) <- rev(a$dim)
        img <- img[,rev(seq_len(ncol(img))),drop=FALSE]
        attributes(img) <- a
      }
      grid::grid.raster(img,x=x,y=y,width=grid::unit(w,"bigpts"),height=grid::unit(h,"bigpts"),
        just=c("left","top"),default.units="native",interpolate=FALSE)
    }
  }
  paint <- function() {
    vector_svg <- svg && mode!="raster"
    for (g in page$head) draw(g,to_svg=vector_svg)
    for (panel in page$panels) {
      re <- mode=="hybrid" && "edges" %in% layers && length(panel$edge)>0
      rn <- mode=="hybrid" && "nodes" %in% layers
      if (!re) draw(panel$edge,panel$x,panel$y,vector_svg)
      if (re||rn) {
        img <- bitmap(panel$w,panel$h,function(){
          if (re) draw(panel$edge,to_svg=FALSE)
          if (rn) draw(panel$points,to_svg=FALSE)
        })
        image(img,panel$x,panel$y,panel$w,panel$h)
      }
      if (!rn) draw(panel$points,panel$x,panel$y,vector_svg)
      for (g in panel$words) draw(g,panel$x,panel$y,vector_svg)
    }
    for (g in page$foot) draw(g,to_svg=vector_svg)
  }
  if (ext=="png") bitmap(page$w,page$h,paint,TRUE,file)
  else {
    if (!svg) {
      # Quartz keeps fractional page dimensions and supports Unicode labels.
      if (quartz_pdf)
        grDevices::quartz(type="pdf",file=file,width=page$w/72,height=page$h/72,
                          family="Arial",bg="white")
      else grDevices::pdf(file,width=page$w/72,height=page$h/72,useDingbats=FALSE,bg="white")
      on.exit(grDevices::dev.off())
      start(page$w,page$h)
    }
    if (mode=="raster") {
      img <- bitmap(page$w,page$h,paint,TRUE)
      image(img,0,0,page$w,page$h)
    } else paint()
    if (svg) writeLines(enc2utf8(c(out,"</svg>")),file,useBytes=TRUE)
  }
  invisible(file)
}


ez_save <- function(p, file, mode=NULL, dpi=NULL, width=NULL, height=NULL,
                    raster_layers=NULL, renderer=c("auto","viewer","ggplot")) {
  renderer <- match.arg(renderer)
  viewer <- renderer=="viewer" || (renderer=="auto" && .ez_clean(p))
  s <- attr(p,"nc_settings")
  if (viewer) {
    origin <- attr(p,"nc_origin")
    if (is.null(origin)) origin <- p
    data <- .nc_payload(origin,"Spatial network")
    if (is.null(s)) s <- .nc_settings(NULL,data)
    if (!isTRUE(attr(p,"ez_title_set")) && !nzchar(s$titleText)) s$titleText <- data$title
  }
  if (is.null(width)) width <- if (!is.null(s$figWidth)) s$figWidth/25.4 else 9
  if (is.null(height)) height <- if (!is.null(s$figHeight)) s$figHeight/25.4 else 6
  if (is.null(raster_layers)) raster_layers <- if (is.null(s$rasterParts)) "edges" else s$rasterParts
  if (identical(raster_layers,"both")) raster_layers <- c("edges","nodes")
  if (!length(raster_layers) || !all(raster_layers %in% c("edges","nodes")))
    stop("Specify edges, nodes or both in raster_layers.")
  ext <- tolower(tools::file_ext(file))
  if (!ext %in% c("pdf","svg","png")) stop("Use .pdf, .svg, or .png.")
  a <- attr(p,"nc_spec")$inputs
  if (is.null(mode) && ext!="png") mode <- attr(p,"ez_export_mode")
  if (is.null(mode)) mode <- if (ext=="png") "raster" else if (isFALSE(a$vector_edges)) "hybrid" else "vector"
  mode <- match.arg(mode,c("vector","hybrid","raster"))
  if (is.null(dpi)) dpi <- if (!is.null(a$edge_dpi)) a$edge_dpi else 600
  if (any(!is.finite(c(dpi,width,height))) || min(width,height,dpi)<=0)
    stop("Supply positive width, height and dpi.")
  if (ext=="png" && mode!="raster") stop("PNG supports raster output only.")
  if (viewer) {
    page <- .ez_page(p,data,s,width*72,height*72)
    return(invisible(.ez_write(page,file,ext,mode,dpi,raster_layers)))
  }
  for (i in seq_along(p$layers)) if (inherits(p$layers[[i]]$geom,"GeomEzEdges")) {
    params <- p$layers[[i]]$geom_params
    params$vector_edges <- mode!="hybrid" || !"edges" %in% raster_layers
    params$edge_dpi <- dpi
    original <- p$layers[[i]]
    p$layers[[i]] <- .ez_geom(data=original$data,mapping=original$mapping,
                              params=c(params,original$aes_params),
                              inherit.aes=FALSE,show.legend=FALSE)
  }
  if (mode=="hybrid" && "nodes" %in% raster_layers) {
    point <- attr(p,"nc_spec")$point_layer
    if (length(point)) p$layers[[point]] <- .ez_raster_points(p$layers[[point]],dpi)
  }
  if (ext=="png") {
    if (!requireNamespace("ragg",quietly=TRUE)) stop("Install ragg to export PNG.")
    ggplot2::ggsave(file,p,width=width,height=height,dpi=dpi,device=ragg::agg_png,bg="white")
  } else {
    plot <- p
    if (mode=="raster") {
      capture <- .ez_capture(ggplot2::ggplotGrob(p),width,height,dpi)
      plot <- grid::rasterGrob(capture,width=1,height=1,default.units="npc",interpolate=FALSE)
    }
    if (ext=="pdf") {
      ggplot2::ggsave(file,plot,width=width,height=height,device=grDevices::pdf,
                      useDingbats=FALSE,bg="white")
    } else {
      # Some R builds report Cairo support even if its runtime is unavailable.
      if (requireNamespace("svglite",quietly=TRUE)) dev <- svglite::svglite
      else if (isTRUE(capabilities("cairo")) &&
               nzchar(suppressWarnings(grDevices::grSoftVersion()[["cairo"]]))) dev <- grDevices::svg
      else stop("For R SVG output install svglite, or choose SVG in the offline HTML viewer.")
      ggplot2::ggsave(file,plot,width=width,height=height,device=dev,bg="white")
    }
  }
  invisible(file)
}

# Rescale to a fractional loss of opacity. No spread means no fading.
.ez_distance <- function(values,near_is_high=FALSE,reference=0) {
  good <- is.finite(values)
  out <- numeric(length(values))
  if (!any(good)) return(out)
  r <- range(values[good])
  span <- diff(r)
  if (span<=1e-12*max(reference,abs(r))) return(out)
  out[good] <- if (near_is_high) (r[2]-values[good])/span else (values[good]-r[1])/span
  out
}


eznetplot <- function(
    nodes, edges = NULL, mapping = ggplot2::aes(),
    view = NULL, coords = NULL, index = NULL,
    facet = NULL, ncol = NULL, flip_x = FALSE, flip_y = FALSE,
    node_fill = "#299D93", node_colour = "#FFFFFF",
    node_size = 2.7, node_stroke = 0.29, node_alpha = 0.92,
    edge_colour = NULL, edge_width = NULL, edge_alpha = NULL,
    sparsity = 1, sparsity_base = c("nonzero", "possible"),
    ties = c("include", "first"),
    labels = NULL, label = NULL, label_size = 3, repel_labels = FALSE,
    edge_format = c("auto","matrix","list"), edge_columns = NULL,
    edge_curvature = 0, edge_direction = c("fixed","alternating","clockwise","counterclockwise"),
    edge_curve_scale = c("fixed","distance"), vector_edges = TRUE, edge_dpi = 600,
    node_size_by = NULL, node_min_ratio = .4,
    node_alpha_by = NULL, edge_alpha_by = NULL,
    node_fade = .8, edge_fade = .8, walk_steps = 2L,
    node_colour_by = NULL, colour_percentiles = c(0, 100),
    size_percentiles = c(0, 100)
) {
  fail <- function(...) stop(..., call. = FALSE)
  if (!requireNamespace("ggplot2", quietly = TRUE) ||
      utils::packageVersion("ggplot2") < "3.5.0")
    fail("Please install ggplot2 >= 3.5.0.")
  if (!is.data.frame(nodes) || !nrow(nodes) || anyDuplicated(names(nodes)))
    fail("nodes must be a nonempty data frame with unique column names.")
  nodes <- as.data.frame(nodes)
  if (anyNA(names(nodes)) || any(!nzchar(names(nodes)))) fail("Give every column a name.")
  if (any(startsWith(names(nodes), ".nc_")))
    fail("Column names beginning with .nc_ are reserved for plotting.")
  if (!inherits(mapping, "uneval") || any(c("x", "y") %in% names(mapping)))
    fail("Use ggplot2::aes() for node aesthetics and coords for positions.")

  # Automatic column matches only apply at the initial import. Explicit
  # mappings, fixed styles, facets and subsequent edits keep their meaning.
  auto_map <- missing(mapping) && is.null(facet)
  auto_fill <- auto_map && missing(node_fill) && is.null(node_colour_by)
  auto_size <- auto_map && missing(node_size_by) && missing(node_size)
  auto_opacity <- auto_map && missing(node_alpha_by) && missing(node_alpha)
  # Retain the original coordinate system for reversible, linked projections.
  inputs <- mget(names(formals(eznetplot)), envir = environment())
  inputs$walk_steps <- .ez_h(walk_steps)
  colour_percentiles <- .ez_percentiles(colour_percentiles)
  size_percentiles <- .ez_percentiles(size_percentiles)
  inputs$nodes <- nodes
  inputs$sparsity_base <- match.arg(sparsity_base)
  inputs$ties <- match.arg(ties)
  if (any(startsWith(names(nodes), "@"))) fail("Column names starting with @ are reserved.")
  inputs$edge_format <- edge_format <- match.arg(edge_format)
  inputs$edge_direction <- edge_direction <- match.arg(edge_direction)
  inputs$edge_curve_scale <- edge_curve_scale <- match.arg(edge_curve_scale)
  if (!is.numeric(edge_curvature) || length(edge_curvature)!=1L ||
      !is.finite(edge_curvature) || abs(edge_curvature)>1)
    fail("edge_curvature must be between -1 and 1.")
  if (!(isTRUE(vector_edges) || isFALSE(vector_edges)) || !is.numeric(edge_dpi) ||
      length(edge_dpi)!=1L || !is.finite(edge_dpi) || edge_dpi<=0)
    fail("Specify TRUE or FALSE for vector_edges and a positive edge_dpi.")
  # Identify each location once, even when annotations are in long format.
  pick <- function(keys,columns=names(nodes)) .ez_match_column(columns,keys)
  if (is.null(coords)) {
    axis_name <- function(k,geo) pick(c(k,paste0("coord",k),paste0(k,"coord"),
      paste0("mni",k),paste0(k,"mni"),paste0(k,"coordinate"),paste0("coordinate",k),geo))
    x <- axis_name("x","longitude")
    y <- axis_name("y","latitude")
    if (is.null(x) || is.null(y)) fail("Supply coords with the names of the X and Y columns.")
    coords <- c(x,y,axis_name("z","altitude"))
  }
  if (!is.character(coords) || !length(coords) %in% 2:3 ||
      anyDuplicated(coords) || !all(coords %in% names(nodes)) ||
      !all(vapply(nodes[coords], function(x) is.numeric(x) &&
                  is.null(dim(x)) && all(is.finite(x)), logical(1))))
    fail("Supply two or three distinct finite numeric coordinate columns via coords.")
  if (is.null(index)) index <- pick(c("index","id","nodeid","nodeindex","roi"))
  if (is.null(label)) label <- pick(c("label","acronym","name","region","node","roi"))
  inputs$index <- index
  inputs$label <- label
  if (!is.null(index) && (length(index) != 1L || !index %in% names(nodes)))
    fail("index must name a node ID column.")
  id <- if (is.null(index)) as.character(seq_len(nrow(nodes))) else
    as.character(nodes[[index]])
  if (anyNA(id) || any(!nzchar(id))) fail("Node IDs must be non-missing and nonempty.")
  ids <- unique(id)
  first <- match(ids, id)
  n <- length(ids)
  if (anyDuplicated(id)) {
    origin <- match(id, id)
    for (col in coords) {
      if (any(nodes[[col]] != nodes[[col]][origin]))
        fail("Repeated node IDs must have identical coordinates.")
    }
  }

  axes <- list(axial = c(1L, 2L), sagittal = c(2L, 3L), coronal = c(1L, 3L))
  if (is.null(view))
    view <- if (length(coords)==3L && is.null(facet) && !anyDuplicated(id)) names(axes) else "axial"
  inputs$view <- view <- tolower(view)
  if (!length(view) || !all(view %in% names(axes)) || anyDuplicated(view))
    fail("Choose one or more distinct views from axial, sagittal and coronal.")
  if (length(coords) == 2L && any(view != "axial"))
    fail("Sagittal and coronal views require a third coordinate.")
  flag <- function(x) isTRUE(x) || isFALSE(x)
  if (!flag(flip_x) || !flag(flip_y) || !flag(repel_labels))
    fail("flip_x, flip_y and repel_labels must each be TRUE or FALSE.")
  fraction <- function(x) is.numeric(x) && length(x) == 1L &&
    is.finite(x) && x >= 0 && x <= 1
  if (!fraction(node_alpha) || (!is.null(edge_alpha) && !fraction(edge_alpha)))
    fail("node_alpha and edge_alpha must be between 0 and 1.")

  if (!fraction(node_fade) || !fraction(edge_fade))
    fail("node_fade and edge_fade must be between 0 and 1.")
  default_alpha_by <- if (length(coords)==3L) "depth" else "fixed"
  if (is.null(node_alpha_by))
    node_alpha_by <- if (is.null(mapping$alpha)) default_alpha_by else "fixed"
  if (is.null(edge_alpha_by)) edge_alpha_by <- default_alpha_by
  inputs$node_alpha_by <- node_alpha_by <- match.arg(node_alpha_by,c("fixed","depth","length"))
  inputs$edge_alpha_by <- edge_alpha_by <- match.arg(edge_alpha_by,c("fixed","depth","length"))
  opacity_modes <- c(node_alpha_by,edge_alpha_by)
  if ("depth" %in% opacity_modes && length(coords)!=3L)
    fail("View depth requires three coordinates.")
  if (node_alpha_by!="fixed" && !is.null(mapping$alpha))
    fail("Choose either a node alpha aesthetic or spatial node opacity.")
  if (!fraction(sparsity)) fail("sparsity must be a fraction between 0 and 1.")
  if (!is.null(edge_width) && (!is.numeric(edge_width) || !length(edge_width) %in% 1:2 ||
      any(!is.finite(edge_width)) || any(edge_width < 0) || is.unsorted(edge_width)))
    fail("edge_width must be a nonnegative width or c(min, max).")
  if (!is.null(edge_colour) && length(edge_colour) != 1L && (length(edge_colour) != 2L ||
      !setequal(c("positive", "negative"), names(edge_colour))))
    fail("Supply one edge colour or a pair named positive and negative.")
  # Match the two matrix dimensions independently before testing symmetry.
  links <- NULL
  full <- list(i = integer(), j = integer(), w = numeric())
  if (is.null(edges)) weights <- numeric()
  if (!is.null(edges)) {
    sparsity_base <- match.arg(sparsity_base)
    ties <- match.arg(ties)
    if (edge_format=="list" || (edge_format=="auto" &&
        (!is.null(edge_columns) || !is.null(.ez_edge_columns(colnames(edges))) ||
         (is.data.frame(edges) && ncol(edges) %in% 2:3 && !identical(dim(edges),c(n,n))))))
    {
      list_data <- .ez_list_edges(edges,ids,edge_columns)
      rows <- ids
      ij <- list_data$ij
      weights <- list_data$weights
    } else {
      if (is.data.frame(edges)) edges <- as.matrix(edges)
      if (!is.matrix(edges) || !(is.numeric(edges) || is.logical(edges)) ||
          !identical(dim(edges), c(n, n)) || any(!is.finite(edges)))
        fail("edges must be a finite numeric or logical ", n, " x ", n, " matrix.")
      rn <- rownames(edges)
      cn <- colnames(edges)
      # read.table(header = FALSE) adds V1, V2, ... to an unlabelled matrix.
      if (identical(cn, paste0("V", seq_len(n))) &&
          (is.null(rn) || identical(rn,as.character(seq_len(n))))) rn <- cn <- NULL
      if (is.null(rn) && is.null(cn)) {
        rows <- as.character(seq_len(n))
        if (!setequal(rows, ids)) rows <- ids
      } else {
        if (is.null(rn) || is.null(cn) || !setequal(rn, ids) || !setequal(cn, ids))
          fail("Both matrix dimensions must match the node IDs, or both be unnamed.")
        rows <- rn
        edges <- edges[, match(rows, cn), drop = FALSE]
      }
      if (any(abs(edges-t(edges)) > 1e-12 * pmax(1,abs(edges),abs(t(edges)))))
        fail("edges must be symmetric. Directed networks are not supported.")
  
      ij <- which(upper.tri(edges) & edges != 0, arr.ind = TRUE)
      weights <- edges[ij]
    }
    pos <- match(rows, ids)
    full <- list(i = pos[ij[, 1]] - 1L, j = pos[ij[, 2]] - 1L, w = weights)
    if ("length" %in% opacity_modes || (edge_curve_scale=="distance" && edge_curvature != 0)) {
      loc <- as.matrix(nodes[first,coords,drop=FALSE])
      len <- sqrt(rowSums((loc[1L+full$i,,drop=FALSE] - loc[1L+full$j,,drop=FALSE])^2))
    }
  }
  # Match the viewer's starting style using the full input, even when filtered.
  if (is.null(edge_colour)) edge_colour <- if (any(weights<0))
    c(positive="#C34B36",negative="#2875AE") else "#395568"
  if (is.null(edge_width)) {
    width <- if (length(weights)>500L) .2 else .4
    edge_width <- if (length(unique(abs(weights)))>1L) c(.25,1)*width else width
  }
  if (is.null(edge_alpha)) edge_alpha <- min(.55,max(.025,4.5/sqrt(max(1,length(weights)))))
  inputs$edge_width <- edge_width
  inputs$edge_colour <- edge_colour
  inputs$edge_alpha <- edge_alpha
  if (length(weights)) {
    total <- if (sparsity_base == "possible") choose(n, 2) else length(weights)
    k <- min(length(weights), ceiling(sparsity * total))
    if (k > 0L) {
      magnitude <- abs(weights)
      keep <- seq_along(weights)
      if (k < length(weights)) {
        keep <- order(magnitude, decreasing = TRUE, method = "radix")[seq_len(k)]
        if (ties == "include") {
          keep <- which(magnitude >= magnitude[keep[k]])
          if (length(keep) > k)
            warning("Tied cutoff retained ", length(keep), " edges instead of ", k,
                    ". Use ties = 'first' for a strict count.", call. = FALSE)
        }
      }
      # Weak links first so the strongest remain visible. I() in the segment
      # layer keeps edge styles independent of the node scales and legends.
      keep <- keep[order(magnitude[keep],-keep)]
      ends <- first[match(rows, ids)]
      w <- weights[keep]
      bend <- switch(edge_direction,
        fixed=rep(edge_curvature,length(keep)),
        clockwise=rep(abs(edge_curvature),length(keep)),
        counterclockwise=rep(-abs(edge_curvature),length(keep)),
        alternating=edge_curvature * ifelse(keep %% 2L == 1L,1,-1))
      if (edge_curve_scale=="distance" && edge_curvature != 0) {
        if (max(len)>0) bend <- bend * len[keep]/max(len)
      }
      links <- data.frame(
        .ez_bend=bend,
        .nc_from = ends[ij[keep, 1]], .nc_to = ends[ij[keep, 2]], .nc_weight = w,
        .nc_width = min(edge_width) + diff(range(edge_width)) * abs(w) / max(abs(w)),
        .nc_colour = if (length(edge_colour) == 1L) edge_colour else
          unname(edge_colour[ifelse(w > 0, "positive", "negative")])
      )
    }
  }

  if ("length" %in% opacity_modes && !length(full$w))
    fail("Length-based opacity requires at least one input edge.")
  if (node_alpha_by=="length") {
    # Use all input links so threshold changes do not change the mapping.
    ends <- c(full$i,full$j)+1L
    totals <- rowsum(rep(len,2L),ends,reorder=FALSE)
    used <- as.integer(rownames(totals))
    means <- rep(NA_real_,n)
    means[used] <- totals[,1L]/tabulate(ends,nbins=n)[used]
    node_length <- .ez_distance(means)[match(id,ids)]
  }
  if (edge_alpha_by=="length" && !is.null(links))
    edge_length <- .ez_distance(len)[keep]

  # Translate each multi-view panel to a common centre. coord_fixed() uses
  # one physical scale for both axes and facet_wrap shares it across panels.
  project <- function(v) {
    xy <- coords[axes[[v]]]
    x <- nodes[[xy[1]]]
    y <- nodes[[xy[2]]]
    if (length(view) > 1L) {
      x <- x - mean(range(x))
      y <- y - mean(range(y))
    }
    d <- nodes
    d$.nc_x <- if (flip_x) -x else x
    d$.nc_y <- if (flip_y) -y else y
    d$.nc_view <- factor(v, levels = view, labels = tools::toTitleCase(view))
    if ("depth" %in% opacity_modes) {
      z <- nodes[[setdiff(coords,xy)]]
      d$.nc_depth <- .ez_distance(z,TRUE,max(diff(range(x)),diff(range(y))))
    }
    if (node_alpha_by!="fixed") {
      fade <- if (node_alpha_by=="depth") d$.nc_depth else node_length
      d$.nc_opacity <- node_alpha*(1-node_fade*fade)
    }
    d
  }
  projections <- lapply(view, project)
  points <- do.call(rbind, projections)
  strips <- if (length(view) > 1L) ".nc_view"
  if (!is.null(facet)) {
    if (!is.character(facet) || !length(facet) || anyDuplicated(facet) ||
        !all(facet %in% names(nodes)))
      fail("facet must contain names of distinct annotation columns.")
    points <- do.call(rbind, lapply(facet, function(f) {
      d <- points
      d$.nc_panel <- factor(f, levels = facet)
      d$.nc_value <- d[[f]]
      d
    }))
    if (!"fill" %in% names(mapping))
      mapping$fill <- ggplot2::aes(fill = .nc_value)$fill
    strips <- c(strips, ".nc_panel")
  }

  p <- ggplot2::ggplot(points, ggplot2::aes(x = .nc_x, y = .nc_y))
  xlim <- ylim <- NULL
  if (!is.null(links)) {
    segments <- do.call(rbind, lapply(projections, function(d) {
      from <- links$.nc_from
      to <- links$.nc_to
      fade <- switch(edge_alpha_by,
        fixed=0, length=edge_length, depth=(d$.nc_depth[from]+d$.nc_depth[to])/2)
      data.frame(links, .nc_view = d$.nc_view[from],
                 .nc_opacity = edge_alpha*(1-edge_fade*fade),
                 .nc_x = d$.nc_x[from], .nc_y = d$.nc_y[from],
                 .nc_xend = d$.nc_x[to], .nc_yend = d$.nc_y[to])
    }))
    if (edge_curvature != 0) {
      cp <- with(segments, .ez_bends(.nc_x,.nc_y,.nc_xend,.nc_yend,.ez_bend))
      xlim <- range(points$.nc_x, .ez_extreme(segments$.nc_x,cp$x,segments$.nc_xend))
      ylim <- range(points$.nc_y, .ez_extreme(segments$.nc_y,cp$y,segments$.nc_yend))
    }
    p <- p + .ez_geom(
      data = segments, inherit.aes = FALSE, show.legend = FALSE,
      params=list(vector_edges=vector_edges,edge_dpi=edge_dpi),
      mapping = ggplot2::aes(x = .nc_x, y = .nc_y, xend = .nc_xend, yend = .nc_yend,
                             alpha = I(.nc_opacity), colour = I(.nc_colour),
                             linewidth = I(.nc_width), ezbend=I(.ez_bend))
    )
  }
  style <- list(shape = 21, size = node_size, stroke = node_stroke,
                fill = node_fill, colour = node_colour, alpha = node_alpha)
  if (node_alpha_by!="fixed") mapping$alpha <- ggplot2::aes(alpha=I(.nc_opacity))$alpha
  style[names(style) %in% names(mapping)] <- NULL
  p <- p + do.call(ggplot2::geom_point, c(list(mapping = mapping), style))

  if (node_alpha_by=="depth" && node_fade>0) {
    # Only change paint order. Row indices still correspond to the node table.
    point <- length(p$layers)
    p$layers[[point]]$geom <- ggplot2::ggproto("GeomEzDepthPoint", ggplot2::GeomPoint,
      draw_panel=function(data,panel_params,coord,na.rm=FALSE) {
        ggplot2::GeomPoint$draw_panel(data[order(data$alpha),,drop=FALSE],
                                     panel_params,coord,na.rm=na.rm)
      })
  }

  # A continuous ggplot2 colour bar is raster by default. Use vector tiles for
  # numeric columns. For computed aesthetics, add the same guide explicitly.
  for (a in intersect(c("fill", "colour"), names(mapping))) {
    expr <- rlang::get_expr(mapping[[a]])
    if (is.symbol(expr) && is.numeric(points[[as.character(expr)]])) {
      bar <- ggplot2::guide_colourbar(display = "rectangles")
      p <- p + do.call(ggplot2::guides, setNames(list(bar), a))
    }
  }
  if (identical(rlang::get_expr(mapping$fill), quote(.nc_value)))
    p <- p + ggplot2::labs(fill = "Value")

  if (!is.null(labels) && !identical(labels, FALSE)) {
    if (is.null(label)) {
      candidates <- c("label", "acronym", "region", index)
      label <- candidates[candidates %in% names(nodes)][1]
    }
    if (length(label) != 1L || (!is.na(label) && !label %in% names(nodes)))
      fail("label must name a node text column.")
    text <- if (is.na(label)) id else as.character(nodes[[label]])
    if (!isTRUE(labels)) {
      selected <- as.character(labels)
      if (!all(selected %in% c(id, text))) fail("Unknown node ID or label in labels.")
      if (isTRUE(attr(labels,"ids_only"))) text[!id %in% selected] <- ""
      else text[!id %in% selected & !text %in% selected] <- ""
    }
    text[is.na(text)] <- id[is.na(text)]
    points$.nc_text <- rep(text, length.out = nrow(points))
    if (repel_labels) {
      if (!requireNamespace("ggrepel", quietly = TRUE))
        fail("Install ggrepel to use repel_labels = TRUE.")
      p <- p + ggrepel::geom_text_repel(
        ggplot2::aes(label = .nc_text), data = points, size = label_size,
        seed = 1, max.overlaps = Inf, min.segment.length = 0, segment.size = 0.2)
    } else {
      p <- p + ggplot2::geom_text(ggplot2::aes(label = .nc_text),
                                  data = points, size = label_size, vjust = -0.8)
    }
  }
  if (length(strips)) {
    p <- p + ggplot2::facet_wrap(stats::reformulate(strips), ncol = ncol)
  }
  # Reserve room for large points and for labels at the panel edges.
  # Keep equal coordinate scales for both axes and all views.
  if (isTRUE(node_size > 3.5) || !is.null(points$.nc_text)) {
    xr <- range(xlim,points$.nc_x)
    yr <- range(ylim,points$.nc_y)
    span <- max(diff(xr),diff(yr))
    if (span>0) {
      pad <- span * min(.12, max(0,node_size-3)*.018)
      xlim <- xr+c(-pad,pad)
      ylim <- yr+c(-pad,pad)
      labelled <- which(nzchar(points$.nc_text))
      if (length(labelled)) {
        space <- span * min(.15, .025*label_size)
        xlim <- range(xlim,range(points$.nc_x[labelled])+c(-space,space))
        ylim <- range(ylim,range(points$.nc_y[labelled])+c(-space,space))
      }
    }
  }
  p <- p + ggplot2::coord_fixed(xlim=xlim,ylim=ylim) + ggplot2::theme_void() +
    ggplot2::theme(strip.text = ggplot2::element_text(face = "bold", size = 11),
                   plot.margin = ggplot2::margin(9, 9, 9, 9))
  attr(p, "nc_spec") <- list(inputs = inputs, coords = coords, ids = ids, id = id,
                             first = first, view = view, full = full,
                             label = label, edge_alpha = edge_alpha,
                             point_layer = if (is.null(links)) 1L else 2L)
  auto <- list()
  if (!anyDuplicated(id)) {
    numeric_names <- names(nodes)[vapply(nodes,is.numeric,logical(1))]
    if (auto_fill) {
      field <- pick(c("module","group","network","community","class","cluster","colour","color","value"))
      if (length(field)) {
        auto$field <- field
        auto$palette <- if (is.numeric(nodes[[field]])) "Viridis" else "Tableau"
      }
    }
    if (auto_size) auto$sizeBy <- pick(c("size","nodesize","radius"),numeric_names)
    if (auto_opacity && length(coords)==2L) auto$alphaBy <- pick(c("opacity","alpha"),numeric_names)
  }
  attr(p,"nc_spec")$auto <- auto
  # The import dialog treats identifiers as text, including numeric IDs.
  # Preserve numeric ID columns in explicit R mappings.
  attr(p,"nc_spec")$id_as_text <- auto_map && length(index)==1L &&
    !index %in% coords && !identical(node_size_by,index)
  if (!is.null(node_colour_by)) {
    if (!is.character(node_colour_by) || length(node_colour_by) != 1L || is.na(node_colour_by))
      fail("node_colour_by must name a column or graph measure.")
    if (node_colour_by == "weighted_degree") node_colour_by <- "strength"
    key <- paste0("@", node_colour_by)
    auto$field <- if (key %in% names(.ez_metric_names)) key else node_colour_by
    is_numeric <- auto$field %in% names(.ez_metric_names) ||
      (is.numeric(nodes[[auto$field]]) && !(isTRUE(attr(p,"nc_spec")$id_as_text) && identical(auto$field, index)))
    auto$palette <- if (is_numeric) "Viridis" else "Tableau"
  }
  if (any(colour_percentiles != c(0, 100))) {
    auto$colourLow <- colour_percentiles[1]
    auto$colourHigh <- colour_percentiles[2]
  }
  if (any(size_percentiles != c(0, 100))) {
    auto$sizeLow <- size_percentiles[1]
    auto$sizeHigh <- size_percentiles[2]
  }
  if (!is.null(node_size_by)) {
    if (!is.character(node_size_by) || length(node_size_by)!=1L || is.na(node_size_by))
      fail("node_size_by must name a numeric column or graph measure.")
    if (node_size_by=="weighted_degree") node_size_by <- "strength"
    key <- if (paste0("@",node_size_by) %in% names(.ez_metric_names)) paste0("@",node_size_by) else node_size_by
    auto$sizeBy <- key
  }
  if (length(auto)) p <- ez_apply(p,c(list(version=1L,nodeMin=node_min_ratio,walkSteps=inputs$walk_steps),auto))
  .ez_stamp(p)
}

.nc_hex <- function(col) {
  if (!length(col)) return(character())
  missing <- is.na(col)
  rgb <- grDevices::col2rgb(col, alpha = TRUE)
  out <- grDevices::rgb(rgb[1, ], rgb[2, ], rgb[3, ], maxColorValue = 255)
  out[missing | rgb[4, ] == 0] <- "#00000000"
  unname(out)
}

.nc_palettes <- function() {
  list(
    "Tableau" = c("#2678BC","#EE8C2B","#D64A52","#45A49C","#4A9658",
                  "#DCB537","#9661B1","#E37D9B","#987461","#8B929B"),
    "Okabe-Ito" = c("#0072B2","#E69F00","#009E73","#CC79A7",
                    "#56B4E9","#D55E00","#F0E442","#343434"),
    "Spectrum" = c("#246D7B","#41A99C","#B8DCAA","#FFF0AB","#FAA466","#E3574D","#951342"),
    "Blue to red" = c("#2255A4","#69ACD5","#F5F4E9","#E98869","#AD283F"),
    "Viridis" = grDevices::hcl.colors(12, "Viridis"),
    "Magma" = c("#000004","#120D32","#36106B","#5A167E","#7D2482","#A3307E",
                "#C83E73","#E95462","#F97C5D","#FDA872","#FED395","#FCFDBF"),
    "Ocean" = grDevices::hcl.colors(10, "Teal", rev = TRUE),
    "Lagoon" = c("#186E83","#F18453","#6554A4","#31A98D","#D74F75","#9BB548","#427ED6","#E2AF33","#7E5269","#58BBD4"),
    "Terrace" = c("#225763","#CE634C","#95AB67","#A5638E","#488C93","#DEAB60","#7270AA","#8E493A","#66B391","#CF7482"),
    "Jewel" = c("#5F4690","#1D6996","#38A6A5","#0F8554","#73AF48","#E9AC2B","#E68310","#CC503E","#94346E","#6F4070"),
    "Orchard" = c("#774097","#DF5C77","#FF9A52","#EBC44C","#76AB52","#149476","#3A79A5","#5352A5"),
    "Dusk" = c("#201C49","#443779","#754A95","#B85B98","#E77780","#FDA669","#FCE499"),
    "Glacier" = c("#F3F8FE","#D0EBF3","#90D1DA","#4BB5BD","#20839C","#22507F","#122E56"),
    "Fern" = c("#F7F4C8","#D0E59B","#93CD79","#55AD75","#238479","#17596C","#142F4C"),
    "Ember" = c("#FFF3CF","#FEDA91","#FCB465","#F2824C","#D94F3D","#AA2941","#601339"),
    "Tidal" = c("#0C4964","#19869D","#64B9BF","#B7E0D9","#FBF7EA","#FCD8AA","#F39467","#D95147","#912743"),
    # Journal and data-visualisation palettes from ggsci 5.2.0 (Nan Xiao).
    "NPG" = c("#E64B35","#4DBBD5","#00A087","#3C5488","#F39B7F","#8491B4","#91D1C2","#DC0000",
      "#7E6148","#B09C85"),
    "AAAS" = c("#3B4992","#EE0000","#008B45","#631879","#008280","#BB0021","#5F559B","#A20056",
      "#808180","#1B1919"),
    "NEJM" = c("#BC3C29","#0072B5","#E18727","#20854E","#7876B1","#6F99AD","#FFDC91","#EE4C97"),
    "Lancet" = c("#00468B","#ED0000","#42B540","#0099B4","#925E9F","#FDAF91","#AD002A","#ADB6B6",
      "#1B1919"),
    "JAMA" = c("#374E55","#DF8F44","#00A1D5","#B24745","#79AF97","#6A6599","#80796B"),
    "BMJ" = c("#2A6EBB","#F0AB00","#C50084","#7D5CC6","#E37222","#69BE28","#00B2A9","#CD202C",
      "#747678"),
    "JCO" = c("#0073C2","#EFC000","#868686","#CD534C","#7AA6DC","#003C67","#8F7700","#3B3B3B",
      "#A73030","#4A6990"),
    "UCSCGB" = c("#FF0000","#FF9900","#FFCC00","#00FF00","#6699FF","#CC33FF","#99991E","#999999",
      "#FF00CC","#CC0000","#FFCCCC","#FFFF00","#CCFF00","#358000","#0000CC","#99CCFF",
      "#00FFFF","#CCFFFF","#9900CC","#CC99FF","#996600","#666600","#666666","#CCCCCC",
      "#79CC3D","#CCCC99"),
    "D3" = c("#1F77B4","#FF7F0E","#2CA02C","#D62728","#9467BD","#8C564B","#E377C2","#7F7F7F",
      "#BCBD22","#17BECF"),
    "IGV" = c("#5050FF","#CE3D32","#749B58","#F0E685","#466983","#BA6338","#5DB1DD","#802268",
      "#6BD76B","#D595A7","#924822","#837B8D","#C75127","#D58F5C","#7A65A5","#E4AF69",
      "#3B1B53","#CDDEB7","#612A79","#AE1F63","#E7C76F","#5A655E","#CC9900","#99CC00",
      "#A9A9A9","#CC9900","#99CC00","#33CC00","#00CC33","#00CC99","#0099CC","#0A47FF",
      "#4775FF","#FFC20A","#FFD147","#990033","#991A00","#996600","#809900","#339900",
      "#00991A","#009966","#008099","#003399","#1A0099","#660099","#990080","#D60047",
      "#FF1463","#00D68F","#14FFB1"),
    "UChicago" = c("#800000","#767676","#FFA319","#8A9045","#155F83","#C16622","#8F3931","#58593F",
      "#350E20"),
    "Observable" = c("#4269D0","#EFB118","#FF725C","#6CC5B0","#3CA951","#FF8AB7","#A463F2","#97BBF5",
      "#9C6B4E","#9498A0"),
    "Plum & jade" = c("#502672","#8850A3","#C09AD1","#E7D5EF","#F7F6F5","#C6E7D7","#75C1AE","#279089","#085D62")
  )
}

.nc_payload <- function(p, title) {
  saved <- attr(p,"ez_snapshot")
  if (!is.null(saved)) {saved$title <- title; return(saved)}
  spec <- attr(p, "nc_spec")
  if (is.null(spec)) stop("Supply a plot created by eznetplot().")
  a <- spec$inputs
  first <- spec$first
  n <- length(first)
  base <- a$nodes[first,,drop = FALSE]
  xyz <- as.matrix(base[spec$coords])
  if (ncol(xyz) == 2L) xyz <- cbind(xyz, 0)
  # ggplot_build resolves user-defined scales before the browser takes over.
  built <- ggplot2::ggplot_build(p)
  drawn <- built$data[[spec$point_layer]]
  layout <- built$layout$layout
  if (nrow(drawn) != nrow(p$data))
    stop("Use a complete node table in each annotation panel.")
  parts <- split(seq_len(nrow(drawn)), drawn$PANEL, drop = TRUE)
  # Only embed the first camera. The browser generates the other coordinates.
  if (length(spec$view) > 1L) {
    if (is.null(layout$.nc_view)) stop("Keep the .nc_view facet for multiple projections.")
    parts <- parts[as.character(layout$.nc_view) == tools::toTitleCase(spec$view[1])]
  }
  annotations <- setdiff(names(layout), c("PANEL","ROW","COL","SCALE_X","SCALE_Y",
                                           "COORD",".nc_view"))
  ids <- rep(spec$id, length.out = nrow(p$data))
  blocks <- lapply(parts, function(ix) {
    if (length(ix) != n || !setequal(ids[ix], spec$ids))
      stop("Each panel must have one row per node ID. Add a facet for long data.")
    ix[match(spec$ids, ids[ix])]
  })
  flat <- unlist(blocks, use.names = FALSE)
  all <- p$data[flat,,drop = FALSE]
  drawn <- drawn[flat,,drop = FALSE]
  titles <- vapply(names(blocks), function(b) {
    row <- layout[as.character(layout$PANEL) == b, annotations, drop = FALSE]
    if (ncol(row)) paste(as.character(unlist(lapply(row, as.character))),collapse = " / ") else ""
  }, character(1))
  fields <- Filter(function(x) is.atomic(x) && is.null(dim(x)), as.list(all))
  fields[c(".nc_view",".nc_panel",".nc_x",".nc_y",".nc_depth",".nc_opacity")] <- NULL
  key <- function(attr) {
    expr <- rlang::get_expr(p$layers[[spec$point_layer]]$mapping[[attr]])
    if (is.symbol(expr) && as.character(expr) %in% names(fields))
      as.character(expr) else NULL
  }
  # Unique IDs and degree are useful even for a coordinate-only data frame.
  if (isTRUE(spec$id_as_text)) fields[[a$index]] <- as.character(fields[[a$index]])
  fields[["@id"]] <- rep(spec$ids, length(blocks))
  full <- spec$full
  fields[["@degree"]] <- rep(tabulate(1L + c(full$i,full$j), n), length(blocks))
  values <- lapply(fields, function(x) {
    numeric <- is.numeric(x)
    if (numeric) x[!is.finite(x)] <- NA
    list(numeric = numeric, data = I(if (numeric) as.numeric(x) else as.character(x)))
  })
  label <- spec$label
  if (!length(label) || is.na(label)) {
    keys <- c("label","acronym","region","@id")
    label <- keys[keys %in% names(values)][1]
  }
  pins <- character()
  if (!is.null(a$labels) && !identical(a$labels, FALSE) && !isTRUE(a$labels))
    pins <- spec$ids[spec$ids %in% a$labels | values[[label]]$data[seq_len(n)] %in% a$labels]
  fill <- key("fill")
  if (is.null(fill)) fill <- if (is.null(a$mapping$fill)) "@solid" else "@plot"
  colours <- a$edge_colour
  if (length(colours) == 2L) colours <- colours[c("positive","negative")]
  ec <- .nc_hex(colours)
  s <- list(
    curvature = a$edge_curvature, direction = a$edge_direction,
    curveScale = a$edge_curve_scale, exportMode=if (a$vector_edges) "vector" else "hybrid",
    dpi = a$edge_dpi, alphaBy = paste0("@",a$node_alpha_by),
    edgeAlphaBy = paste0("@",a$edge_alpha_by),
    nodeFade = a$node_fade, edgeFade = a$edge_fade,
    version = 1L, walkSteps = a$walk_steps, views = I(spec$view), rot = I(as.numeric(diag(3))),
    flipX = a$flip_x, flipY = a$flip_y, field = fill, palette = "Original",
    solid = .nc_hex(a$node_fill), size = a$node_size,
    sizeBy = if (is.null(a$mapping$size)) "@fixed" else "@plot",
    alpha = a$node_alpha, mappedAlpha = !is.null(a$mapping$alpha),
    stroke = a$node_stroke, outline = .nc_hex(a$node_colour),
    mappedOutline = !is.null(a$mapping$colour), mappedStroke = !is.null(a$mapping$stroke),
    edges = length(full$w) > 0L && a$sparsity > 0,
    edgeAlpha = if (is.null(spec$edge_alpha)) 0.12 else spec$edge_alpha,
    width = max(a$edge_width), weighted = length(a$edge_width) == 2L,
    minRatio = if (length(a$edge_width)==1L) .25 else if (max(a$edge_width) > 0) min(a$edge_width) / max(a$edge_width) else 0,
    signed = length(ec) == 2L, positive = ec[1],
    negative = if (length(ec) == 2L) ec[2] else "#2875AE",
    keep = a$sparsity, denominator = a$sparsity_base, ties = a$ties,
    labelField = label, pins = I(pins), labelSize = a$label_size,
    labels = if (isTRUE(a$labels)) "all" else "selected", repel = a$repel_labels
  )
  if (length(spec$auto)) s[names(spec$auto)] <- spec$auto
  if (length(a$ncol) && a$ncol %in% 1:4)
    s$layoutMode <- c("column","two","three","four")[as.integer(a$ncol)]
  else if (length(a$ncol) && a$ncol>=length(titles)*length(spec$view)) s$layoutMode <- "row"
  list(columns=list(id=a$index,coords=I(spec$coords)), title = title, id = I(spec$ids), xyz = unname(xyz), dim = length(spec$coords),
       panels = I(unname(titles)), fields = values, original = fill,
       palette = .nc_palettes(), defaults = s,
       style = list(fill = I(.nc_hex(drawn$fill)), outline = I(.nc_hex(drawn$colour)),
                    size = I(drawn$size), stroke = I(drawn$stroke), alpha = I(drawn$alpha)),
       links = list(i = I(full$i), j = I(full$j), w = I(as.numeric(full$w))))
}

.nc_settings <- function(settings, data) {
  if (is.character(settings)) {
    if (!requireNamespace("jsonlite",quietly=TRUE)) stop("Install jsonlite to load JSON.")
    if (length(settings)!=1 || !file.exists(settings)) stop("Supply a local settings JSON file.")
    settings <- jsonlite::fromJSON(paste(readLines(settings,warn=FALSE,encoding="UTF-8"),collapse="\n"),
                                   simplifyVector=FALSE)
  }
  s <- .ez_settings_defaults(data)
  if (is.null(settings)) return(s)
  bad <- function(key) stop("Invalid eznetplot setting: ", key, call. = FALSE)
  if (!is.list(settings) || !isTRUE(settings$version == 1)) bad("version")
  for (key in intersect(names(settings), names(s))) {
    x <- settings[[key]]
    if (key %in% c("rot","views","pins")) {
      x <- unlist(x, use.names = FALSE)
      if (key != "rot") x <- as.character(x)
      if (anyNA(x)) bad(key)
      s[[key]] <- I(x)
    } else {
      if (length(x) != 1L || is.na(x) ||
          (is.logical(s[[key]]) && !is.logical(x)) ||
          (is.numeric(s[[key]]) && (!is.numeric(x) || !is.finite(x) || (key!="curvature" && x < 0) || x>2400)) ||
          (is.character(s[[key]]) && !is.character(x))) bad(key)
      s[[key]] <- x
    }
  }
  if (is.null(settings$fontLabel) && !is.null(settings$labelSize))
    s$fontLabel <- min(72,max(3,round(s$labelSize*72/25.4,2)))
  if (is.null(settings$figWidth) && is.null(settings$figHeight) && !is.null(settings$views)) {
    count <- length(s$views)*length(data$panels)
    s$figWidth <- if (count==1) 150 else 180
    s$figHeight <- if (count==1) 150 else if (count>3) 155 else 100
  }
  if (!s$rasterParts %in% c("edges","nodes","both") ||
      !s$figureType %in% c("pdf","svg","png") ||
      !s$layoutMode %in% c("auto","row","column","two","three","four")) bad("output")
  if (any(nchar(c(s$titleText,s$nameAxial,s$nameSagittal,s$nameCoronal))>1000)) bad("title")
  s$walkSteps <- .ez_h(s$walkSteps)
  if (s$nodeMin<.05 || s$nodeMin>1) bad("nodeMin")
  if (min(s$figWidth,s$figHeight)<30 || max(s$figWidth,s$figHeight)>600) bad("page size")
  sizes <- c(s$fontTitle,s$fontView,s$fontLegend,s$fontLabel)
  if (min(sizes)<3 || max(sizes)>72) bad("font size")
  if (!s$direction %in% c("fixed","clockwise","counterclockwise","alternating") ||
      abs(s$curvature)>1 || !s$curveScale %in% c("fixed","distance")) bad("curvature")
  if (!s$exportMode %in% c("vector","hybrid","raster") || s$dpi<=0 || s$dpi>2400) bad("export")
  if (!length(s$views) || anyDuplicated(s$views) ||
      !all(s$views %in% c("axial","sagittal","coronal")) ||
      (data$dim == 2 && any(s$views != "axial"))) bad("views")
  if (!is.numeric(s$rot) || length(s$rot) != 9L || any(!is.finite(s$rot))) bad("rot")
  rot <- matrix(s$rot, 3, byrow = TRUE)
  if (max(abs(crossprod(rot) - diag(3))) > 1e-6 || det(rot) < 0 ||
      (data$dim == 2 && abs(rot[3,3] - 1) > 1e-7)) bad("rot")
  .ez_percentiles(c(s$colourLow, s$colourHigh))
  .ez_percentiles(c(s$sizeLow, s$sizeHigh))
  if (!s$field %in% c("@solid", data$original, names(data$fields), names(.ez_metric_names))) bad("field")
  if (is.null(settings$palette) && s$field %in% names(.ez_metric_names)) s$palette <- "Viridis"
  if (!s$palette %in% c("Original", names(data$palette)) ||
      (s$palette == "Original" && !s$field %in% c(data$original, "@solid"))) bad("palette")
  numeric <- names(Filter(function(f) f$numeric, data$fields))
  modes <- c("@fixed",if (data$dim==3L) "@depth",if (length(data$links$w)) "@length")
  if (!s$alphaBy %in% c(modes,numeric)) bad("alphaBy")
  if (!s$edgeAlphaBy %in% modes) bad("edgeAlphaBy")
  if (s$alphaBy!="@fixed") s$mappedAlpha <- FALSE
  if (max(s$nodeFade,s$edgeFade)>1) bad("fade")
  if (!s$sizeBy %in% c("@fixed","@plot",numeric,names(.ez_metric_names))) bad("sizeBy")
  if (s$field == "@plot" && s$palette != "Original") bad("palette")
  if (!s$labelField %in% names(data$fields) ||
      !s$labels %in% c("all", "selected", "none")) bad("labels")
  if (!all(s$pins %in% data$id)) bad("unknown label IDs")
  if (!s$denominator %in% c("possible","nonzero") ||
      !s$ties %in% c("first","include") ||
      max(s$alpha,s$edgeAlpha,s$minRatio,s$keep) > 1) bad("edge or opacity controls")
  for (key in c("outline","solid","positive","negative"))
    if (!grepl("^#[[:xdigit:]]{6}([[:xdigit:]]{2})?$", s[[key]])) bad(key)
  s
}

# Save an ezNetPlot view without bundling the network. Titles, column names and
# pinned identifiers are part of a view. Arbitrary ggplot layers are not.
ez_save_settings <- function(p, file) {
  if (!requireNamespace("jsonlite", quietly = TRUE))
    stop("Install jsonlite to write settings.")
  if (!is.character(file) || length(file) != 1L || is.na(file) ||
      tolower(tools::file_ext(file)) != "json")
    stop("Choose a .json file for the settings.")
  settings <- attr(p, "nc_settings")
  origin <- attr(p, "nc_origin")
  if (is.null(origin)) origin <- p
  data <- .nc_payload(origin, "Spatial network")
  settings <- .nc_settings(settings, data)
  if (!isTRUE(attr(p, "ez_title_set")) && !nzchar(settings$titleText))
    settings$titleText <- data$title
  # Keep views, pins and the rotation as arrays even with zero or one entry.
  for (key in c("views", "pins", "rot")) settings[[key]] <- I(unname(settings[[key]]))
  jsonlite::write_json(settings, path.expand(file), auto_unbox = TRUE,
                       digits = NA, pretty = TRUE)
  invisible(file)
}

# Apply an exported JSON file to the original ggplot, using the original node
# coordinates every time. This avoids accumulating rotation or rounding error.
ez_apply <- function(p, settings) {
  # A partial list edits the existing style. A JSON file loads a complete
  # preset. Both reproject from the same original coordinates.
  previous <- attr(p,"nc_settings")
  if (is.list(settings) && isTRUE(settings$version==1) && !is.null(previous)) {
    if (!is.null(settings$field) && !identical(previous$field, settings$field) &&
        is.null(settings$palette) && settings$field %in% names(.ez_metric_names))
      settings$palette <- "Viridis"
    overlap <- setdiff(names(previous),names(settings))
    if (!is.null(settings$labelSize)) overlap <- setdiff(overlap,"fontLabel")
    settings <- c(settings,previous[overlap])
  }
  if (!is.null(attr(p,"nc_origin"))) p <- attr(p,"nc_origin")
  data <- .nc_payload(p, if (is.character(p$labels$title)) p$labels$title else "Spatial network")
  s <- .nc_settings(settings, data)
  custom <- is.character(settings) || any(c("titleText","nameAxial","nameSagittal","nameCoronal",
    "layoutMode","figWidth","figHeight","fontTitle","fontView","fontLegend","fontLabel",
    "showTitle","showViews","showLabels","showLegend") %in% names(settings))
  spec <- attr(p, "nc_spec")
  a <- spec$inputs
  a$node_size_by <- NULL
  a$node_colour_by <- NULL
  a$colour_percentiles <- a$size_percentiles <- c(0, 100)
  needed <- intersect(c(s$field, s$sizeBy), names(.ez_metric_names))
  if (length(needed)) {
    scores <- .ez_scores(data$links, length(spec$ids), needed, s$walkSteps)
    for (key in needed) data$fields[[key]] <- list(numeric = TRUE, data = scores[[key]])
  }
  colour <- data$fields[[s$field]]
  if (s$palette != "Original")
    colour <- .ez_clip(colour, c(s$colourLow, s$colourHigh))
  size <- .ez_clip(data$fields[[s$sizeBy]], c(s$sizeLow, s$sizeHigh))
  a$walk_steps <- s$walkSteps
  a$view <- as.character(s$views)
  a$flip_x <- s$flipX
  a$flip_y <- s$flipY
  a$node_size <- s$size
  a$node_alpha <- s$alpha
  spatial <- s$alphaBy %in% c("@depth","@length")
  a$node_alpha_by <- if (spatial) substring(s$alphaBy,2L) else "fixed"
  a$edge_alpha_by <- substring(s$edgeAlphaBy,2L)
  a$node_fade <- s$nodeFade
  a$edge_fade <- s$edgeFade
  a$node_colour <- s$outline
  a$node_stroke <- s$stroke
  a$edge_curvature <- s$curvature
  a$edge_direction <- s$direction
  a$edge_curve_scale <- s$curveScale
  a$vector_edges <- s$exportMode != "hybrid" || s$rasterParts=="nodes"
  a$edge_dpi <- s$dpi
  a$edge_alpha <- s$edgeAlpha
  a$edge_width <- if (s$weighted) c(s$minRatio,1) * s$width else s$width
  a$edge_colour <- if (s$signed) c(positive=s$positive, negative=s$negative) else s$positive
  a$sparsity <- if (s$edges) s$keep else 0
  a$sparsity_base <- s$denominator
  a$ties <- s$ties
  a$repel_labels <- s$repel
  a$label_size <- if (custom) s$fontLabel*25.4/72 else s$labelSize
  a$labels <- switch(s$labels, all=TRUE, none=FALSE,
                     selected=if (length(s$pins)) structure(as.character(s$pins),ids_only=TRUE) else FALSE)

  if (!s$showLabels) a$labels <- FALSE
  # Use private plotting columns so X/Y/Z remain available for colour mappings.
  aux <- function(key) make.unique(c(names(a$nodes), paste0("nc.",key)))[ncol(a$nodes)+1L]
  pos <- match(spec$id,spec$ids)
  xyz <- data$xyz %*% matrix(as.numeric(s$rot), 3)
  a$coords <- vapply(c("x","y","z")[seq_len(data$dim)], aux, character(1))
  a$nodes[a$coords] <- as.data.frame(xyz[pos,seq_len(data$dim),drop=FALSE])
  field <- function(name) {
    if (name==".nc_value" && "ez.value" %in% names(a$nodes)) return("ez.value")
    if (name %in% names(a$nodes) || name == ".nc_value") return(name)
    if (name %in% setdiff(names(.ez_metric_names),"@degree")) {
      col <- aux(sub("@","",name))
      a$nodes[[col]] <<- data$fields[[name]]$data[pos]
      return(col)
    }
    if (!name %in% c("@degree","@id")) stop("Unknown node column: ",name)
    col <- aux(sub("@","",name))
    a$nodes[[col]] <<- unclass(data$fields[[name]]$data)[pos]
    col
  }
  a$label <- field(s$labelField)
  map <- a$mapping
  if (!s$mappedAlpha) map$alpha <- NULL
  if (s$alphaBy != "@fixed" && !spatial) {
    alpha_col <- field(s$alphaBy)
    map$alpha <- ggplot2::aes(alpha = !!rlang::sym(alpha_col))$alpha
  }
  if (!s$mappedOutline) map$colour <- NULL
  if (!s$mappedStroke) map$stroke <- NULL
  if (s$sizeBy != "@plot") map$size <- NULL
  if (!s$sizeBy %in% c("@fixed","@plot")) {
    size_col <- field(s$sizeBy)
    if (s$sizeLow > 0 || s$sizeHigh < 100) {
      clipped <- aux("size_display")
      a$nodes[[clipped]] <- if (s$sizeBy %in% names(.ez_metric_names))
        size$data[pos] else as.numeric(.ez_clip(list(numeric = TRUE, data = a$nodes[[size_col]]),
                                               c(s$sizeLow, s$sizeHigh))$data)
      size_col <- clipped
    }
    map$size <- ggplot2::aes(size = !!rlang::sym(size_col))$size
  }
  if (s$field == "@solid") {
    a$node_fill <- s$solid
    map$fill <- NULL
    if (length(a$facet)) map$fill <- ggplot2::aes(fill=I(!!s$solid))$fill
  } else if (s$palette != "Original") {
    fill_col <- field(s$field)
    if (colour$numeric && (s$colourLow > 0 || s$colourHigh < 100)) {
      clipped <- aux("colour_display")
      a$nodes[[clipped]] <- if (s$field %in% names(.ez_metric_names))
        colour$data[pos] else as.numeric(.ez_clip(list(numeric = TRUE, data = a$nodes[[fill_col]]),
                                                 c(s$colourLow, s$colourHigh))$data)
      fill_col <- clipped
    }
    if (identical(s$field,a$index) && !data$fields[[s$field]]$numeric)
      a$nodes[[fill_col]] <- as.character(a$nodes[[fill_col]])
    map$fill <- ggplot2::aes(fill = !!rlang::sym(fill_col))$fill
  }
  a$mapping <- map
  q <- do.call(eznetplot, a)
  q$scales <- p$scales$clone()
  # A fixed style no longer trains its old scale, including manual legends.
  replaced <- c(if (s$field == "@solid" || s$palette != "Original") "fill",
                if (!s$mappedOutline) "colour", if (!s$mappedAlpha) "alpha",
                if (!s$mappedStroke) "stroke", if (s$sizeBy != "@plot") "size")
  q$scales$scales <- Filter(function(scale) !all(scale$aesthetics %in% replaced),
                           q$scales$scales)
  q$theme <- p$theme
  if (s$alphaBy != "@fixed" && !spatial) {
    r <- range(data$fields[[s$alphaBy]]$data,na.rm=TRUE)
    direct <- r[1]>=0 && r[2]<=1
    if (!all(is.finite(r))) stop("Opacity needs finite values.")
    q <- q + ggplot2::scale_alpha_continuous(range = s$alpha * if(direct) c(0,1) else c(.15,1),
                  limits=if (direct) c(0,1) else r, na.value=0,guide="none")
  }
  if (is.null(a$facet) && !inherits(p$facet, "FacetNull") &&
      (length(spec$view)==1L || !is.null(attr(p,"ez_snapshot")))) {
    if (length(a$view) == 1L) q$facet <- p$facet else {
      keys <- setdiff(names(ggplot2::ggplot_build(p)$layout$layout),
                      c("PANEL","ROW","COL","SCALE_X","SCALE_Y","COORD",".nc_view"))
      q <- q + ggplot2::facet_wrap(stats::reformulate(c(".nc_view",keys)))
    }
  }
  if (!s$sizeBy %in% c("@fixed","@plot"))
    q <- suppressMessages(q + ggplot2::scale_radius(range=c(s$size*s$nodeMin,s$size),
      name=if (s$sizeBy %in% names(.ez_metric_names)) .ez_metric_label(s$sizeBy,s$walkSteps) else s$sizeBy,
      guide=ggplot2::guide_legend(override.aes=list(fill="#526F80", colour="#FFFFFF", alpha=1))))
  if (s$field != "@solid" && s$palette != "Original") {
    values <- data$fields[[s$field]]
    pal <- data$palette[[s$palette]]
    title <- if (s$field %in% names(.ez_metric_names)) .ez_metric_label(s$field, s$walkSteps) else
      switch(s$field, "@id"="ID", ".nc_value"="Value", s$field)
    if (values$numeric) {
      # Interpolate sRGB identically to the offline renderer.
      ramp <- grDevices::colorRamp(pal, space = "rgb")
      rgb_palette <- function(x) {
        ok <- is.finite(x) & x >= 0 & x <= 1
        out <- rep(NA_character_, length(x))
        if (any(ok)) {
          rgb <- floor(ramp(x[ok]) + .5 + 1e-10)
          out[ok] <- grDevices::rgb(rgb[,1], rgb[,2], rgb[,3], maxColorValue=255)
        }
        out
      }
      scale <- ggplot2::continuous_scale("fill", palette=rgb_palette, name=title,
                                         guide=ggplot2::guide_colourbar(display="rectangles"), na.value="#B9C3CC")
    } else {
      keys <- unique(stats::na.omit(as.character(values$data)))
      scale <- ggplot2::scale_fill_manual(values=setNames(rep_len(pal,length(keys)), keys),
                                           name=title, breaks=keys, na.value="#B9C3CC",
                                           guide=if(length(keys)>24) "none" else "legend")
    }
    q <- suppressMessages(q + scale)
  }
  if (length(a$view) > 1L &&
      (max(abs(as.numeric(s$rot) - as.numeric(diag(3)))) > 1e-7 || s$flipX || s$flipY)) {
    q$facet$params$labeller <- ggplot2::labeller(
      .nc_view = function(v) paste(v,"(transformed)"))
  }
  if (custom) q <- .ez_format(q,data,s)
  if (custom && s$showLegend && s$signed && attr(q,"nc_spec")$point_layer==2L) {
    # A zero-length, invisible line layer supplies a separate edge key.
    key <- data.frame(.sign=factor(c("Positive","Negative"),levels=c("Positive","Negative")),
                      .x=q$data$.nc_x[1],.y=q$data$.nc_y[1])
    q <- q + ggplot2::geom_segment(data=key,inherit.aes=FALSE,alpha=0,
      mapping=ggplot2::aes(x=.x,y=.y,xend=.x,yend=.y,linetype=.sign)) +
      ggplot2::scale_linetype_manual(name="Edges",values=c("solid","solid"),
        guide=ggplot2::guide_legend(override.aes=list(alpha=1,linewidth=.7,
                       colour=c(s$positive,s$negative))))
  }
  attr(q,"ez_title_set") <- is.character(settings) || "titleText" %in% names(settings)
  attr(q,"ez_export_mode") <- s$exportMode
  attr(q, "nc_origin") <- p
  attr(q, "nc_settings") <- s
  attr(q, "ez_display") <- list(colour = colour, size = size)
  if (is.null(attr(p,"ez_unedited")) || .ez_clean(p) || !is.null(attr(p,"ez_snapshot")))
    q <- .ez_stamp(q)
  else attr(q,"ez_unedited") <- NULL
  q
}

# Decode only data. Never parse node values, headers or labels as R expressions.
ez_unpack <- function(encoded) {
  raw <- jsonlite::base64_dec(paste0(encoded,collapse=""))
  obj <- jsonlite::fromJSON(rawToChar(raw), simplifyVector=FALSE)
  vec <- function(x) unlist(x, use.names=FALSE)
  obj$id <- as.character(vec(obj$id))
  obj$panels <- as.character(vec(obj$panels))
  obj$xyz <- do.call(rbind,lapply(obj$xyz,vec))
  obj$palette <- lapply(obj$palette,vec)
  obj$style <- lapply(obj$style,vec)
  obj$links <- lapply(obj$links,function(x) as.numeric(vec(x)))
  obj$defaults$views <- as.character(vec(obj$defaults$views))
  obj$defaults$rot <- as.numeric(vec(obj$defaults$rot))
  obj$defaults$pins <- as.character(vec(obj$defaults$pins))
  obj$fields <- lapply(obj$fields,function(x){
    value <- if (x$numeric) NA_real_ else NA_character_
    x$data <- vapply(x$data,function(v) if (is.null(v)) value else
      if (x$numeric) as.numeric(v) else as.character(v),value)
    x
  })
  obj
}

# Input data include every row and all nonzero links, before thresholding.
ez_tables <- function(data, id=NULL, coords=NULL) {
  n <- length(data$id)
  keep <- setdiff(names(data$fields), c("@id","@degree",".nc_value"))
  nodes <- as.data.frame(lapply(data$fields[keep],function(x) x$data),
                         stringsAsFactors=FALSE, check.names=FALSE)
  fresh <- function(name) tail(make.unique(c(names(nodes),name)),1L)
  if (!length(id) || !nzchar(id)) {
    id <- fresh("ez.id")
    nodes[[id]] <- rep(data$id, length(data$panels))
  }
  if (is.null(coords)) coords <- unlist(data$columns$coords, use.names=FALSE)
  if (id %in% coords) {
    numeric_id <- fresh("ez.coordinate")
    nodes[[numeric_id]] <- as.numeric(nodes[[id]])
    coords[coords==id] <- numeric_id
  }
  stopifnot(all(coords %in% names(nodes)), id %in% names(nodes))
  if (!identical(as.character(nodes[[id]][seq_len(n)]),data$id))
    stop("The chosen ID column does not match the embedded edges.")
  link <- data$links
  edges <- if (length(link$w)) data.frame(source=data$id[link$i+1L],
                target=data$id[link$j+1L],weight=link$w) else NULL
  mapping <- ggplot2::aes()
  for (a in c("fill","size","alpha","colour","stroke")) {
    key <- if (a=="colour") "outline" else a
    col <- fresh(paste0("ez.",key))
    nodes[[col]] <- data$style[[key]]
    mapping[[a]] <- ggplot2::aes(x=I(!!rlang::sym(col)))$x
  }
  if (length(data$panels)>1L)
    nodes$ez.panel <- factor(rep(data$panels,each=n), levels=data$panels)
  if (".nc_value" %in% names(data$fields))
    nodes$ez.value <- data$fields[[".nc_value"]]$data
  list(nodes=nodes, edges=edges, mapping=mapping, index=id, coords=coords)
}

ez_replay <- function(p, data, settings) {
  if (length(data$panels)>1L)
    p <- p + ggplot2::facet_wrap(~ez.panel,ncol=if (length(data$panels)==8) 4 else NULL)
  # Reproduce an original categorical scale where a legend is available.
  k <- data$original
  if (k %in% names(data$fields) && !data$fields[[k]]$numeric) {
    v <- data$fields[[k]]$data
    use <- !is.na(v) & !duplicated(v)
    if (sum(use)<=24 && !anyDuplicated(data$style$fill[use])) {
      p <- p + ggplot2::scale_fill_identity(name=k,guide="legend",
        breaks=data$style$fill[use],labels=v[use])
      spec <- attr(p,"nc_spec")
      # Use the actual style column, allowing an input already called ez.fill.
      fill <- rlang::get_expr(spec$inputs$mapping$fill)[[2]]
      spec$inputs$mapping$fill <- ggplot2::aes(fill=!!fill)$fill
      p$layers[[spec$point_layer]]$mapping$fill <- spec$inputs$mapping$fill
      attr(p,"nc_spec") <- spec
    }
  }
  # Use the observed colour stops for a continuous legend from an R plot.
  # Original node colours are retained at their data values.
  if (settings$palette=="Original" && settings$field==k &&
      k %in% names(data$fields) && data$fields[[k]]$numeric) {
    values <- data$fields[[k]]$data
    valid <- which(is.finite(values) & !duplicated(values))
    if (length(valid)>1L) {
      v <- values[valid]
      z <- (v-min(v))/diff(range(v))
      rgb <- grDevices::col2rgb(data$style$fill[valid],alpha=TRUE)
      channel <- lapply(seq_len(4),function(i) stats::approxfun(z,rgb[i,],rule=2))
      ramp <- function(x) {
        ok <- is.finite(x)
        out <- rep(NA_character_,length(x))
        if (any(ok)) {
          rgba <- lapply(channel,function(f) round(f(x[ok])))
          out[ok] <- do.call(grDevices::rgb,c(rgba,list(maxColorValue=255)))
        }
        out
      }
      spec <- attr(p,"nc_spec")
      field <- if (k==".nc_value") "ez.value" else k
      spec$inputs$mapping$fill <- ggplot2::aes(fill=!!rlang::sym(field))$fill
      p$layers[[spec$point_layer]]$mapping$fill <- spec$inputs$mapping$fill
      attr(p,"nc_spec") <- spec
      missing <- if (anyNA(values)) data$style$fill[which(is.na(values))[1]] else "#B9C3CC"
      p <- p + ggplot2::continuous_scale("fill",palette=ramp,na.value=missing,
        name=if (k==".nc_value") "Value" else k,guide=ggplot2::guide_colourbar(display="rectangles"))
    }
  }
  attr(p,"ez_snapshot") <- data
  ez_apply(p,settings)
}

ezNetPlot <- eznetplot
ggnetcanvas <- eznetplot
nc_apply <- ez_apply

# The small compressed web template below keeps this R file portable. No HTML
# template, browser or server is needed for static plots or export.
# After editing the R source or viewer, run python3 website/sync.py.
ez_interactive <- function(p, file=tempfile("ezNetPlot-",fileext=".html"),
                           open=interactive(), title="Spatial network",
                           settings=attr(p,"nc_settings")) {
  if (!requireNamespace("jsonlite",quietly=TRUE)) stop("Install jsonlite to write HTML.")
  force(settings)
  keep_title <- isTRUE(attr(p,"ez_title_set"))
  if (!is.null(attr(p,"nc_origin"))) p <- attr(p,"nc_origin")
  if (!is.character(title) || length(title)!=1L || is.na(title)) stop("Supply one title.")
  data <- .nc_payload(p,title)
  data$settings <- .nc_settings(settings,data)
  if (!missing(title) || (missing(settings) && !keep_title && !nzchar(data$settings$titleText)))
    data$settings$titleText <- title
  json <- jsonlite::toJSON(data,auto_unbox=TRUE,digits=NA,na="null",null="null")
  json <- gsub("<","\\u003c",json,fixed=TRUE)
  page <- rawToChar(memDecompress(jsonlite::base64_dec(.ez_web()),type="gzip"))
  Encoding(page) <- "UTF-8"
  parts <- strsplit(page,"\n/*DATA*/\n",fixed=TRUE)[[1]]
  stopifnot(length(parts)==2L)
  if (!grepl("\\.html?$",file,ignore.case=TRUE)) stop("Choose an .html file.")
  writeLines(enc2utf8(c(parts[1],as.character(json),parts[2])),path.expand(file),useBytes=TRUE)
  file <- normalizePath(file)
  if (open) utils::browseURL(paste0("file://",utils::URLencode(file)))
  invisible(file)
}
nc_interactive <- ez_interactive


.ez_web <- function() paste0(
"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"
)

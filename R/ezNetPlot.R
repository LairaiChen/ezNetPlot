# ezNetPlot | Offline spatial network plots
# Requires ggplot2 >= 3.5.0. Settings & HTML use jsonlite. Hybrid / raster
# output uses ragg. Optional repelled text uses ggrepel. No web server needed.
#
# From the project root, source("R/ezNetPlot.R"). See MANUAL.md for examples.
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

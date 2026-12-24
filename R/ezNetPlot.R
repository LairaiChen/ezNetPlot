# ezNetPlot | Offline spatial network plots
# Requires ggplot2 >= 3.5.0. Settings & HTML use jsonlite. Hybrid / raster
# output uses ragg. Optional repelled text uses ggrepel. No web server needed.
#
# source("ezNetPlot.R")
# nodes <- read.csv("nodes.csv", check.names = FALSE)
# mat <- as.matrix(read.table("network.edge", header = FALSE))
# p <- eznetplot(nodes, mat, ggplot2::aes(fill = module),
#                view = c("axial", "sagittal", "coronal"),
#                edge_curvature = .18, edge_direction = "alternating")
# ez_save(p, "network.pdf", mode = "hybrid", dpi = 600, width = 10, height = 5)
# ez_interactive(p, file = "network.html")
# edited <- ez_apply(p, "ezNetPlot-settings.json")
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
# Use node_size_by for a numeric column or degree, strength, betweenness or
# eigenvector. Prefix a graph measure with @ in sizeBy in settings. Graph
# measures use all input links. Only strength uses weights (absolute values).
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

# The node graph is undirected. Size measures are computed before filtering.
.ez_metric_names <- c("@degree"="Degree","@strength"="Strength",
                      "@betweenness"="Betweenness","@eigenvector"="Eigenvector centrality")
.ez_metric <- function(links,n,key) {
  if (!key %in% names(.ez_metric_names)) stop("Unknown graph measure: ", key)
  if (!length(links$w)) return(numeric(n))
  i <- as.integer(links$i)+1L
  j <- as.integer(links$j)+1L
  from <- c(i,j)
  to <- c(j,i)
  if (key=="@degree") return(tabulate(from,nbins=n))
  sum_at <- function(x) {
    groups <- rowsum(x,from,reorder=FALSE)
    out <- numeric(n)
    out[as.integer(rownames(groups))] <- groups[,1]
    out
  }
  if (key=="@strength") return(sum_at(rep(abs(links$w),2L)))
  if (key=="@eigenvector") {
    x <- rep(1,n)
    for (iter in seq_len(2000L)) {
      y <- x+sum_at(x[to])
      y <- y/max(y)
      if (max(abs(y-x))<1e-10) return(y)
      x <- y
    }
    stop("Eigenvector centrality did not converge. Try another measure.")
  }
  # Unweighted Brandes traversal, normalised by the number of ordered
  # endpoint pairs excluding the node. Isolates contribute zero.
  bc <- numeric(n)
  if (n<=2L) return(bc)
  adj <- split(to,factor(from,levels=seq_len(n)))
  for (src in seq_len(n)) {
    if (!length(adj[[src]])) next
    distance <- rep.int(-1L,n)
    distance[src] <- 0L
    paths <- numeric(n)
    paths[src] <- 1
    queue <- integer(n)
    queue[1L] <- src
    last <- 1L
    head <- 1L
    while (head<=last) {
      u <- queue[head]
      head <- head+1L
      nb <- adj[[u]]
      fresh <- nb[distance[nb]<0L]
      if (length(fresh)) {
        distance[fresh] <- distance[u]+1L
        queue[last+seq_along(fresh)] <- fresh
        last <- last+length(fresh)
      }
      children <- nb[distance[nb]==distance[u]+1L]
      paths[children] <- paths[children]+paths[u]
    }
    delta <- numeric(n)
    for (h in last:2L) {
      u <- queue[h]
      nb <- adj[[u]]
      prev <- nb[distance[nb]==distance[u]-1L]
      delta[prev] <- delta[prev]+paths[prev]*((1+delta[u])/paths[u])
      bc[u] <- bc[u]+delta[u]
    }
  }
  bc/((n-1)*(n-2))
}

ez_node_metric <- function(p, metric=c("degree","strength","betweenness","eigenvector")) {
  spec <- attr(p,"nc_spec")
  if (is.null(spec)) stop("Supply a plot created by eznetplot().")
  values <- .ez_metric(spec$full,length(spec$ids),paste0("@",match.arg(metric)))
  setNames(values,spec$ids)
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

.ez_settings_defaults <- function(data) {
  n <- length(data$panels)*length(data$defaults$views)
  opacity <- if (data$dim==3L) "@depth" else "@fixed"
  more <- list(titleText=data$title,nameAxial=if (data$dim==2) "XY" else "Axial",
    nameSagittal="Sagittal",nameCoronal="Coronal",nodeMin=.4,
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
    field <- data$fields[[s$field]]
    vals <- field$data
    which_vals <- which(!is.na(vals) & !duplicated(vals))
    if (length(which_vals)) {
      palette <- data$palette[[s$palette]]
      original <- s$palette=="Original"
      if (field$numeric) which_vals <- which_vals[order(vals[which_vals])]
      n <- length(which_vals)
      if (field$numeric && n>1L) {
        word(.ez_key_name(s$field))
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
        word(.ez_key_name(s$field))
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
      sizes <- data$fields[[s$sizeBy]]$data
      # Reuse the trained size scale for computed metrics such as
      # betweenness. The full graph was already traversed by ez_apply().
      if (is.null(sizes)) sizes <- built$plot$scales$get_scales("size")$get_limits()
      r <- if (any(is.finite(sizes))) range(sizes,finite=TRUE) else c(0,0)
      if (diff(r)>0) {
        title <- if (s$sizeBy %in% names(.ez_metric_names)) .ez_metric_names[[s$sizeBy]] else .ez_key_name(s$sizeBy)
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
    node_fade = .8, edge_fade = .8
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
  auto_fill <- auto_map && missing(node_fill)
  auto_size <- auto_map && missing(node_size_by) && missing(node_size)
  auto_opacity <- auto_map && missing(node_alpha_by) && missing(node_alpha)
  # Retain the original coordinate system for reversible, linked projections.
  inputs <- mget(names(formals(eznetplot)), envir = environment())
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
  if (!is.null(node_size_by)) {
    if (!is.character(node_size_by) || length(node_size_by)!=1L || is.na(node_size_by))
      fail("node_size_by must name a numeric column or graph measure.")
    key <- if (paste0("@",node_size_by) %in% names(.ez_metric_names)) paste0("@",node_size_by) else node_size_by
    auto$sizeBy <- key
  }
  if (length(auto)) p <- ez_apply(p,c(list(version=1L,nodeMin=node_min_ratio),auto))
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
    version = 1L, views = I(spec$view), rot = I(as.numeric(diag(3))),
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
  if (!s$field %in% c("@solid", data$original, names(data$fields))) bad("field")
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

# Apply an exported JSON file to the original ggplot, using the original node
# coordinates every time. This avoids accumulating rotation or rounding error.
ez_apply <- function(p, settings) {
  # A partial list edits the existing style. A JSON file loads a complete
  # preset. Both reproject from the same original coordinates.
  previous <- attr(p,"nc_settings")
  if (is.list(settings) && isTRUE(settings$version==1) && !is.null(previous)) {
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
      a$nodes[[col]] <<- .ez_metric(data$links,length(spec$ids),name)[pos]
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
  if (!s$sizeBy %in% c("@fixed","@plot"))
    map$size <- ggplot2::aes(size = !!rlang::sym(field(s$sizeBy)))$size
  if (s$field == "@solid") {
    a$node_fill <- s$solid
    map$fill <- NULL
    if (length(a$facet)) map$fill <- ggplot2::aes(fill=I(!!s$solid))$fill
  } else if (s$palette != "Original") {
    fill_col <- field(s$field)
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
      name=if (s$sizeBy %in% names(.ez_metric_names)) .ez_metric_names[[s$sizeBy]] else s$sizeBy,
      guide=ggplot2::guide_legend(override.aes=list(fill="#526F80", colour="#FFFFFF", alpha=1))))
  if (s$field != "@solid" && s$palette != "Original") {
    values <- data$fields[[s$field]]
    pal <- data$palette[[s$palette]]
    title <- switch(s$field,"@degree"="Degree","@id"="ID",".nc_value"="Value",s$field)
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

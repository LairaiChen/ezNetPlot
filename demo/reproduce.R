# Rebuild the three published figures from the repository root.
# Rscript --vanilla demo/reproduce.R [brain|climate|flights]
# Network marks use the bundled renderer. The comparisons below are calculated
# directly from the supplied tables, then drawn on the same page in PDF points.
source("R/ezNetPlot.R", encoding = "UTF-8")

count <- function(x) format(x, big.mark = ",", trim = TRUE, scientific = FALSE)
ink <- "#122F46"
muted <- "#455F70"
pale <- "#D7E2E6"
teal <- "#087B76"
blue <- "#1C638D"
unit_mm <- 72 / 25.4

# Text and simple geometric marks in ezNetPlot's page coordinate system.
canvas <- function() {
  marks <- list()
  add <- function(...) {
    marks[[length(marks) + 1L]] <<- list(...)
    invisible(NULL)
  }
  text <- function(x, y, label, size = 8, colour = ink, bold = FALSE)
    add(kind = "text", x = x, y = y, txt = as.character(label),
        fs = size, col = colour, bold = bold)
  line <- function(x, y, u, v, col = pale, width = .55)
    add(kind = "line", x = x, y = y, u = u, v = v, col = col,
        lw = width, alpha = 1, bend = 0)
  dot <- function(x, y, radius, fill, border = NA_character_, stroke = 0)
    add(kind = "dots", x = x, y = y, r = radius, fill = fill, col = border,
        lw = stroke, alpha = 1)
  panel <- function(x, y, letter, name) {
    text(x, y, letter, 11, teal, TRUE)
    text(x + 13, y, name, 9, ink, TRUE)
  }
  list(text = text, line = line, dot = dot, panel = panel, get = function() marks)
}

# Place one unmodified projection in each requested rectangle. Use ezNetPlot's
# own page builder so the foreground order, arcs, spatial scaling and opacity
# remain identical to interactive views when the drawing area is the same size.
network <- function(nodes, edges, preset, height) {
  plot <- ez_apply(eznetplot(nodes, edges), preset)
  s <- attr(plot, "nc_settings")
  d <- .nc_payload(attr(plot, "nc_origin"), s$titleText)
  s$showTitle <- s$showViews <- s$showLegend <- FALSE
  page <- .ez_page(plot, d, s, 180 * unit_mm, height)
  list(panels = page$panels, settings = s, palette = d$palette[[s$palette]])
}

# Reuse the diameter transformation of the plotting engine for calibrated keys.
size_key <- function(g, s, values, labels, extent, x, y, gap) {
  pos <- (values - min(extent)) / diff(range(extent))
  diameter <- s$size * (s$nodeMin + (1 - s$nodeMin) * pos)
  radii <- unit_mm * (.38 * diameter + .22 * s$stroke)
  for (i in seq_along(values)) {
    left <- x + (i - 1) * gap
    g$dot(left, y - 2.6, radii[i], ink)
    g$text(left + 6, y, labels[i], 7.3)
  }
}

sign_key <- function(g, s, x, y) {
  g$line(x, y - 2.7, x + 13, y - 2.7, s$positive, 1.65)
  g$text(x + 17, y, "Positive", 7.4)
  g$line(x + 54, y - 2.7, x + 67, y - 2.7, s$negative, 1.65)
  g$text(x + 71, y, "Negative", 7.4)
}

# Locate selected sites using the actual projected points. Label coordinates
# are fixed in page units so repeated renders do not depend on random jitter.
callout <- function(g, net, n, sites, label, x, y, width) {
  panel <- net$panels[[1]]
  pts <- panel$points
  i <- match(sites, n$label)
  stopifnot(!anyNA(i), net$settings$alphaBy == "@fixed")
  px <- mean(panel$x + pts$x[i])
  py <- mean(68 + pts$y[i])
  radius <- max(pts$r[i]) + 1.45
  dx <- x + width / 2 - px
  dy <- y - 2.6 - py
  distance <- sqrt(dx^2 + dy^2)
  g$line(px + dx * radius / distance, py + dy * radius / distance,
         x + width / 2, y - 2.6, ink, .5)
  g$dot(px, py, radius, NA_character_, "white", 1.35)
  g$dot(px, py, radius, NA_character_, ink, .55)
  g$line(x - 1, y - 2.6, x + width + 1, y - 2.6, "white", 9.4)
  g$text(x, y, label, 7.5, ink, TRUE)
}

brain_figure <- function(g, net, n, e, from, to) {
  s <- net$settings
  modules <- unique(n$module)
  colours <- setNames(net$palette[seq_along(modules)], modules)
  g$text(16, 41, sprintf("%s cortical parcels and %s subcortical regions  /  %s simulated links  /  Three orthogonal projections",
    sum(n$division == "Cortical"), sum(n$division == "Subcortical"), count(nrow(e))), 8.3, muted)
  for (i in 1:3)
    g$panel(net$panels[[i]]$x + 6, 63, letters[i], c(s$nameSagittal, s$nameAxial, s$nameCoronal)[i])
  g$text(16, 251, "Node degree", 7.6, ink, TRUE)
  size_key(g, s, c(10, 30, 50), c(10, 30, 50), n$degree, 75, 251, 27)
  g$text(168, 251, "Correlation", 7.6, ink, TRUE)
  sign_key(g, s, 219, 251)
  g$text(344, 251, "Opacity decreases with depth", 7.6, muted)
  g$line(16, 263, 494, 263)
  g$panel(16, 281, "d", "Node degree by group")
  g$text(16, 295, "Median and interquartile range of the number of neighbours", 7.35, muted)
  median_degree <- tapply(n$degree, n$module, median)
  groups <- names(sort(median_degree, decreasing = TRUE))
  map_x <- function(degree) 143 + 2.8 * degree
  for (tick in seq(0, 50, 10)) {
    x <- map_x(tick)
    g$line(x, 305, x, 403, pale, .43)
    g$text(x - 3, 415, tick, 7.1, muted)
  }
  for (i in seq_along(groups)) {
    name <- groups[i]
    y <- 310 + (i - 1) * 12.5
    q <- quantile(n$degree[n$module == name], c(.25, .5, .75))
    col <- colours[[name]]
    g$dot(19, y, 2.65, col)
    g$text(27, y + 2.6, name, 7.45)
    g$line(map_x(q[1]), y, map_x(q[3]), y, col, 3)
    g$dot(map_x(q[2]), y, 2.8, ink, "#FFFFFF", .65)
  }
  g$panel(310, 281, "e", "Links within and between groups")
  g$text(310, 295, "Each undirected pair counts once.", 7.35, muted)
  within <- n$module[from] == n$module[to]
  for (j in 1:2) {
    keep <- if (j == 1) within else !within
    y <- 316 + 43 * (j - 1)
    total <- sum(keep)
    pos <- sum(e$weight[keep] > 0)
    g$text(310, y, c("Within groups", "Between groups")[j], 7.9, ink, TRUE)
    g$text(459, y, count(total), 8, ink, TRUE)
    split <- 310 + 182 * pos / total
    g$line(310, y + 10, split, y + 10, s$positive, 7)
    if (pos < total) g$line(split, y + 10, 492, y + 10, s$negative, 7)
    g$text(310, y + 25, sprintf("%s positive   /   %s negative", count(pos), count(total - pos)), 7.5, muted)
  }
  g$text(310, 414, "Each bar shows the share of each sign.", 7.2, muted)
  "Schaefer et al. (2018) and Tian et al. (2020) atlas coordinates. All connections are simulated."
}

ranking <- function(g, x, y, labels, values, colours, label_space, length, step = 15) {
  for (i in seq_along(labels)) {
    yy <- y + (i - 1) * step
    start <- x + label_space
    g$text(x, yy + 2.5, labels[i], 7.6)
    g$line(start, yy, start + length * values[i] / max(values), yy, colours[i], 5.2)
    g$text(start + length + 8, yy + 2.5, count(values[i]), 7.6, ink, TRUE)
  }
}

climate_figure <- function(g, net, n, e, from, to) {
  s <- net$settings
  g$text(16, 41, sprintf("Monthly temperature anomalies, 1991-2020  /  %s stations  /  %s retained correlations",
    count(nrow(n)), count(nrow(e))), 8.3, muted)
  g$panel(16, 63, "a", "Station network")
  sign_key(g, s, 388, 63)
  callout(g, net, n, "Cold Bay Airport", "Cold Bay", 21, 172, 34)
  callout(g, net, n, c("Gaya", "Kandi"), "Gaya and Kandi", 216, 244, 58)
  g$text(16, 336, "Node degree", 7.6, ink, TRUE)
  size_key(g, s, c(10, 70, 139), c(10, 70, 139), n$degree, 78, 336, 31)
  g$text(203, 336, "Strength", 7.6, ink, TRUE)
  g$text(248, 336, "0", 7.4)
  ramp <- grDevices::colorRampPalette(net$palette)(100)
  for (i in 1:100) g$line(258 + i, 333.4, 259.25 + i, 333.4, ramp[i], 6.3)
  g$text(364, 336, sprintf("%.1f", max(n$strength)), 7.4)
  g$text(391, 336, "Sum of absolute correlations", 7.2, muted)
  g$line(16, 349, 494, 349)
  g$panel(16, 367, "b", "Correlation sign by separation")
  g$text(16, 381, "Share of retained links in each distance band", 7.35, muted)
  band <- cut(e$distance_km, c(0, 1000, 5000, 10000, Inf), right = FALSE)
  for (i in 1:4) {
    w <- e$weight[as.integer(band) == i]
    y <- 398 + (i - 1) * 17.5
    g$text(16, y + 2.6, c("<1,000 km", "1,000-4,999", "5,000-9,999", "10,000+")[i], 7.5)
    split <- 79 + 118 * mean(w > 0)
    g$line(79, y, split, y, s$positive, 7)
    if (any(w < 0)) g$line(split, y, 197, y, s$negative, 7)
    g$text(205, y + 2.6, paste("n =", count(length(w))), 7.5)
  }
  g$panel(276, 367, "c", "Stations with the most distant links")
  g$text(276, 381, "Number of neighbours at least 5,000 km away", 7.35, muted)
  top <- head(order(-n$distant_degree, n$label), 5)
  ranking(g, 276, 397, n$label[top], n$distant_degree[top], rep(teal, 5), 76, 112, 13.8)
  "NOAA GHCN-M v4. Station coverage and the correlation thresholds affect which links appear."
}

flights_figure <- function(g, net, n, e, from, to) {
  s <- net$settings
  regions <- unique(n$group)
  colours <- setNames(net$palette[seq_along(regions)], regions)
  g$text(16, 41, sprintf("%s observed flights  /  %s airports  /  %s routes with at least 30 flights in both directions combined",
    count(sum(e$weight)), count(nrow(n)), count(nrow(e))), 8.3, muted)
  g$panel(16, 63, "a", "Airport network")
  callout(g, net, n, "LAX", "LAX", 46, 164, 16)
  callout(g, net, n, "ORD", "ORD", 137, 95, 18)
  callout(g, net, n, "LHR", "LHR", 203, 92, 16)
  callout(g, net, n, "BOM", "BOM", 293, 182, 18)
  callout(g, net, n, "DEL", "DEL", 319, 116, 16)
  callout(g, net, n, "MEL", "MEL", 386, 258, 16)
  callout(g, net, n, "SYD", "SYD", 453, 241, 16)
  callout(g, net, n, "BNE", "BNE", 457, 205, 16)
  g$text(160, 63, "Flights per airport", 7.6, ink, TRUE)
  size_key(g, s, sqrt(c(1000, 10000, 30000)), c("1k", "10k", "30k"), n$size, 240, 63, 32)
  g$text(355, 63, "Wider arcs indicate more flights", 7.5, muted)
  for (i in seq_along(regions)) {
    x <- c(19, 83, 178, 235, 290, 369)[i]
    g$dot(x, 289, 3, colours[i])
    g$text(x + 7, 291.6, regions[i], 7.65)
  }
  g$line(16, 305, 494, 305)
  g$panel(16, 323, "b", "Busiest routes")
  g$text(16, 337, "Recorded flights per airport pair", 7.35, muted)
  top <- head(order(-e$weight), 5)
  pairs <- paste(n$label[from[top]], n$label[to[top]], sep = " - ")
  ranking(g, 16, 353, pairs, e$weight[top], rep(blue, 5), 55, 129)
  g$panel(270, 323, "c", "Busiest airports")
  g$text(270, 337, "Arrivals and departures on retained routes", 7.35, muted)
  top <- head(order(-n$flights), 5)
  ranking(g, 270, 353, n$label[top], n$flights[top], colours[n$group[top]], 34, 145)
  "OpenSky Network (April 2019) and OurAirports. Coverage varies by region. Arcs connect endpoints only."
}

build_figure <- function(key) {
  directory <- file.path("demo", key)
  read_table <- function(kind) read.csv(file.path(directory, paste0(key, "_", kind, ".csv")),
    stringsAsFactors = FALSE, fileEncoding = "UTF-8", check.names = FALSE)
  n <- read_table("nodes")
  e <- read_table("edges")
  from <- match(e$source, n$index)
  to <- match(e$target, n$index)
  stopifnot(!anyNA(from), !anyNA(to), !anyDuplicated(n$index),
            all(tabulate(c(from, to), nrow(n)) == n$degree))
  if (key == "climate") {
    distant <- e$distance_km >= 5000
    stopifnot(all(tabulate(c(from[distant], to[distant]), nrow(n)) == n$distant_degree))
  }
  if (key == "flights") stopifnot(sum(n$flights) == 2 * sum(e$weight))
  net <- network(n, e, file.path(directory, "publication.json"),
                 switch(key, brain = 201, climate = 286, flights = 239))
  page_h <- switch(key, brain = 452, climate = 490, flights = 452)
  g <- canvas()
  g$text(16, 25, net$settings$titleText, 15, ink, TRUE)
  render <- switch(key, brain = brain_figure, climate = climate_figure, flights = flights_figure)
  source_note <- render(g, net, n, e, from, to)
  g$line(16, page_h - 25, 494, page_h - 25)
  g$text(16, page_h - 11, source_note, 7.2, muted)
  panels <- lapply(net$panels, function(panel) {
    panel$y <- 68
    panel
  })
  page <- list(w = 180 * unit_mm, h = page_h, head = list(), panels = panels, foot = g$get())
  path <- file.path(directory, key)
  .ez_write(page, paste0(path, ".pdf"), "pdf", net$settings$exportMode, 600, "edges")
  .ez_write(page, paste0(path, ".png"), "png", "raster", 300, "edges")
  message("Built ", path, ".pdf and ", path, ".png")
}

keys <- c("brain", "climate", "flights")
requested <- commandArgs(trailingOnly = TRUE)
if (!length(requested)) requested <- keys
stopifnot(all(requested %in% keys))
for (key in requested) build_figure(key)

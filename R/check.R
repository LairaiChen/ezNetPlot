# Run from the repository root with Rscript --vanilla R/check.R.
# All outputs go to a temporary directory. No demo files are overwritten.
source("R/ezNetPlot.R", encoding = "UTF-8")

# A signed path and an isolate provide known answers for both weight modes.
nodes <- data.frame(index = c("A", "B", "C", "D"), X = 0:3, Y = c(1, 2, 1, 0))
edges <- data.frame(source = c("A", "B"), target = c("B", "C"), weight = c(-2, 1))
p <- eznetplot(nodes, edges)
scores <- ez_network_measures(p)
stopifnot(
  identical(scores$node_id, nodes$index),
  all(scores$degree == c(1, 2, 1, 0)),
  all(scores$strength == c(2, 3, 1, 0)),
  all(scores$eccentricity == c(2, 1, 2, 0)),
  all(scores$weighted_eccentricity == c(1.5, 1, 1.5, 0)),
  all(scores$global_efficiency == mean(scores$nodal_efficiency)),
  all(scores$weighted_global_efficiency == mean(scores$weighted_nodal_efficiency)),
  all(is.finite(as.matrix(scores[-1]))),
  ncol(scores) == 27L
)

# A display cutoff must leave the measured graph intact.
styled <- ez_apply(p, list(
  version = 1, field = "@weighted_pagerank", sizeBy = "@degree",
  keep = 0.5, colourLow = 5, colourHigh = 95, sizeHigh = 90, pins = "B"
))
stopifnot(isTRUE(all.equal(scores, ez_network_measures(styled))))
folder <- tempfile("eznetplot-")
dir.create(folder)
preset <- file.path(folder, "settings.json")
ez_save_settings(styled, preset)
saved <- jsonlite::read_json(preset)
stopifnot(is.list(saved$views), is.list(saved$pins), length(saved$pins) == 1L,
          is.null(saved$links), is.null(saved$xyz), is.null(saved$fields))
# A single view and an empty selection must also survive JSON round trips.
empty <- file.path(folder, "no-labels.json")
ez_save_settings(p, empty)
unlabelled <- jsonlite::read_json(empty)
stopifnot(identical(unlabelled$views, list("axial")),
          is.list(unlabelled$pins), length(unlabelled$pins) == 0L)
restored <- ez_apply(p, preset)
stopifnot(isTRUE(all.equal(attr(styled, "nc_settings"), attr(restored, "nc_settings"))))
ez_save(restored, file.path(folder, "plot.svg"), mode = "vector")
ez_interactive(restored, file.path(folder, "plot.html"), open = FALSE)
ez_export_measures(restored, file.path(folder, "scores.csv"), c("degree", "strength"))
stopifnot(all(file.size(file.path(folder, c("plot.svg", "plot.html", "scores.csv"))) > 0))

# Check both sets of presets against the shipped tables.
for (name in c("brain", "climate", "flights")) {
  path <- file.path("demo", name)
  read_demo <- function(kind) {
    read.csv(file.path(path, paste0(name, "_", kind, ".csv")), fileEncoding = "UTF-8")
  }
  nodes <- read_demo("nodes")
  edges <- read_demo("edges")
  p <- eznetplot(nodes, edges)
  stopifnot(all(ez_node_metric(p, "degree") == nodes$degree))
  for (file in c("settings.json", "publication.json")) {
    view <- ez_apply(p, file.path(path, file))
    stopifnot(all(ez_node_metric(view, "degree") == nodes$degree))
  }
}

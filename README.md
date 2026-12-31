# ezNetPlot

**Interactive 2D and 3D network visualisation in the browser, with reproducible figures in R.**

Rotate linked views, map network measures to node colour and size, and save the view as an editable figure or a runnable R script. The [offline viewer](website/index.html) fits in one HTML file under 400 KiB, including a brain demo. No installation or R session is needed to use it.

**[Download the viewer](https://github.com/LairaiChen/ezNetPlot/raw/refs/heads/main/website/index.html)** · [Download all files (ZIP)](https://github.com/LairaiChen/ezNetPlot/archive/refs/heads/main.zip) · [User manual](MANUAL.md) · [Examples and data sources](demo/README.md) · [R functions](R/ezNetPlot.R)

**Start in the browser.** Save `index.html` and open it locally. If GitHub shows source code, choose **Download raw file**. [Try the brain demo](#try-the-brain-demo).

**Start in R.** Extract the ZIP and follow the [R example](#start-in-r) to create a PDF, a reusable settings file and a table of node measures.

[![Three views of the same brain network, with node diameter showing degree and colour showing group membership. Two charts below summarise degree and edge signs.](demo/brain/brain.png)](demo/brain/brain.pdf)

*The brain demo uses 320 atlas regions and 3,755 simulated connections. The charts below the network are added by the [figure script](demo/reproduce.R).* [PDF](demo/brain/brain.pdf) · [Figure settings](demo/brain/publication.json)

## Try the brain demo

1. Drag one view. All three rotate together. Click a node to label it in each view. Each panel fits the network to the available space and uses the same scale on both axes.
2. Under **Nodes → Size by → Network measures → Local connectivity & cohesion**, select **Degree**. The diameter now reflects the number of neighbours in the full graph.
3. Under **Edges**, set **Retain strongest** to **40%**. The display drops to 1,502 connections. Node sizes stay the same because hiding edges leaves the measured graph intact.
4. Choose **Export → R script** to take the network and display settings into R. For an editable PDF, use **Export → Figure → PDF**.

Open **Quick guide** at the bottom of the viewer for help offline.

## What can I do with my network?

| Goal | How ezNetPlot handles it |
| --- | --- |
| Compare 2D or 3D positions | Supply X and Y, plus Z for three linked projections. Overlapping nodes keep their coordinates. Rotate the view or move labels to see them more clearly. |
| Compare two node measures | Map colour and size independently using imported columns or [12 pairs of unweighted and weighted measures](MANUAL.md#network-measures). Preview 29 palettes and cap each numeric scale at chosen percentiles. |
| Inspect dense networks | During rotation the viewer temporarily samples edges, then restores the full selection on release. We tested rotation with [more than two million edges](MANUAL.md#dense-networks). |
| Make a figure or share a view | Save vector, raster or hybrid graphics, an interactive HTML snapshot, a settings file, a table of measures or a complete R script. [Compare the exports](MANUAL.md#what-to-share). |

Choose **Import data** and load a node table alone, or add an undirected edge list or symmetric matrix. CSV, TSV, plain text and BrainNet `.node` and `.edge` files are supported. See the [input examples](MANUAL.md#import-a-network) for column names and matrix order.

**Before sharing** check what the file contains. Interactive HTML and R scripts include the full network, even edges hidden in the figure. Settings JSON includes titles, column names and selected node IDs.

## Start in R

Download and extract the ZIP. Run this example from the directory containing `R`, `website` and `demo`.

```r
# Once, if needed: install.packages(c("ggplot2", "jsonlite"))
source("R/ezNetPlot.R", encoding = "UTF-8")
nodes <- read.csv("demo/brain/brain_nodes.csv")
edges <- read.csv("demo/brain/brain_edges.csv")

p <- eznetplot(nodes, edges,
               node_colour_by = "weighted_pagerank",
               node_size_by = "degree",
               colour_percentiles = c(5, 95))
ez_save(p, "brain.pdf", mode = "vector")
ez_save_settings(p, "view.json")
ez_export_measures(p, "measures.csv", c("degree", "weighted_pagerank"))
```

Open the same network in the viewer and choose **Load settings** to apply `view.json`. In R, use `ez_apply(p, "view.json")` or open an interactive copy with `ez_interactive(p)`. See the [R guide](MANUAL.md#run-in-r) for dependencies, presets and custom ggplot2 layers.

## Other examples

| [Climate](demo/climate/) | [Air traffic](demo/flights/) |
| --- | --- |
| [![Temperature synchrony among weather stations, with retained links grouped by distance.](demo/climate/climate.png)](demo/climate/climate.pdf) | [![Observed air traffic in April 2019, with the five busiest routes and airports in the sample.](demo/flights/flights.png)](demo/flights/flights.pdf) |
| 2,344 weather stations and 23,092 correlations. A hybrid PDF keeps nodes and labels editable over a 600 dpi edge layer. [PDF](demo/climate/climate.pdf) · [Settings](demo/climate/publication.json) | 451 airports, 3,825 routes and 613,908 recorded flights. The PDF is fully vector. [PDF](demo/flights/flights.pdf) · [Settings](demo/flights/publication.json) |

To explore either example, drag both CSV files from its folder into the viewer. Choose **Plot network**, then **Load settings** and select `publication.json`. The [demo guide](demo/README.md) explains how to rebuild the complete figures, including the charts and callouts.

## Citation and data sources

Jason HJ Chen. *ezNetPlot* [computer software]. [Repository](https://github.com/LairaiChen/ezNetPlot) · [Citation metadata](CITATION.cff)

Record the commit used in your analysis. When reusing the examples, cite the underlying atlases and datasets. The [data notes](demo/README.md) cover the Schaefer and Tian atlases, NOAA GHCN-M, OpenSky and OurAirports, including selection criteria and licence notices.

Working on the source? See [how to synchronise and test the standalone files](MANUAL.md#maintaining-the-standalone-files).

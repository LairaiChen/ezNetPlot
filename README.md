# ezNetPlot

**A lightweight, offline viewer for 2D and 3D spatial networks.** The entire viewer fits in one **317 KiB HTML file**, including the brain demo and the code for exporting an R script. Open it in a browser, drop in your data and work locally. No installation, server or R session is required.

**Automatic scaling preserves the shape of your network.** Each view centres and fits the projected nodes and curved links as you rotate or resize the window. Both axes use the same scale within a view. Your coordinates stay fixed, even when points overlap.

[**Standalone viewer**](website/index.html) · [Download all demos and R code](https://github.com/LairaiChen/ezNetPlot/archive/refs/heads/main.zip) · [Demo guide](demo/README.md) · [Citation](CITATION.cff)

Choose **Download raw file** on the [viewer page](website/index.html), or right-click the [HTML file](https://raw.githubusercontent.com/LairaiChen/ezNetPlot/main/website/index.html) and choose **Save Link As**. Open `index.html` locally.

**Try the built-in demo.** Drag any view to rotate all three, click a node to label it, then set **Edges → Retain strongest** to **40%**. The brain example goes from 3,755 to 1,502 links while all 320 regions stay in place.

[![Three views of a simulated brain network with distributions of degree and the signs of within-group and between-group links.](demo/brain/brain.png)](demo/brain/brain.pdf)

**Figure 1. Simulated brain connectivity.** The three projections show the same 320 atlas regions and 3,755 simulated links. Colour identifies the group, larger circles indicate more neighbours and opacity decreases with depth. The lower panels summarise the simulation. No participant measurements are included. [PDF](demo/brain/brain.pdf) · [Network settings](demo/brain/publication.json)

## Explore and export in the browser

| Task | What the viewer does |
| --- | --- |
| Import a network | Drop a node table alone or add an edge list or symmetric matrix. Check the suggested column matches before plotting. CSV, TSV, plain text and BrainNet `.node` and `.edge` files are supported. |
| Compare projections | Use a flat XY view or display axial, sagittal and coronal projections together. Rotation, styling and label selections stay linked across views. |
| See depth and overlap | Fade distant nodes and edges independently. The 3D default is **80% depth fade**. You can also fade by edge length or mean incident edge length. Label repulsion moves text while leaving the nodes in place. |
| Explore network structure | Colour by category or a continuous measure. Scale node diameter by a numeric column, degree, strength, betweenness or eigenvector centrality. These metrics use the full input graph, so filtering links preserves the comparison. |
| Inspect dense networks | Rank edges by absolute weight, distinguish positive and negative links, and adjust width, curvature and opacity. During rotation, dense views temporarily draw a subset of links. Releasing the pointer restores every retained link. |
| Prepare a figure | Edit titles, arrange panels and choose dimensions in millimetres and font sizes in points. Export vector PDF or SVG, or rasterise just the dense edge layer while keeping nodes and text editable. PNG is also available. |
| Reproduce a view | Save settings as JSON, share an interactive HTML snapshot or download a runnable R script with your data and settings. The standalone [R functions](R/ezNetPlot.R) also work without the viewer. |

### Use your own data

Choose **Import data**. A typical node table has `index`, `label`, `X`, `Y` and optionally `Z`. Additional columns can supply colours, sizes and labels. An undirected edge list has `source`, `target` and optionally `weight`. Use each pair once. In an adjacency matrix, zero means no connection.

To try another dataset, drag both CSV files from [climate](demo/climate/) or [flights](demo/flights/) onto the page. Check the column assignments and choose **Plot network**. Select **Load settings** and open `publication.json` from the same folder.

Imported files are processed in your browser. **Interactive HTML and exported R scripts embed the data.** Check these files before sharing. Settings JSON includes display options and selected node IDs.

## Start in R

Run the following from the extracted project directory. The plotting functions work independently of the website.

```r
# Install once if needed
install.packages(c("ggplot2", "jsonlite", "ragg"))

source("R/ezNetPlot.R")
nodes <- read.csv("demo/brain/brain_nodes.csv")
edges <- read.csv("demo/brain/brain_edges.csv")
p <- eznetplot(nodes, edges)
p <- ez_apply(p, "demo/brain/publication.json")

ez_save(p, "brain-network.pdf")
# ez_interactive(p)  # Optional offline browser session
```

Use ggplot2 3.5 or newer. Settings and interactive HTML use jsonlite. Raster and hybrid output use ragg. Install ggrepel for repelled labels. The [demo guide](demo/README.md) explains settings, display filters, graph metrics and the difference between `ez_save()` and native ggplot2 output.

## More examples

[![Global temperature synchrony with links coloured by sign, a comparison by separation and a ranking of long-distance connections.](demo/climate/climate.png)](demo/climate/climate.pdf)

**Figure 2. Temperature synchrony.** The map shows 23,092 retained correlations between 2,344 weather stations. The comparison by distance reflects the selection rules in the [data notes](demo/README.md). Only the edge layer is rasterised in the PDF, at 600 dpi. [PDF](demo/climate/climate.pdf) · [Network settings](demo/climate/publication.json)

[![Observed flights between airports in April 2019 with the five busiest routes and five busiest airports in the selected sample.](demo/flights/flights.png)](demo/flights/flights.pdf)

**Figure 3. Observed air traffic.** The map shows 613,908 recorded flights on 3,825 routes between 451 airports. Rankings cover the retained routes and reflect regional differences in OpenSky coverage. [PDF](demo/flights/flights.pdf) · [Network settings](demo/flights/publication.json)

## Reproduce the figures

The publication presets reproduce the network layers. The [figure script](demo/reproduce.R) adds the panel lettering, calibrated legends, callouts and quantitative comparisons. From the project root, run

```sh
Rscript --vanilla demo/reproduce.R
```

Append `brain`, `climate` or `flights` to rebuild one example. The script replaces the matching PDF and 300 dpi PNG in each selected demo folder. The figures are 180 mm wide. The brain and flight PDFs are fully vector. The data files and the original interactive presets remain unchanged.

## Citation and data sources

**Jason HJ Chen.** *ezNetPlot* [computer software]. [GitHub repository](https://github.com/LairaiChen/ezNetPlot). Cite the commit used for your analysis. GitHub citation metadata are available in [CITATION.cff](CITATION.cff).

The examples use the Schaefer and Tian atlases, NOAA GHCN-M temperature records, OpenSky flight observations and OurAirports metadata. See the [source references, selection methods and attribution notices](demo/README.md) before reusing the data. Please cite the underlying sources as well as the software.

# ezNetPlot

Visualise a spatial network in an offline browser or from R. Supply node coordinates and, optionally, an undirected edge list or adjacency matrix. ezNetPlot keeps nodes at their supplied positions and projects them into one or more synchronised views.

[Download the project](https://github.com/LairaiChen/ezNetPlot/archive/refs/heads/main.zip) · [Demo guide](demo/README.md) · [R functions](R/ezNetPlot.R) · [Citation](CITATION.cff)

[![Three views of a simulated brain network with distributions of degree and the signs of within-group and between-group links.](demo/brain/brain.png)](demo/brain/brain.pdf)

**Figure 1. Simulated brain connectivity.** The three projections show the same 320 atlas regions and 3,755 simulated links. Colour identifies the group, larger circles indicate more neighbours and opacity decreases with depth. The lower panels summarise the simulation. No participant measurements are included. [PDF](demo/brain/brain.pdf) · [Network settings](demo/brain/publication.json)

## Start in a browser

1. Download and extract the project. Open [website/index.html](website/index.html) from the extracted folder in a browser. The file works offline and opens with the brain demo.
2. To switch examples, drag both CSV files from [climate](demo/climate/) or [flights](demo/flights/) onto the page. Check the column assignments and choose **Plot network**.
3. Choose **Load settings** and select `publication.json` from the same folder. Rotate a 3D view, filter links, change colour and size mappings or select node labels.
4. Choose **Export** to save PDF, SVG, PNG, interactive HTML, settings or a runnable R script. The HTML and script include the loaded data. Check them before sharing.

The browser needs neither R nor a server. To start with your own data, use a node CSV with `index`, `label`, `X`, `Y` and optionally `Z`. An edge list uses `source`, `target` and optionally `weight`. Each pair appears once. A symmetric matrix can be used instead. Zero means no connection.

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

# ezNetPlot demos

Open [the offline viewer](../website/index.html) in a browser. It starts with the 320-node brain demo, with the sagittal view on the left and the axial and coronal views alongside it. The viewer includes all 300 cortical and 20 subcortical nodes and their 3,755 simulated connections.

To switch datasets, open another demo folder and drag **both CSV files together** onto the page. Check the preview and choose **Plot network**. To use the suggested styling, choose **Load settings** and select the same folder’s `settings.json`. Drop just the node CSV for a view without connections.

| Demo | Nodes | Undirected edges | What to look for |
| --- | ---: | ---: | --- |
| [Brain](brain/) | 320 | 3,755 | Rotate the three views together to see depth fading. Set **Retain strongest** to 40% to see the original 1,502 simulated links. |
| [Climate](climate/) | 2,344 | 23,092 | Larger circles have more links. Darker circles have greater total absolute correlation. Try colouring by `distant_degree` to highlight long-range hubs. |
| [Flights](flights/) | 451 | 3,825 | Node size reflects observed traffic. Edge width shows the count for a route. Try reducing **Retain strongest** to 20%. |

Every node has a unique `index` and a readable `label`. Each row of the edge list uses two node IDs, `source` and `target`, and one `weight`. Each pair appears once. `degree` counts a node’s neighbours in the supplied list before interactive filtering. An omitted pair may have fallen below the demo’s selection cutoff.

## Publication figures

Select a PDF to view the finished multi-panel figure. Each 180 mm figure has a 300 dpi PNG preview. Use the adjacent JSON with the two CSV files to explore the network in the browser or R. The original `settings.json` files retain the interactive defaults.

| Figure | Network preset | PDF contents |
| --- | --- | --- |
| [1. Brain connectivity](brain/brain.pdf) | [Brain](brain/publication.json) | Vector projections, degree distributions and sign composition |
| [2. Temperature synchrony](climate/climate.pdf) | [Climate](climate/publication.json) | 600 dpi edge layer with vector nodes, labels and comparisons |
| [3. Air traffic](flights/flights.pdf) | [Flights](flights/publication.json) | Vector map, route counts and airport rankings |

Run `Rscript --vanilla demo/reproduce.R` from the project root to rebuild all three PDF and PNG pairs in place. To rebuild a single example, add the directory name, for example `Rscript --vanilla demo/reproduce.R climate`. The [script](reproduce.R) uses the page drawing functions in the bundled R file and the supplied CSV tables. It needs ggplot2, jsonlite and ragg. The published figures were generated on macOS with R 4.6.1, ggplot2 4.0.3, jsonlite 2.0.0 and ragg 1.5.2. Font metrics can vary by system.

**Figure 1.** Panels a to c show the same atlas in sagittal, axial and coronal projections. Diameter increases linearly with degree. Colour identifies one of seven cortical networks or the pooled subcortical group. Edge width increases with absolute weight. Panel d gives the median (point) and interquartile range (line) within each group. Panel e compares the fraction of positive and negative links within and between groups. All 257 negative links in this simulation occur between groups. These values describe the simulation only.

**Figure 2.** Panel a shows correlations between monthly temperature anomalies. Diameter increases with degree, colour encodes strength and the line colours distinguish signs. Gaya and Kandi share a callout because their projected coordinates nearly coincide. Panel b groups retained links by great-circle distance, with lower bounds included and upper bounds excluded. Panel c ranks stations by their number of links of at least 5,000 km. Cold Bay Airport has 136 such neighbours among its 139 links. The distance-dependent retention criteria below affect these comparisons.

**Figure 3.** Panel a uses continent colours and scales node diameter linearly with the square root of the airport flight count. Line width increases with the number of observed flights on each route. Panels b and c rank airport pairs and airports separately, each with its own bar scale. Melbourne and Sydney (MEL and SYD) form the busiest pair in the retained data, with 4,647 flights. Chicago O'Hare (ORD) has the highest combined count of arrivals and departures, at 30,034. Each flight contributes once to the route total and once at each endpoint.

## Style and export a figure

Use a pencil beside the figure title or a view heading to rename it. Changing a heading preserves the projection and coordinates. The same editor is available under **Export → Edit titles**.

Choose **Nodes → Size by** to use a numeric column or a measure calculated from the full undirected network. **Degree** counts neighbours. **Strength** sums absolute edge weights. **Betweenness** uses unweighted shortest paths, normalised by the number of possible endpoint pairs. **Eigenvector centrality** uses unweighted links and scales the highest value to one. Hiding or filtering edges leaves these measures unchanged. **Node size** sets the largest diameter and **Minimum size** sets the smallest as a fraction of it.

Set **Opacity by** separately under **Nodes** and **Edges**. For 3D coordinates, both start at **View depth** with **80% fade**. For 2D coordinates, both start at **Uniform**. Explicit opacity mappings and saved choices take precedence. With a spatial mapping, **Maximum opacity** sets the upper limit and **Fade** controls how much opacity is removed. At 80% fade, the farthest node retains 20% of the maximum opacity.

- **View depth** uses the axis perpendicular to each 3D view. Nearer nodes appear more opaque and draw last. Each edge uses its midpoint depth. Rotate the network to see the effect. The near side is positive Z in axial, positive X in sagittal and positive Y in coronal before rotation.
- **Edge length** fades longer edges. **Mean edge length** fades nodes whose incident edges are longer on average. These modes use straight-line distances across all input links, independent of rotation and filtering. In the geographic demos the coordinates are in degrees, so length describes separation on the flat map. Isolated nodes keep their maximum opacity.
- The browser and R use the same linear scaling. A constant depth or length produces no fading. Both settings are saved with JSON, interactive HTML and the R script.

In **Export**, preview the selected views, choose a layout and set the page size in millimetres. Choose which text to include and set its size in points. Titles and headings shrink to fit if needed.

- For PDF or SVG, choose **Full vector** to keep everything editable. With **Hybrid**, select **Edges only**, **Nodes only** or **Edges and nodes** under **Rasterise**. The remaining layers, including text, stay vector. **Full raster** and PNG turn the whole page into an image.
- Tick **Include R script** to download a ZIP containing the figure and a runnable R script. The script embeds the network data. Check before sharing it. For text outside the built-in PDF font, the viewer opens the browser print dialog. Choose **Save as PDF** there. In this case the script downloads separately.
- **Settings JSON** saves the styling and export choices for reuse with the same data. **Interactive HTML** saves the data and viewer together for offline use.

## Run in R

Start in the project folder that contains `R`, `website` and `demo`. The example uses ggplot2 3.5 or newer and jsonlite. Install ragg for hybrid and raster output, including the climate preset. Install ggrepel for label repulsion. Change `name` to `"climate"` or `"flights"` for the other demos.

```r
source("R/ezNetPlot.R")
name <- "brain"
d <- file.path("demo", name)
nodes <- read.csv(file.path(d, paste0(name, "_nodes.csv")), fileEncoding = "UTF-8")
edges <- read.csv(file.path(d, paste0(name, "_edges.csv")), fileEncoding = "UTF-8")
p <- eznetplot(nodes, edges)
p <- ez_apply(p, file.path(d, "settings.json"))
print(p)                                    # Native ggplot2 preview
# ez_interactive(p)                          # Open the offline viewer
# ez_save(p, paste0(name, ".pdf"))           # Use the preset layout and export mode
# ez_save(p, paste0(name, ".svg"), mode = "vector")
```

With a regular node table, `eznetplot()` starts with an XY view in 2D or axial, sagittal and coronal views in 3D. Set `view = "axial"` for a single projection. Faceted tables start with one projection. Like the import dialog, R recognises common coordinate, label, group, size and opacity column names. Explicit settings take precedence. Pass `mapping = ggplot2::aes()` to skip automatic style mappings.

To reproduce a browser figure, use the same unfiltered data and apply its settings JSON before calling `ez_save()`. This also sets the title. Without a title, the browser uses the imported filename and R uses “Spatial network”. To reproduce the opening brain figure, keep the `ez_apply()` line above. It selects the sagittal view first and a 180 × 100 mm page.

For standard ezNetPlot plots, `ez_save()` matches the viewer’s export layout, including headings, legend, node sizes, labels and layer choices. Vector SVG works directly. Text spacing and antialiasing can vary with fonts and graphics devices. `print()` and `ggplot2::ggsave()` use the native ggplot2 layout. Adding a ggplot2 layer, theme or scale also switches `ez_save()` to this layout so your edits are preserved. You can select it explicitly with `renderer = "ggplot"`. Native ggplot2 SVG needs svglite or Cairo.

To edit the loaded demo in R, pass a partial list to `ez_apply()`. This example preserves the demo style and changes the size mapping, title and page layout.

```r
p <- ez_apply(p, list(
  version = 1, sizeBy = "@betweenness", nodeMin = 0.3,
  titleText = "Brain network", nameAxial = "Superior", layoutMode = "row",
  figWidth = 180, figHeight = 110, fontTitle = 14, fontView = 10
))
ez_save(p, "network.pdf", mode = "hybrid", raster_layers = "edges", dpi = 600)
```

You can also start with `eznetplot(nodes, edges, node_size_by = "degree")`. Other choices are `"strength"`, `"betweenness"`, `"eigenvector"` and numeric column names. In a settings list, prefix calculated measures with `@` to distinguish them from columns. Use `ez_node_metric(p, "degree")` to inspect the values. The optional `width` and `height` arguments to `ez_save()` use inches.

To switch off the default depth cue, use `ez_apply(p, list(version = 1, alphaBy = "@fixed", edgeAlphaBy = "@fixed"))`. Use `"@depth"` to restore it or `"@length"` to fade by length. When starting a plot in R, the corresponding arguments to `eznetplot()` are `node_alpha_by` and `edge_alpha_by` (each accepts `"fixed"`, `"depth"` or `"length"`), plus `node_fade` and `edge_fade` (0 to 1).

## Brain · atlas coordinates and simulated connectivity

The first 300 nodes are [Schaefer 2018 cortical parcels](https://doi.org/10.1093/cercor/bhx179) from the [seven-network centroid table](https://github.com/ThomasYeoLab/CBIG/blob/master/stable_projects/brain_parcellation/Schaefer2018_LocalGlobal/Parcellations/MNI/Centroid_coordinates/Schaefer2018_300Parcels_7Networks_order_FSLMNI152_1mm.Centroid_RAS.csv). The last 20 use centres from the [Tian 2020 Melbourne Subcortex Atlas](https://github.com/yetianmed/subcortex/tree/master/Group-Parcellation/3T/Subcortex-Only). Each hemisphere has 150 cortical and 10 subcortical labels. Coordinates are MNI RAS millimetres, with positive X to the right, Y anterior and Z superior.

The 20-node subset is a custom combination of two Tian 3T scales. In each hemisphere it uses S2 anterior and posterior hippocampus and lateral and medial amygdala, plus S1 anterior and posterior thalamus, nucleus accumbens, globus pallidus, putamen and caudate. `atlas` and `atlas_label` retain each source identity.

**All 3,755 connections are simulated.** The two sets below come from separate simulations. They illustrate network visualisation and contain no participant measurements. The combined graph does not represent a single correlation matrix.

- The original 1,502 links retain their endpoints and weights. The simulation used 360 time points per node and NumPy seed 320. It combined network-specific noise, shared signals with positive or negative loadings, spatially smoothed noise and independent noise. We kept the union of each node’s seven strongest absolute Pearson correlations and its most negative correlation when at or below −0.25.
- The additional 2,253 links fill previously unconnected pairs. We generated 360 new samples per node using NumPy `default_rng(321)`. We combined independent standard normal noise with a shared module signal (coefficient 0.32), spatially smoothed noise (0.40) and a shared signal with opposing loadings (+0.32 for default mode, −0.32 for dorsal and ventral attention, zero elsewhere). The spatial weights used a Gaussian kernel with a 20 mm standard deviation, normalised to unit Euclidean norm for each node. We retained the 2,253 strongest remaining pairs with absolute Pearson correlation below 0.25.
- The CSV contains 3,498 positive and 257 negative links. Set **Retain strongest** to **40%** with **Rank within** set to **Nonzero edges** to recover the original link set. The node table reports `degree` and `strength` for the full network. Strength sums absolute weights.

Please cite [Tian, Margulies, Breakspear and Zalesky (2020), *Topographic organization of the human subcortex unveiled with functional connectivity gradients*](https://doi.org/10.1038/s41593-020-00711-6) in any publication using the subcortical atlas, as required by its [licence](https://github.com/yetianmed/subcortex/blob/master/license.txt).

## Climate · monthly temperature synchrony, 1991–2020

The demo uses [NOAA GHCN-M monthly temperature observations](https://www.ncei.noaa.gov/products/land-based-station/global-historical-climatology-network-monthly) from Menne, Gleason, Lawrimore, Rennie and Williams (2017), [dataset DOI](https://doi.org/10.7289/V5XW4GTH). We used the [adjusted QCF archive](https://www.ncei.noaa.gov/pub/data/ghcn/v4/) for version 4.0.1 dated 23 December 2026, accessed 25 December 2026. The [NOAA format guide](https://www.ncei.noaa.gov/pub/data/ghcn/v4/readme.txt) describes the station coordinates, temperature units and quality flags.

**Reading the map.** The median station has 12 links. Cold Bay Airport, Alaska, has 139, including 136 to stations at least 5,000 km away. Gdov has the largest sum of absolute correlations. In the preset, diameter increases with degree and colour darkens with strength. Slate links show positive correlations and blue links show negative correlations. To explore local clusters, reduce **Retain strongest**. To switch back to temperature, set **Colour by** to `mean_temp_C` and choose **Blue to red**.

**Station selection.** We excluded missing temperatures and observations with a NOAA quality flag. Of 5,490 stations with at least 324 valid months and at least 24 observations for every calendar month, we selected one per occupied 1.5° × 1.5° cell. We preferred more complete records, then proximity to the cell centre in degrees, then the lowest station ID. Nodes keep their reported coordinates. The grid controls sampling density. It does not move stations to cell centres.

**Correlation.** For each station, we fitted calendar-month indicators and a linear time trend together using all valid months. The signed weight is the Pearson correlation of the resulting residuals, calculated over months shared by both stations. Only pairs with at least 324 shared months qualified. The CSV stores weights to ten decimal places for numerical reproducibility. Measurement accuracy is unchanged.

**Display filters.** We screened all eligible pairs before rounding. A pair entered the candidate list if it met any of the following rules. The `selection` column records the first applicable rule.

| Selection | Rule | Retained links |
| --- | --- | ---: |
| `strong` | Absolute correlation of at least 0.85 at any distance | 17,524 |
| `distant` | At least 5,000 km apart with absolute correlation of at least 0.30, or at least 8,000 km apart with absolute correlation of at least 0.25 | 4,339 |
| `top3` | Among either station’s three strongest eligible absolute correlations, with absolute correlation of at least 0.30 | 1,229 |

For each candidate, we recalculated the correlation separately for 1991–2005 and 2006–2020 using the same full-period residuals. Both halves had to agree in sign with the full record and have an absolute correlation of at least 0.15. We counted each pair once. There is no cap on a station’s degree. The 17 stations with no retained link remain visible. Sampling density and the display filters affect which stations appear as hubs. These exploratory correlations do not establish significance or causation.

- `degree` counts links, `strength` sums their absolute weights, and `distant_degree` counts links of at least 5,000 km. `size` is the square root of degree for the initial CSV import. Loading the preset switches sizing to degree.
- `mean_temp_C` averages the 12 calendar-month means. `anomaly_sd_C` is the sample standard deviation of residuals. `group` separates latitude bands at 23.5° and 66.5°. Three stations have unavailable elevation, left blank.
- `distance_km` uses great-circle distance with a mean Earth radius of 6,371.0088 km. `shared_months`, `r_1991_2005` and `r_2006_2020` give the overlap and the two half-period correlations.

## Flights · April 2019

Xavier Olive, Martin Strohmeier and Jannis Lübbe released [OpenSky flight records, version 0.8](https://doi.org/10.5281/zenodo.4088205) under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). This demo aggregates their April 2019 file and adds [OurAirports public-domain metadata](https://ourairports.com/data/) retrieved on 24 December 2026.

We used the UTC day of the last received message. We matched both endpoints to distinct medium or large airports listed with scheduled service and a three-letter IATA code. We pooled both directions and kept pairs with at least 30 observed flights. The resulting network covers 613,908 flight records across six continents. OpenSky coverage varies by region and the endpoints were inferred from trajectories. Counts describe the matched observations and may include non-commercial flights.

`index` is the four-letter ICAO code and `label` is the IATA code. `weight` counts observed flights on the route. `flights` sums the weights incident on the airport, so the sum across nodes counts each flight twice. `size` is the square root of `flights` for easier visual comparison. `group` identifies the continent.

Both geographic demos use X for longitude and Y for latitude in decimal degrees. The flat view does not wrap at the date line. Curves show links between endpoints and do not trace aircraft paths or physical distances.

## CBIG licence notice

Copyright (c) 2016 Computational Brain Imaging Group (CBIG)

Permission is hereby granted, free of charge, to any person obtaining a copy of this software and associated documentation files (the "Software"), to deal in the Software without restriction, including without limitation the rights to use, copy, modify, merge, publish, distribute, sublicense, and/or sell copies of the Software, and to permit persons to whom the Software is furnished to do so, subject to the following conditions:

The above copyright notice and this permission notice shall be included in all copies or substantial portions of the Software.

THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY, FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM, OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE SOFTWARE.

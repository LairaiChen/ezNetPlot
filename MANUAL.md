# ezNetPlot user manual

[Overview and downloads](README.md) · [Import](#import-a-network) · [Views and filtering](#views-and-filtering) · [Colour and size](#style-and-export-a-figure) · [Measures](#network-measures) · [Exports](#what-to-share) · [R](#run-in-r) · [Troubleshooting](#troubleshooting) · [Demos and sources](demo/README.md)

Download [website/index.html](website/index.html) using **Download raw file**. Open it locally in a current browser. The brain demo opens automatically. The **Quick guide** at the bottom of the viewer works offline.

ezNetPlot is a general-purpose viewer for spatial networks. It uses the positions you supply and gives real-time visual feedback as you rotate the view. It does not estimate a layout, register coordinates to a template or draw a cortical surface. To show a network in relation to cortical folds, consider [BrainNet Viewer (Xia et al., 2013)](https://doi.org/10.1371/journal.pone.0068910).

## Import a network

Choose **Import data** or drag the files onto the viewer. Check **First row is a header**, the suggested columns and the preview before choosing **Plot network**. Use plain text, CSV or TSV. The viewer also accepts BrainNet node and matrix files.

### A small example you can check by hand

Save these as two separate CSV files. Use `index` as the node ID, `label` for text and `group` for colour.

**nodes.csv**

```csv
index,label,X,Y,group
A,North,0,1,Coast
B,West,-1,0,Inland
C,East,1,0,Inland
D,South,0,-1,Coast
```

**edges.csv**

```csv
source,target,weight
A,B,0.8
A,C,-0.4
```

A has degree 2 and strength 1.2. D has no neighbours and remains visible. Turn on **Edges → Colour → By sign** to distinguish the links. With **Retain strongest** at 50% of nonzero edges, only A–B remains on screen. Export degree and strength to confirm that A still has both neighbours in the input graph.

### Input rules

- **Nodes.** Use a distinct, nonempty ID and finite numeric X and Y coordinates for each row. Add Z for a 3D network. If you omit IDs, use one-based row numbers for endpoints. Labels can repeat. Supply optional attributes in extra columns. A node table alone is sufficient for a scatter plot.
- **Edge list.** Each row connects two known IDs. Omit weight for unit weights. List each pair once. A–B and B–A are the same connection. For directed or repeated observations, choose an aggregation rule appropriate to the study before import. Zero weights represent absent edges. Self-connections are ignored.
- **Adjacency matrix.** Use a square symmetric matrix. The diagonal is ignored. Choose **Node row order** for an unlabelled matrix aligned to the table, **ID order (1 to N)** for consecutive numeric IDs, or **Row & column IDs** for a labelled matrix. Check that every ID occurs once on each axis.
- **BrainNet files.** For a headerless `.node` file check the X, Y, Z, group, size and label columns. Pair it with the matching `.edge` matrix in the same order. Surface meshes are outside the scope of the viewer.

## Views and filtering

Drag a panel or focus its canvas and use the arrow keys. Clicking a node toggles its label across the views. Search by name or ID under **Labels** to select a hidden node. On a narrow screen, open **Appearance** to show the controls. **Reset view** clears rotation and flips. **Reset** in Appearance restores the network’s default display settings.

The axial, sagittal and coronal views start in the XY, YZ and XZ planes. Both axes in a panel use a common scale. Each projection fits its own panel, so distances on the screen can differ across panels. At rest, the fit allows for curved edges. When comparing networks, use the same coordinates, panel sizes and orientation. Straight edges make the fit easier to compare.

**Retain strongest** ranks edges by absolute weight. In **Edges → Filtering & weights**, **Rank within** sets the denominator. With *Nonzero edges*, 10% of 100 supplied edges keeps 10. With *Possible pairs*, 10% of the 190 possible pairs among 20 nodes keeps 19 if enough edges exist. Counts round up. **Keep all ties** can add edges at the cutoff. **Input order** gives a strict count.

Display filtering never changes the graph used for measures. To study the graph after thresholding, filter the edge list before import. Record the resulting node and edge counts and any treatment of signs and ties.

### Dense networks

A **Sampled edges** label appears while a drag skips edges. The viewer draws a subset ranked by absolute weight, temporarily hides labels and restores the selection after release. Wait for the full redraw before tracking a particular connection. Large vector files can be slow to edit. Try hybrid output with rasterised edges.

In a separate browser test, a network of 6,400 nodes and 2,047,680 edges rotated in three linked views. During movement each panel drew 1,800 edges. Across five drags, drawing callbacks began a median of 16.7 ms apart. The first complete redraw after release took a median of 2.10 s on an Apple M5 with 32 GB of memory. These measurements describe browser rotation with sampling. They exclude display latency and measure calculations. The largest graph tested for R figure export had 199,900 edges. Performance depends on the network, browser, hardware and display settings.

## Style and export a figure

Use a pencil beside the figure title or a view heading to rename it. Changing a heading preserves the projection and coordinates. The same editor is available under **Edit titles** in the figure export dialog.

Under **Nodes**, open **Colour by** or **Size by**. Both menus start with **Uniform**, **Node columns** and **Network measures**. Colour accepts categories and numbers. Size accepts numbers. Hover or click a parent to open the next menu. Checkmarks show the active group and option. Use the arrow keys to navigate, Enter to choose and Escape to close. Narrow screens show one menu at a time. **Node size** sets the largest diameter and **Minimum size** sets the smallest as a fraction of it.

Under **More node options → Percentile thresholds**, set the lower and upper limits for each numeric scale. Both start at 0 and 100, which uses the full range. Try colouring the brain demo by weighted PageRank and sizing it by unweighted betweenness. Set **Colour** to 5 and 95. The bottom 5% of scores share the first colour and the top 5% share the last. The size scale stays unchanged. Hover over a node to see the original value. **Reset** in this section restores both full ranges.

Limits use linear interpolation between sorted finite values, as in R’s `quantile(type = 7)`. If the two cutoffs coincide, the full range is used. The viewer disables limits for uniform styles, categories and original plot colours. Changing these limits leaves the data and exported network measures intact. The JSON settings, HTML snapshot and R script preserve the two ranges.

Open **Palette** to preview individual colours for categorical data or a gradient for numeric data. The 12 additional palettes use the default colour sets in [ggsci 5.2.0 by Nan Xiao](https://nanx.me/ggsci/articles/ggsci.html). NPG, AAAS, NEJM, Lancet, JAMA, BMJ, JCO, UCSCGB, D3, IGV, UChicago and Observable are stored locally in both interfaces. No ggsci installation is required.

Set **Opacity by** separately under **Nodes** and **Edges**. For 3D coordinates, both start at **View depth** with **80% fade**. For 2D coordinates, both start at **Uniform**. Explicit opacity mappings and saved choices take precedence. With a spatial mapping, **Maximum opacity** sets the upper limit and **Fade** controls how much opacity is removed. At 80% fade, the farthest node retains 20% of the maximum opacity.

- **View depth** uses the axis perpendicular to each 3D view. Nearer nodes appear more opaque and draw last. Each edge uses its midpoint depth. Rotate the network to see the effect. The near side is positive Z in axial, positive X in sagittal and positive Y in coronal before rotation.
- **Edge length** fades longer edges. **Mean edge length** fades nodes whose incident edges are longer on average. These modes use straight-line distances across all input links, independent of rotation and filtering. In the geographic demos the coordinates are in degrees, so length describes separation on the flat map. Isolated nodes keep their maximum opacity.
- The browser and R use the same linear scaling. A constant depth or length produces no fading. Both settings are saved with JSON, interactive HTML and the R script.

Choose **Export → Figure** and select PDF, SVG or PNG. In the figure dialog, preview the selected views, choose a layout and set the page size in millimetres. Choose which text to include and set its size in points. Titles and headings shrink to fit if needed.

- For PDF or SVG, choose **Full vector** to keep everything editable. With **Hybrid**, select **Edges only**, **Nodes only** or **Edges and nodes** under **Rasterise**. The remaining layers, including text, stay vector. **Full raster** and PNG turn the whole page into an image.
- Tick **Include R script** to download a ZIP containing the figure and a runnable R script. The script embeds the network data. Check before sharing it. For text outside the built-in PDF font, the viewer opens the browser print dialog. Choose **Save as PDF** there. In this case the script downloads separately.
- **Settings JSON** saves the styling and export choices for reuse with the same data. **Interactive HTML** saves the data and viewer together for offline use.

## Network measures

Open **Network measures** under **Colour by** or **Size by** and choose a group. The two columns show the unweighted and weighted options. The first four pairs are under **Local connectivity & cohesion**, the next three under **Path-based centrality**, and the final five under **Spectral & walk-based influence**. Degree and strength form the first pair. A column named `degree` under **Node columns** uses the imported values, while **Network measures → Local connectivity & cohesion → Degree** counts neighbours in the full input graph.

**Export → Network measures** saves the selected columns in a UTF-8 CSV. Each row has a `node_id` from the original table. Select individual boxes, a column heading or **Select all**. Use **Cancel calculation** to stop a long export. Calculations run locally and use all nonzero undirected links, including those hidden by display filters. The viewer ignores self-connections. An edge-free table has zero degree and strength.

A full export has 27 columns. These are the ID, 24 selected measures and two extra columns for nodal efficiency.

The unweighted calculation gives every link unit weight and unit length. Weighted calculations use the absolute weight, so opposite signs do not cancel. Weighted shortest paths use length `1 / abs(weight)`. Signed colours still use the original values. If your input represents costs or distances, convert it to connection strengths before using the weighted path options.

| Menu item | R name | Definition |
| --- | --- | --- |
| Degree / strength | `degree` / `strength` | Number of neighbours or sum of absolute incident weights. |
| Clustering coefficient | `clustering` | Fraction of possible neighbour pairs that are linked. Weighted triangles contribute the geometric mean of their three magnitudes after division by the maximum magnitude ([Onnela convention](https://networkx.org/documentation/stable/reference/algorithms/generated/networkx.algorithms.cluster.clustering.html)). |
| Local efficiency | `local_efficiency` | Mean inverse distance between neighbours after removing the node. Paths can pass through the rest of the graph. Fewer than two neighbours gives zero. |
| Global efficiency | `global_efficiency` | Both colour and size use the node’s mean inverse distance to all other nodes. The network mean appears below the selector. The CSV includes both `nodal_efficiency` and the repeated `global_efficiency` for the graph. Unreachable pairs contribute zero to [both efficiency measures](https://r.igraph.org/reference/global_efficiency.html). |
| Closeness centrality | `closeness` | Reciprocal of mean distance to other reachable nodes. Isolates score zero. |
| Betweenness centrality | `betweenness` | Sum of the fractions of shortest paths that pass through the node, divided by the number of possible endpoint pairs excluding that node. |
| Eccentricity | `eccentricity` | Greatest shortest-path distance within the node’s connected component. Isolates score zero. |
| Eigenvector centrality | `eigenvector` | Leading adjacency eigenvector scaled to a maximum of one. Iteration starts from equal scores. |
| PageRank | `pagerank` | Stationary probability with damping 0.85, uniform teleportation and uniform redistribution from isolates. |
| Subgraph centrality | `subgraph` | Diagonal of [the matrix exponential of the adjacency matrix](https://networkx.org/documentation/stable/reference/algorithms/generated/networkx.algorithms.centrality.subgraph_centrality.html). In weighted mode magnitudes are divided by the largest magnitude. The length-zero walk contributes one. |
| K-coreness | `coreness` | Highest minimum degree of a core containing the node. In the weighted version each removal updates the remaining strengths and the threshold can be fractional. |
| Accessibility | `accessibility` | Exponential of the Shannon entropy of the destination distribution after exactly h random-walk steps. A walk can revisit nodes. Weighted transitions are proportional to edge magnitudes. Isolates score zero. |

**Walk steps (h)** ranges from 1 to 20 and defaults to 2. Colour and size share this setting when both use accessibility. The CSV records the length in the accessibility column name. The figure setting is saved as `walkSteps` in JSON. The export dialog lets you choose a separate length for the CSV. Local efficiency and subgraph centrality can take longer on large graphs. Very dense graphs may produce subgraph scores outside the floating-point range.

## What to share

| Output | Where to find it | What travels with the file |
| --- | --- | --- |
| PDF, SVG or PNG | **Export → Figure → format** | The drawn figure, including visible titles and labels. Choose hybrid for editable text with a dense raster edge layer. |
| Settings JSON | Figure dialog or **R code → Settings JSON** | Styling, mappings, camera orientation, titles, selected IDs and output choices. Load a compatible network first. |
| Interactive HTML | Figure dialog | A standalone viewer with the network and current settings. Recipients can reveal hidden edges. |
| R script | **Export → R script → Download .R** | Executable plotting functions, mapped data, all input links and editable settings. |
| Measures CSV | **Export → Network measures** | Node IDs and selected scores, including scores for nodes whose edges are hidden. |

Imported data are processed locally. Check titles, selected IDs, labels and values before sharing. Hiding connections is a display choice and does not remove them from an HTML snapshot or R script.

### Reproduce a browser figure

1. In **Export → Figure**, set the format, layout, dimensions and layers. Select **Include R script** for the figure and script together, or download the script separately.
2. Install ggplot2 and jsonlite in R. For hybrid or raster output install ragg. For repelled labels install ggrepel. Run the whole downloaded file from a writable directory with `Rscript --vanilla ezNetPlot-replay.R`.
3. The script reports the output path. Look for `ezNetPlot-figure.pdf`, `.svg` or `.png`. If that name exists, the script chooses another filename. In an interactive session the resulting plot is available as `plot`.
4. To change just one setting, edit the `settings` list near the top of the downloaded script and rerun it. For example, change `keep` from 1 to 0.4. Leave the encoded data block intact.

The download contains the R code needed for static output. To launch a new viewer from an R session, also source the standalone [R file](R/ezNetPlot.R), which contains the offline HTML template.

## Run in R

Start in the project folder that contains `R`, `website` and `demo`. The example uses ggplot2 3.5 or newer and jsonlite. Install ragg for hybrid and raster output, including the climate preset. Install ggrepel for label repulsion. Change `name` to `"climate"` or `"flights"` for the other demos.

```r
source("R/ezNetPlot.R", encoding = "UTF-8")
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

Use `node_colour_by` for a column or measure and `node_size_by` for a numeric column or measure. Prefix the name with `weighted_` for a weighted measure, using `strength` for weighted degree. Use `@` before computed metric names in settings to distinguish them from imported columns. The optional `width` and `height` arguments to `ez_save()` use inches.

```r
p <- eznetplot(nodes, edges,
               node_colour_by = "weighted_pagerank", node_size_by = "betweenness",
               colour_percentiles = c(5, 95), size_percentiles = c(0, 100))
# Keep the colour limits and change only the size limits.
p <- ez_apply(p, list(version = 1, sizeLow = 10, sizeHigh = 90))

# An alternative style for the brain example
p <- eznetplot(nodes, edges, node_size_by = "weighted_accessibility", walk_steps = 3)
p <- ez_apply(p, list(version = 1, field = "module", palette = "NPG"))
ez_node_metric(p, "closeness", weighted = TRUE)
ez_global_efficiency(p, weighted = TRUE)
scores <- ez_network_measures(p, metrics = c("degree", "clustering", "pagerank"),
                             weighted = c(FALSE, TRUE))
ez_export_measures(p, "measures.csv", c("degree", "clustering", "pagerank"),
                   weighted = c(FALSE, TRUE))
```

In a settings list, `field = "@weighted_pagerank"` and `sizeBy = "@betweenness"` select the two computed measures. Use `colourLow`, `colourHigh`, `sizeLow` and `sizeHigh` for the percentile limits. A lower limit must be smaller than its upper limit. Both must lie between 0 and 100.

Use the brain demo for the `module` example. Omit both `metrics` and `weighted` in `ez_export_measures()` to calculate all 24 variants. Computed measure names take precedence in `node_colour_by` and `node_size_by`. To use a numeric column called `degree` explicitly, set `sizeBy = "degree"` in `ez_apply()`. For one node-level vector, `ez_node_metric(p, "global_efficiency")` returns nodal efficiencies. Use `ez_global_efficiency(p)` for the scalar mean. R uses igraph 2.0 or later when available to accelerate shortest paths and local efficiency. A base R implementation is included. R computes subgraph centrality with dense matrices, so memory use grows quadratically in the number of nodes.

To switch off the default depth cue, use `ez_apply(p, list(version = 1, alphaBy = "@fixed", edgeAlphaBy = "@fixed"))`. Use `"@depth"` to restore it or `"@length"` to fade by length. When starting a plot in R, the corresponding arguments to `eznetplot()` are `node_alpha_by` and `edge_alpha_by` (each accepts `"fixed"`, `"depth"` or `"length"`), plus `node_fade` and `edge_fade` (0 to 1).

### Save settings in R

```r
ez_save_settings(p, "view.json")
restored <- ez_apply(eznetplot(nodes, edges), "view.json")
ez_interactive(restored, "network.html", open = FALSE)
```

For the same data in the browser, use **Load settings** and select `view.json`. The settings file records the ezNetPlot controls, including selected IDs and percentile limits. It cannot encode extra ggplot layers or recreate custom R aesthetics in an unrelated viewer. If you use custom mappings, start from the HTML generated by `ez_interactive()`.

### What to report with a figure

For a reproducible figure, record the input network and coordinate system, the treatment of edge weights, the number of edges retained and the denominator used for filtering. Name the measures mapped to colour and size, their weight modes and any percentile limits. For accessibility, include the walk length. Save the settings alongside the input files so that a colleague can reconstruct the view.

For example, “Node diameter represents degree in the full graph of 3,755 simulated edges. The plot shows the 1,502 edges with the largest absolute weights. Node colour indicates atlas group.”

## Troubleshooting

| Symptom | What to check |
| --- | --- |
| The HTML opens as text | Download the raw file from GitHub. Confirm the local filename ends in `.html` and open it in a browser. |
| The number of edges is unexpected | Check the denominator and the tie rule, then check zeros, the diagonal and the mapping of matrix rows to IDs. |
| An imported degree differs from calculated degree | **Node columns** reads the supplied values. **Network measures** recomputes from the current unfiltered graph. In JSON, `degree` is the column and `@degree` is the measure. |
| Some nodes share a colour or size | Check the percentile limits, ties and missing values. Hover for the raw values. Use the reset beside the thresholds to restore both ranges. |
| A preset is rejected | Load the matching network first. Check its dimensions, field names and pinned IDs. Preserve leading zeros in IDs when reading data in R. |
| A calculation takes too long | Use **Cancel calculation**, select fewer measures and export those first. Local efficiency and subgraph centrality can be expensive. Reducing visible edges does not reduce the size of the graph being analysed. |
| The browser shows the print dialog | Some characters require browser fonts. Choose **Save as PDF**. If requested, the R script downloads separately. |

## Maintaining the standalone files

Edit the plotting functions in [R/ezNetPlot.R](R/ezNetPlot.R) and the viewer in [website/index.html](website/index.html). The viewer contains a copy of the R plotting code. The R file contains a compressed copy of the viewer without the demo data. The [sync script](website/sync.py) updates both from their editable sections. Avoid editing the embedded copies directly.

From the repository root, run the relevant checks. Python 3 uses only the standard library. The R check needs ggplot2 and jsonlite. The optional browser check needs Node.js, Playwright and Chrome. These development tools are unnecessary for opening the viewer.

```sh
python3 website/sync.py
python3 website/sync.py --check
Rscript --vanilla R/check.R
node website/check.cjs
```

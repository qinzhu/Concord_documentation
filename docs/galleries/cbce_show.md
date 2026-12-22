---
template: atlas.html
atlas: cbce
hide:
  - toc
---

# Embryogenesis atlas

Explore 404,089 cells from *C. elegans* and *C. briggsae*. Drag to rotate. Tap a cell to see its annotations, then use **+** to zoom in.

<div class="cc-chart" data-atlas="cbce">
<a class="cc-fallback" href="../cbce/cbce_hcl_embryotime.png"><img src="../cbce/cbce_hcl_embryotime.png" alt="HCL embedding colored by embryo time, with blue central regions and branching green to orange arms"></a>
</div>

<a href="../../downloads/concord-cbce.html" download>Download this atlas for offline use</a> · Open the HTML file in a browser to interact with it.

## Reading the map

Each point is a cell. **Embryo time** uses the original `embryo.time` annotations and blue–green–red palette. Gray marks missing times. **Species**, **Cell class** and **Cell type or lineage** recolor the same cells within each embedding. To highlight a lineage, type a few letters in **Find a label**, then choose a match.

The **Notebook** camera shows the HCL embedding at 20° azimuth and 0° elevation. **Gallery** uses 290° and 75° for HCL. The kNN gallery already uses the notebook angle.

## Choose a renderer

The map opens with 48,000 cells and loads the rest of the selected embedding in the background. The count under the map updates when all 404,089 cells are ready.

- **Canvas** is the default. It shows all cells when still and uses the 48,000-cell preview while rotating. The preview includes all 605 cell type and lineage labels and the outer boundary of the map. Use the full data for proportions.
- **WebGL2** keeps all 404,089 cells on screen during rotation once loaded. Choose it from **Renderer** to try graphics acceleration on a desktop. If WebGL2 is unavailable or the graphics connection drops, the map switches back to Canvas.

With data saving enabled, choose **Load all cells** or select WebGL2 to fetch the extra detail. If a browser cannot decompress the data, the preview stays interactive. Tap another point while zoomed to center it, or reset to see the whole atlas.

The two embeddings have independent coordinates. Their axes do not measure developmental time.

The atlas combines [Large et al. (2025)](https://doi.org/10.1126/science.adu8249) with our collection of early *C. elegans* embryos. The [single-species tutorial](../notebooks/tutorial_celegans.ipynb) demonstrates batch integration on a separate dataset. [Explore mouse intestine development](huycke_show.md).

## Original figures

Open a static image on any device or download a full Plotly file for a WebGL-capable browser. Each interactive file is about 11–15 MB.

| Color | HCL | kNN |
| --- | --- | --- |
| Embryo time | <a href="../cbce/cbce_hcl_embryotime.png">Image</a> · <a href="../cbce/cbce_hcl_embryotime.html" download>Plotly</a> | <a href="../cbce/cbce_knn_embryotime.png">Image</a> · <a href="../cbce/cbce_knn_embryotime.html" download>Plotly</a> |
| Cell class | <a href="../cbce/cbce_hcl_broad.png">Image</a> · <a href="../cbce/cbce_hcl_broad.html" download>Plotly</a> | <a href="../cbce/cbce_knn_broad.png">Image</a> · <a href="../cbce/cbce_knn_broad.html" download>Plotly</a> |
| Species | <a href="../cbce/cbce_hcl_species.png">Image</a> · <a href="../cbce/cbce_hcl_species.html" download>Plotly</a> | <a href="../cbce/cbce_knn_species.png">Image</a> · <a href="../cbce/cbce_knn_species.html" download>Plotly</a> |
| Cell type or lineage | <a href="../cbce/cbce_hcl_ct_or_lin.png">Image</a> · <a href="../cbce/cbce_hcl_ct_or_lin.html" download>Plotly</a> | <a href="../cbce/cbce_knn_ct_or_lin.png">Image</a> · <a href="../cbce/cbce_knn_ct_or_lin.html" download>Plotly</a> |

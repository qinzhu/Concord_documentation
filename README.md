# CONCORD documentation

The [public site](https://qinzhu.github.io/Concord_documentation/) describes the deployed version. CONCORD now supports R and Seurat 5 through the [RunCONCORD() preview](https://qinzhu.github.io/Concord_documentation/seurat/). See [Run with AI](https://qinzhu.github.io/Concord_documentation/assistant/) for example prompts and parameter guidance. The editable pages are in `docs/`. The API pages read signatures and docstrings from the adjacent [CONCORD checkout](https://github.com/Gartner-Lab/Concord) at `../Concord/src`.

## Build and check a preview

Use a Python 3.12 environment with the documentation tools installed. From the root of this repository, build in a temporary directory to keep the tracked site separate.

```sh
python -m pip install 'mkdocs>=1.6,<2' 'mkdocs-material[imaging]' mkdocs-jupyter 'mkdocstrings[python]' nbconvert
preview=$(mktemp -d)
python -m mkdocs build --site-dir "$preview"
python check_docs.py "$preview"
python -m http.server 8000 --bind 127.0.0.1 --directory "$preview"
```

Open [the local preview](http://127.0.0.1:8000/) and stop the server with Ctrl+C when finished. The social card plugin can fetch fonts and requires system imaging libraries. For a local build without it, disable `social` in a temporary copy of the configuration next to `mkdocs.yml`.

`check_docs.py` compares the constructor table against the neighboring Python source. It also checks local page links, fragments, API directives and notebook downloads. The check expects the default directory-style URLs.

## Maintain R and AI downloads

Edit the R example in `../Concord/integrations/seurat/` and the skill in `../Concord/.agents/skills/concord/`. Run `python build_downloads.py` to refresh the Seurat and CONCORD ZIPs, both legacy skill URLs, the standalone R script, the plain-text parameter guide and the JSON constructor reference. Commit the refreshed files under `docs/downloads/`. The checks compare the downloads against these sources. Keep the sibling checkout at the revision matching the site.

Test the extracted skill with `python ../Concord/tests/check_dataset_skill.py /path/to/concord/scripts` using the target package version.

Before deployment, extract the Seurat ZIP into an empty directory, set `CONCORD_PYTHON` and run `Rscript --vanilla validate.R` for the offline smoke test. Run the full example from the same folder with the public Scanpy files available. Verify matching cell and gene order, the two 2,638 × 100 embeddings, 15 epochs and both neighborhood metrics. Recreate the five panels below and copy them to `docs/images/`.

```r
source("example.R")
for (k in c("original_plot", "before_batch", "after_batch", "before_type", "after_type")) {
    ggplot2::ggsave(paste0("pbmc3k-", k, ".png"), plot = get(k), width = 5.2,
                    height = if (grepl("batch", k)) 4.4 else 5.32, dpi = 180, bg = "white")
}
```

After rerunning the Python notebook, copy `pbmc_example/simulated_batches.png` to `docs/images/pbmc3k-python-batches.png` for the full-size link. The simulation in `integrations/seurat/prepare_pbmc3k.py` must match the function in `pbmc_tutorial.ipynb`. The Seurat ZIP and CONCORD skill contain the same example files.

## Maintain the tutorials

MkDocs renders saved outputs. It never trains models as part of the build. To update outputs, install PyTorch and the adjacent package in the notebook kernel, restart the kernel, and run the example in order. Start with PBMC3k. Check for local paths and stale checkpoint names before saving notebooks.

- The source download link and fallback figure descriptions come from `notebook_pages.py`. Write a short description in each PNG output's `metadata["image/png"]["alt"]`. Some nbconvert versions warn about missing descriptions before the hook restores them in the final HTML.
- Embed the Plotly library once before the first interactive figure in each notebook. Keep the chart definitions with their output cells. Avoid loading a second, incompatible library from a CDN.
- If a dataset is unavailable, identify historical figures clearly. Keep raw counts separate from log-normalized expression, and record which data were used to rank genes.
- When changing a constructor keyword, update `docs/api/configuration.md`, the corresponding docstring and affected tutorials together. Use `python check_docs.py` on a fresh build to check for drift.

## Maintain the gallery

Run `python build_gallery.py` with NumPy and SciPy after replacing any of the 13 Plotly HTML exports. Use `python build_gallery.py --check` to compare the generated assets. The script matches XYZ triples before sampling because Plotly orders cells by category. It rejects ambiguous or unmatched coordinates. The preview reserves a representative of each category, fills the remaining places from a seeded permutation and rounds centered positions to the nearest 0.0005 UMAP units. It preserves the exported palettes and fractional embryo times. The original PNG and Plotly files remain available.

The worm atlas keeps 48,000 cells for rotation, including the convex hull vertices so the frame stays fixed. The selected embedding adds the remaining 356,089 rows from its gzip-compressed detail file. Keep both preview and detail scripts together when publishing. `docs/javascripts/worm-density.js` decodes the coordinates and labels, then draws into a reusable pixel buffer. Browsers without `DecompressionStream` retain the preview. The mouse intestine preview still uses 32,000 cells.

`docs/javascripts/atlas.js` defaults to Canvas 2D. The worm gallery and its offline download offer a WebGL2 renderer in `worm-webgl.js`. It uploads the selected embedding once and updates the camera on rotation. Check a full rotation in each mode, including Canvas fallback on context loss.

`gallery_downloads.py` bundles each interactive atlas and a static fallback as a self-contained download during the build. `notebook_pages.py` routes saved 3D scatter figures to the same viewer on small screens, touch devices or browsers without WebGL. These notebook views use all saved points. Check the gallery and all nine 3D tutorial outputs with WebGL disabled after changing the viewer or the Plotly export format.

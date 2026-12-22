---
description: Run CONCORD on a Seurat 5 object in R, check barcode order and color one PBMC UMAP by batch and cell type.
---

# Run CONCORD in R with Seurat

Add a `concord` reduction to a Seurat object with one call to `RunCONCORD()`. Keep your assays, metadata and existing reductions, then use Seurat for neighbors, clustering and UMAP.

[Download the R example](downloads/CONCORD-Seurat.zip){ .md-button .md-button--primary }
[Get RunCONCORD.R only](downloads/RunCONCORD.R){ .md-button download }

**R interface preview · Seurat 5 · CPU**

The R script runs [CONCORD 1.1.0](https://pypi.org/project/concord-sc/1.1.0/) or the [v1.1.1 preview](release.md#v111) in a separate local Python process. The ZIP includes the script, a runnable example, reference labels and checks. You can stay in R after setup. No manual AnnData export, `reticulate` or `rpy2` is required.

## Set up once { #setup }

Unzip the example. Open the folder containing `RunCONCORD.R` and `example.R` as your working directory in **both R and the terminal**. If you already have Seurat 5, Matrix and jsonlite, skip this R command.

```r
install.packages(c("Seurat", "Matrix", "jsonlite"))
```

=== "macOS / Linux"

    In a terminal with Python 3.12 available, create a dedicated environment.

    ```sh
    python3.12 -m venv .venv
    .venv/bin/python -m pip install torch==2.5.1 concord-sc==1.1.0
    .venv/bin/python -m pip check
    ```

    In R, point to that environment at the start of each session.

    ```r
    options(concord.python = file.path(getwd(), ".venv/bin/python"))
    ```

=== "Windows"

    In PowerShell with Python 3.12 available, create a dedicated environment.

    ```powershell
    py -3.12 -m venv .venv
    .\.venv\Scripts\python.exe -m pip install torch==2.5.1 concord-sc==1.1.0
    .\.venv\Scripts\python.exe -m pip check
    ```

    In R, point to that environment at the start of each session.

    ```r
    options(concord.python = file.path(getwd(), ".venv/Scripts/python.exe"))
    ```

=== "Existing env"

    Select the interpreter that has PyTorch and `concord-sc==1.1.0` installed. Replace the example path with your own. For a virtual environment, point directly to its Python executable.

    ```r
    options(concord.python = "/path/to/environment/bin/python")
    ```

    You can also set `CONCORD_PYTHON` before starting R. An explicit `python =` argument overrides the R option, which overrides the environment variable.

**Quick run** · For the whole example, run `source("example.R")` in R. To follow it step by step, use the sections below instead.

## Fit 80 PBMCs { #fit }

Seurat's [`pbmc_small`](https://satijalab.github.io/seurat-object/reference/pbmc_small.html) contains 80 cells from a single 10x PBMC3k sample. Its RNA assay already has normalized expression and 20 variable genes.

**Is `groups` the batch?** Yes, for this demonstration. Passing `batch = "groups"` makes CONCORD sample by `g1` and `g2`. These are example groups in one sample. They have no documented technical batch meaning. With your own data, choose a verified technical batch column or omit `batch` to pool cells.

```r
library(Seurat)
source("RunCONCORD.R")
data("pbmc_small", package = "SeuratObject")
table(pbmc_small$groups)   # g1 = 44, g2 = 36

pbmc <- RunCONCORD(
    pbmc_small, batch = "groups",
    n.epochs = 5, latent.dim = 16, batch.size = 32, seed = 0
)
```

`batch.size` sets the target number of cells in a training minibatch. We use small values for a quick demonstration. The standard fit uses 15 epochs, 100 dimensions and a target batch size of 256.

```r
z <- Embeddings(pbmc, "concord")
dim(z)  # 80 16
stopifnot(identical(rownames(z), colnames(pbmc_small)),
          identical(pbmc[[]], pbmc_small[[]]),
          all(is.finite(z)))
```

Each row is one cell, in its original order. The 16 columns are learned coordinates. Pass all 16 to Seurat.

## One UMAP, two views { #plot }

**Example batch** shows the groups supplied to CONCORD. **PBMC3k cell type** shows reference annotations added after fitting. Both panels use exactly the same coordinates. All eight cell types occur in both groups.

<div class="cc-seurat-pair">
<a href="../images/seurat-pbmc.png"><img src="../images/seurat-pbmc.png" width="1040" height="880" alt="UMAP of 80 cells with example groups g1 and g2 occurring together in several neighborhoods"></a>
<a href="../images/seurat-pbmc-types.png"><img src="../images/seurat-pbmc-types.png" width="1040" height="1064" alt="Same UMAP by eight PBMC3k cell types. Megakaryocytes form a group at the upper left. CD4 T, CD8 T and NK cells share neighborhoods on the left."></a>
</div>

Select a panel to enlarge it. For example, the small island near the upper left contains both `g1` and `g2`. In the second panel these cells share the megakaryocyte annotation. The example demonstrates how to read the plots. Assessing batch correction requires genuine technical batches.

### Compute the layout once

Use distinct graph and UMAP names so you can compare with previous results. Both [FindNeighbors](https://satijalab.org/seurat/reference/findneighbors) and [RunUMAP](https://satijalab.org/seurat/reference/runumap) take the new reduction directly.

```r
dims <- seq_len(ncol(z))
pbmc <- FindNeighbors(
    pbmc, reduction = "concord", dims = dims,
    graph.name = c("concord_nn", "concord_snn"), verbose = FALSE
)
pbmc <- RunUMAP(
    pbmc, reduction = "concord", dims = dims, n.neighbors = 15,
    reduction.name = "concord.umap", reduction.key = "cUMAP_",
    seed.use = 0, verbose = FALSE
)
```

### Match cell types by barcode { #cell-types }

`pbmc_small` includes cluster IDs but no cell-type names. We matched its barcodes to the `louvain` labels in `scanpy.datasets.pbmc3k_processed()`, the same [PBMC3k reference](notebooks/pbmc_tutorial.ipynb) used in the Python example. All 80 barcodes and the counts for all 230 shared genes matched the raw data. These cluster annotations come from expression and provide a visual reference only.

The example ZIP includes `pbmc_small_cell_types.csv`. Read it from the extracted folder. Match by barcode and add the labels to a plotting copy so that `pbmc` keeps its original metadata.

```r
labels <- read.csv("pbmc_small_cell_types.csv", row.names = "barcode",
                   stringsAsFactors = FALSE)
stopifnot(setequal(rownames(labels), colnames(pbmc)),
          !anyNA(labels$cell_type), all(nzchar(labels$cell_type)))
annotated <- pbmc
annotated$cell_type <- labels[colnames(pbmc), "cell_type"]
table(annotated$cell_type, annotated$groups)

by_batch <- DimPlot(annotated, reduction = "concord.umap", group.by = "groups")
by_type <- DimPlot(annotated, reduction = "concord.umap", group.by = "cell_type")
patchwork::wrap_plots(by_batch, by_type, ncol = 2)
```

The downloadable `example.R` sets the colors, titles and legend layout shown above. Print `pbmc_plot` or `cell_type_plot` for a larger view in R. Use the bundled lookup table only with `pbmc_small`. Barcodes can repeat across experiments.

For optional clustering, use `pbmc <- FindClusters(pbmc, graph.name = "concord_snn")`. This updates active cluster identities. To keep the current object, assign the clustered result to a new variable.

## Use your own Seurat object { #your-data }

Start with an object called `obj`. If you already normalized the RNA assay and selected features, skip those steps. For one dataset, omit `batch`. For several experiments, choose a column that records the technical batches you intend to model. Check its labels before training.

```r
# Only for RNA counts that still need preprocessing
obj <- NormalizeData(obj, assay = "RNA")
obj <- FindVariableFeatures(obj, assay = "RNA", nfeatures = 2000)

# Replace "library_id" with your actual metadata column
table(obj[[]][["library_id"]], useNA = "ifany")
obj <- RunCONCORD(obj, assay = "RNA", batch = "library_id")

z <- Embeddings(obj, "concord")
stopifnot(identical(rownames(z), colnames(obj)), all(is.finite(z)))
obj[["concord"]]@misc$training
```

If your object already has annotations, use your own column names in `group.by`. Create the layout from your fitted reduction and color it twice without refitting.

```r
obj <- RunUMAP(obj, reduction = "concord", dims = seq_len(ncol(z)),
               reduction.name = "concord.umap", reduction.key = "cUMAP_")
DimPlot(obj, reduction = "concord.umap", group.by = "library_id")
DimPlot(obj, reduction = "concord.umap", group.by = "cell_type")
```

- **Features.** By default the script uses `VariableFeatures(obj[["RNA"]])`. Supply `features = genes` to use an ordered character vector. The script uses normalized values as given. It does no further gene ranking or normalization.
- **Split layers.** Seurat 5 `data` or `data.*` layers can stay split. Every requested gene must exist in each layer and every cell must occur exactly once. See [Seurat's layer guide](https://satijalab.org/seurat/articles/essential_commands.html).
- **Small groups.** The wrapper checks for at least four cells per group because the default sampler discards smaller minibatches. Investigate missing or rare labels. Use `batch = NULL` only when pooled training makes sense. The Python fallback for [batch-aware gene selection](api/utils.md#selecting-features) is a separate operation.
- **Second fit.** Set both `reduction.name = "concord2"` and `reduction.key = "CCD2_"`. Use the new name when retrieving coordinates.
- **Storage.** Save the Seurat object with `saveRDS()`. The reduction includes the feature order, settings, version and accepted minibatch counts in `@misc`. For a reusable model checkpoint or projection, use the [Python projection workflow](notebooks/fit_and_project.ipynb).

## Check the setup { #checks }

If R cannot find the script, inspect `getwd()` and `file.exists("RunCONCORD.R")`. If Python fails, check the selected executable and its packages in the same R session.

```r
py <- getOption("concord.python", Sys.getenv("CONCORD_PYTHON", "python"))
system2(py, c("-I", "-c", shQuote(
    "import concord, torch; print(concord.__version__, torch.__version__)"
)))
```

**Memory and privacy.** In-memory sparse `dgCMatrix` input stays sparse during transfer. Dense numeric matrices also work. R and Python need memory for the selected data. The script uses a private temporary folder for selected values, identifiers, optional batch labels, settings and results. It cleans up on return or handled errors. For data that exceed RAM, see the [Python loader options](quickstart.md#choosing-a-loader). This R preview does not stream disk-backed layers.

**Reproduce the comparison.** Run `source("validate.R")` in a fresh R session after setting the Python path. On macOS with R 4.4.2, Seurat 5.3.0, Python 3.12.2 and CPU PyTorch 2.5.1, all 1,280 coordinates matched a direct Python fit on the same 80 cells. Other platforms and dependency versions can yield small numerical differences.

Need an AnnData file with annotations and existing reductions? See [Exchange data with Seurat](notebooks/seurat_anndata_conv.ipynb).

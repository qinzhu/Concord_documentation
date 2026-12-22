---
description: Run CONCORD on a Seurat 5 object in R, check barcode order and plot a PBMC embedding with Seurat.
---

# Run CONCORD in R with Seurat

Add a `concord` reduction to a Seurat object with one call to `RunCONCORD()`. Keep your assays, metadata and existing reductions, then use Seurat for neighbors, clustering and UMAP.

[Download the R example](downloads/CONCORD-Seurat.zip){ .md-button .md-button--primary }
[Get RunCONCORD.R only](downloads/RunCONCORD.R){ .md-button download }

**R interface preview · Seurat 5 · CPU**

The R script runs [CONCORD 1.1.0](https://pypi.org/project/concord-sc/1.1.0/) or the [v1.1.1 preview](release.md#v111) in a separate local Python process. The ZIP includes the script, a runnable example and checks. You can stay in R after setup. No manual AnnData export, `reticulate` or `rpy2` is required.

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

Seurat includes a small peripheral blood mononuclear cell dataset. Its RNA assay already has normalized expression and 20 variable genes. Check the two example groups before fitting.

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

Here `batch` names the metadata column used for sampling. `batch.size` sets the target number of cells in a training minibatch. We use small values for a quick demonstration. The standard fit uses 15 epochs, 100 dimensions and a target batch size of 256.

```r
z <- Embeddings(pbmc, "concord")
dim(z)  # 80 16
stopifnot(identical(rownames(z), colnames(pbmc_small)),
          identical(pbmc[[]], pbmc_small[[]]),
          all(is.finite(z)))
```

Each row is one cell, in its original order. The 16 columns are learned coordinates. Pass all 16 to Seurat.

## Build neighbors and plot a UMAP { #plot }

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
DimPlot(pbmc, reduction = "concord.umap", group.by = "groups",
        cols = c("#444ACB", "#008779"), pt.size = 3)
```

<figure markdown>
![Seurat UMAP of 80 PBMCs colored by the two example groups, with both colors appearing in several neighborhoods](images/seurat-pbmc.png){ width="600" }
<figcaption>Output from the bundled R example. The colors illustrate how to pass metadata through the workflow. This small example checks the software and cannot establish batch correction quality.</figcaption>
</figure>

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

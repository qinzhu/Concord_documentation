---
description: Fit PBMC3k in Seurat 5, then integrate two simulated batches. Compare UMAPs and check mixing within cell types.
---

# Run CONCORD in R with Seurat

Fit **2,638 PBMCs** from one sample, then see what changes when a technical effect separates the same cells into two batches. Both runs use 2,000 genes and 15 epochs. Follow along in R, try [optional preprocessing with scFAST](#scfast) or open the [matching Python notebook](notebooks/pbmc_tutorial.ipynb).

[Download the R example](downloads/CONCORD-Seurat.zip){ .md-button .md-button--primary }
[Get RunCONCORD.R only](downloads/RunCONCORD.R){ .md-button download }

**R interface · Seurat 5 · CPU**

The R script runs [CONCORD 1.1.1](https://pypi.org/project/concord-sc/1.1.1/) in a separate local Python process. It also works with 1.1.0. The ZIP includes the R function, PBMC3k tutorial and an offline check. You can stay in R after setup. No manual AnnData export, `reticulate` or `rpy2` is required.

## Set up once { #setup }

Unzip the example. Open the folder containing `RunCONCORD.R` and `example.R` as your working directory in **both R and the terminal**. If you already have Seurat 5, Matrix and jsonlite, skip this R command.

```r
install.packages(c("Seurat", "Matrix", "jsonlite"))
```

=== "macOS / Linux"

    In a terminal with Python 3.12 available, create a dedicated environment.

    ```sh
    python3.12 -m venv .venv
    .venv/bin/python -m pip install torch==2.5.1 concord-sc==1.1.1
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
    .\.venv\Scripts\python.exe -m pip install torch==2.5.1 concord-sc==1.1.1
    .\.venv\Scripts\python.exe -m pip check
    ```

    In R, point to that environment at the start of each session.

    ```r
    options(concord.python = file.path(getwd(), ".venv/Scripts/python.exe"))
    ```

=== "Existing env"

    Select the interpreter that has PyTorch and `concord-sc==1.1.1` installed. Replace the example path with your own. For a virtual environment, point directly to its Python executable.

    ```r
    options(concord.python = "/path/to/environment/bin/python")
    ```

    You can also set `CONCORD_PYTHON` before starting R. An explicit `python =` argument overrides the R option, which overrides the environment variable.

**Quick run** · Use `source("example.R")` to run both fits and display the plots and neighborhood scores. The first run downloads two public Scanpy datasets. For no download, use the [80-cell setup check](#checks). To work through the two fits yourself, run the code below instead.

## Run 1 · One sample { #fit }

Start with [10x Genomics PBMC3k](https://www.10xgenomics.com/datasets/3-k-pbm-cs-from-a-healthy-donor-1-standard-1-1-0). `LoadPBMC3k()` reads the original counts and matches 2,638 barcodes to eight reference annotations from the [Scanpy example](https://scanpy.scverse.org/en/stable/tutorials/basics/clustering-2017.html). The labels come from expression-based clusters and are used only for plots and checks.

```r
library(Seurat)
source("RunCONCORD.R")
source("pbmc3k.R")
inputs <- LoadPBMC3k()

pbmc <- RunCONCORD(inputs$original, n.epochs = 15, seed = 0)
z <- Embeddings(pbmc, "concord")
dim(z)  # 2638 100
stopifnot(identical(rownames(z), colnames(inputs$original)),
          identical(pbmc[[]], inputs$original[[]]), all(is.finite(z)))
```

Leave `batch` unset because these cells come from a single sample. `RunCONCORD()` adds a reduction named `concord` to the object. Use all 100 coordinates for UMAP.

```r
pbmc <- PBMCLayout(pbmc, "concord", "concord.umap", "cUMAP_")
original_plot <- PBMCPlot(pbmc, "concord.umap", "cell_type", "Original PBMC3k")
print(original_plot)
```

<figure markdown>
![Original PBMC3k UMAP by eight reference cell types. B cells, monocytes and T cells occupy different regions. CD4 and CD8 T cells meet along an edge.](images/pbmc3k-original_plot.png){ width="470" }
<figcaption>Each point represents one cell. The T-cell populations overlap along part of their boundary.</figcaption>
</figure>

**How the example prepares the data.** The ZIP includes `prepare_pbmc3k.py` to load Scanpy's counts and rank 2,000 genes with Seurat v3 on raw counts for each run. The R helper creates the Seurat objects and uses `NormalizeData()` to normalize each cell over all genes to 10,000 and apply log1p. `PBMCLayout()` runs Seurat's `RunUMAP()` with cosine distance, 30 neighbors and seed 0. Only the [RunCONCORD.R script](downloads/RunCONCORD.R) is needed for [your own object](#your-data).

## Run 2 · Integrate simulated batches { #batches }

The original experiment has one sample. Randomly assigning two labels would give the sampler two groups without creating a technical difference. Instead we also change the counts.

1. Split the original cells at random into A and B, with **1,319 distinct cells per group**. Each cell occurs once.
2. Select genes at random with probability 0.33. In B only, retain each count for these genes with probability 0.30. A is unchanged.
3. Rank genes within the simulated batches on these altered counts. This uses `batch_key="sim_batch"` for selection. In R, `batch = "sim_batch"` separately tells CONCORD which groups to sample during training.

The [Python notebook](notebooks/pbmc_tutorial.ipynb) shows the exact simulation with seed 42. It never uses the annotations to assign batches. For real experiments, skip the simulation and check your technical labels.

```r
sim <- inputs$simulated
table(sim$cell_type, sim$sim_batch)
```

### See the effect before integration

Start with 30 principal components of the normalized, centered expression values. We keep the same cells and selected genes for PCA and CONCORD. This baseline requires no extra CONCORD fit.

```r
sim <- ScaleData(sim, features = VariableFeatures(sim), do.scale = FALSE, verbose = FALSE)
sim <- RunPCA(sim, features = VariableFeatures(sim), npcs = 30, seed.use = 0, verbose = FALSE)
sim <- PBMCLayout(sim, "pca", "pca.umap", "pUMAP_")
```

### Supply the batch column

```r
sim <- RunCONCORD(sim, batch = "sim_batch", n.epochs = 15, seed = 0)
sim <- PBMCLayout(sim, "concord", "concord.umap", "cUMAP_")
dim(Embeddings(sim, "concord"))  # 2638 100
```

Only the technical batch goes into the sampler. `cell_type` is reserved for checking the result. The separate `batch.size` argument controls the target training minibatch size and defaults to 256. CONCORD stores the embedding alongside the original expression values.

## Compare batch and cell type { #plot }

Read across each row from PCA to CONCORD. In the first row, A and B occupy different parts of several PCA neighborhoods. After integration, the two colors mix more. Each column uses one UMAP for both coloring schemes. The two columns were laid out separately, so compare neighborhoods within them.

<div class="cc-seurat-pair">
<a href="../images/pbmc3k-before_batch.png"><img src="../images/pbmc3k-before_batch.png" width="936" height="792" alt="PCA colored by artificial batch. Several populations split into orange and blue regions."></a>
<a href="../images/pbmc3k-after_batch.png"><img src="../images/pbmc3k-after_batch.png" width="936" height="792" alt="CONCORD colored by artificial batch. Blue and orange cells mix in the major populations."></a>
<a href="../images/pbmc3k-before_type.png"><img src="../images/pbmc3k-before_type.png" width="936" height="957" alt="PCA colored by eight reference populations. Some batch-separated regions share a cell type."></a>
<a href="../images/pbmc3k-after_type.png"><img src="../images/pbmc3k-after_type.png" width="936" height="957" alt="CONCORD colored by eight reference populations. B cells and monocytes form distinct regions, while some T-cell labels overlap."></a>
</div>

### Recolor the same cells { #cell-types }

```r
before_batch <- PBMCPlot(sim, "pca.umap", "sim_batch", "PCA by batch")
after_batch <- PBMCPlot(sim, "concord.umap", "sim_batch", "CONCORD by batch")
before_type <- PBMCPlot(sim, "pca.umap", "cell_type", "PCA by cell type")
after_type <- PBMCPlot(sim, "concord.umap", "cell_type", "CONCORD by cell type")
comparison <- patchwork::wrap_plots(before_batch, after_batch, before_type, after_type, ncol = 2)
print(comparison)
```

### Check the underlying coordinates

The helper finds each cell's 30 nearest neighbors by cosine distance in PCA or CONCORD space, excluding the cell itself. First ask how often two neighbors share a reference label. Then, among same-type pairs only, ask how often they share a batch. With this random split, a well-mixed result should be near 50%. Real batches can have different proportions within each cell type.

```r
scores <- rbind(original_concord = PBMCNeighbors(pbmc, "concord"),
                simulated_pca = PBMCNeighbors(sim, "pca"),
                simulated_concord = PBMCNeighbors(sim, "concord"))
print(round(100 * scores, 2))
```

| Representation | Same cell type | Same batch within cell type |
| --- | ---: | ---: |
| Original sample · CONCORD | 90.0% | — |
| Simulated batches · PCA | 89.8% | 89.1% |
| Simulated batches · CONCORD | 88.0% | 55.9% |

In this CPU run the batches mixed more, while agreement with the reference labels fell by about 1.8 percentage points relative to PCA. Inspect rare populations separately because the overall scores favor abundant cell types. Both the representation and the use of batch information change between PCA and CONCORD. To isolate the batch argument, compare otherwise identical CONCORD fits on the same simulated matrix. This example demonstrates one artificial effect. It cannot predict performance on real batches.

## Optional preprocessing with scFAST { #scfast }

[scFAST](https://gartner-lab.github.io/scFAST/) can select variable genes and normalize sparse counts in R. The default examples above work without it. To try it, install the [R package](https://github.com/Gartner-Lab/scFAST/tree/v0.3.1/r) once. Building from source requires a C++17 compiler.

```r
install.packages("remotes")  # if needed
remotes::install_github("Gartner-Lab/scFAST", ref = "v0.3.1", subdir = "r")
```

### Try it on PBMC3k

Start after [`inputs <- LoadPBMC3k()`](#fit). These objects already have normalized RNA data. Use raw counts to recalculate the 2,000 genes and pass them to `RunCONCORD()` with `features`. The helper below expects one RNA counts layer with genes in rows.

```r
scfast_genes <- function(obj, batch = NULL) {
    x <- LayerData(obj, assay = "RNA", layer = "counts")
    candidates <- x[Matrix::rowSums(x > 0) >= 10, , drop = FALSE]
    hv <- scFAST::hvg(candidates, method = "seurat_v3", n_top = 2000,
                      batch = batch, threads = 4)
    rownames(candidates)[hv$selected]
}

one <- inputs$original
one_fit <- RunCONCORD(one, features = scfast_genes(one),
                      n.epochs = 15, seed = 0)

two <- inputs$simulated
genes <- scfast_genes(two, batch = two$sim_batch)
two_fit <- RunCONCORD(two, features = genes, batch = "sim_batch",
                      n.epochs = 15, seed = 0)
dim(Embeddings(two_fit, "concord"))  # 2638 100
```

For the second run, scFAST takes a **vector of batch labels** for ranking. `RunCONCORD()` takes the **column name** for sampling. A few selected genes can differ from the default example, so the plots and neighbor scores may change.

### Start from your own raw counts

For a single sample with one RNA counts layer and no normalized data, use the helper above and run the following in place of `NormalizeData()` and `FindVariableFeatures()`. Only the ranking step filters genes. `scFAST::normalize()` uses the full count matrix and already applies `log1p`.

```r
x <- LayerData(obj, assay = "RNA", layer = "counts")
genes <- scfast_genes(obj)
LayerData(obj, assay = "RNA", layer = "data") <-
    scFAST::normalize(x, target_sum = 10000, threads = 4)
obj <- RunCONCORD(obj, features = genes, n.epochs = 15, seed = 0)
```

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

For an offline setup check, run `source("smoke_test.R")` in a fresh session. This uses Seurat’s 80-cell `pbmc_small` and 20 variable genes. Its `groups` column illustrates the argument with no documented technical batch effect. Use the full PBMC3k runs above to study integration.

If R cannot find the script, inspect `getwd()` and `file.exists("RunCONCORD.R")`. If Python fails, check the selected executable and its packages in the same R session.

```r
py <- getOption("concord.python", Sys.getenv("CONCORD_PYTHON", "python"))
system2(py, c("-I", "-c", shQuote(
    "import concord, torch; print(concord.__version__, torch.__version__)"
)))
```

**Memory and privacy.** In-memory sparse `dgCMatrix` input stays sparse during transfer. Dense numeric matrices also work. R and Python need memory for the selected data. The script uses a private temporary folder for selected values, identifiers, optional batch labels, settings and results. It cleans up on return or handled errors. For data that exceed RAM, see the [Python loader options](quickstart.md#choosing-a-loader). The R interface does not stream disk-backed layers.

**Check the offline example against Python.** Run `source("validate.R")` in a fresh R session after setting the Python path. On macOS with R 4.4.2, Seurat 5.3.0, Python 3.12.2 and CPU PyTorch 2.5.1, all 1,280 coordinates matched a direct Python fit on the same 80 cells. Other platforms and dependency versions can yield small numerical differences.

Need an AnnData file with annotations and existing reductions? See [Exchange data with Seurat](notebooks/seurat_anndata_conv.ipynb).

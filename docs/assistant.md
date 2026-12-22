---
description: Copy a CONCORD prompt, download the quickstart skill and choose parameters for AnnData and Seurat.
---

# Run CONCORD with AI

Try CONCORD on example cells or process your own AnnData file with a coding assistant. Both skills run the Python package locally. CONCORD itself requires no AI service or API key.

[Quickstart skill](downloads/concord-quickstart.zip){ .md-button .md-button--primary }
[Dataset skill](downloads/concord-process-dataset.zip){ .md-button }

Choose [Quickstart](#skill) for installation, a synthetic example or Seurat. Choose [Process a dataset](#dataset) for an existing `.h5ad` file. Both work with [CONCORD 1.1.0](quickstart.md) and the [v1.1.1 preview](release.md#v111). See the [API guide for assistants](downloads/concord-api.txt).

## Copy an example prompt { #prompts }

Choose a task and copy the prompt into your assistant. The third option asks for a plan without running a fit.

<div class="cc-prompts" markdown>

=== "Python"

    ```text
    Install Gartner Lab’s CONCORD 1.1.0 (concord-sc) in a fresh Python 3.12 environment with CPU PyTorch. Use the supplied checkout or wheel, or the exact PyPI version if available. Verify the installed version. Run python -m concord.demo in a fresh folder using only generated data. Show me embedding.png, confirm the 576 × 100 embedding and checkpoint reload, and tell me where the results are saved. If 1.1.0 is unavailable, ask me for the checkout or wheel.
    ```

    [Download this prompt](downloads/concord-prompt.txt) · [Run the commands yourself](quickstart.md)

=== "R / Seurat"

    ```text
    Run the CONCORD Seurat 5 example locally using only Seurat's built-in pbmc_small object. Use the tutorial and example ZIP at https://qinzhu.github.io/Concord_documentation/seurat/ and a Python 3.12 environment with CPU PyTorch and concord-sc==1.1.0. Set CONCORD_PYTHON to that environment's interpreter and run example.R in the extracted folder. Verify 80 cells by 16 dimensions in the original barcode order and unchanged metadata. Show the Seurat UMAP, report versions and explain what batch = "groups" does.
    ```

    [Read the R tutorial](seurat.md) · [Download the example ZIP](downloads/CONCORD-Seurat.zip)

=== "Settings"

    ```text
    Help me plan a CONCORD 1.1.0 analysis without starting training. Read https://qinzhu.github.io/Concord_documentation/downloads/concord-api.txt. Ask for any missing details about data format, cell and gene counts, normalization, batch sizes, available RAM and the analysis goal. Explain feature selection and sampling separately. Estimate dense input memory and propose a minimal Python or R call, quality checks and any assumptions. Use a summary of my data only.
    ```

    [See the parameter guide](#parameters) · [Get constructor defaults as JSON](downloads/concord-parameters.json)

</div>

## Install the quickstart skill { #skill }

**CONCORD Quickstart** bundles setup instructions, Python and R checks, and a concise reference for choosing parameters. The installation prompts use the published version.

1. [Download the skill ZIP](downloads/concord-quickstart.zip) and unzip it.
2. For Codex, put the `concord-quickstart` folder in your project's `.agents/skills/` directory. If the checkout already contains the updated skill, use that copy. Other assistants can read `SKILL.md` and `references/api.md` directly.
3. Start a session in that project and ask for one of the workflows below. The assistant still needs access to the Python package and, for R, the [separate Seurat example](downloads/CONCORD-Seurat.zip).

```text
Use $concord-quickstart to run the offline Python demo and show the reload check.
```

```text
Use $concord-quickstart to run the Seurat example and show the UMAP in R.
```

## Process your own dataset { #dataset }

The **concord-process-dataset** skill includes three commands for inspection, fitting and projection. It also includes guides to batch choice, parameter settings and large datasets. Start by inspecting your file before deciding how to fit it.

1. [Download and unzip the dataset skill](downloads/concord-process-dataset.zip). Keep the scripts and references together. For Codex, place the folder under your project's `.agents/skills/` directory. Other assistants can read its `SKILL.md` directly.
2. Use an environment with `concord-sc` 1.1.0 or 1.1.1, PyTorch and AnnData 0.11 or newer. Start a session in your project. Replace `cells.h5ad` with the path to your local file.
3. Ask the assistant to explain the input and design before training. Check what files your assistant can access. Avoid including private data, identifiers or credentials in prompts.

<div class="cc-prompts" markdown>

```text
Use $concord-process-dataset to inspect cells.h5ad locally. Do not train yet. Identify possible raw counts, flag technical groups confounded with biology, estimate memory, and propose a 15-epoch baseline. Explain which columns you would use for feature selection, sampling and evaluation.
```

</div>

After reviewing the proposed settings, ask for a fit. Substitute the correct layer and metadata names. Omit the batch field if the data come from one sample.

<div class="cc-prompts" markdown>

```text
Use $concord-process-dataset to fit the agreed baseline in a new folder. Use the counts layer, library for technical sampling and cell_type only for evaluation. Save the prepared input, check cell order and training updates, compare mixing with label preservation, and show the UMAP. Report warnings, output paths and the checkpoint ID. Ask before additional fits.
```

</div>

### Run the same workflow from a terminal

Run from the extracted skill directory. Supply full paths to your files if they live elsewhere. Each output directory must be new.

```sh
python scripts/inspect_input.py cells.h5ad --json inspect.json
python scripts/run_concord.py --input cells.h5ad --counts counts \
  --batch-key library --color-by cell_type --device cpu \
  --keep-input --output baseline
```

Open `run.json` for the number of selected genes, training history, optimizer steps, mixing checks and warnings. The script saves coordinates to `embedding.h5ad` under `obsm["X_concord"]`. This lightweight file includes the requested annotations and omits expression values. Keep the original input, `features.txt`, `run.json` and `model/` for reproducibility.

For a trusted fit, project a query containing the fitted genes with the same count scale. The script uses the checkpoint ID, ordered genes and normalization target from the run. Missing fitted genes stop projection by default.

```sh
python scripts/project_cells.py --run baseline --input query.h5ad \
  --counts counts --output projected
```

**Why 15 epochs?** This matches the Python default. Small datasets can benefit from longer fits, but cell count alone cannot determine training length. If technical separation remains within shared cell types, compare a longer fit across the same seeds and check rare populations and continuous structure. Use the observed update counts. The sampler allocates batches by domain and removes duplicate cells.

**Scope.** The scripts were checked on CPU with small simulations and a PBMC3k fit. Fitting and projection load the chosen count matrix into RAM. See [loader choices](quickstart.md#choosing-a-loader) for disk-backed data. GPU and cluster execution remain unverified for this preview.

## Choose parameters { #parameters }

Start with the input format and the scientific question. Supply dimensions, the expression scale and batch sizes before asking an assistant to tune a fit.

| Decision | Python with AnnData | R with Seurat |
| --- | --- | --- |
| Which genes enter the encoder? | `input_feature=genes`. The default uses all columns. | `features = genes`. The default uses Seurat variable features. |
| Should batches affect gene ranking? | `batch_key` in `select_features()`. Record a pooled fallback warning. | Choose features in Seurat before the fit. |
| Which cells are sampled together? | `domain_key="library"` | `batch = "library"` |
| How many cells per minibatch? | `batch_size=256` | `batch.size = 256` |
| How long and how wide? | `n_epochs=15`, `latent_dim=100` | `n.epochs = 15`, `latent.dim = 100` |
| Where are the coordinates? | `adata.obsm["Concord"]` | `Embeddings(obj, "concord")` |

**Expression scale.** For Seurat v3 gene ranking in Python, start with counts. Normalize across the full gene set and log-transform once. The dataset skill requests up to 3,000 genes, or half the eligible genes below 6,000, and uses the median library size. To follow the PBMC3k tutorial, set `--n-features 2000 --target-sum 10000`. The R script uses normalized Seurat layers directly.

**Batches.** Use a complete technical batch field when appropriate. Omit the field for pooled training. Under default sampling, fewer than four distinct cells cannot form a minibatch. A pooled retry for [gene selection](api/utils.md#selecting-features) leaves the training sampler unchanged.

**Memory.** A dense float32 input takes approximately `4 × cells × selected genes` bytes before training and outputs. One million cells and 2,000 genes would take about 8 GB just for that matrix. Start with sparse input when RAM is limited. Review [loader options](quickstart.md#choosing-a-loader) before requesting preloading, compact masks or chunking.

### Give an assistant the API

- [Plain-text API and parameter guide](downloads/concord-api.txt) includes calls, input requirements, output keys, projection and verification steps for the supported workflows.
- [Constructor parameters as JSON](downloads/concord-parameters.json) lists Python argument names, defaults and descriptions, including required and automatically selected options. The documentation build checks the table against the implementation.
- [Constructor options](api/configuration.md) and [parameter examples](notebooks/parameter_guidance.ipynb) explain the choices in more depth.

## Check the result { #results }

**Python demo** · The fit uses 512 simulated cells and projects 64 more with reversed gene order. Check `summary.json` for a `[576, 100]` embedding, a checkpoint ID and the maximum reload error. The output folder also contains `cells.h5ad`, `model/` and `embedding.png`.

![Two principal components of the 576 simulated cells, colored by their three generated groups](images/demo.png){width="570"}

**R demo** · Check that `Embeddings(pbmc, "concord")` has 80 rows and 16 columns and that its barcodes match the original object. The [Seurat UMAP](seurat.md#plot) uses these coordinates. The R preview fits an embedding without saving a model checkpoint.

**Public PBMC3k** · For a larger example, ask for `python -m concord.demo --dataset pbmc3k --output pbmc-demo`. Scanpy may download two files. The [walkthrough](notebooks/pbmc_tutorial.ipynb) explains the 2,638-cell fit. These checks verify the software. Assess biological signal and batch mixing separately on your dataset.

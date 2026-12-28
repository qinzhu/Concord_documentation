---
description: Use one CONCORD skill for installation, Seurat, AnnData, batch choices and projection, or copy a prompt.
---

# Run CONCORD with AI

One skill covers setup, examples in Python and R, and analysis of your own data. Ask `$concord` for the task you want. CONCORD runs locally and requires no AI service or API key.

[Download the CONCORD skill](downloads/concord.zip){ .md-button .md-button--primary }
[Installation instructions](#skill){ .md-button }

The ZIP includes the Seurat example, AnnData scripts and [parameter guide](downloads/concord-api.txt). [Start with your own dataset →](#dataset)

**Updated December 27, 2026.** The skill now flags batch labels that may group several independent captures. If you use the skill bundled with CONCORD 1.1.1, [update the skill folder](#skill) to get these checks. You can keep your [CONCORD 1.1.0 or 1.1.1 installation](quickstart.md).

## Copy an example prompt { #prompts }

Choose a task and copy the prompt into your assistant. The third option asks for a plan without running a fit.

<div class="cc-prompts" markdown>

=== "Python"

    ```text
    In a fresh Python 3.12 environment with CPU PyTorch, install Gartner Lab’s CONCORD (concord-sc==1.1.1) from PyPI or the matching local wheel. Verify the installed version. Run python -m concord.demo in a fresh folder using only generated data. Show me embedding.png, confirm the 576 × 100 embedding and checkpoint reload, and tell me where the results are saved.
    ```

    [Download this prompt](downloads/concord-prompt.txt) · [Run the commands yourself](quickstart.md)

=== "R / Seurat"

    ```text
    Run the two-fit CONCORD PBMC3k tutorial in Seurat 5. Use assets/seurat in the CONCORD skill or get the ZIP from https://qinzhu.github.io/Concord_documentation/seurat/. Set CONCORD_PYTHON to a Python 3.12 interpreter with CPU PyTorch and concord-sc==1.1.1. Run example.R with the public Scanpy data. Verify both 2,638 × 100 embeddings, barcode order and metadata. Show the original sample and the simulated PCA and CONCORD panels. Compare mixing within cell types with label preservation. Explain which effect was simulated.
    ```

    [Read the R tutorial](seurat.md) · [Download the example ZIP](downloads/CONCORD-Seurat.zip)

=== "Settings"

    ```text
    Help me plan a CONCORD 1.1.1 analysis without starting training. Read https://qinzhu.github.io/Concord_documentation/downloads/concord-api.txt. Ask how the cells were captured, which libraries were prepared independently and how many cells each contains. Check the data format, gene count, normalization, available RAM and analysis goal. Explain feature selection and sampling separately. Estimate dense input memory and propose a minimal Python or R call, quality checks and any assumptions. Use a summary of my data only.
    ```

    [See the parameter guide](#parameters) · [Get constructor defaults as JSON](downloads/concord-parameters.json)

</div>

## Install the CONCORD skill { #skill }

1. [Download the ZIP](downloads/concord.zip) and extract the `concord` folder. Keep `SKILL.md`, `references/`, `scripts/`, `agents/` and `assets/` together.
2. For Codex, place the folder at `.agents/skills/concord/` in your project. To update an existing copy, back up any local edits and replace the whole `concord` folder. Other assistants can read `SKILL.md` directly.
3. Start a session in that project and ask for a task. The assistant needs access to Python and, for the Seurat example, R. The skill can guide installation.

```text
Use $concord to run the offline Python demo and show the reload check.
```

```text
Use $concord to run PBMC3k in Seurat, first on one sample and then with simulated batches. Show the plots and explain the scores.
```

If you installed an earlier quickstart or dataset skill, switch to `$concord`. Both previous download links now deliver this same folder.

## Process your own dataset { #dataset }

Use the same skill to inspect a local `.h5ad` file, choose settings, fit CONCORD and project new cells. The scripts require PyTorch, `concord-sc` 1.1.0 or 1.1.1 and AnnData 0.11 or newer. Check what your assistant can access and keep private identifiers and credentials out of prompts.

Start with inspection. Replace `cells.h5ad` with the path to your file.

<div class="cc-prompts" markdown>

```text
Use $concord to inspect cells.h5ad locally. Do not train yet. Identify possible raw counts and the column that best identifies independent captures. Flag labels that may combine captures or confound technical and biological effects. Ask me about unclear labels. Estimate memory and propose a 15-epoch baseline. Explain which columns you would use for feature selection, sampling and evaluation.
```

</div>

**Use one training domain per independent capture.** For example, if you prepared ten libraries independently using two chemistries, use the ten library IDs. Keep sequencing lanes from the same library together. Tagged samples that shared a capture also share a domain. For a single capture, omit `--batch-key`.

The inspection and fit scripts use column names and values to flag possible groupings. Check each warning against the experimental design. The scripts leave your choice unchanged.

After reviewing the settings, ask for a fit. This example assumes that `library` identifies independent captures. Substitute your own layer and column names.

<div class="cc-prompts" markdown>

```text
Use $concord to fit the agreed baseline in a new folder. Use the counts layer, library for technical sampling with p_intra_domain=1.0 and cell_type only for evaluation. Save the prepared input, check cell order and training updates, compare mixing within cell types with label preservation, and show the UMAP. Report warnings, output paths and the checkpoint ID. Ask before additional fits.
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

**Scope.** The scripts were checked on CPU with small simulations and a PBMC3k fit. Fitting and projection load the chosen count matrix into RAM. See [loader choices](quickstart.md#choosing-a-loader) for disk-backed data. GPU and cluster execution remain unverified for this workflow.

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

**Expression scale.** For Seurat v3 gene ranking in Python, start with counts. Normalize across the full gene set and log-transform once. The AnnData workflow requests up to 3,000 genes, or half the eligible genes below 6,000, and uses the median library size. To follow the PBMC3k tutorial, set `--n-features 2000 --target-sum 10000`. The R script uses normalized Seurat layers directly.

**Batches.** With `--batch-key library` and the default `p_intra_domain=1.0`, each minibatch draws cells from one library. A group with fewer than four distinct cells cannot form a training minibatch. If each library contains a different condition, report that the design cannot separate condition from library effects. The optional `--feature-batch-key` controls gene ranking separately. A pooled retry for [gene selection](api/utils.md#selecting-features) leaves the training sampler unchanged.

**Memory.** A dense float32 input takes approximately `4 × cells × selected genes` bytes before training and outputs. One million cells and 2,000 genes would take about 8 GB just for that matrix. Start with sparse input when RAM is limited. Review [loader options](quickstart.md#choosing-a-loader) before requesting preloading, compact masks or chunking.

### Give an assistant the API

- [Plain-text API and parameter guide](downloads/concord-api.txt) includes calls, input requirements, output keys, projection and verification steps for the supported workflows.
- [Constructor parameters as JSON](downloads/concord-parameters.json) lists Python argument names, defaults and descriptions, including required and automatically selected options. The documentation build checks the table against the implementation.
- [Constructor options](api/configuration.md) and [parameter examples](notebooks/parameter_guidance.ipynb) explain the choices in more depth.

## Check the result { #results }

**Python demo** · The fit uses 512 simulated cells and projects 64 more with reversed gene order. Check `summary.json` for a `[576, 100]` embedding, a checkpoint ID and the maximum reload error. The output folder also contains `cells.h5ad`, `model/` and `embedding.png`.

![Two principal components of the 576 simulated cells, colored by their three generated groups](images/demo.png){width="570"}

**R demo** · Both PBMC3k fits run for 15 epochs. Check for 2,638 rows and 100 coordinates in both `pbmc` and `sim`. Compare the [batch and cell-type views](seurat.md#plot) and `scores`. The second fit uses simulated batches. For a quick offline setup check, ask for `smoke_test.R` on 80 cells for five epochs.

**Public PBMC3k** · For a larger example, ask for `python -m concord.demo --dataset pbmc3k --output pbmc-demo`. Scanpy may download two files. The CLI runs the single-sample fit. For both runs, ask for the [Python notebook](notebooks/pbmc_tutorial.ipynb) and its simulated batch comparison. These checks verify the software. Assess biological signal and batch mixing separately on your dataset.

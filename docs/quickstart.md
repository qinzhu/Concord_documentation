# Install and run CONCORD

CONCORD now supports **R and Seurat 5** through the downloadable [RunCONCORD() interface](seurat.md). Start with the [R tutorial](seurat.md#setup) to keep your Seurat object and fit PBMC3k with and without a simulated technical effect. The [Python notebook](notebooks/pbmc_tutorial.ipynb) follows the same two runs.

For Python and AnnData, follow the steps below. You can optionally use [scFAST for preprocessing](#scfast). To delegate either workflow, [copy a prompt or download the CONCORD skill](assistant.md). The [v1.1.1 wheel](release.md#v111) includes the skill and the R interface.

## Installation

Start in a fresh Python 3.12 environment. Install [PyTorch for your platform](https://pytorch.org/get-started/locally/) first, then install `concord-sc` from [PyPI](https://pypi.org/project/concord-sc/1.1.1/) and try the example.

```sh
python -m pip install torch==2.5.1
python -m pip install concord-sc==1.1.1
python -m pip check
python -m concord.demo
```

The offline example fits 512 generated cells, reloads a checkpoint and projects 64 new cells. Open `concord-demo/embedding.png` to see the result. The directory also contains `cells.h5ad`, `summary.json` and the saved model. For another run, choose a new directory with `--output`.

To try real data, run `python -m concord.demo --dataset pbmc3k --output pbmc-demo`. Scanpy may download two public example files. This fit uses 2,638 annotated cells.

To install the [GitHub release](https://github.com/Gartner-Lab/Concord/tree/v1.1.1), use `python -m pip install https://github.com/Gartner-Lab/Concord/archive/refs/tags/v1.1.1.zip`. For a local checkout, use `python -m pip install .` from the directory containing `setup.py`. For a wheel, use `python -m pip install path/to/concord_sc-1.1.1-py3-none-any.whl`.

Check `python -c "import concord; print(concord.__version__, concord.__file__)"` if a command is missing. [PyPI 1.0.13](https://pypi.org/project/concord-sc/1.0.13/) predates this demo.

The default training path requires no FAISS installation. For CPU neighbor sampling with FAISS, use `python -m pip install '.[faiss]'` from the checkout. The `optional` extra includes `gseapy` and `rpy2` for enrichment and calling R from Python. The [Seurat interface](seurat.md) runs Python from R and requires neither extra.

## Select genes and fit PBMC3k

The first run downloads the original PBMC3k counts and a processed copy with cluster labels through Scanpy. Align the two by cell ID. The processed object's `.raw.X` already contains transformed values. Use the original counts for Seurat v3 feature selection. Normalize across the full gene set and apply the log transform once.

```python
import concord as ccd
import scanpy as sc

counts = sc.datasets.pbmc3k()
labels = sc.datasets.pbmc3k_processed().obs[["n_genes", "louvain"]]
adata = counts[labels.index].copy()
adata.obs = labels.copy()
```

### Choose Scanpy or scFAST { #scfast }

Run **one** of the two tabs on the raw counts above. Both select 2,000 genes and normalize each cell over all genes. The model code below is the same for both.

=== "Scanpy (default)"

    Use the packages you already installed.

    ```python
    genes = ccd.ul.select_features(adata, n_top_features=2000, flavor="seurat_v3")
    sc.pp.normalize_total(adata, target_sum=10_000)
    sc.pp.log1p(adata)
    ```

=== "scFAST (optional)"

    [scFAST](https://gartner-lab.github.io/scFAST/) can use multiple CPU threads to preprocess sparse counts. Install the Python core with its Seurat v3 support in your CONCORD environment.

    ```sh
    python -m pip install "scfast[loess]==0.3.1"
    ```

    Rank genes detected in at least 10 cells, matching CONCORD's default filter. Keep the full matrix for normalization.

    ```python
    import scfast as sf

    keep, _ = sc.pp.filter_genes(adata.X, min_cells=10, inplace=False)
    candidates = adata[:, keep]
    hv = sf.hvg(candidates, method="seurat_v3", n_top=2000, threads=4)
    genes = candidates.var_names[hv.selected].tolist()
    adata.X = sf.normalize(adata, target_sum=10_000, threads=4)
    ```

    `sf.normalize` includes `log1p`. Skip any further normalization or log transform. Small numerical differences can change the final coordinates. To compare both options, start again from `counts` and use a fresh model directory.

### Fit and plot

```python
model = ccd.Concord(
    adata, input_feature=genes, device="cpu", preload_dense=True,
    num_workers=0, seed=0, save_dir="pbmc_model",
)
model.fit_transform(output_key="Concord")
print(adata.obsm["Concord"].shape)  # (2638, 100)
ccd.ul.run_umap(adata, source_key="Concord", result_key="Concord_UMAP", random_state=0)
ccd.pl.plot_embedding(adata, basis="Concord_UMAP", color_by=["louvain"], ncols=1)
```

## Integrate multiple batches

In the [PBMC3k notebook](notebooks/pbmc_tutorial.ipynb), set `use_scfast = True` to try scFAST on the original counts and the simulated batches. For the second run, the notebook passes `batch="sim_batch"` to `sf.hvg` and `domain_key="sim_batch"` to the model. For [Seurat](seurat.md#scfast), the same two choices are available in R.

For a reference with a complete `obs["batch"]` column, make two independent choices.

- Pass `batch_key="batch"` to `select_features` to combine within-batch gene rankings. CONCORD 1.1.x pools cells by default and accepts an optional batch key. Version 1.0.13 always uses pooled ranking.
- Pass `domain_key="batch"` to `Concord` to control which cells the model samples together during training. This still applies if gene selection falls back to pooling.

If a small or nearly constant batch prevents a Seurat v3 variance fit, `ccd.ul.select_features` in CONCORD 1.1.x warns and retries once on the same filtered sample with pooled cells. Set `batch_fallback="raise"` to require batch-aware ranking. This retry applies only to the CONCORD selector. If `sf.hvg` fails on a small batch, review the labels and omit `batch` to rank pooled counts when appropriate. Save the selected genes for reproducibility.

CONCORD 1.1.x also filters genes detected in fewer than ten sampled cells by default. Set `min_cells=0` to disable this filter. For inputs above 100,000 cells 1.0.13 automatically samples 50,000. CONCORD 1.1.x uses all cells unless you set `subsample_frac`. The published positional argument order is preserved. Pass the new options by keyword.

## Train and reuse an encoder offline

Here we train on 512 synthetic cells, save the fit and project 32 new cells. The query columns are deliberately reversed. CONCORD looks up each feature by name and preserves query cell order.

```python
import anndata as ad
import numpy as np
from concord import Concord

rng = np.random.default_rng(42)
cells = ad.AnnData(rng.random((544, 64), dtype=np.float32))
reference = cells[:512].copy()
query = cells[512:, ::-1].copy()

model = Concord(reference, device="cpu", n_epochs=2, preload_dense=True, save_dir="demo_model")
model.fit_transform(output_key="Concord")
print(model.history[-1]["train_loss"], model.checkpoint_id)

restored = Concord.load("demo_model", device="cpu", checkpoint_id=model.checkpoint_id)
restored.predict_adata(query, output_key="projected")
print(query.obsm["projected"].shape)  # (32, 100)
```

For real data, prepare the reference and query with the same preprocessing. Give each feature a unique name and include all fitted features in the query. Keep the matching configuration and weights together, and record the checkpoint ID to reload that fit in another session. Load only trusted checkpoints. Save `model.history` separately if you need it after reloading.

### Choosing a loader

- Leave `preload_dense=False` to fetch batches on demand. Row-oriented CSR is a good starting point for sparse data. Backed CSC row reads can load the whole matrix.
- For CPU training, `preload_dense=True` can reduce batch preparation time. Allow at least four bytes per cell per selected feature for the dense tensor, plus the input, training workspace and results.
- For very sparse, preprocessed float32 CSR or CSC in memory, try `compact_masks=True` with CPU HCL, zero workers, no kNN sampling, no covariates, no importance mask and no auxiliary heads. Keep preloading and chunking off. Each view still uses a dense projection.
- `chunked=True` samples within chunks. Chunk size can change the batches and the number of optimizer and scheduler steps. Feature selection, metadata and the complete output embedding can still require considerable RAM.

Continue with the [two-run PBMC3k walkthrough](notebooks/pbmc_tutorial.ipynb), the [C. elegans integration tutorial](notebooks/tutorial_celegans.ipynb) or the [advanced projection tutorial](notebooks/fit_and_project.ipynb).

# Train and reuse a CONCORD model

`concord.Concord` works with AnnData. Use the same preprocessing and feature definitions for the reference and the query. The [offline tutorial](../notebooks/fit_and_project.ipynb) generates both objects, trains a small CPU model and checks a reload.

This reference covers CONCORD 1.1.1 and 1.1.0. The published 1.0.13 wheel predates checkpoint IDs, training history, compact masking and batch-aware feature selection.

| Goal | Call | Result |
| --- | --- | --- |
| Configure a model | [Concord](#concord.Concord) | A configured object. See [all constructor options](configuration.md). |
| Fit and embed the reference | [fit_transform](#concord.Concord.fit_transform) | Writes `reference.obsm["Concord"]` and populates `model.history`. |
| Fit with custom early stopping | [init_model](#concord.Concord.init_model), then [train](#concord.Concord.train) | Trained weights and history. Call `predict_adata` to obtain coordinates. |
| Restore a fit | [Concord.load](#concord.Concord.load) | An inference model with its fitted feature order and class labels. |
| Project new cells | [predict_adata](#concord.Concord.predict_adata) | Writes `query.obsm["Concord_pred"]` by default. |

## Reuse a trained encoder

Suppose `reference` and `query` contain preprocessed expression in `X`. This example assumes the reference fits in memory. Replace `"reference_model"` with a writable directory. Load only trusted checkpoints.

```python
from concord import Concord

model = Concord(reference, save_dir="reference_model", device="cpu", preload_dense=True)
model.fit_transform(output_key="reference_embedding")

restored = Concord.load("reference_model", device="cpu", checkpoint_id=model.checkpoint_id)
restored.predict_adata(query, output_key="projected")
embedding = query.obsm["projected"]
```

Save the checkpoint ID with the analysis. Keep `config_<id>.json` and `final_model_<id>.pt` together. Without an ID, `load` uses the complete pair with the most recently modified configuration. It verifies the recorded weight digest when present and checks tensor names and shapes. A saved fit supports inference. Resuming the same optimization trajectory would require optimizer, scheduler and random states.

For transfer learning, pass `pretrained_model` to a new constructor. Only compatible parameter names and shapes transfer. Review skipped parameters and check feature and category order yourself. Equal dimensions cannot establish gene identity.

### Inputs and mutation

- Each row represents a cell. Each column needs a unique name. With `input_feature=None` all columns are used. An ordered [feature list](utils.md#selecting-features) selects and orders the model inputs.
- Named checkpoints align reordered query columns and allow extra genes. Missing model genes or duplicate names raise errors. An older unnamed checkpoint warns and checks only the width. Verify its original column order before projection.
- Enable `normalize_total` and `log1p` only for inputs requiring those transformations. Total-count normalization uses all columns before subsetting, so extra genes can change the denominator. Keep the same gene coverage for raw reference and query data.
- Training can transform `X` and recode `obs` columns. With `copy_adata=True` it works on a copy and still writes the results to the original object. A single-domain fit preserves any existing `tmp_domain_label` annotations. Prediction preserves query `X` and the order of cells.
- When using a backed query in ordinary mode, prepare the exact feature order and transformations ahead of time. If alignment or preprocessing is needed, supply an in-memory query or use a model configured for chunking.

### Output keys

Both high-level methods return `None`. Read results from the input object. For `output_key="projected"` the following names apply.

| Location | Contents |
| --- | --- |
| `obsm["projected"]` | One row per cell and one column per latent coordinate. |
| `obs["projected_class_pred"]` | Predicted class label if a classifier was trained and requested. |
| `obs["projected_class_prob_<label>"]` | One probability column per trained class when enabled. |
| `obs["projected_class_true"]` | Observed labels when available. New query cells need no class column. |
| `layers["projected_decoded"]` | Requested reconstruction when all query genes are modeled, in query column order. |
| `obsm["projected_decoded"]` | Requested reconstruction of a subset, as a DataFrame with fitted feature names. |

For reconstruction, train with `use_decoder=True` and request `return_decoded=True`. Supply the fitted covariate categories. Use the original domain column, specify a query column with `domain_key`, or choose a known `decoder_domain`. A fixed domain appends `_<domain>` to the reconstruction key. A new domain can still be encoded without reconstruction.

## Inspect the training history

Every call to `train` or `fit_transform` starts a fresh history. Each dictionary records one epoch, starting at 1. History is available with progress on or off. Prediction leaves it intact. Save it before closing the session because a loaded model starts with an empty history.

```python
import pandas as pd

history = pd.DataFrame(model.history)
print(history[["epoch", "train_loss", "val_loss", "lr", "train_batches", "train_rows"]])
history.drop(columns="chunks").to_csv("epochs.csv", index=False)
```

| Fields | Interpretation |
| --- | --- |
| `train_loss`, `val_loss` | Mean of the processed batch losses. Each batch has equal weight, including short batches. Without validation, its losses are None and counts are zero. |
| `train_clr`, `train_mse`, `train_classifier`, `train_importance_penalty` | Weighted components. Corresponding `val_` fields describe validation. |
| `train_batches`, `train_rows`, `val_batches`, `val_rows` | Actual processed batches and rows. A training batch is one optimizer step. Repeated rows count each time. |
| `lr`, `next_lr` | Learning rate before the epoch and after all its scheduler steps. The scheduler advances per trained chunk and at epoch end. An ordinary epoch has one chunk. |
| `best_epoch`, `best_chunk`, `best_val_loss` | Best validation check so far. Its weights are restored after training. Chunk-level selection can differ from the epoch mean. |
| `checks_without_improvement`, `stopped_early`, `chunks` | Patience counter, stopping decision and the per-chunk metrics and learning rates for the chunks actually completed. |

## Choosing how to load cells

`preload_dense=False` fetches sampled rows on demand and densifies each sparse batch. With `preload_dense=True` the CPU loader gathers complete cells from a dense tensor in sampled order. A full unchunked fit with `train_frac=1.0` can reuse that tensor for immediate prediction. A later `predict_adata` call reads the supplied query afresh.

`chunked=True` builds a separate sampler for each chunk. Changing chunk size changes which cells can meet in a batch and can change validation membership and the number of optimizer and scheduler steps. Keep chunk settings fixed for reproduction.

### Compact masks for very sparse CPU input

With `compact_masks=True` the two masks use sampled coordinates and build independent dense views. The linear projection remains dense. Validation and prediction still densify each batch. The benefit depends on sparsity and the feature count.

Use preprocessed in-memory SciPy CSR or CSC with finite float32 values, CPU HCL, zero workers and no kNN, covariates, class column, auxiliary heads or importance mask. Training domains and validation are supported. Leave `preload_dense`, `chunked`, `normalize_total` and `log1p` off. For a compatible sparse `reference` use the following configuration.

```python
encoder = Concord(
    reference, device="cpu", compact_masks=True, num_workers=0, save_dir="sparse_model"
)
encoder.fit_transform(output_key="compact_embedding")
```

### What must fit in memory

| Allocation | Lower bound for float32 |
| --- | --- |
| Dense preload | Four bytes per cell per selected feature. |
| Two dense training views | Eight bytes per batch row per selected feature. Compact CSC also uses a temporary row-oriented sparse copy. |
| Complete embedding | Four bytes per cell per latent dimension. Both prediction methods collect the entire result before assignment. |
| Optional reconstruction | Four bytes per cell per modeled feature, plus intermediate copies. |

Also budget for the original data, labels, indices, model, gradients and optimizer. Backed AnnData can load layers into RAM. Row reads from backed CSC may materialize the full matrix. Prefer row-oriented CSR and test a small file first. Feature selection materializes its working sample. The package has no public streaming export.

### Read expression from a backed file

This example assumes a prepared H5AD with a row-oriented CSR or dense `X`, a manageable amount of metadata, and no large auxiliary arrays. Select genes and normalize ahead of time. The file is opened read-only. The example saves the coordinates in input row order and a separate table of cell IDs, then closes the file even if training fails.

```python
import anndata as ad
import numpy as np
from concord import Concord

backed = ad.read_h5ad("prepared.h5ad", backed="r")
try:
    model = Concord(
        backed, chunked=True, chunk_size=10_000, preload_dense=False,
        num_workers=0, device="cpu", save_dir="chunk_model",
    )
    model.fit_transform(output_key="Concord")
    np.save("coordinates.npy", backed.obsm["Concord"])
    backed.obs_names.to_series().to_csv("cells.csv", index=False, header=["cell_id"])
finally:
    backed.file.close()
```

Budget for **the entire output matrix** before running this example. Choose a chunk size that leaves enough cells in the final chunk for training and any validation split. Check the actual steps in `model.history`. When comparing with an unchunked fit, expect different training batches and possibly different coordinates.

## Reproducibility and validation

Keep input order, software, seed, device, layout and batch size fixed for close comparisons. By default `legacy_verbose_sampling=True` preserves an extra historical random draw during verbose fits. Use False for a consistent draw sequence across progress settings. Checking the sampler length preserves the CPU random state.

A validation split must leave at least two cells. A singleton tail joins the preceding validation batch. Early stopping uses consecutive checks without improvement, once per epoch in ordinary training and once per chunk with chunking. `fit_transform` uses patience two. For custom patience use `init_model()` followed by `train(patience=...)` and `predict_adata(...)`.

## Method reference

::: concord.Concord
    options:
      merge_init_into_class: false
      members_order: source
      members:
        - __init__
        - get_default_params
        - setup_config
        - init_model
        - init_trainer
        - init_dataloader
        - train
        - load
        - predict
        - predict_adata
        - fit_transform
        - get_domain_embeddings
        - get_covariate_embeddings
        - save_model

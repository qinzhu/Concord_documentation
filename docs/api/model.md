# PyTorch components

Use [Concord](main.md) to fit AnnData. For a custom PyTorch loop, import only the components you need. The `concord.ml` alias and `concord.model` expose the same core classes.

```python
import torch
from concord.ml import ConcordModel, ConcordSampler, Trainer
from concord.model.augment import FeatureDropAugment, MaskNonZerosAugment
from concord.model.loss import NTXent_general

net = ConcordModel(
    input_dim=32, hidden_dim=8, num_domains=1, num_classes=None,
    encoder_dims=[16], use_decoder=False,
)
x = torch.rand(64, 32)
augment = torch.nn.Sequential(MaskNonZerosAugment(0.4), FeatureDropAugment(0.3))
first = net.encode(augment(x))
with torch.no_grad():
    second = net.encode(augment(x))
loss = NTXent_general(temperature=0.4, beta=1.0)(first, second)
loss.backward()
```

This example shows one contrastive backward pass on generated data. Both views use the same cell order. Only the first pass contributes encoder gradients. These direct imports work without Scanpy or plotting modules. Importing every name with `*` also loads the data stack.

## Network and objective

`ConcordModel.hidden_dim` in the constructor corresponds to the wrapper's `latent_dim`. Check the low-level defaults explicitly, especially the decoder and loss weighting. Domain and covariate codes condition reconstruction. The classifier receives the latent coordinates directly.

<span id="concord.model.ConcordModel.__init__"></span>

::: concord.model.ConcordModel
    options:
      members: [forward, encode, freeze_encoder, load_model, get_importance_weights, get_embeddings]

::: concord.model.loss.NTXent_general
    options:
      members: [forward]

## Sampling and views

The sampler allocates batches across domains and draws candidate rows, optionally from neighborhoods. It removes duplicate rows and drops short batches. The number of accepted batches can differ across epochs. A length query before iteration is provisional. Use the observed counts in [training history](main.md#inspect-the-training-history) to count optimizer steps.

<span id="concord.model.ConcordSampler.__init__"></span>

::: concord.model.ConcordSampler
    options:
      members: [__iter__, __len__]

::: concord.model.augment.MaskNonZerosAugment
    options:
      members: false

::: concord.model.augment.FeatureDropAugment
    options:
      members: false

### Compact masks

For very sparse CPU inputs, `CompactBatch` sums duplicate coordinates in the supplied order and discards zeros after cancellation. Supply the full matrix shape even when some columns are empty. Use the same storage layout and batch shape for exact comparisons because rounding can vary with strides. See [compact training requirements](main.md#compact-masks-for-very-sparse-cpu-input).

```python
import numpy as np
from concord.model.compact import CompactBatch, CompactMask

batch = CompactBatch(row=[0, 1], column=[1, 2], values=np.array([2.0, 4.0], dtype=np.float32), shape=(2, 5))
mask = CompactMask(element=0.4, feature=0.3)
view_a, view_b = mask(batch), mask(batch)
assert view_a.shape == view_b.shape == (2, 5)
```

::: concord.model.compact.CompactBatch
    options:
      members: [dense]

::: concord.model.compact.CompactMask
    options:
      members: [forward]

## Data and training

The manager controls preprocessing and loaders. Its direct defaults differ from those used by the wrapper. For preprocessed inputs, disable both transformations. For a backed file, use zero workers.

`AnnDataset.get_embedding("X", [7, 2, 7])` reads three rows from the supplied AnnData in that order, including the repeat. A named `obsm` key also works. For backed `X` pass the original unsliced AnnData in dense or CSR storage. The helper refuses backed views and backed CSC because row selection can materialize a larger matrix. This safeguard applies to the row helper only. See the [loader memory guide](main.md#what-must-fit-in-memory).

<span id="concord.model.DataLoaderManager.__init__"></span>

::: concord.model.DataLoaderManager
    options:
      members: [anndata_to_dataloader, compute_neighborhood, build_sampler, prediction_from_preload]

<span id="concord.model.AnnDataset.__init__"></span>

::: concord.model.AnnDataset
    options:
      members: [__len__, get_embedding, subset, get_class_labels, get_domain_labels, shuffle_indices]

<span id="concord.model.chunkloader.ChunkLoader.__init__"></span>

::: concord.model.chunkloader.ChunkLoader
    options:
      members: [__iter__, __len__, __next__]

`Trainer.train_epoch` and `Trainer.validate_epoch` return the mean loss over processed batches. Inspect `trainer.last_train_metrics` and `trainer.last_val_metrics` for the most recent counts and components. Each training pass clears the preceding validation metrics.

<span id="concord.model.Trainer.__init__"></span>

::: concord.model.Trainer
    options:
      members: [train_epoch, validate_epoch, forward_pass]

## Neighbor search

`Neighborhood` uses FAISS when requested and available. Choose `use_faiss=False` for scikit-learn. Neighborhood membership and hard-negative weighting in the loss are independent controls.

<span id="concord.model.Neighborhood.__init__"></span>

::: concord.model.Neighborhood
    options:
      members: [get_knn, update_embedding, average_knn_distance, compute_knn_graph, get_knn_graph]

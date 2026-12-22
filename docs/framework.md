# How CONCORD learns an embedding

CONCORD maps each cell to a vector of latent coordinates. The encoder learns from pairs of masked expression profiles. The training sampler determines which other cells the model compares with each pair.

![Cell states represented in a low-dimensional space](images/sub1.png){width="60%"}

## Two views of the same cell

Given a batch of cells, CONCORD independently masks expression entries and entire features to create two views. The encoder processes both views in the same cell order. The contrastive objective rewards agreement between the two views of each cell while separating it from other cells in the batch. The second encoding is detached during the contrastive update.

![Overview of the encoder and paired views](images/sub2.png){width="60%"}

The default model uses one hidden layer. You can change the widths and embedding size or add a classifier or reconstruction head. See the [constructor options](api/configuration.md) and the [PyTorch example](api/model.md).

## Which cells share a batch?

Here a **domain** usually means a dataset or sequencing batch. A **training batch** is the group of cells used in one optimizer step.

### Compare cells within domains

Within one domain, differences between cells cannot be explained by the domain label alone.

![Contrasting cells from a single dataset](images/sub_singd.png){width="90%"}

When several datasets are mixed, differences between experiments can help distinguish cells. An embedding may then separate cells by their dataset of origin.

![Contrasting cells from several datasets with uniform sampling](images/sub_multid.png){width="90%"}

Pass `domain_key` to identify the domain of each cell. At the default `p_intra_domain=1.0`, the sampler requests cells from one domain for each training batch. Reducing the fraction allows more cross-domain comparisons. Evaluate batch mixing alongside the preservation of known populations, especially when cell type and domain overlap unevenly.

![Within-domain comparisons during training on multiple datasets](images/sub_intmulti.png){width="90%"}

The optional `batch_key` in [feature selection](api/utils.md#selecting-features) acts earlier, when ranking genes. You can rank genes on pooled cells and still train with domain-aware sampling.

### Compare nearby states

Similar cells can be hard to distinguish. CONCORD offers two independent controls.

- `clr_beta` changes how strongly the loss weights similar negative examples already in the batch. The default is 1.0. Zero gives ordinary NT-Xent.
- `p_intra_knn` changes how often the sampler draws nearby cells. The default is zero. To enable it, provide a neighborhood embedding or allow warm-up training. See [sampling parameters](api/configuration.md#sampling) for interactions with validation.

![Neighborhood sampling for comparisons between nearby cells](images/sub3.png){width="95%"}

The [sampler](api/model.md#concord.model.ConcordSampler) combines domain and neighborhood choices. Repeated candidate cells are deduplicated. Use [training history](api/main.md#inspect-the-training-history) to see how many batches and rows contributed.

![Domain and neighborhood sampling choices](images/sub4.png){width="60%"}

## Use the learned coordinates

`fit_transform` stores the embedding in `adata.obsm["Concord"]` by default. Use the full coordinates to compute neighborhoods. A two- or three-dimensional layout can help inspect annotations, but a visually continuous path alone cannot establish a lineage or its direction.

![Encoder with optional classification and reconstruction heads](images/sub5.png){width="70%"}

Start with [PBMC3k](notebooks/pbmc_tutorial.ipynb) or [batch integration](notebooks/tutorial_celegans.ipynb). Advanced examples include [fitting and reloading a model](notebooks/fit_and_project.ipynb), [simulating a trajectory](notebooks/simulation_trajectory_show.ipynb) or [transferring labels](notebooks/simulation_clustereasy_classification_mode.ipynb). The [paper](https://doi.org/10.1038/s41587-025-02950-z) describes the objective and experimental evaluations.

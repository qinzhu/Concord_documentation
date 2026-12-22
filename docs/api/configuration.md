# Constructor options

Pass these options by name to `concord.Concord`. The tables list constructor defaults before the model checks the input. Use `model.get_default_params()` on a new instance for the default options and `model.config` for the settings resolved for your data. See [training and prediction](main.md) for methods, result keys and checkpoints.

## Data and output

| Option | Default | Meaning |
| --- | --- | --- |
| `adata` | Required | AnnData with cells in rows, unique feature names and expression in `X`. |
| `save_dir` | `"save/"` | Log and checkpoint directory. Use `None` to disable both. |
| `copy_adata` | `False` | Use an in-memory working copy during training. Results still go on the original object. |
| `verbose` | `False` | Enable progress and informational logging. See `legacy_verbose_sampling` below. |
| `input_feature` | `None` | All columns, or supply an ordered sequence of unique gene names. Integer positions and boolean masks resolve to names at fitting. |
| `normalize_total` | `False` | Normalize each cell over the **full** input to 10,000 counts before selecting features. |
| `log1p` | `False` | Apply log(1 + x) after optional normalization and before feature selection. |
| `domain_key` | `None` | Observation column for dataset-aware sampling. Omit for one domain. Distinct from `batch_key` in [feature selection](utils.md#selecting-features). |

## Training and validation

| Option | Default | Meaning |
| --- | --- | --- |
| `seed` | `0` | Seed for Python, NumPy and PyTorch. Keep cell and feature order fixed for comparisons. |
| `legacy_verbose_sampling` | `True` | Reproduce the original extra sampling draw during verbose training. Set False for a consistent sequence across verbosity levels. |
| `batch_size` | `256` | Target cells per training batch. Deduplication can shorten batches. The standard sampler drops batches with fewer than four distinct cells. |
| `n_epochs` | `15` | Maximum passes through the training data, including any kNN warm-up. |
| `train_frac` | `1.0` | Fraction for training. Values below one reserve validation cells. Leave at least two for validation and enough to form a training batch. |
| `lr` | `0.01` | Initial Adam learning rate. |
| `schedule_ratio` | `0.97` | Multiply the rate after each trained chunk and again at epoch end. An ordinary epoch has one chunk. |
| `pretrained_model` | `None` | Trusted weights path for partial transfer by matching key and shape. For inference use [Concord.load](main.md#concord.Concord.load). |

## Encoder and contrastive views

| Option | Default | Meaning |
| --- | --- | --- |
| `encoder_dims` | `[1000]` | Widths of hidden layers before the latent layer. |
| `latent_dim` | `100` | Columns in the embedding. |
| `norm_type` | `"layer_norm"` | Hidden normalization. Also accepts `"batch_norm"` or `"none"`. |
| `dropout_prob` | `0.0` | Dropout inside the network. Independent of input masks. |
| `element_mask_prob` | `0.4` | Probability of masking a nonzero expression entry in a view. |
| `feature_mask_prob` | `0.3` | Probability of masking a feature across the entire batch in a view. |
| `clr_temperature` | `0.4` | Scale of cosine similarity logits. Must be greater than zero and at most one. |
| `clr_beta` | `1.0` | Positive values weight more similar negatives more heavily. Zero uses ordinary NT-Xent. |
| `clr_weight` | `1.0` | Multiplier on the contrastive loss. |

## Sampling

| Option | Default | Meaning |
| --- | --- | --- |
| `p_intra_domain` | `1.0` | Target fraction of requested rows from the current domain. Set to one automatically for a single domain. |
| `sampler_domain_minibatch_strategy` | `"proportional"` | Allocate batches by domain size, equally (`"equal"`) or by supplied weights (`"coverage"`). The latter two use replacement. |
| `domain_coverage` | `None` | Weights by integer domain code for coverage allocation. Inspect the order in `model.config.unique_domains`. |
| `p_intra_knn` | `0.0` | Fraction of slots drawn from a neighborhood. Zero disables kNN. The wrapper disables kNN when `train_frac < 1`. |
| `sampler_emb` | `None` | Embedding key for neighbor search. With no key, positive kNN sampling and a warm-up, CONCORD constructs `X_concord_warmup`. |
| `sampler_knn` | `None` | Neighborhood size. With kNN enabled the starting value is the smaller of 1,000 and one tenth of the cell count rounded down. |
| `knn_warmup_epochs` | `2` | Initial epochs without neighborhood sampling when no embedding is provided. Leave at least one epoch for the subsequent neighbor search. |
| `dist_metric` | `"euclidean"` | Neighborhood metric. Also accepts `"cosine"`. |
| `use_faiss` | `True` | Request FAISS for kNN. The CPU alternative uses scikit-learn. No index is needed for default training. |
| `use_ivf` | `True` | Request an inverted-file index on the FAISS path. |
| `ivf_nprobe` | `10` | Number of inverted lists to probe in an IVF search. |

## Optional heads and feature weights

| Option | Default | Meaning |
| --- | --- | --- |
| `use_classifier` | `False` | Predict classes from latent coordinates. Requires `class_key` and at least one labeled class. |
| `class_key` | `None` | Observation column with training classes. Queries can omit this column. |
| `unlabeled_class` | `None` | Observed label to exclude from classification loss while retaining the cells in contrastive training. |
| `classifier_weight` | `1.0` | Multiplier on supervised cross-entropy. |
| `use_decoder` | `False` | Enable reconstruction from the latent coordinates and any conditioning vectors. |
| `decoder_dims` | `[1000]` | Hidden layer widths between the decoder input and reconstructed features. |
| `decoder_final_activation` | `"relu"` | Output activation for the reconstruction head. |
| `decoder_weight` | `1.0` | Multiplier on reconstruction mean squared error. |
| `domain_embedding_dim` | `8` | Width of decoder domain vectors. Set to zero to omit them. |
| `covariate_embedding_dims` | `{}` | Mapping of observation column names to decoder embedding widths. Use the same categories at reconstruction time. |
| `use_importance_mask` | `False` | Learn a multiplicative input weight per feature. |
| `importance_penalty_weight` | `0` | Penalty multiplier. Zero leaves the learned weights unpenalized. |
| `importance_penalty_type` | `"L1"` | Penalty on importance weights. Also accepts `"L2"`. |

## Device and storage

| Option | Default | Meaning |
| --- | --- | --- |
| `device` | Automatic | CUDA device 0 if available, otherwise CPU. Specify `"cpu"` for the portable examples. |
| `preload_dense` | `False` | Keep a float32 matrix in memory to reduce CPU batch preparation. |
| `compact_masks` | `False` | Build the two dense views from sparse coordinates on CPU. See [input restrictions](main.md#compact-masks-for-very-sparse-cpu-input). |
| `num_workers` | `None` | Automatic. Zero for preloaded or compact input and shared backed files. Up to four for ordinary in-memory on-demand input. Use zero to load in the current process. |
| `chunked` | `False` | Shuffle and process chunks, each with its own sampler and schedule update. |
| `chunk_size` | `10000` | Positive number of cells per chunk when chunking is enabled. |

For approximate matrix and output costs, see [what must fit in memory](main.md#what-must-fit-in-memory).

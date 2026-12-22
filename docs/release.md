# CONCORD release notes

## v1.1.1 { #v111 }

The Python package now includes [R support for Seurat 5](seurat.md) and [one CONCORD skill for AI assistants](assistant.md). The encoder, training code and default 15 epochs are unchanged from v1.1.0.

- **R and Seurat.** Use `RunCONCORD()` to add a reduction to a Seurat object. The [R example](downloads/CONCORD-Seurat.zip) and [Python notebook](notebooks/pbmc_tutorial.ipynb) both fit the original PBMC3k sample and integrate simulated batches. They compare mixing with cell-type preservation. The 80-cell Seurat example remains available offline as `smoke_test.R`.
- **AI workflows.** [Download the CONCORD skill](downloads/concord.zip) once. Use `$concord` to install the package, run Python and R examples, inspect counts, fit your data, check neighborhoods or project new cells.

[Install v1.1.1 from PyPI](https://pypi.org/project/concord-sc/1.1.1/) · [Tagged source](https://github.com/Gartner-Lab/Concord/tree/v1.1.1) · [Quickstart](quickstart.md)

The wheel includes the R interface under `share/concord-sc/seurat/` and the skill under `share/concord-sc/skills/concord/`. Both downloads also work with v1.1.0. The [CPU benchmark](#cpu-benchmark) below compares the measured v1.1.0 and v1.0.13 installations.

## v1.1.0 · AI-assisted acceleration

[Install from PyPI](https://pypi.org/project/concord-sc/1.1.0/) · [Tagged source](https://github.com/Gartner-Lab/Concord/tree/v1.1.0) · [Quickstart](quickstart.md)

In our v1.1.0 update, we used AI assistance to improve CPU data loading, generate tests and review the implementation. The encoder still uses the published contrastive objective. A coding assistant is optional, and CONCORD does not send expression data to an AI service.

For preloaded CPU training, the loader gathers a minibatch in one operation and can reuse the full input tensor for immediate prediction. The standard masking path finds nonzero entries once for both independently masked views. The float32 CPU loss gathers negatives in the same order with fewer indexing operations.

## CPU benchmark · CONCORD v1.1.0 vs v1.0.13 { #cpu-benchmark }

Version 1.1.0 delivered a **1.50× speedup**, with **33.3% less elapsed time** and **11.8% lower peak process memory** than the published 1.0.13 wheel in this benchmark. All five pairs produced byte-identical embeddings, including after reloading. The seed 0 run used more memory, and we retained it in the summary.

| Seed | 1.0.13 time | 1.1.0 time | 1.0.13 peak RSS | 1.1.0 peak RSS |
| ---: | ---: | ---: | ---: | ---: |
| 0 | 2.124 s | 1.333 s | 890.3 MiB | 943.2 MiB |
| 42 | 1.906 s | 1.271 s | 884.6 MiB | 780.5 MiB |
| 73 | 1.971 s | 1.518 s | 920.0 MiB | 848.9 MiB |
| 17 | 1.980 s | 1.327 s | 981.0 MiB | 826.2 MiB |
| 96 | 1.963 s | 1.307 s | 1085.2 MiB | 791.9 MiB |

Each pair ran in two fresh processes with alternating version order. We report the median of the five per-seed ratios. For example, elapsed time reduction uses `1 − new time / old time` and speedup uses `old time / new time`.

- **Input** was a generated float32 CSC matrix of 4,096 cells by 2,000 features, approximately 6.4% nonzero, with four domains. Both versions used the same cells and gene order.
- **Training** used `preload_dense=True`, one CPU thread, zero data workers, a batch size of 256, one hidden layer of width 1,000, a latent dimension of 300 and five epochs.
- **Environment** was Apple silicon, macOS 26.3, Python 3.12.2, PyTorch 2.5.1, NumPy 1.26.4, SciPy 1.15.2 and AnnData 0.11.3.
- **Timing** starts with model construction and includes fitting, checkpoint saving and prediction. Import, data generation and the reload check are outside the timer. Peak RSS is the process high-water mark through prediction, including imports and input construction.

The results apply to this CPU workload. The default on-demand loader, other thread counts, accelerators and other data distributions can behave differently. Preloading still requires space for the full dense input. Do not use this measurement to size a disk-backed run.

## What's changed for users

- [Explore the embryogenesis atlas](galleries/cbce_show.md) or [mouse intestine development](galleries/huycke_show.md) on a phone, including offline. The worm atlas loads all 404,089 cells progressively. Its optional WebGL2 renderer keeps the full cell count during rotation. Both galleries work without WebGL.
- [Run a checked example](quickstart.md) from the terminal or [give a coding assistant the prompt or skill](assistant.md).
- [Train, inspect and reuse](api/main.md) an encoder with `history`, named features and explicit checkpoint IDs.
- [Select genes](api/utils.md#selecting-features) within batches and choose how to handle a numerically unstable Seurat v3 fit. Pooling remains the default without a batch key. Development-era batch options are keyword-only. Relative to 1.0.13, the default minimum is now ten detected cells per gene, and large inputs require explicit subsampling if desired.
- [Choose a loader](api/main.md#choosing-how-to-load-cells) for dense, sparse or backed files. Compact CPU masks are optional. The public chunked path still changes sampling and collects a full output matrix.
- For reproducibility, keep the same feature list, row order, device and seed. The historical verbose sampling sequence is available by default. Choose `legacy_verbose_sampling=False` for the same sequence with progress on or off.

## Repeat the comparison

From the 1.1.0 repository root on macOS or Linux, use a fresh Python 3.12 environment with CPU PyTorch and the dependencies in `tests/requirements.txt`.

```sh
python -m pip install -r tests/requirements.txt -e .
baseline=$(mktemp -d)
python -m pip install --target "$baseline" --no-deps --only-binary=:all: --require-hashes -r tests/release.txt
python benchmarks/compare_preload.py "$baseline" src --output preload-results.json
```

The driver checks the import path, reloads each fit and rejects a pair with different embedding bytes. Give each run a fresh output path.

[Download the measured results](downloads/preload-macos-arm64.json) or [inspect the benchmark script](downloads/compare_preload.py).

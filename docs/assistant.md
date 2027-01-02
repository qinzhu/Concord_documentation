---
template: assistant.html
description: Copy one prompt to install CONCORD and its skill, verify setup in Python or Seurat and run a local demo or analyze your own cells.
hide:
  - navigation
  - toc
---

# Run CONCORD with AI

<div class="cc-ai-lead">Paste one prompt into your coding assistant to install CONCORD, add the skill and run a demo. No dataset needed.</div>

<div id="prompts" class="cc-setup">
<section id="setup-options" aria-labelledby="setup-title" hidden>
<h2 id="setup-title"><span>01</span> Choose your task</h2>
<fieldset class="cc-choices">
<legend>What should the assistant do?</legend>
<div>
<label><input type="radio" name="task" value="demo" checked><span>Set up &amp; test</span></label>
<label><input type="radio" name="task" value="pbmc"><span>Try PBMC3k</span></label>
<label><input type="radio" name="task" value="inspect"><span>Inspect my data</span></label>
<label><input type="radio" name="task" value="fit"><span>Analyze my data</span></label>
</div>
</fieldset>
<p id="task-note" aria-live="polite">Fit 512 simulated cells, project 64 more and check the saved model.</p>
<fieldset class="cc-choices">
<legend>Workflow</legend>
<div>
<label><input type="radio" name="workflow" value="python" checked><span>Python / AnnData</span></label>
<label><input type="radio" name="workflow" value="r"><span>R / Seurat</span></label>
</div>
</fieldset>
<label for="assistant-name">Coding assistant</label>
<select id="assistant-name">
<option value="auto">Auto-detect</option>
<option value="codex">Codex</option>
<option value="claude">Claude Code</option>
<option value="gemini">Gemini CLI</option>
<option value="temp">This session only</option>
</select>
<div id="file-choice" hidden>
<label for="file-path">Local file path <span>Optional</span></label>
<input id="file-path" type="text" autocomplete="off" autocapitalize="off" spellcheck="false" placeholder="cells.h5ad" aria-describedby="path-note">
<small id="path-note">This path appears in the copied or saved prompt. Leave it blank to provide it later.</small>
</div>
</section>
<section class="cc-paste" aria-labelledby="paste-title">
<div class="cc-paste-head">
<h2 id="paste-title"><span>02</span> Paste into your assistant</h2>
<button type="button" data-copy="setup-prompt" aria-live="polite" hidden>Copy prompt</button>
</div>
<div id="setup-prompt" tabindex="0" aria-label="Setup prompt">{{ concord_setup }}</div>
<div class="cc-save"><a id="save-prompt" href="../downloads/concord-prompt.txt" download="concord-prompt.txt">Save prompt ↓</a><a href="#skill">Manual setup</a></div>
<div role="status" id="cc-status"></div>
</section>
</div>

Use an assistant with terminal, file and download access. It may receive your prompt and command output. CONCORD runs locally without an AI service or API key. [Using a chat without file access?](#chat)

<div class="cc-ai-guide" markdown>

## Manual setup { #skill }

**Skill v1.1** · Updated Dec 27, 2026

[Download the skill](downloads/concord.zip){ .md-button .md-button--primary }
[Get the setup prompt](downloads/concord-prompt.txt){ .md-button }

1. Compare the ZIP's SHA-256 with the value in the [setup prompt](#prompts). Extract the whole `concord` folder, including its scripts, references and Seurat files. Preserve any edited copy.
2. Place it in your project under `.agents/skills/` for Codex or Gemini CLI, or `.claude/skills/` for Claude Code. For a single session, extract it into a temporary folder.
3. Ask your assistant to read the extracted `concord/SKILL.md` now. If needed, restart your assistant for skill discovery. To install and verify the package yourself, follow the [Python guide](quickstart.md) or [Seurat guide](seurat.md).

Both previous skill download links deliver the same folder. The current skill includes the [parameter guide](downloads/concord-api.txt), the [Seurat example](downloads/CONCORD-Seurat.zip) and scripts for [your own AnnData file](#dataset).

## Plan in a chat without file access { #chat }

Share a non-sensitive summary. This prompt asks for a plan only.

<div class="cc-prompts" markdown>

```text
Help me plan a CONCORD 1.1.1 analysis without installing software or training. Use https://qinzhu.github.io/Concord_documentation/downloads/concord-api.txt if available. Ask about file format, counts, normalization, independent captures, cells per capture, genes, available RAM and my goal. Explain feature selection and sampling separately. Estimate memory and suggest a minimal Python or R call with quality checks. Use a summary only.
```

</div>

[Choose parameters](#parameters) · [Constructor defaults as JSON](downloads/concord-parameters.json) · [Check the demo](#results)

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

**R demo** · The setup check runs `smoke_test.R` on the 80 cells bundled with Seurat for five epochs. Look for 16 coordinates per cell, the original barcode order and unchanged metadata. The example groups illustrate batch sampling.

**Try PBMC3k** · The [Python notebook](notebooks/pbmc_tutorial.ipynb) and [Seurat tutorial](seurat.md#plot) each fit one sample, then integrate simulated batches. Both fits use 15 epochs and return 2,638 rows with 100 coordinates each. Compare mixing within cell types and preservation of cell-type labels. Scanpy may download two public data files.

</div>

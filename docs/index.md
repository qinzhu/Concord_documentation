---
title: Get started
template: atlas.html
hide:
  - navigation
  - toc
---

<div class="cc-start">
<section class="cc-hero" aria-labelledby="welcome">
<div class="cc-intro">
<a class="cc-tag" href="release/#v111"><strong>v1.1.1</strong> R and the CONCORD skill <span aria-hidden="true">→</span></a>
<h1 id="welcome">Map cell states<br><em>across datasets.</em></h1>
<p>CONCORD brings single-cell experiments into a shared space. Work in Python with AnnData or try our new <a href="seurat/">R support for Seurat</a>.</p>
<div class="cc-actions">
<a href="galleries/cbce_show/" class="cc-btn cc-primary">Explore the atlas <span aria-hidden="true">→</span></a>
<a href="assistant/" class="cc-btn"><svg viewBox="0 0 24 24" aria-hidden="true"><path d="M10 3c0 6-3 9-8 9 5 0 8 3 8 9 0-6 3-9 8-9-5 0-8-3-8-9ZM19 2v6m-3-3h6"/></svg> Run with AI</a>
</div>
<div class="cc-links"><a href="#demo" data-route="terminal">Install CONCORD</a><span>·</span><a href="notebooks/pbmc_tutorial/">PBMC3k tutorial</a><span>·</span><a href="https://github.com/Gartner-Lab/Concord">GitHub ↗</a><span>·</span><a href="https://doi.org/10.1038/s41587-025-02950-z">Paper ↗</a></div>
</div>
<div class="cc-chart cc-compact" data-atlas="cbce">
<a class="cc-fallback" href="galleries/cbce_show/"><img loading="lazy" src="galleries/cbce/cbce_hcl_embryotime.png" alt="Embryo time on the C. elegans and C. briggsae atlas"></a>
</div>
</section>
<section class="cc-first" id="demo" aria-labelledby="start-title">
<div class="cc-path">
<h2 id="start-title">Run your first example</h2>
<p>Try a simulated dataset in Python or explore PBMC3k in R. Both examples run on a CPU.</p>
<div class="cc-picker" role="group" aria-label="Choose how to run CONCORD">
<button aria-pressed="true" data-option="terminal" aria-controls="terminal">Terminal</button><button aria-pressed="false" data-option="python" aria-controls="python">Python</button><button aria-pressed="false" data-option="r-seurat" aria-controls="r-seurat">R / Seurat</button><button aria-pressed="false" data-option="ai" aria-controls="ai">AI assistant</button>
</div>
</div>
<div class="cc-examples">
<div class="cc-method" id="terminal">
<div class="cc-snippet"><div class="cc-bar"><span>Terminal</span><button data-copy="shell-code">Copy commands</button></div><pre><code id="shell-code">python -m pip install torch==2.5.1
python -m pip install concord-sc==1.1.1
python -m pip check
python -m concord.demo</code></pre></div>
<p>Use a fresh Python 3.12 environment. This installs <a href="https://pypi.org/project/concord-sc/1.1.1/">CONCORD 1.1.1 from PyPI</a>. See <a href="quickstart/#installation">installation options</a>.</p>
</div>
<div class="cc-method" id="ai">
<div class="cc-snippet"><div class="cc-bar"><span>Prompt</span><button data-copy="agent-code">Copy prompt</button></div><pre><code id="agent-code">In a fresh Python 3.12 environment with CPU PyTorch, install Gartner Lab’s CONCORD (concord-sc==1.1.1) from PyPI or the matching local wheel. Verify the installed version. Run python -m concord.demo in a fresh folder using only generated data. Show me embedding.png, confirm the 576 × 100 embedding and checkpoint reload, and tell me where the results are saved.</code></pre></div>
<p>Paste in a coding assistant with local terminal access. <a href="downloads/concord.zip" download>Download the skill</a> or <a href="assistant/">see instructions</a>.</p>
</div>
<div class="cc-method" id="python">
<div class="cc-snippet"><div class="cc-bar"><span>Python</span><button data-copy="python-code">Copy Python</button></div><pre><code id="python-code">from concord.demo import run_demo

result = run_demo("concord-demo")
print(result["embedding_shape"])  # [576, 100]</code></pre></div>
<p>After <a href="quickstart/#installation">installing 1.1.1</a>, run this in a notebook or Python session. Use a fresh output directory.</p>
</div>
<div class="cc-method" id="r-seurat">
<div class="cc-snippet"><div class="cc-bar"><span>R / Seurat 5</span><button data-copy="r-code">Copy R code</button></div><pre><code id="r-code"># In the extracted R folder
source("example.R")

# Original sample
dim(Embeddings(pbmc, "concord"))
# Simulated batches
dim(Embeddings(sim, "concord"))
# Both return 2638 × 100
print(round(100 * scores, 2))</code></pre></div>
<p>First <a href="seurat/#setup">set up Python and Seurat</a> and <a href="downloads/CONCORD-Seurat.zip" download>unzip the example</a>. The first run downloads public PBMC3k data. Compare <a href="seurat/#plot">batch and cell type</a> or use <code>source("smoke_test.R")</code> offline.</p>
</div>
<div role="status" id="cc-status"></div>
</div>
</section>
<section class="cc-learn" aria-labelledby="next-title">
<h2 id="next-title">Explore scRNA-seq datasets</h2>
<div class="cc-cards">
<a href="notebooks/pbmc_tutorial/"><span>01 &nbsp; / &nbsp; Human blood</span><h3>PBMC3k ↗</h3><p>Fit one sample, then integrate two simulated batches and check cell types.</p></a>
<a href="notebooks/tutorial_celegans/"><span>02 &nbsp; / &nbsp; Embryogenesis</span><h3>C. elegans ↗</h3><p>Integrate batches and compare cell type with recorded embryo time.</p></a>
<a href="notebooks/concord_Huycke/"><span>03 &nbsp; / &nbsp; Mouse intestine</span><h3>Intestine development ↗</h3><p>Combine sequencing lanes and explore mesenchymal subtypes.</p></a>
</div>
<p class="cc-further">Optional preprocessing with scFAST<span> &nbsp; · &nbsp; </span><a href="quickstart/#scfast">Python and AnnData</a><span> &nbsp; · &nbsp; </span><a href="seurat/#scfast">R and Seurat</a></p>
<p class="cc-further">Advanced workflows<span> &nbsp; · &nbsp; </span><a href="notebooks/fit_and_project/">Fit a reference and project new cells</a><span> &nbsp; · &nbsp; </span><a href="api/main/">API reference</a></p>
</section>
<section class="cc-lab" id="gartner-lab-tools" aria-labelledby="lab-title">
<h2 id="lab-title">More from the Gartner Lab</h2>
<div class="cc-lab-links">
<a href="https://gartner-lab.github.io/deMULTIplex2/">
<svg viewBox="0 0 24 24" aria-hidden="true"><path d="M3 4h8l10 10-7 7L3 10Z"/><circle cx="7.5" cy="8" r="1.2"/></svg>
<h3>deMULTIplex2 <span aria-hidden="true">↗</span></h3>
<p>Use sample tags to match pooled cells to their original samples.</p>
</a>
<a href="https://github.com/chris-mcginnis-ucsf/DoubletFinder">
<svg viewBox="0 0 24 24" aria-hidden="true"><circle cx="9" cy="10" r="6.5"/><circle cx="15" cy="14" r="6.5"/></svg>
<h3>DoubletFinder <span aria-hidden="true">↗</span></h3>
<p>Detect likely doublets from single-cell RNA expression profiles.</p>
</a>
<a href="https://gartner-lab.github.io/scFAST/">
<svg viewBox="0 0 24 24" aria-hidden="true"><path d="M13 2 4 14h7l-1 8 10-12h-8Z"/></svg>
<h3>scFAST <span aria-hidden="true">↗</span></h3>
<p>Speed up gene selection and normalization for sparse counts in Python or R.</p>
</a>
</div>
</section>
<p class="cc-credits">CONCORD · Contrastive Learning for Cross-domain Reconciliation and Discovery<br>Qin Zhu and colleagues · Gartner Lab, UCSF · <a href="about/">Cite the paper</a> · <a href="LICENSE/">MIT license</a></p>
</div>

# Run CONCORD with an AI assistant

Use a coding assistant with local terminal access. It can install CONCORD 1.1.0 from the official GitHub tag, a source checkout or a wheel. No research data or API key is needed for the demo. Installation may require internet access for dependencies.

## Paste this prompt

```text
Install Gartner Lab’s CONCORD 1.1.0 (concord-sc) in a fresh Python 3.12 environment with CPU PyTorch. Use a supplied checkout or wheel, or install the official tag from https://github.com/Gartner-Lab/Concord/archive/refs/tags/v1.1.0.zip (or concord-sc==1.1.0 if available on PyPI). Verify the installed version. Run python -m concord.demo in a fresh folder using only generated data. Show me embedding.png, confirm the 576 × 100 embedding and checkpoint reload, and tell me where the results are saved. If 1.1.0 is unavailable, ask me for the checkout or wheel.
```

[Download the prompt](downloads/concord-prompt.txt){ .md-button }

## Add a reusable skill

[Download CONCORD Quickstart](downloads/concord-quickstart.zip){ .md-button .md-button--primary }

1. Unzip the archive. The `concord-quickstart` folder contains `SKILL.md` and its display metadata.
2. For a Codex project, place the folder in `.agents/skills/` in your project root. The 1.1.0 source checkout already includes it. Other assistants can read `SKILL.md` as instructions.
3. Ask your assistant to use `$concord-quickstart` to install and verify CONCORD. The skill needs access to the package separately.

## Check the result

The default example fits 512 simulated reference cells and projects 64 new cells with their gene columns reversed. A successful run confirms that the restored encoder gives the same coordinates within numerical tolerance. The 576 × 100 embedding is stored in `cells.h5ad` under `obsm["Concord"]`.

![Two principal components of the 576 simulated cells, colored by their three generated groups](images/demo.png){width="640"}

In the new output directory, look for `embedding.png`, `summary.json`, `cells.h5ad` and `model/`. The PNG displays two principal components of the learned coordinates. The known groups help verify the example and carry no biological interpretation.

For real data, ask the assistant to run `python -m concord.demo --dataset pbmc3k --output pbmc-demo`. Scanpy may download two public files. The [PBMC3k tutorial](notebooks/pbmc_tutorial.ipynb) explains preprocessing, training and visualization. You can also [run the commands yourself](quickstart.md).

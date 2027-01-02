"""Package reviewed files only, keeping the website in sync with the adjacent checkout."""
import argparse
import ast
from hashlib import sha256
from html import escape
from io import BytesIO
import json
from pathlib import Path
import re
from zipfile import ZipFile, ZipInfo, ZIP_DEFLATED

DOCS = Path(__file__).resolve().parent / "docs"
CONCORD = DOCS.parents[1] / "Concord"
SKILL = CONCORD / ".agents/skills/concord"
R = CONCORD / "integrations/seurat"
R_FILES = [
    "RunCONCORD.R", "example.R", "README.md", "validate.R", "compare_python.py",
    "pbmc3k.R", "prepare_pbmc3k.py", "smoke_test.R", "pbmc_small_cell_types.csv",
]


def archive(folder, files, prefix="", assets=None):
    buffer = BytesIO()
    with ZipFile(buffer, "w") as output:
        sources = {name: folder / name for name in files}
        sources.update(assets or {})
        for name, source in sources.items():
            entry = ZipInfo(prefix + name)
            entry.create_system = 3
            entry.external_attr = 0o100644 << 16
            output.writestr(entry, source.read_bytes(), compress_type=ZIP_DEFLATED)
    return buffer.getvalue()


def api_reference():
    # check_docs.py independently verifies all entries and defaults against source.
    guide = (DOCS / "api/configuration.md").read_text(encoding="utf-8")
    fields = {}
    for key, value, note in re.findall(r"^\| `(\w+)` \| ([^|]+?) \| (.+?) \|$", guide, re.M):
        if key in fields:
            raise ValueError(f"Duplicate option {key}")
        info = {"description": re.sub(r"\[([^\]]+)\]\([^)]+\)", r"\1", note)}
        if value == "Required":
            info["required"] = True
        elif value == "Automatic":
            info["automatic"] = True
        else:
            info["default"] = ast.literal_eval(value.strip("`"))
        fields[key] = info
    source = (CONCORD / "src/concord/__init__.py").read_text(encoding="utf-8")
    version = re.search(r'^__version__ = "([^"]+)"', source, re.M).group(1)
    reference = {
        "distribution": "concord-sc", "version": version, "published_version": "1.1.1",
        "constructor": "concord.Concord", "parameters": fields,
        "guide": "https://qinzhu.github.io/Concord_documentation/downloads/concord-api.txt",
    }
    return (json.dumps(reference, indent=2, ensure_ascii=False) + "\n").encode()


def setup_steps(skill):
    """Use the very same archive digest and instructions in every entry point."""
    return {
        "archive": (
            "Download the CONCORD skill from\nhttps://qinzhu.github.io/Concord_documentation/downloads/concord.zip\n"
            f"Extract only if the SHA-256 matches\n{sha256(skill).hexdigest()}"
        ),
        "location": (
            "Extract the concord folder into this project's .agents/skills/ for Codex or Gemini CLI, "
            ".claude/skills/ for Claude Code, or a temporary directory otherwise."
        ),
        "read": (
            "If already present, use a fresh temporary folder. Read the verified SKILL.md and "
            "references/examples.md now and follow them in this session."
        ),
        "python": (
            "In a fresh Python 3.12 environment, install CPU PyTorch 2.5.1 for this platform "
            "and concord-sc==1.1.1 from PyPI. Run python -m pip check and verify the imported concord version."
        ),
        "task": (
            "Run python -m concord.demo --output concord-demo in a new directory using only generated data. "
            "Check summary.json and cells.h5ad for a finite 576 × 100 embedding. Show embedding.png "
            "and report the checkpoint reload error."
        ),
        "report": "Keep data local. Report versions, output paths and any failed checks.",
    }


def setup_prompt(skill, *, html=False):
    steps = setup_steps(skill)
    if html:
        steps = {k: f'<span data-step="{k}">{escape(v)}</span>' for k, v in steps.items()}
    return "{archive}\n\n{location} {read}\n\n{python}\n\n{task}\n\n{report}".format(**steps)


def on_page_content(html, *, page, **kwargs):
    """Render a usable prompt even with JavaScript disabled."""
    if page.file.src_uri not in {"index.md", "assistant.md"}:
        return html
    folder = DOCS / "downloads"
    skill = (folder / "concord.zip").read_bytes()
    if (folder / "concord-prompt.txt").read_text(encoding="utf-8").strip() != setup_prompt(skill):
        raise ValueError("Stale setup prompt. Run python build_downloads.py")
    if html.count("{{ concord_setup }}") != 1:
        raise ValueError(f"Missing or duplicate setup prompt in {page.file.src_uri}")
    return html.replace("{{ concord_setup }}", setup_prompt(skill, html=True))


def downloads():
    skill = archive(SKILL, [
        "SKILL.md", "agents/openai.yaml", "references/api.md",
        "references/examples.md", "references/dataset.md", "references/api-recipes.md",
        "references/choosing-the-batch.md", "references/large-datasets.md", "references/scfast.md",
        "scripts/dataset_io.py", "scripts/inspect_input.py",
        "scripts/run_concord.py", "scripts/project_cells.py",
        "scripts/scfast_features.py", "scripts/scfast_seurat.R",
    ], prefix="concord/", assets={f"assets/seurat/{f}": R / f for f in R_FILES})
    return {
        "CONCORD-Seurat.zip": archive(R, R_FILES),
        "RunCONCORD.R": (R / "RunCONCORD.R").read_bytes(),
        "concord.zip": skill,
        "concord-prompt.txt": (setup_prompt(skill) + "\n").encode(),
        # Preserve old links while maintaining only one skill and entry point.
        "concord-quickstart.zip": skill,
        "concord-process-dataset.zip": skill,
        "concord-api.txt": (SKILL / "references/api.md").read_bytes(),
        "concord-parameters.json": api_reference(),
    }


def sync(check=False):
    for name, content in downloads().items():
        destination = DOCS / "downloads" / name
        if check:
            if not destination.exists() or destination.read_bytes() != content:
                raise ValueError(f"Stale download {name}. Run python build_downloads.py")
        else:
            destination.write_bytes(content)
    print("Verified downloads" if check else "Refreshed downloads")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true")
    sync(check=parser.parse_args().check)

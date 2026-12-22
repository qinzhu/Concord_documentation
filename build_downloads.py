"""Package reviewed files only, keeping the website in sync with the adjacent checkout."""
import argparse
import ast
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
        "distribution": "concord-sc", "version": version, "published_version": "1.1.0",
        "constructor": "concord.Concord", "parameters": fields,
        "guide": "https://qinzhu.github.io/Concord_documentation/downloads/concord-api.txt",
    }
    return (json.dumps(reference, indent=2, ensure_ascii=False) + "\n").encode()


def downloads():
    skill = archive(SKILL, [
        "SKILL.md", "agents/openai.yaml", "references/api.md",
        "references/examples.md", "references/dataset.md", "references/api-recipes.md",
        "references/choosing-the-batch.md", "references/large-datasets.md",
        "scripts/dataset_io.py", "scripts/inspect_input.py",
        "scripts/run_concord.py", "scripts/project_cells.py",
    ], prefix="concord/", assets={f"assets/seurat/{f}": R / f for f in R_FILES})
    return {
        "CONCORD-Seurat.zip": archive(R, R_FILES),
        "RunCONCORD.R": (R / "RunCONCORD.R").read_bytes(),
        "concord.zip": skill,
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

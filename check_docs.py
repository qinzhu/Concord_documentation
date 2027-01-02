"""Check a local MkDocs build against the neighboring CONCORD checkout."""
import argparse
import ast
from html.parser import HTMLParser
from pathlib import Path
import re
from urllib.parse import unquote, urlsplit

import build_downloads

ROOT = Path(__file__).resolve().parent
DOCS = ROOT / "docs"


def check_options():
    """Compare the public table with constructor arguments and keyword defaults."""
    source = (ROOT.parent / "Concord/src/concord/concord.py").read_text(encoding="utf-8")
    cls = next(n for n in ast.parse(source).body if isinstance(n, ast.ClassDef) and n.name == "Concord")
    init = next(n for n in cls.body if isinstance(n, ast.FunctionDef) and n.name == "__init__")
    params = next(
        n.value for n in init.body
        if isinstance(n, ast.Assign) and ast.unparse(n.targets[0]) == "self.default_params"
    )
    args = init.args
    expected = {p.arg: "Required" for p in args.args[1:]}
    for arg, expr in zip(reversed(args.args), reversed(args.defaults)):
        expected[arg.arg] = ast.literal_eval(expr)
    for kw in params.keywords:
        expected[kw.arg] = "Automatic" if kw.arg == "device" else ast.literal_eval(kw.value)

    guide = (DOCS / "api/configuration.md").read_text(encoding="utf-8")
    found = {}
    for key, value in re.findall(r"^\| `(\w+)` \| ([^|]+?) \|", guide, re.M):
        if key in found:
            raise ValueError(f"Duplicate option {key}")
        found[key] = ast.literal_eval(value.strip("`")) if value.startswith("`") else value
    for key in expected.keys() | found.keys():
        if key not in expected or key not in found or repr(expected[key]) != repr(found[key]):
            raise ValueError(f"Check {key}. Source {expected.get(key)!r}, guide {found.get(key)!r}")
    print(f"Checked {len(found)} constructor entries")


class Page(HTMLParser):
    def __init__(self, path):
        super().__init__()
        self.ids = set()
        self.links = set()
        self.feed(path.read_text(encoding="utf-8"))
        self.close()

    def handle_starttag(self, tag, attrs):
        attrs = dict(attrs)
        if "id" in attrs:
            self.ids.add(attrs["id"])
        if tag == "a" and attrs.get("href"):
            self.links.add(attrs["href"])


def check_site(site):
    pages = {path: Page(path) for path in site.rglob("index.html")}
    problems = []
    # The installer prompt must identify the downloadable skill, including when
    # a visitor has JavaScript disabled or uses the homepage's quick copy.
    skill = (site / "downloads/concord.zip").read_bytes()
    installer = build_downloads.setup_prompt(skill)
    if (site / "downloads/concord-prompt.txt").read_text(encoding="utf-8").strip() != installer:
        problems.append("Downloaded prompt does not match the packaged skill")
    rendered = build_downloads.setup_prompt(skill, html=True)
    for entry, element in (("index.html", "agent-code"), ("assistant/index.html", "setup-prompt")):
        path = site / entry
        if element not in pages[path].ids or rendered not in path.read_text(encoding="utf-8"):
            problems.append(f"Missing or stale setup prompt in {entry}")
    for path, page in pages.items():
        for href in page.links:
            url = urlsplit(href)
            if url.scheme or url.netloc or url.path.startswith("/"):
                continue
            target = (path.parent / unquote(url.path)).resolve() if url.path else path
            if target.is_dir():
                target /= "index.html"
            if not target.is_file() or (
                url.fragment and target in pages and unquote(url.fragment) not in pages[target].ids
            ):
                problems.append(f"Broken link in {path.relative_to(site)} to {href}")

    for md in (DOCS / "api").glob("*.md"):
        page = pages[site / "api" / md.stem / "index.html"]
        for name in re.findall(r"^::: (\S+)", md.read_text(encoding="utf-8"), re.M):
            if name not in page.ids:
                problems.append(f"Missing API entry {name}")
    for nb in (DOCS / "notebooks").glob("*.ipynb"):
        folder = site / "notebooks" / nb.stem
        if nb.name not in pages[folder / "index.html"].links or (folder / nb.name).read_bytes() != nb.read_bytes():
            problems.append(f"Missing or stale download for {nb.name}")
    if problems:
        raise ValueError("\n".join(sorted(problems)))
    print(f"Checked local links, API entries and notebook downloads across {len(pages)} pages")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("site", type=Path, help="Site directory used for mkdocs build")
    options = parser.parse_args()
    check_options()
    build_downloads.sync(check=True)
    check_site(options.site.resolve())

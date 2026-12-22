"""Expose notebook downloads and retain figure descriptions in the HTML guide."""
from html import escape
import json
from pathlib import Path
import re
from urllib.parse import quote

from mkdocs.utils import get_relative_url


def on_page_content(html, *, page, **kwargs):
    """The source file is copied alongside the HTML by mkdocs-jupyter."""
    path = Path(page.file.abs_src_path)
    if path.suffix != ".ipynb":
        return html

    # Some nbconvert lab templates discard the standard image/png alt metadata.
    # Match the actual image bytes so mixed output types cannot shift captions.
    descriptions = {}
    for cell in json.loads(path.read_text(encoding="utf-8"))["cells"]:
        for output in cell.get("outputs", []):
            alt = output.get("metadata", {}).get("image/png", {}).get("alt")
            png = output.get("data", {}).get("image/png")
            if alt and png:
                descriptions["".join(png).strip()] = alt

    placeholder = 'alt="No description has been provided for this image"'

    def describe(match):
        tag = match[0]
        if placeholder in tag:
            png = re.search(r'src="data:image/png;base64,([^"]+)"', tag)
            if png and png[1] in descriptions:
                return tag.replace(placeholder, f'alt="{escape(descriptions[png[1]])}"')
        return tag

    html = re.sub(r"<img [^>]+>", describe, html)
    # Wrap exported figures only, leaving the embedded Plotly library and the
    # downloadable notebook untouched. Load before the inline figure scripts.
    figures = r'Plotly\.newPlot\((?=\s*"[^"]+"\s*,\s*\[)'
    html, count = re.subn(figures, "window.concordFigure(", html)
    if count:
        src = get_relative_url("javascripts/atlas.js", page.url)
        html = f'<script src="{escape(src)}"></script>\n{html}'
    return f'<p><a href="{quote(path.name)}" download>Download this notebook</a></p>\n{html}'

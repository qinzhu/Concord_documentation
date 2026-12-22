"""Bundle each mobile gallery as one HTML file, including a no-script fallback."""
from base64 import b64encode
from pathlib import Path


def on_post_build(*, config, **kwargs):
    site = Path(config.site_dir)
    css = (site / "stylesheets/concord.css").read_text(encoding="utf-8")
    for key, title, image, datasets, credit in (
        ("cbce", "Embryogenesis atlas", "cbce_hcl_embryotime",
         ["worm-density", "worm-webgl", "cbce_hcl", "cbce_knn", "cbce_hcl_detail", "cbce_knn_detail"],
         'Large et al. (2025), doi:10.1126/science.adu8249, and early <i>C. elegans</i> embryos from our collection.'),
        ("huycke", "Mouse intestine development", "huycke_broadct", ["huycke"],
         'Huycke et al. (2024), Cell, S0092-8674(24)00465-3.'),
    ):
        png = (site / f"galleries/{key}/{image}.png").read_bytes()
        note = (
            "The map starts with 48,000 cells. In browsers with gzip decompression it fills in "
            "all 404,089 cells when still. Choose WebGL2 to keep every cell visible during rotation "
            "on supported devices. Tap a point and use + to zoom in on it."
            if key == "cbce" else
            "The interactive view samples 32,000 cells, keeping every category represented. "
            "Use the full dataset to estimate proportions."
        )
        source = "\n".join(
            (site / f"javascripts/{stem}.js").read_text(encoding="utf-8")
            for stem in [*datasets, "atlas"]
        ).replace("</", "<\\/")
        page = f"""<!doctype html>
<html lang="en"><head>
<meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<title>{title} · CONCORD</title>
<style>
{css}
* {{box-sizing:border-box}}
body {{ --md-default-bg-color:white; margin:auto; max-width:940px; padding:16px;
  color:var(--cc-ink); font:16px/1.5 var(--md-text-font); background:var(--md-default-bg-color); }}
h1 {{ font-size:clamp(24px,5vw,36px); line-height:1.14; margin:8px 0; letter-spacing:-.04em }}
p {{margin:8px 0 16px; color:var(--cc-fg)}}
button,select {{cursor:pointer}}
img {{max-width:100%}}
footer {{font-size:14px; margin-top:20px}}
b {{font-weight:800;color:var(--cc-link)}}
</style></head>
<body data-md-color-scheme="default">
<b>CONCORD</b>
<h1>{title}</h1>
<p>Drag sideways to rotate or tap a point to see its annotations.</p>
<div class="cc-chart" data-atlas="{key}">
<img class="cc-fallback" src="data:image/png;base64,{b64encode(png).decode()}" alt="{title} · 3D UMAP">
</div>
<footer>
<p>{note} The map shows a 3D UMAP of CONCORD coordinates.</p>
<p>{credit}</p>
<p>CONCORD · Gartner Lab, UCSF · doi:10.1038/s41587-025-02950-z</p>
</footer>
<script>{source}</script>
</body></html>"""
        (site / f"downloads/concord-{key}.html").write_text(page, encoding="utf-8")

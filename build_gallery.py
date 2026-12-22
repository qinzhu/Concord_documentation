"""Build the portable gallery from existing Plotly exports with NumPy and SciPy."""
import argparse
import base64
import gzip
import json
from pathlib import Path

import numpy as np
from scipy.spatial import ConvexHull

DOCS = Path(__file__).resolve().parent / "docs"
SAMPLE = 32_000
WORM_PREVIEW = 48_000
VIEWS = {
    "cbce_hcl": ("embryotime", "broad", "species", "ct_or_lin"),
    "cbce_knn": ("embryotime", "broad", "species", "ct_or_lin"),
    "huycke": ("broadct", "phase", "zone", "stage", "lane"),
}


def read_export(prefix, name):
    path = DOCS / "galleries" / prefix.split("_")[0] / f"{prefix}_{name}.html"
    text = path.read_text(encoding="utf-8").rsplit("Plotly.newPlot(", 1)[1]
    text = text[text.index("["):]
    traces, end = json.JSONDecoder().raw_decode(text)
    layout, _ = json.JSONDecoder().raw_decode(text[end:].lstrip(", \n\t"))
    return traces, layout


def decode(values):
    if isinstance(values, dict):
        return np.frombuffer(base64.b64decode(values["bdata"]), dtype=values["dtype"])
    return np.asarray(values)


def encode(values):
    return base64.b64encode(values.tobytes()).decode("ascii")


def align(prefix, name):
    """Plotly groups cells by label in each export. Join on the exact XYZ triples."""
    traces, layout = read_export(prefix, name)
    coords = [np.column_stack([decode(t[k]) for k in "xyz"]) for t in traces]
    xyz = np.concatenate(coords)
    order = np.lexsort(xyz.T)
    points = xyz[order]
    if not np.isfinite(points).all() or np.any(np.all(points[1:] == points[:-1], axis=1)):
        raise ValueError(f"Cannot align ambiguous positions in {prefix}/{name}")
    if name == "embryotime":
        values = decode(traces[0]["marker"]["color"])[order]
        scale = layout["coloraxis"]["colorscale"]
        if not np.allclose([v for v, _ in scale], np.linspace(0, 1, len(scale))):
            raise ValueError("Expected evenly spaced time palette")
        meta = {"ramp": [color for _, color in scale],
                "range": [float(np.nanmin(values)), float(np.nanmax(values))]}
        # Preserve fractional time annotations. Missing times get a separate code.
        observed = np.unique(values[np.isfinite(values)])
        meta["times"] = observed.tolist()
        codes = np.searchsorted(observed, values)
    else:
        meta = {"groups": [[t["name"], t["marker"]["color"]] for t in traces]}
        codes = np.repeat(np.arange(len(traces)), [len(c) for c in coords])[order]
    return points, codes.astype("<u2"), meta


def worm_data(xyz, columns, layers, rows):
    """The preview and its complement share the same origin, scale and labels."""
    time, broad, species, lineage = (columns[k] for k in VIEWS["cbce_hcl"])
    if time.max() >= 256 or broad.max() >= 8 or species.max() >= 2 or lineage.max() >= 1024:
        raise ValueError("Update the atlas encoding for the new number of labels")
    # One byte for the time index, two for three categorical annotations.
    labels = (lineage | (broad << 10) | (species << 13)).astype("<u2")
    missing = np.ones(len(xyz), dtype=bool)
    missing[rows] = False
    rest = np.flatnonzero(missing)
    if len(rest) + len(rows) != len(xyz):
        raise ValueError("Duplicate preview cell")

    def pack(indices):
        # Separate coordinate planes compress well in the existing sorted order.
        return (xyz[indices].T.tobytes() + labels[indices].tobytes()
                + time[indices].astype("u1").tobytes())

    preview = {"total": len(xyz), "layers": layers,
               "packed": base64.b64encode(pack(rows)).decode("ascii")}
    # Fix the OS header byte to keep gzip output reproducible across platforms.
    compressed = bytearray(gzip.compress(pack(rest), compresslevel=6, mtime=0))
    compressed[9] = 255
    return preview, base64.b64encode(compressed).decode("ascii")


def build(prefix, names):
    columns, layers = {}, {}
    reference = None
    for name in names:
        xyz, columns[name], layers[name] = align(prefix, name)
        if reference is None:
            reference = xyz
        elif not np.array_equal(xyz, reference):
            raise ValueError(f"Unmatched coordinates in {prefix}/{name}")

    # Keep at least one representative per category and sample the rest uniformly.
    rng = np.random.default_rng(42)
    order = rng.permutation(len(reference))
    keep = np.zeros(len(order), dtype=bool)
    for name, values in columns.items():
        if "groups" in layers[name]:
            _, first = np.unique(values[order], return_index=True)
            keep[first] = True
    worms = prefix.startswith("cbce_")
    count = WORM_PREVIEW if worms else SAMPLE
    if worms:
        # Every orthographic projection reaches its extrema on the hull. Keeping
        # these vertices lets us skip the remaining cells without a framing jump.
        coords = reference.astype(np.float64)
        coords -= (coords.min(0) + coords.max(0)) / 2
        coords = np.rint(coords * 2000)
        if np.abs(coords).max() > 32767:
            raise ValueError("Coordinate overflow")
        coords = coords.astype("<i2")
        boundary = np.zeros(len(order), dtype=bool)
        boundary[ConvexHull(coords).vertices] = True
        keep |= boundary[order]
    if keep.sum() > count or len(order) < count:
        raise ValueError("More groups than preview positions")
    keep[np.flatnonzero(~keep)[:count - keep.sum()]] = True
    rows = order[keep]
    rng.shuffle(rows)
    if worms:
        return worm_data(coords, columns, layers, rows)
    # A common scale for all axes preserves the 3D geometry. Center before rounding.
    sample = reference[rows].astype(np.float64)
    sample -= (sample.min(axis=0) + sample.max(axis=0)) / 2
    rounded = np.rint(sample * 2000)
    if np.abs(rounded).max() > 32767:
        raise ValueError("Preview coordinate overflow")
    for name, codes in columns.items():
        values = codes[rows]
        if len(np.unique(values)) != len(np.unique(codes)) and "groups" in layers[name]:
            raise ValueError(f"Missing groups in {name}")
        layers[name]["values"] = encode(values)
    data = {"total": len(reference), "xyz": encode(rounded.astype("<i2")), "layers": layers}
    return data, None


def write_asset(key, data, check):
    target = DOCS / "javascripts" / (key + ".js")
    payload = json.dumps(data, separators=(",", ":"), allow_nan=False)
    source = f'// Generated with build_gallery.py from {key} Plotly exports.\nwindow.{key} = {payload};\n'
    if check:
        if target.read_text(encoding="utf-8") != source:
            raise SystemExit(f"Stale file {target.name}")
    else:
        target.write_text(source, encoding="utf-8")
    print(f"{key}  {len(source):,} bytes")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true", help="Fail on stale preview data")
    args = parser.parse_args()
    for key, columns in VIEWS.items():
        preview, detail = build(key, columns)
        write_asset(key, preview, args.check)
        if detail:
            write_asset(key + "_detail", detail, args.check)

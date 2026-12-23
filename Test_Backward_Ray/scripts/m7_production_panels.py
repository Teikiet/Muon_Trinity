#!/usr/bin/env python3
"""Three-panel production heatmaps: method A, method B and their paired ratio.

Same layout as plot/m7_c8_m4/canonical_impact_m.png (A | B | A/B ratio) but on
the production detector-plane photons (telescope pointing zenith vs emission
altitude).  Metrics: impact position error, arrival direction error, optical
path error and arrival time error.  Pairs: M5 vs M4 (800 nodes, launch-only)
and M4 vs C8.  Cells show the maximum absolute error over the method's own
answers; the ratio uses the photons answered by both and ratio < 1 favors the
first-named method.
"""
import argparse
import glob
from pathlib import Path
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LogNorm
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from scripts import m7_production_collect as collect
from scripts.telescope_hybrid_maps import _edges
from tbr.exact_tracer import C_LIGHT

PAIRS = {
    "M5_vs_M4": dict(a="m5", b="m4_800", a_label="M5 256-node",
                     b_label="M4 800 (launch-only)", a_short="M5", b_short="M4"),
    "M4_vs_C8": dict(a="m4_800", b="c8", a_label="M4 800 (launch-only)",
                     b_label="C8 (1 m export)", a_short="M4", b_short="C8"),
}
METRICS = {
    "impact_m": dict(title="Impact position error (m)", field="impact", factor=1.0, gate=None),
    "direction_deg": dict(title="Arrival direction error (degrees)", field="direction",
                          factor=1.0, gate=None),
    "optical_m": dict(title="Optical-path error (m)", field="optical", factor=1.0,
                      gate=0.03),
    "time_ns": dict(title="Arrival time error (ns)", field="optical",
                    factor=1e9 / C_LIGHT, gate=0.03 * 1e9 / C_LIGHT),
}


def reduce_cells(data, results, pair, metric, angles, heights):
    spec = METRICS[metric]
    ra, rb = results[pair["a"]], results[pair["b"]]
    ea = np.where(ra["answered"], ra[spec["field"]] * spec["factor"], np.nan)
    eb = np.where(rb["answered"], rb[spec["field"]] * spec["factor"], np.nan)
    theta_index = data["theta_index"].astype(int)
    height_index = np.searchsorted(heights, data["height_m"]).astype(int)
    cell = height_index * len(angles) + theta_index
    ga = np.full((len(heights), len(angles)), np.nan)
    gb = np.full_like(ga, np.nan)
    ratio = np.full_like(ga, np.nan)
    for k in np.unique(cell):
        mask = cell == k
        j, i = divmod(int(k), len(angles))
        va, vb = ea[mask], eb[mask]
        fa, fb = np.isfinite(va), np.isfinite(vb)
        if fa.any():
            ga[j, i] = np.max(va[fa])
        if fb.any():
            gb[j, i] = np.max(vb[fb])
        paired = fa & fb
        if paired.any():
            left, right = np.max(va[paired]), np.max(vb[paired])
            ratio[j, i] = max(left, 1e-16) / max(right, 1e-16)
    return ga, gb, ratio


def panel_figure(path, grids, labels, xe, ye, title, note, norm, gate, zoom):
    fig, axes = plt.subplots(1, 3, figsize=(15.5, 4.4), layout="constrained")
    fig.suptitle(f"{title}\n{note}", fontsize=12)
    for i, (g, label) in enumerate(zip(grids, labels)):
        ax = axes[i]
        ax.set_facecolor("#e1e1e1")
        if i < 2:
            cmap, this_norm, marker = "turbo", norm, gate
        else:
            cmap, this_norm, marker = "RdBu_r", LogNorm(0.01, 100), 1.0
        mesh_data = np.maximum(g, this_norm.vmin) if isinstance(this_norm, LogNorm) else g
        mesh = ax.pcolormesh(xe, ye, mesh_data, shading="flat", cmap=cmap, norm=this_norm)
        ax.set_yscale("log")
        ax.set_xlim((85, 101) if zoom else (0, 100))
        ax.set_xlabel("Telescope pointing zenith (degrees)")
        ax.set_ylabel("Emission altitude (km)")
        ax.set_title(f"{label} · {85 if zoom else 0}°–{101 if zoom else 100}°", fontsize=9)
        ax.axhline(2.944, color="#474747", ls=":", lw=0.7)
        ax.axvline(90, color="#474747", ls="--", lw=0.7)
        if not np.isfinite(g).any():
            ax.text(.5, .5, "No comparable data", transform=ax.transAxes, ha="center")
        bar = fig.colorbar(mesh, ax=ax, pad=.02)
        if marker is not None and this_norm.vmin <= marker <= this_norm.vmax:
            bar.ax.axhline(marker, color="black", lw=1)
    fig.savefig(path, dpi=150)
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--shards", required=True,
                        help="Glob for the bench shards, e.g. '.../bench_task_*.npz'")
    parser.add_argument("--archive", type=Path, required=True)
    parser.add_argument("--plots", type=Path, default=ROOT / "plot" / "m7_production")
    parser.add_argument("--m4", default="m4_800")
    args = parser.parse_args()
    paths = sorted(glob.glob(args.shards))
    if not paths:
        raise SystemExit(f"no shards match {args.shards}")
    data = collect.load_shards(paths)
    with np.load(args.archive) as z:
        angles = np.asarray(z["theta_deg"], float)
        heights = np.asarray(z["height_m"], float)
    results = {key: collect.compute(data, key) for key in {"c8", "m5", args.m4}}
    xe, ye = _edges(angles), _edges(heights / 1000.0, True)
    args.plots.mkdir(parents=True, exist_ok=True)
    for pair_name, base_pair in PAIRS.items():
        pair = dict(base_pair)
        if pair["a"].startswith("m4_"):
            pair["a"] = args.m4
            pair["a_label"] = args.m4.replace("m4_", "M4 ") + " (launch-only)"
        if pair["b"].startswith("m4_"):
            pair["b"] = args.m4
            pair["b_label"] = args.m4.replace("m4_", "M4 ") + " (launch-only)"
        for metric, spec in METRICS.items():
            ga, gb, ratio = reduce_cells(data, results, pair, metric, angles, heights)
            finite = np.r_[ga[np.isfinite(ga)], gb[np.isfinite(gb)]]
            positive = finite[finite > 0]
            lo = max(1e-14, float(np.min(positive, initial=1.0)) * 0.5,
                     float(np.max(positive, initial=1.0)) * 1e-9)
            hi = max(lo * 10, float(np.max(positive, initial=1.0)))
            norm = LogNorm(lo, hi)
            note = (f"Maximum absolute error per cell · ratio {pair['a_short']}/"
                    f"{pair['b_short']} on paired answers · ratio < 1 favors "
                    f"{pair['a_short']} · gray = no answer")
            for zoom, suffix in ((False, ""), (True, "_zoom")):
                path = args.plots / f"production_{pair_name}_{metric}{suffix}.png"
                panel_figure(path, [ga, gb, ratio],
                             [pair["a_label"], pair["b_label"],
                              f"{pair['a_short']} / {pair['b_short']} ratio"],
                             xe, ye, f"Production photons · {pair['a_short']} vs "
                             f"{pair['b_short']} · {spec['title']}", note, norm,
                             spec["gate"], zoom)
            print("wrote", pair_name, metric, flush=True)


if __name__ == "__main__":
    main()


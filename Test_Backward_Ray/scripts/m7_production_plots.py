#!/usr/bin/env python3
"""Plot the production comparison of C8, M4 (500/800 nodes, launch-only) and M5."""
import argparse
import csv
from pathlib import Path
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LogNorm, ListedColormap, BoundaryNorm
from matplotlib.patches import Patch
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from scripts.telescope_hybrid_maps import _edges

METHODS = ("c8", "m4_500", "m4_800", "m5")
CERT = ("c8_cert", "m4_500_cert", "m4_800_cert")
LABELS = {"c8": "C8 (1 m export)", "m4_500": "M4 500 nodes (launch-only)",
          "m4_800": "M4 800 nodes (launch-only)", "m5": "M5 256 nodes",
          "c8_cert": "C8 certified continuation", "m4_500_cert": "M4 500 certified",
          "m4_800_cert": "M4 800 certified"}
BEST_COLORS = {"none": "#777777", "c8": "#008baa", "m4_500": "#b35c16",
               "m4_800": "#d6bc4f", "m5": "#09712c"}
BEST_ORDER = ("none", "c8", "m4_500", "m4_800", "m5")


def read_csv(path):
    with path.open() as fh:
        return list(csv.DictReader(fh))


def num(v):
    try:
        return float(v)
    except (TypeError, ValueError):
        return np.nan


def image(path, grids, titles, xe, ye, title, note, norm, cmap="turbo",
          categorical=False, classes=None, colors=None):
    n = len(grids)
    fig, axes = plt.subplots(n, 2, squeeze=False, figsize=(11.4, 2.7 * n),
                             layout="constrained")
    fig.suptitle(f"{title}\n{note}", fontsize=12)
    mesh = None
    for i, (g, label) in enumerate(zip(grids, titles)):
        for j, zoom in enumerate((False, True)):
            ax = axes[i, j]
            ax.set_facecolor("#e1e1e1")
            mesh_data = np.maximum(g, norm.vmin) if isinstance(norm, LogNorm) else g
            mesh = ax.pcolormesh(xe, ye, mesh_data, shading="flat", cmap=cmap, norm=norm)
            ax.set_yscale("log")
            ax.set_xlim((85, 101) if zoom else (0, 100))
            ax.set_xlabel("Telescope pointing zenith (degrees)")
            ax.set_ylabel("Emission altitude (km)")
            ax.set_title(f"{label} · {85 if zoom else 0}°–{101 if zoom else 100}°", fontsize=9)
            ax.axhline(2.944, color="#474747", ls=":", lw=0.7)
            ax.axvline(90, color="#474747", ls="--", lw=0.7)
            if not np.isfinite(g).any():
                ax.text(.5, .5, "No comparable data", transform=ax.transAxes, ha="center")
    if categorical:
        handles = [Patch(facecolor=colors[k], label=k) for k in classes]
        fig.legend(handles=handles, loc="outside lower center", ncol=len(classes), fontsize=8)
    elif mesh is not None:
        fig.colorbar(mesh, ax=axes, pad=.02)
    fig.savefig(path, dpi=150)
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--results", type=Path, default=ROOT / "results")
    parser.add_argument("--plots", type=Path, default=ROOT / "plot" / "m7_production")
    parser.add_argument("--archive", type=Path, required=True)
    args = parser.parse_args()
    args.plots.mkdir(parents=True, exist_ok=True)
    cells = read_csv(args.results / "M7_production_cells.csv")
    regions = read_csv(args.results / "M7_production_regions.csv")
    with np.load(args.archive) as z:
        angles = np.asarray(z["theta_deg"], float)
        heights = np.asarray(z["height_m"], float)
    xe, ye = _edges(angles), _edges(heights / 1000.0, True)
    full = np.full((len(heights), len(angles)), np.nan)

    def grid(column, divide=None):
        g = full.copy()
        denom = full.copy() if divide is not None else None
        for r in cells:
            g[int(r["height_index"]), int(r["theta_index"])] = num(r[column])
            if denom is not None:
                denom[int(r["height_index"]), int(r["theta_index"])] = num(r[divide])
        if denom is not None:
            g = np.where(denom > 0, g / denom, np.nan)
        return g

    labels = [LABELS[m] for m in METHODS]
    image(args.plots / "production_optical_error.png",
          [grid(f"{m}_max_optical_m") for m in METHODS], labels, xe, ye,
          "Optical-path error at the telescope plane (straight production route)",
          "Maximum |δL_opt| per cell · strict gate 3 cm · gray = no data",
          LogNorm(1e-6, 1.0))
    image(args.plots / "production_optical_certified.png",
          [grid(f"{m}_max_optical_m") for m in CERT],
          [LABELS[m] for m in CERT], xe, ye,
          "Optical-path error with the certified DOP853 sphere-to-plane continuation",
          "Accuracy diagnostic (same table, DOP853 continuation) · strict gate 3 cm",
          LogNorm(1e-6, 1.0))
    image(args.plots / "production_coverage.png",
          [grid(f"{m}_answered", divide="photons") for m in METHODS], labels, xe, ye,
          "Fraction of photons answered by each method",
          "Answered without fallback · gray = no data", plt.Normalize(0, 1), cmap="viridis")
    image(args.plots / "production_over_3cm.png",
          [grid(f"{m}_over_3cm", divide=f"{m}_answered") for m in METHODS], labels, xe, ye,
          "Fraction of answered photons above the 3 cm optical-path gate",
          "Straight production route · gray = no data", plt.Normalize(0, 1), cmap="inferno")
    image(args.plots / "production_wrong_crossings.png",
          [grid(f"{m}_wrong", divide=f"{m}_answered") for m in METHODS], labels, xe, ye,
          "Fraction of answered photons with a wrong plane crossing (>1 m)",
          "Straight production route · gray = no data", plt.Normalize(0, 1), cmap="inferno")
    image(args.plots / "production_runtime.png",
          [grid(f"{m}_median_complete_ns") / 1000.0 for m in METHODS], labels, xe, ye,
          "Complete route runtime including M5 fallback (µs per photon)",
          "Median per cell · same harness · gray = no data", LogNorm(0.1, 1e5))
    image(args.plots / "production_fallback.png",
          [grid(f"{m}_fallback_share") for m in METHODS], labels, xe, ye,
          "Share of photons routed to the M5 fallback",
          "Fraction of cell photons refused or ambiguous · gray = no data",
          plt.Normalize(0, 1), cmap="magma")
    best_grid = full.copy()
    best_idx = {k: i for i, k in enumerate(BEST_ORDER)}
    for r in cells:
        best_grid[int(r["height_index"]), int(r["theta_index"])] = best_idx.get(r["best_method"], 0)
    image(args.plots / "production_best_method.png", [best_grid], ["Best method per cell"],
          xe, ye,
          "Best method per cell: clears the strict gate and has the lowest complete runtime",
          "Categories: none, C8, M4 500, M4 800, M5 (complete routes include fallback)",
          BoundaryNorm(np.arange(-.5, len(BEST_ORDER)), len(BEST_ORDER)),
          cmap=ListedColormap([BEST_COLORS[k] for k in BEST_ORDER]),
          categorical=True, classes=BEST_ORDER, colors=BEST_COLORS)
    zbins = sorted({r["region_value"] for r in regions if r["region_type"] == "zenith_bin"},
                   key=lambda s: float(s.split("-")[0]))
    fig, axes = plt.subplots(1, 3, figsize=(15, 4.2), layout="constrained")
    for key in METHODS + CERT:
        rows = [r for r in regions if r["region_type"] == "zenith_bin" and r["method"] == key]
        rows = sorted(rows, key=lambda r: float(r["region_value"].split("-")[0]))
        x = np.arange(len(rows))
        axes[0].plot(x, [num(r["p95_optical_m"]) for r in rows], marker="o", label=LABELS[key])
        axes[1].plot(x, [num(r["median_complete_ns"]) / 1000.0 for r in rows],
                     marker="o", label=LABELS[key])
        axes[2].plot(x, [num(r["fallback_share"]) for r in rows], marker="o", label=LABELS[key])
    for ax, title in zip(axes, ("95th percentile optical error (m)",
                                "Median complete runtime (µs)", "Fallback share")):
        ax.set_yscale("log")
        ax.set_xticks(np.arange(len(zbins)))
        ax.set_xticklabels(zbins, rotation=30, ha="right")
        ax.set_title(title)
        ax.set_xlabel("Telescope pointing zenith bin (deg)")
        ax.grid(alpha=0.3)
    axes[0].legend(fontsize=6, ncol=2)
    fig.suptitle("Production performance by telescope pointing zenith", fontsize=12)
    fig.savefig(args.plots / "production_by_zenith.png", dpi=150)
    plt.close(fig)
    lines = ["# Production comparison plots", "",
             "C8 and M4 receive only emission position, unit direction, wavelength and",
             "the exact detector geometry. M4 solves the arrival angle and selects the",
             "branch from the invariant; M5 is the 256-node plane transport. The timed",
             "production route is the compiled straight sphere-to-plane projection with",
             "M5 fallback; the certified DOP853 continuation is the accuracy diagnostic.",
             "M4 uses 500 and 800 angular nodes at the production stored heights with the",
             "between-height correction. C8 uses the smooth primary exported at 1 m.",
             "The historical `plot/m7_c8_m4` maps are the M4 lookup with known arrival angle.",
             "", "| Plot | What it shows |", "|---|---|"]
    for name, desc in (
        ("production_optical_error.png", "Maximum optical-path error per cell (straight route)"),
        ("production_optical_certified.png", "Same with the certified DOP853 continuation"),
        ("production_coverage.png", "Answered fraction without fallback"),
        ("production_over_3cm.png", "Fraction of answers above 3 cm"),
        ("production_wrong_crossings.png", "Fraction of answers landing >1 m from the reference"),
        ("production_runtime.png", "Median complete route time including fallback"),
        ("production_fallback.png", "Share routed to M5"),
        ("production_best_method.png", "Best method per cell (clears gate and fastest)"),
        ("production_by_zenith.png", "Per-zenith error, runtime and fallback share"),
    ):
        lines.append(f"| [{name}]({name}) | {desc} |")
    (args.plots / "README.md").write_text("\n".join(lines) + "\n")
    print("wrote", args.plots, flush=True)


if __name__ == "__main__":
    main()



#!/usr/bin/env python3
"""Three-panel production heatmaps on the canonical emission-plane axes.

Reuses m7_c8_m4_maps.compare/image and the canonical plotting cell from
m5b_plot_map._namespace(): x = horizontal distance (R_E+h) sin(phi) and
y = Cartesian vertical height (R_E+h) cos(phi) - R_E, with the zenith dash
lines and the ground/top arcs.  The photons are the production detector-plane
rays (launch-only M4 800, C8 1 m straight route, M5 256-node).  Pairs:
M5 vs M4 and M4 vs C8; metrics: impact, direction, optical path, arrival time.
"""
import argparse
import glob
from pathlib import Path
import sys

import numpy as np
from matplotlib.patches import Patch

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from scripts import m7_c8_m4_maps as legacy
from scripts import m7_production_collect as collect
from scripts.m5b_plot_map import _namespace
from tbr.atmosphere import EARTH_RADIUS_M
from tbr.exact_tracer import C_LIGHT

PAIRS = {
    "M5_vs_M4": dict(a="m5", b="m4_800",
                     labels=["M5 256-node", "M4 800 (launch-only)", "M5 / M4 ratio"],
                     ratio_note="ratio <1 favors M5"),
    "M4_vs_C8": dict(a="m4_800", b="c8",
                     labels=["M4 800 (launch-only)", "C8 (1 m export)", "M4 / C8 ratio"],
                     ratio_note="ratio <1 favors M4"),
}
METRICS = ("impact_m", "direction_urad", "optical_m", "time_ns")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--shards", required=True,
                        help="Glob for the bench shards, e.g. '.../bench_task_*.npz'")
    parser.add_argument("--plots", type=Path, default=ROOT / "plot" / "m7_production")
    parser.add_argument("--results", type=Path,
                        default=Path("/scratch/general/vast/u1520754/tbr/m7_prod/panels_csv"))
    parser.add_argument("--m4", default="m4_800")
    args = parser.parse_args()
    paths = sorted(glob.glob(args.shards))
    if not paths:
        raise SystemExit(f"no shards match {args.shards}")
    data = collect.load_shards(paths)
    ns = _namespace()
    ns["LINE_OBS_H_KM"] = 2.944
    xe, ye = ns["PLOT_XEDGES"], ns["PLOT_ZEDGES"]
    launch_km = data["launch"] / 1000.0
    r_e_km = EARTH_RADIUS_M / 1000.0
    x = np.hypot(launch_km[:, 0], launch_km[:, 1])
    z = launch_km[:, 2] - r_e_km
    cells = legacy.cell_index(x, z, xe, ye)
    keys = {k for pair in PAIRS.values() for k in (pair["a"], pair["b"])}
    keys = {(args.m4 if k.startswith("m4_") else k) for k in keys}
    results = {k: collect.compute(data, k) for k in keys}
    args.plots.mkdir(parents=True, exist_ok=True)
    args.results.mkdir(parents=True, exist_ok=True)
    n = len(data["row_id"])
    for pair_name, base in PAIRS.items():
        pair = dict(base)
        a = args.m4 if pair["a"].startswith("m4_") else pair["a"]
        b = args.m4 if pair["b"].startswith("m4_") else pair["b"]
        if a != pair["a"]:
            pair["labels"][1] = pair["labels"][1].replace("800", args.m4.split("_")[1])
        if b != pair["b"]:
            pair["labels"][1] = pair["labels"][1].replace("800", args.m4.split("_")[1])
        ra, rb = results[a], results[b]
        error = np.full((n, 2, len(METRICS)), np.nan)
        for j, r in enumerate((ra, rb)):
            ans = r["answered"]
            error[:, j, 0] = np.where(ans, r["impact"], np.nan)
            error[:, j, 1] = np.where(ans, r["direction"] * np.pi / 180.0 * 1e6, np.nan)
            error[:, j, 2] = np.where(ans, r["optical"], np.nan)
            error[:, j, 3] = np.where(ans, r["optical"] * 1e9 / C_LIGHT, np.nan)
        status = np.column_stack((~ra["answered"], ~rb["answered"])).astype(int)
        runtime = np.full((n, 2), np.nan)
        labels = pair["labels"]

        def decorate(ax, title, _):
            ns["decorate_axes"](ax, title, ns["ZENITH_LINES_DEG"], ns["LINE_OBS_H_KM"])
            ax.get_legend().remove()
            if title == labels[0]:
                handles, names = ax.get_legend_handles_labels()
                ax.legend([*handles, Patch(facecolor="#e1e1e1")], [*names, "No data"],
                          loc="upper right", framealpha=.85, fontsize=7)

        legacy.compare(pair_name, error, status, runtime, cells, xe, ye, METRICS, np.mean,
                       args.plots, args.results, decorate, labels=labels,
                       ratio_note=pair["ratio_note"], make_extra=False,
                       prefix="Production photons · ")
        print("wrote", pair_name, flush=True)


if __name__ == "__main__":
    main()

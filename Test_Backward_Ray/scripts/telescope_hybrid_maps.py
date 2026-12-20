"""Render the detector-plane hybrid scan with the M5b heat-map primitives."""

import argparse
import csv
from pathlib import Path
import sys

import matplotlib.pyplot as plt
from matplotlib.colors import BoundaryNorm, ListedColormap, LogNorm
from matplotlib.patches import Patch
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from scripts.m5b_plot_map import _namespace

LABELS = ("Arrival position", "Arrival direction", "Geometric travel path", "Arrival time",
          "Absorption probability", "Optical depth")
UNITS = ("cm", "degrees", "cm", "ns", "percentage points", "% relative")
SCALES = (100, 1, 100, 1, 1, 100)
GATE_METRICS = (0, 1, 3, 5)
ROUTES = ("No reachable sample", "Use M5 · M4 coverage gap", "Use M5 · M4 accuracy failure",
          "M4 accurate · speed unconfirmed", "M4 accurate and faster", "Review · fallback unverified")
COLOURS = ("#bdbdbd", "#653b88", "#d05b45", "#edd48a", "#147854", "#25394b")


def _edges(values, logarithmic=False):
    v = np.log(values) if logarithmic else values
    center = (v[1:] + v[:-1]) / 2
    edges = np.r_[2 * v[0] - center[0], center, 2 * v[-1] - center[-1]]
    return np.exp(edges) if logarithmic else edges


def aggregate(data):
    """Worst accuracy and matched median runtime by actual sampled cell."""
    dims = (data["height_m"].size, data["theta_deg"].size)
    flat = np.ravel_multi_index((data["height_index"], data["theta_index"]), dims)
    indices = np.argsort(flat, kind="stable")
    cells, offsets = np.unique(flat[indices], return_index=True)
    group = np.split(indices, offsets[1:])
    errors = np.full((2, *dims, len(LABELS)), np.nan)
    runtimes = np.full((4, *dims), np.nan)
    counts = np.zeros(dims, int)
    available = np.zeros((2, *dims), int)
    routes = np.zeros(dims, int)
    m4_ok = data["m4_status"] == "ok"
    m5_ok = data["m5_status"] == "hit"
    for flat_index, ids in zip(cells, group):
        z, a = np.unravel_index(flat_index, dims)
        counts[z, a] = len(ids)
        passes = []
        for m, (key, found, aperture) in enumerate(
            (("m4_error", m4_ok, data["m4_hit"]), ("m5_error", m5_ok, data["m5_hit"]))
        ):
            good = found[ids] & np.isfinite(data[key][ids]).all(axis=1)
            available[m, z, a] = good.sum()
            if good.any():
                errors[m, z, a] = data[key][ids[good]].max(axis=0)
            hit_correct = np.array_equal(aperture[ids], data["reference_hit"][ids])
            passes.append(good.all() and hit_correct
                          and np.all(errors[m, z, a, GATE_METRICS] <= data["limits"]))
        paired = ids[np.logical_and.reduce(
            [np.isfinite(data["lookup_us"][ids]), np.isfinite(data["m4_plane_us"][ids]),
             np.isfinite(data["m5_plane_us"][ids])])]
        if paired.size:
            for j, key in enumerate(("lookup_us", "m4_plane_us", "m5_plane_us")):
                runtimes[j, z, a] = np.median(data[key][paired])
            runtimes[3, z, a] = np.median(data["m5_plane_us"][paired] / data["m4_plane_us"][paired])
        if passes[0]:
            routes[z, a] = 4 if paired.size == ids.size and np.all(
                data["m4_plane_us"][paired] < data["m5_plane_us"][paired]) else 3
        elif not passes[1]:
            routes[z, a] = 5
        elif available[0, z, a] != counts[z, a]:
            routes[z, a] = 1
        else:
            routes[z, a] = 2
    return errors, runtimes, counts, available, routes


def write_cells(path, d, errors, runtimes, counts, available, routes):
    fields = ["zenith_deg", "emission_height_m", "reachable_samples", "m4_answers", "m5_answers",
              "classification", "m4_sphere_lookup_us", "m4_plane_us", "m5_plane_us",
              "median_m5_over_m4_plane_speedup"]
    fields += [f"{method}_{metric}_max" for method in ("m4", "m5") for metric in d["metrics"]]
    with path.open("w", newline="") as fh:
        writer = csv.writer(fh)
        writer.writerow(fields)
        for z, h in enumerate(d["height_m"]):
            for a, angle in enumerate(d["theta_deg"]):
                writer.writerow([angle, h, counts[z, a], *available[:, z, a],
                                 ROUTES[routes[z, a]], *runtimes[:, z, a], *errors[:, z, a].ravel()])


def _lognorm(values, gate=None):
    good = values[np.isfinite(values) & (values > 0)]
    if good.size == 0:
        return LogNorm(1e-12, 1e-10)
    lower = max(float(good.min()), float(good.max()) * 1e-8)
    upper = float(good.max())
    if gate is not None:
        lower, upper = min(lower, gate / 10), max(upper, gate * 1.001)
    lower = 10.0 ** np.floor(np.log10(lower))
    upper = max(10.0 ** np.ceil(np.log10(upper)), lower * 10)
    return LogNorm(lower, upper)


def format_axes(ax, title, zoom, y_edges):
    ax.set_title(title, fontsize=11)
    ax.set_yscale("log")
    ax.set_ylim(y_edges[0], y_edges[-1])
    ax.set_xlim(85 if zoom else 0, 96 if zoom else 100)
    ax.axvline(90, ls="--", lw=0.75, color="white", alpha=0.75)
    ax.axhline(2.944, ls=":", lw=0.8, color="white", alpha=0.7)
    ax.set_xlabel("Nominal plane arrival sight zenith (°)")
    ax.set_ylabel("Production height above sea level (km)")


def panel_figure(ns, fields, titles, quantity, unit, path, reachable, counts, notes, gate=None,
                 speed_row=False):
    norm_all = _lognorm(np.asarray(fields[:-1] if speed_row else fields), gate)
    y_edges = ns["PLOT_ZEDGES"]
    fig, axes = plt.subplots(len(fields), 2, figsize=(12, 3.5 * len(fields)), squeeze=False,
                             layout="constrained")
    for i, value in enumerate(fields):
        ratio = speed_row and i == len(fields) - 1
        norm = _lognorm(value, 1.0) if ratio else norm_all
        for j, ax in enumerate(axes[i]):
            ax.set_facecolor("black")
            shown = np.where(np.isfinite(value), np.maximum(value, norm.vmin), np.nan)
            ns["_draw_map"](ax, shown, counts, reachable, "turbo", norm)
            format_axes(ax, f"{titles[i]} · {'85°–96°' if j else '0°–100°'}", bool(j), y_edges)
        cbar = ns["_make_log_colorbar"](
            fig, list(axes[i]), norm, "turbo", "M5 / M4 (×)" if ratio else unit)
        marker = 1.0 if ratio else gate
        if marker is not None:
            cbar.ax.axhline(marker, color="black", linewidth=1.8)
    if gate is not None:
        quantity += f" (limit {gate:g} {unit})"
    fig.suptitle(quantity, fontsize=15)
    fig.legend(handles=[
        Patch(facecolor="#bdbdbd", label="No reachable ray in the tested cell"),
        Patch(facecolor="black", label="Answer or timing unavailable"),
        Patch(facecolor="white", edgecolor="0.5", label=notes),
    ], loc="outside lower center", fontsize=8, ncol=3)
    fig.savefig(path, dpi=150)
    plt.close(fig)


def draw(d, errors, runtimes, counts, routes, out):
    ns = _namespace()
    z_edges = _edges(d["height_m"] / 1000, True)
    z_edges[[0, -1]] = d["height_m"][[0, -1]] / 1000
    ns.update(PLOT_XEDGES=_edges(d["theta_deg"]), PLOT_ZEDGES=z_edges,
              MIN_COUNT=1, _upsample_field=lambda *a, **kw: None, CBAR_DECADE_STEP=1)
    reachable = counts > 0
    full_gates = dict(zip(GATE_METRICS, d["limits"]))
    for i, (label, unit, factor, key) in enumerate(zip(LABELS, UNITS, SCALES, d["metrics"])):
        panel_figure(ns, errors[..., i] * factor, ("Cached M4", "M5"),
                     f"{label} error at the detector plane", unit, out / f"hybrid_{key}.png",
                     reachable, counts, "Worst error among answered samples",
                     None if i not in full_gates else full_gates[i] * factor)
    panel_figure(ns, runtimes, ("M4 sphere lookup", "M4 through plane", "M5 through plane",
                              "Speedup of M4 through plane"),
                 "Warm scalar runtime at the detector plane", "µs CPU per ray",
                 out / "hybrid_runtime.png", reachable, counts,
                 "Matched rays; median CPU time", speed_row=True)
    fig, axes = plt.subplots(1, 2, figsize=(12, 5.5), layout="constrained")
    cmap = ListedColormap(COLOURS)
    for j, ax in enumerate(axes):
        ax.pcolormesh(ns["PLOT_XEDGES"], ns["PLOT_ZEDGES"], routes, cmap=cmap,
                      norm=BoundaryNorm(np.arange(-0.5, len(ROUTES)), len(ROUTES)), shading="flat")
        format_axes(ax, "Near-horizon stress scan" if j else "Full scan", j, ns["PLOT_ZEDGES"])
    fig.suptitle("Routing evidence from the tested samples", fontsize=15)
    fig.legend(handles=[Patch(facecolor=c, label=label) for c, label in zip(COLOURS, ROUTES)],
               loc="outside lower center", ncol=3, fontsize=9)
    fig.savefig(out / "hybrid_routing.png", dpi=150)
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("record", type=Path)
    parser.add_argument("--plots", type=Path, required=True)
    parser.add_argument("--cells", type=Path, required=True)
    args = parser.parse_args()
    with np.load(args.record) as source:
        d = {key: source[key] for key in source.files}
    errors, runtimes, counts, available, routes = aggregate(d)
    args.plots.mkdir(parents=True, exist_ok=True)
    args.cells.parent.mkdir(parents=True, exist_ok=True)
    write_cells(args.cells, d, errors, runtimes, counts, available, routes)
    draw(d, errors, runtimes, counts, routes, args.plots)
    print(f"{counts.sum()} reachable samples, {np.count_nonzero(counts)} tested reachable cells")
    for i, route in enumerate(ROUTES):
        print(f"{route}: {(routes == i).sum()} cells")
    print(f"Wrote maps to {args.plots} and cell CSV to {args.cells}")


if __name__ == "__main__":
    main()

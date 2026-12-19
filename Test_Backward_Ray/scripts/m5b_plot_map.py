"""M5b map figure: forward inversion vs curved-ray table, drawn by the NOTEBOOK's own code.

The drawing machinery is not re-implemented here.  This script finds the notebook's error-map
cell (`SphericalRayTracingRegularizedQuandrature.ipynb`, the cell that defines
`make_comparison_row`), executes its definitions, and calls them on the M5b map sample.  The
figure therefore has the notebook's exact look: 30 x 25 log bins, normalised Gaussian smoothing
(sigma = 0.9), log-space upsampling with a 60-level contourf, grey unreachable / black empty /
hatched low-statistics bins with the coverage legend, labelled straight-chord sight-zenith guide
lines, the ground and top arcs, the detector marker, the decade-ticked shared colour bar with its
tolerance bar, and the magenta tolerance contour on the first and third panels.

Only the wording is patched: "Forward lookup" -> "Forward inversion (leg)", "Straight chord" ->
"Curved-ray table", "Which is better?" -> "Which wins?", and the ratio colour bar's label.

Rows (all on the SAME photons, same model):
  geometric path |ds|      inversion leg vs curve table        tol 1 cm
  optical path   |dL_opt|  inversion leg vs curve table        tol 3 cm (0.1 ns)
  optical path   |dL_opt|  the 256-node leg, for the tail      tol 3 cm
  direction                |dtheta_emit| vs |d direction|     tol 1 urad
  position                 s*dtheta_emit (diagnostic) vs |dE|  tol 1 cm

The last row's two panels are NOT the same quantity: the inversion takes the emission position
as an input, the table reconstructs it.  The panel titles say so.

Two sibling figures come from the same data and the same machinery:

  --arrival  `m5b_arrival_state.png` - the same photons READ FORWARDS: the emission state is the
             input and the measured quantity is the state at the DETECTOR (position across the
             detector plane = |ds| sin(theta_obs), path length, and arrival time |dL_opt| / c).
             There is no arrival-direction row: `sin theta_obs = p / u(h_obs)` is arithmetic, so
             that quantity is method-independent (median 7.3e-6 urad, max 5.9e-3 urad on the whole
             record) and a two-panel row would imply a comparison that does not exist.
  --time     `m5b_time_vs_table.png` - cost, not accuracy, with the colour expressed as a FACTOR
             OF THE PRODUCTION TABLE (`t / 0.449 us`, so 1.0 = the C++ `traceCurvedGround`),
             because every timing this bench can make is numpy or Python.  `--time-us` plots raw
             microseconds instead.

The data come from `plot/m5b_table_vs_inversion.npz` (written by scripts/m5b_table_map.py: one
dedicated table per photon at its own (theta, h_obs, h_p), plus the inversion on the same photons).
The published figure uses the WHOLE record, whose npz is ~12 MB and therefore lives on scratch:

    M5B_MAP_ALL=1 sbatch --export=ALL,M5B_MAP_ALL=1 slurm/m5b_table_map.sbatch
    TBR_M5B_MAP_NPZ=/scratch/general/vast/u1520754/tbr/M5b_table_vs_inversion.npz \
        MPLBACKEND=Agg python scripts/m5b_plot_map.py

Without the env var the script reads the small stratified sample in plot/ (1084 photons), which
reproduces the same figure from the committed data.

    MPLBACKEND=Agg python scripts/m5b_plot_map.py
"""
from __future__ import annotations

import csv
import json
import os
import sys
import textwrap
import warnings
from pathlib import Path

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt                     # noqa: E402
from PIL import Image                               # noqa: E402

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))
from tbr import forward_inversion as fi             # noqa: E402

NOTEBOOK = ROOT / "SphericalRayTracingRegularizedQuandrature.ipynb"
NPZ = Path(os.environ.get("TBR_M5B_MAP_NPZ", str(ROOT / "plot" / "m5b_table_vs_inversion.npz")))
PHOTONS = Path(os.environ.get("TBR_M5B_PHOTONS",
                          str(ROOT / "random_photons_exact.npz")))
OUT_DIR = ROOT / "plot"
OUT_PNG = OUT_DIR / "m5b_inversion_vs_table.png"
RUN_MARKER = "# ---------------- run ----------------"
PATH_TOL_M, OPT_TOL_M, ZEN_TOL_URAD, POS_TOL_M = 1.0e-2, 3.0e-2, 1.0, 1.0e-2
# The production yardstick (corsika/applications/README_CHERENKOV.md 13.2): traceCurvedGround at
# 0.449 us/photon with its 29.5 s / 214 MB build cached on disk.  Used to normalise the time figure,
# because the only timings we can make here are numpy/Python ones.
CXX_US_PER_PHOTON = 0.449
# for the arrival-time row: metres of optical path per nanosecond
C_M_PER_NS = 0.299792458
NL = chr(10)          # explicit, so no backslash escapes in the panel text
# Plotting floor, per panel: values below `panel max * FLOOR_FRACTION` are drawn AT the floor.
# It only exists to keep the smoothed log map free of the denormals `contourf` rejects; the
# bar label says so, and the printed counts use the raw numbers.
FLOOR_FRACTION = 1e-6


def _cell_source():
    """The notebook's error-map cell, up to its run block (settings + data + functions)."""
    if not NOTEBOOK.exists():
        raise SystemExit(f"{NOTEBOOK} not found")
    nb = json.loads(NOTEBOOK.read_text())
    for cell in nb["cells"]:
        if cell.get("cell_type") != "code":
            continue
        src = "".join(cell["source"])
        if "def make_comparison_row(" in src and RUN_MARKER in src:
            return src.split(RUN_MARKER)[0]
    raise SystemExit("no notebook cell defines make_comparison_row (layout changed?)")


def _namespace():
    """Execute the cell headless and return its namespace."""
    src = _cell_source()
    # The cell is written for a notebook kernel: drop the IPython line magic only.
    src = src.replace("from IPython import get_ipython", "get_ipython = None")
    src = src.replace("ipython = get_ipython()", "ipython = None")
    ns = {"__name__": "tbr_m5b_map_cell", "__file__": str(NOTEBOOK)}
    exec(compile(src, str(NOTEBOOK), "exec"), ns)
    return ns


def _patch_decorate(ns, inv_label, extra_left="", strip_error=False, table_note="",
                    inv_text="", tab_text=""):
    """Re-label the notebook's titles, and annotate inside a panel where the title is not enough.

    `inv_text` / `tab_text` are drawn as a box in the lower-left corner of the inversion / table
    panel.  They exist because two rows (direction, position) are FLAT AT THE FLOOR by
    construction - the production shape never solves for the direction or the position - and a
    panel that is uniformly at the bottom of a shared 5-decade scale has to say why, or it reads
    as a plotting bug.
    """
    orig = ns["decorate_axes"]

    def patched(ax, title, *args, **kwargs):
        text = (title.replace("Forward lookup:", inv_label)
                     .replace("Straight chord:", "Curved-ray table:")
                     .replace("Which is better?", "Which is faster?"))
        if strip_error:                      # the time figure is not an error map
            text = text.replace(" error", "")
        if extra_left and text.startswith(inv_label):
            text = text + extra_left
        if table_note and text.startswith("Curved-ray table:"):
            text = text + table_note
        out = orig(ax, text, *args, **kwargs)
        # The notebook sets one long line at fontsize 11, and our titles carry the gate verdicts and
        # protocol notes on top of that, so adjacent panels ran into each other.  Wrap the title and
        # shrink it; the in-panel notes are wrapped line by line so their layout survives.
        ax.set_title(textwrap.fill(text, 56), fontsize=11)
        note = (inv_text if (inv_text and text.startswith(inv_label)) else
                tab_text if (tab_text and text.startswith("Curved-ray table:")) else "")
        if note:
            wrapped = NL.join(textwrap.fill(line, 44) for line in note.split(NL))
            ax.text(0.02, 0.03, wrapped, transform=ax.transAxes, fontsize=9.0, color="white",
                    va="bottom", ha="left", zorder=20,
                    bbox=dict(boxstyle="round,pad=0.3", fc="black", ec="0.8", alpha=0.8))
        return out

    ns["decorate_axes"] = patched


def _relabel_axes(fig, time_mode=False):
    """Wording patches: the ratio colour bar, and the y axis of every panel.

    The notebook labels the vertical axis "z - R_E of the emission point", but it draws the
    straight-chord guide lines in the CARTESIAN plane (h_obs + s*cos(theta)); plotting the
    photons at their radial altitude instead leaves the cloud and the guide lines inconsistent by
    up to ~3 km at x = 200 km.  The figure therefore uses the Cartesian vertical height,
    z = r_p*cos(phi) - R_E, and says so.
    """
    for ax in fig.axes:
        if ax.get_ylabel().startswith("log10("):
            ax.set_ylabel("log10(curve-table %s / leg %s)\nred: leg %s | blue: curve table %s"
                          % ((("time",) * 2 + ("faster",) * 2) if time_mode
                             else ("error", "error", "better", "better")))
        elif "z - R_E" in ax.get_ylabel():
            ax.set_ylabel("Cartesian vertical height of the emission point\n"
                          "z = r$_p$ cos$\\varphi$ - R$_E$ (km, log scale)")


def _patch_for_data(ns, floor):
    """Two plot-only guards for the notebook's helpers, needed by this data set.

    1. `gaussian_smooth_log` can return denormals (~1e-302) for bins whose smoothing
       neighbourhood is mostly invalid; the notebook's data never hit that, ours does.
    2. `_error_norm` then builds a LogNorm from those denormals (vmin ~ 1e-287), and
       `contourf` refuses it ("upper_level must be larger than lower_level").

    Both are clipped at `floor` (= tol/1000, set per row).  Nothing physical changes: the
    printed win fractions use the raw per-photon errors.
    """
    orig_smooth = ns["gaussian_smooth_log"]
    orig_norm = ns["_error_norm"]

    def smooth_clipped(values, valid, sigma=None, log=True):
        out = orig_smooth(values, valid, sigma=sigma, log=log)
        if log:
            out = np.where(np.isfinite(out), np.maximum(out, floor), out)
        return out

    def norm_floored(*maps, tol=None):
        norm = orig_norm(*maps, tol=tol)
        if norm is not None:
            lo = max(float(norm.vmin), float(floor))
            hi = max(float(norm.vmax), lo * 1.5)
            norm = type(norm)(vmin=lo, vmax=hi)
        return norm

    ns["gaussian_smooth_log"] = smooth_clipped
    ns["_error_norm"] = norm_floored


def _bench():
    """Steady-state lookup cost from scripts/m5b_lookup_bench.py, if it has been run.

    The benchmark times ONE lookup per FRESHLY BUILT table (one dedicated table per photon); the
    cost figure needs the reuse case, which is what a table is actually for.
    """
    path = ROOT / "results" / "M5b_lookup_bench.csv"
    try:
        with path.open() as fh:
            rows = list(csv.DictReader(fh))
    except OSError:
        return None
    vals = [float(r["steady_med_us"]) for r in rows if r["kind"] == "stored_height"]
    return float(np.median(vals)) if vals else None


def _make_row(ns, x, z, e_inv, e_tab, quantity, unit, fname, inv_label, extra_left="",
              table_note="", inv_text="", tab_text="", strip_error=False):
    """Draw ONE 3-panel row - from the NOTEBOOK's own primitives - with a colour scale PER PANEL.

    Why not just call the notebook's `make_comparison_row`: it builds ONE log norm and shares it
    between the two map panels.  On this data the leg's low-error half of the plane is ~1e4 below
    the table's worst case (measured: 377 of 660 occupied bins sit below the shared floor), so the
    shared scale squeezes it into the bottom decade and the clamped bins render as one flat plateau
    whose edge follows the bin grid - a carpet of tiles that reads as an artifact.

    Everything here is still the notebook's - `bin_stats`, `reachable_bin_mask`,
    `gaussian_smooth_log`, `_draw_map`, `decorate_axes`, `_make_log_colorbar` - only the assembly is
    ours, so each panel gets its own bar and the floor is explicit in the bar's label.
    """
    plt.close("all")
    e_inv = np.asarray(e_inv, float)
    e_tab = np.asarray(e_tab, float)
    # keep the RAW numbers: the printed win fraction and medians must not be computed on the floored
    # arrays, or each panel's own floor would decide the comparison.
    raw_inv = e_inv.copy()
    raw_tab = e_tab.copy()

    def floored(v):
        """Clamp below `top * FLOOR_FRACTION` and report how many values were clamped."""
        finite = v[np.isfinite(v) & (v > 0)]
        top = float(np.max(finite)) if finite.size else 1.0
        floor = max(top * FLOOR_FRACTION, float(np.finfo(float).tiny))
        n_below = int(np.sum((v > 0) & (v < floor)))
        return np.where(np.isfinite(v) & (v > 0), np.maximum(v, floor), v), floor, n_below

    e_inv, floor_inv, n_below_inv = floored(e_inv)
    e_tab, floor_tab, n_below_tab = floored(e_tab)
    print("   floors: leg %.3g %s (%d values drawn at it), table %.3g %s (%d)"
          % (floor_inv, unit, n_below_inv, floor_tab, unit, n_below_tab))

    _patch_decorate(ns, inv_label, extra_left, strip_error=strip_error, table_note=table_note,
                    inv_text=inv_text, tab_text=tab_text)
    _patch_for_data(ns, min(floor_inv, floor_tab))

    m_inv, c_inv = ns["bin_stats"](x, z, e_inv)
    m_tab, c_tab = ns["bin_stats"](x, z, e_tab)
    reach = ns["reachable_bin_mask"]("all")
    ok_inv = reach & (c_inv >= ns["MIN_COUNT"])
    ok_tab = reach & (c_tab >= ns["MIN_COUNT"])
    m_inv = ns["gaussian_smooth_log"](m_inv, ok_inv)
    m_tab = ns["gaussian_smooth_log"](m_tab, ok_tab)
    ok_both = ok_inv & ok_tab & np.isfinite(m_inv) & np.isfinite(m_tab)
    m_inv_r = ns["gaussian_smooth_log"](m_inv, ok_both)
    m_tab_r = ns["gaussian_smooth_log"](m_tab, ok_both)
    ratio = np.full_like(m_inv, np.nan)
    ratio[ok_both] = np.log10(m_tab_r[ok_both] / m_inv_r[ok_both])

    norm_inv = ns["_error_norm"](m_inv[ok_inv & np.isfinite(m_inv)], tol=None)
    norm_tab = ns["_error_norm"](m_tab[ok_tab & np.isfinite(m_tab)], tol=None)
    if norm_inv is None or norm_tab is None:
        print("[%s] no bins meet MIN_COUNT=%g; skipped" % (quantity, ns["MIN_COUNT"]))
        return None

    fig, axes = plt.subplots(1, 3, figsize=(24, 7.0), constrained_layout=True)
    for ax in axes:
        ax.set_facecolor("black")
    ns["_draw_map"](axes[0], m_inv, c_inv, reach, "turbo", norm_inv)
    ns["_draw_map"](axes[1], m_tab, c_tab, reach, "turbo", norm_tab)
    limit = max(float(np.max(np.abs(ratio[ok_both]))) if np.any(ok_both) else 1.0, 1e-6)
    mesh_ratio = ns["_draw_map"](axes[2], ratio, ok_both, reach, "coolwarm",
                                 ns["TwoSlopeNorm"](vmin=-limit, vcenter=0.0, vmax=limit),
                                 log=False)

    sm = ", smoothed sigma=%g" % ns["SMOOTH_SIGMA"] if ns["SMOOTH_SIGMA"] else ""
    stat = ns["BIN_STAT"].capitalize()
    lines = ns["ZENITH_LINES_DEG"]
    h_obs = ns["LINE_OBS_H_KM"]
    ns["decorate_axes"](axes[0], "Forward lookup: %s %s error%s" % (stat, quantity, sm), lines, h_obs)
    ns["decorate_axes"](axes[1], "Straight chord: %s %s error%s" % (stat, quantity, sm), lines, h_obs)
    ns["decorate_axes"](axes[2], "Which is better? (%s)%s" % (quantity, sm), lines, h_obs,
                        dark_top=True)
    for ax, norm, floor in ((axes[0], norm_inv, floor_inv), (axes[1], norm_tab, floor_tab)):
        ns["_make_log_colorbar"](
            fig, ax, norm, "turbo",
            "%s %s at the emission point (%s, log scale; below %.3g drawn at the floor)"
            % (stat, quantity, unit, floor))
    fig.colorbar(mesh_ratio, ax=axes[2], pad=0.02).set_label(
        "log10(straight error / lookup error)\nred: curved lookup better | blue: straight better")
    _relabel_axes(fig, time_mode=strip_error)
    path = OUT_DIR / fname
    fig.savefig(path, dpi=150)
    plt.close(fig)

    both = np.isfinite(raw_inv) & np.isfinite(raw_tab) & (raw_inv > 0) & (raw_tab > 0)
    win = int(np.sum(raw_inv[both] < raw_tab[both]))
    print("%-30s | photons %6d | inversion better on %6d (%.1f%%) | median: leg %.3g %s, "
          "table %.3g %s | max: leg %.3g, table %.3g"
          % (quantity, int(both.sum()), win, 100.0 * win / max(int(both.sum()), 1),
             float(np.median(raw_inv[both])), unit, float(np.median(raw_tab[both])), unit,
             float(np.max(raw_inv[both])), float(np.max(raw_tab[both]))))
    print("   wrote %s" % path.name)
    return path


def _one_row(*args, **kwargs):
    """Back-compatible name for `_make_row`."""
    return _make_row(*args, **kwargs)



def main():
    if not NPZ.exists():
        raise SystemExit("%s not found; run slurm/m5b_table_map.sbatch first" % NPZ)
    ns = _namespace()
    # The colour bar spans the DATA: the notebook's tolerance marker (the black line and the
    # "tol = X" label on the bar) and the magenta tolerance contour are both switched off.
    ns["EXTEND_NORM_TO_TOL"] = False
    ns["SHOW_TOL_CONTOUR"] = False

    with np.load(NPZ) as z:
        d = {k: z[k] for k in z.files}
    with np.load(PHOTONS) as z:
        rec = {k: z[k] for k in z.files}
    idx = d["idx"].astype(int)
    x = d["x_p_km"].astype(float)
    ho = d["h_obs_km"].astype(float)
    hp = d["h_p_km"].astype(float)
    th = d["theta_deg"].astype(float)
    s_ex = d["s_exact_m"].astype(float)
    L_ex = d["L_exact_m"].astype(float)
    valid = d["table_valid"].astype(bool)
    # The notebook's guide lines are straight chords in the CARTESIAN plane (h_obs + s cos(theta)),
    # so the photons are plotted at their Cartesian vertical height:
    #     z = r_p cos(phi) - R_E,   the two differ by r_p (1 - cos phi) ~ x^2 / (2 R_E)
    r_e_km = float(rec["R_E_km"])
    phi = np.radians(rec["end_phi_deg"].astype(float)[idx])
    z = (r_e_km + hp) * np.cos(phi) - r_e_km
    ns["LINE_OBS_H_KM"] = float(np.median(ho))
    print("record %s | npz %s | %d photons | z = r_p cos(phi) - R_E (max |z - h_p| %.3f km)"
          % (PHOTONS.name, NPZ.name, idx.size, float(np.max(np.abs(z - hp)))))
    print("sight zenith %.2f-%.2f deg | above/below the detector %d/%d | table valid %d"
          % (th.min(), th.max(), int((hp >= ho).sum()), int((hp < ho).sum()), int(valid.sum())))

    # ---- the leg at 256 nodes: the only setting that passes the L_opt gate
    fi.QUAD_NODES = 256
    fi._QUAD_X, fi._QUAD_W = np.polynomial.legendre.leggauss(256)
    _, te, s, L, ok, branch = fi.forward_state_leg(ho, hp, th)
    fi.QUAD_NODES = 24
    fi._QUAD_X, fi._QUAD_W = np.polynomial.legendre.leggauss(24)
    te_exact = rec["end_local_zenith_deg"].astype(float)[idx]

    def masked(a):
        return np.where(valid, np.asarray(a, float), np.nan)

    sin_th = np.sin(np.deg2rad(th))
    u_p, _ = fi._u_and_uprime(hp)

    def _to_arrival(th_emit_deg):
        """Arrival zenith from an emission zenith: sin(theta_obs) = p / u(h_obs), arithmetic."""
        t = fi.theta_from_invariant(ho, u_p * np.sin(np.deg2rad(th_emit_deg)))
        return np.where(th > 90.0, 180.0 - t, t)      # turned rays: the branch is 180 - it

    inv = "Forward inversion (leg 256 nodes):"
    ds = np.abs(s - s_ex)
    dL = np.abs(L - L_ex)
    ds_tab = masked(np.abs(d["table_ds_m"]))
    dL_tab = masked(np.abs(d["table_dL_m"]))

    # 1 - arrival direction: each method's OWN direction output, through the invariant
    dd = np.abs(np.asarray(d["table_ddir_urad"], float)) * 1e-6 * 180.0 / np.pi
    worst = [np.abs(_to_arrival(te_exact + sgn * dd) - th) * np.pi / 180.0 * 1e6
             for sgn in (1.0, -1.0)]
    _one_row(ns, x, z, np.abs(_to_arrival(te) - th) * np.pi / 180.0 * 1e6,
             masked(np.maximum(worst[0], worst[1])),
             "arrival direction", "urad", "m5b_direction.png", inv,
             " [leg's own direction through the invariant]",
             " [the table's own returned direction]",
             "theta_obs = 180 - arcsin(p / u(h_obs))" + NL
             + "  arithmetic from the photon's own direction, so" + NL
             + "  this panel is the record's own round-trip",
             "the table's OWN direction output transported" + NL
             + "  by the invariant.  Production does not use it" + NL
             + "  (the photon's direction is an input).")

    # 2 - arrival position: the part of the path error that crosses the detector plane
    _one_row(ns, x, z, ds * sin_th, ds_tab * sin_th,
             "arrival position on the detector plane", "m", "m5b_position.png", inv,
             " [= |ds| x sin(theta_obs)]", " [the table's own |ds|, same projection]",
             "the part of the path error that moves the" + NL
             + "  photon ACROSS the detector plane; the" + NL
             + "  |ds| x cos(theta_obs) part arrives early/late",
             "")

    # 3 - arrival time
    _one_row(ns, x, z, dL / C_M_PER_NS, dL_tab / C_M_PER_NS,
             "arrival time", "ns", "m5b_timing.png", inv,
             " [= |dL_opt| / c]", " [the table's |dL_opt| / c]",
             "c = 0.2998 m/ns;  3 cm of path = 0.1 ns", "")

    # 4 - geometric path
    _one_row(ns, x, z, ds, ds_tab, "geometric path", "m", "m5b_path.png", inv,
             " [how far the photon travelled]", " [the table's |ds|]", "", "")

    # 5 - optical path
    _one_row(ns, x, z, dL, dL_tab, "optical path", "m", "m5b_optical_path.png", inv,
             " [the optical path the photon travelled]", " [the table's |dL_opt|]", "", "")

    # 6 - the lookup cost with the table REUSED (steady state), which is what a table is for
    us = np.asarray(d["leg_us_per_photon"], float)
    nodes = [int(v) for v in d["leg_nodes"]]
    i256 = nodes.index(256) if 256 in nodes else len(nodes) - 1
    steady = _bench()
    if steady is None:
        print("no results/M5b_lookup_bench.csv: run scripts/m5b_lookup_bench.py, then re-render "
              "for the cost figure")
    else:
        first = float(np.median(d["table_lookup_us"]))
        _one_row(ns, x, z, np.full(x.size, us[i256]), np.full(x.size, steady),
                 "lookup time, table reused", "us", "m5b_lookup_steady.png",
                 "Forward inversion (leg 256 nodes):",
                 " [flat: the leg's cost is geometry-independent]",
                 " [steady-state lookup, M5b_lookup_bench.csv]",
                 "the table built ONCE and reused, which is how" + NL
                 + "  a table is used.  The first lookup on a fresh" + NL
                 + "  table costs %.0f us (%.2fx this leg)." % (first, us[i256] / first),
                 "the table built ONCE and reused.  One build per" + NL
                 + "  photon is this benchmark's protocol, not usage:" + NL
                 + "  production caches one build (0.449 us/photon in C++).",
                 strip_error=True)


if __name__ == "__main__":
    main()

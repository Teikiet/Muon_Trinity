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

import json
import os
import sys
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
PHOTONS = ROOT / "random_photons_exact.npz"
OUT_DIR = ROOT / "plot"
OUT_PNG = OUT_DIR / "m5b_inversion_vs_table.png"
RUN_MARKER = "# ---------------- run ----------------"
PATH_TOL_M, OPT_TOL_M, ZEN_TOL_URAD, POS_TOL_M = 1.0e-2, 3.0e-2, 1.0, 1.0e-2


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


def _patch_decorate(ns, inv_label, extra_left="", strip_error=False):
    """Re-label the notebook's titles without touching its drawing code."""
    orig = ns["decorate_axes"]

    def patched(ax, title, *args, **kwargs):
        text = (title.replace("Forward lookup:", inv_label)
                     .replace("Straight chord:", "Curved-ray table:")
                     .replace("Which is better?", "Which is faster?"))
        if strip_error:                      # the time figure is not an error map
            text = text.replace(" error", "")
        if extra_left and text.startswith(inv_label):
            text = text + extra_left
        return orig(ax, text, *args, **kwargs)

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
            hi = max(float(norm.vmax), lo * 10.0)
            norm = type(norm)(vmin=lo, vmax=hi)
        return norm

    ns["gaussian_smooth_log"] = smooth_clipped
    ns["_error_norm"] = norm_floored


def _row(ns, x, z, e_inv, e_tab, quantity, unit, tol, inv_label, fname, extra_left="",
         strip_error=False, floor=None):
    """One 3-panel comparison row, drawn by the notebook's make_comparison_row.

    Errors below `tol/1000` are drawn AT that floor.  Without it the notebook's log colour norm
    collapses on this data: the inversion's direction residuals are ~1e-8 urad against a 1 urad
    tolerance, and the smoothed log map then contains a denormal (vmin ~ 1e-287) that `contourf`
    rejects with "upper_level must be larger than lower_level".  The floor is a plotting
    convention only - the printed win fractions use the raw numbers.

    `floor=None` disables the clamping (the time figure needs none); `tol` must still be numeric
    because the notebook formats it unconditionally.
    """
    plt.close("all")
    floor = float(floor) if floor is not None else (float(tol) * 1e-3 if tol else None)
    e_inv = np.asarray(e_inv, float)
    e_tab = np.asarray(e_tab, float)
    if floor:
        n_inv = int(np.sum((e_inv > 0) & (e_inv < floor)))
        n_tab = int(np.sum((e_tab > 0) & (e_tab < floor)))
        e_inv = np.where(np.isfinite(e_inv) & (e_inv > 0), np.maximum(e_inv, floor), e_inv)
        e_tab = np.where(np.isfinite(e_tab) & (e_tab > 0), np.maximum(e_tab, floor), e_tab)
        print("   floor %.3g %s: clamped %d inversion / %d table values" % (floor, unit, n_inv, n_tab))
    _patch_decorate(ns, inv_label, extra_left, strip_error=strip_error)
    _patch_for_data(ns, floor if floor else 1e-300)
    with warnings.catch_warnings():
        warnings.filterwarnings("ignore", message=".*non-interactive.*")
        ns["make_comparison_row"](np.asarray(x, float), np.asarray(z, float),
                                  e_inv, e_tab, quantity, unit,
                                  float(tol) if tol else None,
                                  ns["ZENITH_LINES_DEG"], ns["LINE_OBS_H_KM"], "", "all")
    fig = plt.gcf()
    _relabel_axes(fig, time_mode=strip_error)
    path = OUT_DIR / fname
    fig.savefig(path, dpi=150)
    plt.close(fig)
    return path


def _time_figure(ns, d, x, z):
    """Colour = per-photon run time, in the same 3-panel layout as the error rows.

    Row 1: the inversion's leg (128 nodes) against the table's **build + lookup** - which is what
    the table costs when a dedicated table is built per photon, i.e. this benchmark's protocol.
    Row 2: the inversion's leg (24 nodes) against the table's **warm lookup only** (a stored
    height, no build) - the fairest per-photon comparison, and the number the C++ table is quoted
    at (0.449 us/photon there, 217 us in this Python bench).

    The inversion's panel is flat by construction: the vectorized leg costs the same per photon
    whatever the geometry, which is the architectural claim (no cold case, no grid).
    """
    nodes = [int(v) for v in d["leg_nodes"]]
    i24 = nodes.index(24) if 24 in nodes else 0
    i128 = nodes.index(128) if 128 in nodes else len(nodes) - 1
    us = np.asarray(d["leg_us_per_photon"], float)
    valid = d["table_valid"].astype(bool)
    build_us = np.where(valid, np.asarray(d["table_build_s"], float) * 1e6, np.nan)
    lookup_us = np.where(valid, np.asarray(d["table_lookup_us"], float), np.nan)

    rows = [
        ("time per photon", "us", None, "Forward inversion (leg %d nodes, %.0f us each):" % (128, us[i128]),
         np.full(x.size, us[i128]), build_us + lookup_us, "m5b_row_time_build.png", "",
         " (flat by construction)", "the curve table, build + lookup"),
        ("time per photon", "us", None, "Forward inversion (leg %d nodes, %.0f us each):" % (24, us[i24]),
         np.full(x.size, us[i24]), lookup_us, "m5b_row_time_lookup.png", "",
         " (flat by construction)", "the curve table, warm lookup only"),
    ]
    # `tol` must be numeric (the notebook formats it unconditionally) and must sit ABOVE every
    # value so no tolerance contour is drawn; EXTEND_NORM_TO_TOL is switched off so it cannot
    # stretch the colour norm either, and `floor=None` keeps the times unclamped.
    ns["EXTEND_NORM_TO_TOL"] = False
    paths = []
    for quantity, unit, _tol, inv_label, e_inv, e_tab, fname, extra, note, tab_label in rows:
        both = np.isfinite(e_inv) & np.isfinite(e_tab) & (e_inv > 0) & (e_tab > 0)
        win = int(np.sum(e_inv[both] < e_tab[both]))
        print("%-34s | photons %6d | inversion faster on %6d (%.1f%%) | median: inv %.1f us, table %.1f us"
              % (tab_label, int(both.sum()), win, 100.0 * win / max(int(both.sum()), 1),
                 float(np.median(e_inv[both])), float(np.median(e_tab[both]))))
        paths.append(_row(ns, x, z, e_inv, e_tab, quantity, unit, 1.0e9, inv_label + note, fname,
                          extra, strip_error=True, floor=0.0))
    imgs = [Image.open(p) for p in paths]
    width = max(i.width for i in imgs)
    height = sum(i.height for i in imgs)
    canvas = Image.new("RGB", (width, height), "white")
    y = 0
    for im in imgs:
        canvas.paste(im.convert("RGB"), (0, y))
        y += im.height
    out = OUT_DIR / "m5b_time_vs_table.png"
    canvas.save(out)
    print("wrote %s (%d x %d px, %d rows)" % (out.name, canvas.width, canvas.height, len(imgs)))
    return out


def main():
    if not NPZ.exists():
        raise SystemExit(f"{NPZ} not found; run slurm/m5b_table_map.sbatch first")
    ns = _namespace()
    d = np.load(NPZ)
    rec = np.load(PHOTONS)
    idx = d["idx"].astype(int)
    x = d["x_p_km"].astype(float)
    ho = d["h_obs_km"].astype(float)
    hp = d["h_p_km"].astype(float)
    th = d["theta_deg"].astype(float)
    # The notebook's guide lines are straight chords in the CARTESIAN plane (h_obs + s cos(theta)),
    # so the photons are plotted at their Cartesian vertical height, not their radial altitude:
    #     z = r_p cos(phi) - R_E,   the two differ by r_p (1 - cos phi) ~ x^2 / (2 R_E)
    # (3.1 km at x = 200 km, which is why the cloud and the guide lines did not line up).
    r_e_km = float(rec["R_E_km"])
    phi = np.radians(rec["end_phi_deg"].astype(float)[idx])
    z = (r_e_km + hp) * np.cos(phi) - r_e_km
    print("vertical coordinate: Cartesian height z = r_p cos(phi) - R_E; "
          "max |z - h_p| = %.3f km at x = %.1f km"
          % (np.max(np.abs(z - hp)), x[int(np.argmax(np.abs(z - hp)))]))
    if "--time" in sys.argv:
        ns["LINE_OBS_H_KM"] = float(np.median(ho))
        _time_figure(ns, d, x, z)
        return
    s_ex = d["s_exact_m"].astype(float)
    L_ex = d["L_exact_m"].astype(float)
    valid = d["table_valid"].astype(bool)
    ns["LINE_OBS_H_KM"] = float(np.median(ho))
    print("sample %d photons; guide-line reference altitude %.4f km (sample median of h_obs)"
          % (x.size, ns["LINE_OBS_H_KM"]))

    # ---- the inversion on the same photons
    te_exact = rec["end_local_zenith_deg"].astype(float)[idx]
    legs = {}
    for nodes in (128, 256):
        fi.QUAD_NODES = nodes
        fi._QUAD_X, fi._QUAD_W = np.polynomial.legendre.leggauss(nodes)
        _, te, s, L, ok, _ = fi.forward_state_leg(ho, hp, th)
        legs[nodes] = dict(te=te, s=s, L=L, ok=ok)
    fi.QUAD_NODES = 24
    fi._QUAD_X, fi._QUAD_W = np.polynomial.legendre.leggauss(24)
    dte_urad = (legs[128]["te"] - te_exact) * np.pi / 180.0 * 1e6      # urad
    pos_equiv_m = np.abs(dte_urad * 1e-6) * s_ex                       # direction x path

    def masked(a):
        a = np.asarray(a, float)
        return np.where(valid, a, np.nan)

    inv128 = "Forward inversion (leg 128 nodes):"
    inv256 = "Forward inversion (leg 256 nodes):"
    rows = [
        ("path length", "m", PATH_TOL_M, inv128, np.abs(legs[128]["s"] - s_ex),
         masked(np.abs(d["table_ds_m"])), "m5b_row_path.png", ""),
        ("optical path", "m", OPT_TOL_M, inv128, np.abs(legs[128]["L"] - L_ex),
         masked(np.abs(d["table_dL_m"])), "m5b_row_optical.png", ""),
        ("optical path", "m", OPT_TOL_M, inv256, np.abs(legs[256]["L"] - L_ex),
         masked(np.abs(d["table_dL_m"])), "m5b_row_optical256.png", ""),
        ("direction", "urad", ZEN_TOL_URAD, inv128, np.abs(dte_urad),
         masked(np.abs(d["table_ddir_urad"])), "m5b_row_direction.png",
         " [local zenith at the emission point]"),
        ("position", "m", POS_TOL_M, inv128, pos_equiv_m,
         masked(np.abs(d["table_dE_m"])), "m5b_row_position.png",
         " [s*dtheta_emit: a direction diagnostic, NOT a reconstruction]"),
    ]

    paths = []
    for quantity, unit, tol, inv_label, e_inv, e_tab, fname, extra in rows:
        e_inv = np.asarray(e_inv, float)
        e_tab = np.asarray(e_tab, float)
        both = np.isfinite(e_inv) & np.isfinite(e_tab) & (e_inv > 0) & (e_tab > 0)
        win = int(np.sum(e_inv[both] < e_tab[both]))
        print("%-13s tol %-6g %-4s | photons compared %4d | inversion better on %4d (%.1f%%)"
              % (quantity, tol, unit, int(both.sum()), win, 100.0 * win / max(int(both.sum()), 1)))
        paths.append(_row(ns, x, z, e_inv, e_tab, quantity, unit, tol, inv_label, fname, extra))

    imgs = [Image.open(p) for p in paths]
    width = max(i.width for i in imgs)
    height = sum(i.height for i in imgs)
    canvas = Image.new("RGB", (width, height), "white")
    y = 0
    for im in imgs:
        canvas.paste(im.convert("RGB"), (0, y))
        y += im.height
    OUT_PNG.parent.mkdir(parents=True, exist_ok=True)
    canvas.save(OUT_PNG)
    print("wrote %s (%d x %d px, %d rows)" % (OUT_PNG.name, canvas.width, canvas.height, len(imgs)))


if __name__ == "__main__":
    main()

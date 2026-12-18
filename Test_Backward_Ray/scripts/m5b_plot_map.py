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
# The production yardstick (corsika/applications/README_CHERENKOV.md 13.2): traceCurvedGround at
# 0.449 us/photon with its 29.5 s / 214 MB build cached on disk.  Used to normalise the time figure,
# because the only timings we can make here are numpy/Python ones.
CXX_US_PER_PHOTON = 0.449
# for the arrival-time row: metres of optical path per nanosecond
C_M_PER_NS = 0.299792458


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
        note = (inv_text if (inv_text and text.startswith(inv_label)) else
                tab_text if (tab_text and text.startswith("Curved-ray table:")) else "")
        if note:
            ax.text(0.02, 0.03, note, transform=ax.transAxes, fontsize=8, color="white",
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
            hi = max(float(norm.vmax), lo * 10.0)
            norm = type(norm)(vmin=lo, vmax=hi)
        return norm

    ns["gaussian_smooth_log"] = smooth_clipped
    ns["_error_norm"] = norm_floored


def _row(ns, x, z, e_inv, e_tab, quantity, unit, tol, inv_label, fname, extra_left="",
         strip_error=False, floor=None, table_note="", inv_text="", tab_text=""):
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
    _patch_decorate(ns, inv_label, extra_left, strip_error=strip_error, table_note=table_note,
                    inv_text=inv_text, tab_text=tab_text)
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


def _compose(paths, out_png):
    """Stack the per-row PNGs into the published figure."""
    imgs = [Image.open(p) for p in paths]
    width = max(i.width for i in imgs)
    height = sum(i.height for i in imgs)
    canvas = Image.new("RGB", (width, height), "white")
    y = 0
    for im in imgs:
        canvas.paste(im.convert("RGB"), (0, y))
        y += im.height
    out_png.parent.mkdir(parents=True, exist_ok=True)
    canvas.save(out_png)
    print("wrote %s (%d x %d px, %d rows)" % (out_png.name, canvas.width, canvas.height,
                                              len(imgs)))
    return out_png


def _time_figure(ns, d, x, z):
    """Colour = per-photon run time, in the same 3-panel layout as the error rows.

    Row 1: the inversion's leg (128 nodes) against the table's **build + lookup** - which is what
    the table costs when a dedicated table is built per photon, i.e. this benchmark's protocol.
    Row 2: the inversion's leg (24 nodes) against the table's **warm lookup only** (a stored
    height, no build) - the fairest per-photon comparison, and the number the C++ table is quoted
    at (0.449 us/photon there, 217 us in this Python bench).

    The inversion's panel is flat by construction: the vectorized leg costs the same per photon
    whatever the geometry, which is the architectural claim (no cold case, no grid).

    CAUTION - this figure does NOT show the table to be slow.  Row 1 charges the table a dedicated
    build per photon (a benchmark protocol, not the production usage: production builds once, 29.5 s
    / 214.3 MB, cached, then 0.449 us/photon in C++).  Row 2's 217 us is the PYTHON table; the
    compiled C++ table at 0.449 us/photon is ~42x FASTER than the 18.8 us numpy leg.  On speed the
    inversion loses to the compiled table; its case is memory, no build and no refusal classes.
    """
    nodes = [int(v) for v in d["leg_nodes"]]
    i24 = nodes.index(24) if 24 in nodes else 0
    i128 = nodes.index(128) if 128 in nodes else len(nodes) - 1
    i256 = nodes.index(256) if 256 in nodes else len(nodes) - 1
    us = np.asarray(d["leg_us_per_photon"], float)
    valid = d["table_valid"].astype(bool)
    build_us = np.where(valid, np.asarray(d["table_build_s"], float) * 1e6, np.nan)
    lookup_us = np.where(valid, np.asarray(d["table_lookup_us"], float), np.nan)

    # Every number below is a measurement in THIS bench - i.e. numpy and Python - and the
    # production table is C++ at 0.449 us/photon.  Comparing the two implementations directly is
    # what makes the figure read as "the table is slower", which is false in production, so the
    # colour is expressed as a factor of the production table: 1.0 = the C++ table.  `--time-us`
    # gives the raw microseconds instead.
    vs_cxx = "--time-us" not in sys.argv
    scale = CXX_US_PER_PHOTON if vs_cxx else 1.0
    unit = "x C++ table" if vs_cxx else "us"

    def factor(us_value):
        return "%.0fx" % (us_value / CXX_US_PER_PHOTON)

    rows = [
        ("time per photon", unit, None,
         "Forward inversion (leg %d nodes, %.1f us = %s C++):" % (128, us[i128], factor(us[i128])),
         np.full(x.size, us[i128] / scale), (build_us + lookup_us) / scale,
         "m5b_row_time_build.png", "",
         " (flat; the table's 37 ms is 99.4 %% a per-photon build)",
         "the curve table, build + lookup",
         " (PYTHON, this benchmark's protocol: one build per photon)"),
        ("time per photon", unit, None,
         "Forward inversion (leg %d nodes, %.1f us = %s C++):" % (24, us[i24], factor(us[i24])),
         np.full(x.size, us[i24] / scale), lookup_us / scale,
         "m5b_row_time_lookup.png", "",
         " (flat; %.1fx faster than the PYTHON table - but 24 nodes FAILS the accuracy gate)"
         % (float(np.median(lookup_us[valid])) / us[i24]),
         "the curve table, warm lookup only", " (PYTHON warm lookup, %s C++)"
         % factor(float(np.median(lookup_us[valid])))),
        ("time per photon", unit, None,
         "Forward inversion (leg %d nodes, %.1f us = %s C++):" % (256, us[i256], factor(us[i256])),
         np.full(x.size, us[i256] / scale), lookup_us / scale,
         "m5b_row_time_parity.png", "",
         " (flat; %.2fx - PARITY with the PYTHON table, and 256 nodes is the only setting that "
         "passes the accuracy gate)" % (float(np.median(lookup_us[valid])) / us[i256]),
         "the curve table, warm lookup only", " (PYTHON warm lookup, %s C++)"
         % factor(float(np.median(lookup_us[valid])))),
    ]

    paths = []
    for (quantity, unit, _tol, inv_label, e_inv, e_tab, fname, extra, note, tab_label,
         tn) in rows:
        both = np.isfinite(e_inv) & np.isfinite(e_tab) & (e_inv > 0) & (e_tab > 0)
        win = int(np.sum(e_inv[both] < e_tab[both]))
        m_inv = float(np.median(e_inv[both])) * scale
        m_tab = float(np.median(e_tab[both])) * scale
        print("%-34s | photons %6d | inversion faster on %6d (%.1f%%) | median: inv %.1f us (%s C++), "
              "table %.1f us (%s C++)"
              % (tab_label, int(both.sum()), win, 100.0 * win / max(int(both.sum()), 1),
                 m_inv, factor(m_inv), m_tab, factor(m_tab)))
        paths.append(_row(ns, x, z, e_inv, e_tab, quantity, unit, 1.0e9, inv_label + note, fname,
                          extra, strip_error=True, floor=0.0, table_note=tn))
    print("baseline (corsika README 13.2): traceCurvedGround %.3f us/photon with the 29.5 s / 214 MB "
          "build cached on disk = 1.0 on this scale.  The 24 / 128 / 256-node numpy legs are "
          "%.0fx / %.0fx / %.0fx it, i.e. EVERYTHING plotted here is slower than the production "
          "table - the Python table more so (%s)."
          % (CXX_US_PER_PHOTON, us[i24] / CXX_US_PER_PHOTON, us[i128] / CXX_US_PER_PHOTON,
             us[i256] / CXX_US_PER_PHOTON, factor(float(np.median(lookup_us[valid])))))
    return _compose(paths, OUT_DIR / "m5b_time_vs_table.png")


def _arrival_figure(ns, d, legs, x, z, ho, hp, th_sight_deg, te_exact_deg, s_ex, L_ex):
    """The ARRIVAL-state figure: the emission point in, the state at the DETECTOR out.

    Rows (same photons, same model, still indexed by the EMISSION point as the main figure):

      arrival position on the detector plane   |ds| * sin(theta_obs)     tol 1 cm
      the same at leg 256 nodes (the setting that passes)
      arrival path length                      |ds|                     tol 1 cm
      arrival time                             |dL_opt| / c             tol 0.1 ns

    Why there is no "arrival direction" row: in the production shape the arrival zenith is
    ARITHMETIC from the photon's own direction (`sin theta_obs = p / u(h_obs)`,
    `forward_inversion.theta_from_invariant`) - method-independent, roundoff for BOTH methods.
    That is a statement, not a comparison, and a two-panel row would imply a comparison that does
    not exist; the number is printed here and recorded in Result.md.

    `|ds| * sin(theta_obs)` is the part of the path error that displaces the photon ACROSS the
    detector plane; the `|ds| * cos(theta_obs)` part arrives early/late along the radius instead,
    which is why a near-vertical photon can have a large `|ds|` and still land on the same spot.
    """
    valid = d["table_valid"].astype(bool)
    sin_th = np.sin(np.deg2rad(th_sight_deg))

    u_p, _ = fi._u_and_uprime(hp)
    p_ex = u_p * np.sin(np.deg2rad(te_exact_deg))
    th_arr = fi.theta_from_invariant(ho, p_ex)            # acute value, in [0, 90]
    # a turned (perigee) ray arrives with a zenith above 90 deg: the invariant gives the acute
    # value and the branch is 180 - it (the same resolution `theta_from_invariant` documents).
    th_arr = np.where(np.asarray(th_sight_deg, float) > 90.0, 180.0 - th_arr, th_arr)
    dth_arr = np.abs(th_arr - th_sight_deg) * np.pi / 180.0 * 1e6
    print("arrival direction: |theta_from_invariant(p) - theta_sight_exact| = median %.3e urad, "
          "max %.3e urad - arithmetic and method-independent, so no row is drawn"
          % (float(np.median(dth_arr)), float(np.max(dth_arr))))

    def masked(a):
        return np.where(valid, np.asarray(a, float), np.nan)

    ds = {n: np.abs(legs[n]["s"] - s_ex) for n in (128, 256)}
    dL = {n: np.abs(legs[n]["L"] - L_ex) for n in (128, 256)}
    ds_tab = masked(np.abs(d["table_ds_m"]))
    dL_tab = masked(np.abs(d["table_dL_m"]))

    inv128 = "Forward inversion (leg 128 nodes):"
    inv256 = "Forward inversion (leg 256 nodes):"
    proj = ("the part of the path error that moves the photon ACROSS the detector plane;\n"
            "  the |ds| x cos(theta_obs) part arrives early/late along the radius instead")
    rows = [
        ("arrival position on the detector plane", "m", 1.0e-2, inv128,
         ds[128] * sin_th, ds_tab * sin_th, "m5b_row_arrival_position.png",
         " [= |ds| x sin(theta_obs)]", " [table |ds| x sin(theta_obs)]", proj,
         "the same projection applied to the table's own |ds|"),
        ("arrival position on the detector plane", "m", 1.0e-2, inv256,
         ds[256] * sin_th, ds_tab * sin_th, "m5b_row_arrival_position256.png",
         " [= |ds| x sin(theta_obs); 256 nodes is the setting that passes the 3 cm gate]",
         " [table |ds| x sin(theta_obs)]", proj,
         "the same projection applied to the table's own |ds|"),
        ("arrival path length", "m", 1.0e-2, inv128, ds[128], ds_tab,
         "m5b_row_arrival_path.png", " [how far the photon travelled]",
         " [the table's own |ds|]", "", ""),
        ("arrival time", "ns", 0.1, inv128, dL[128] / C_M_PER_NS, dL_tab / C_M_PER_NS,
         "m5b_row_arrival_time.png", " [= |dL_opt| / c, c = 0.2998 m/ns; 3 cm = 0.1 ns]",
         " [the table's |dL_opt| / c]", "", ""),
    ]

    paths = []
    for (quantity, unit, tol, inv_label, e_inv, e_tab, fname, extra, tnote, itxt, ttxt) in rows:
        e_inv = np.asarray(e_inv, float)
        e_tab = np.asarray(e_tab, float)
        both = np.isfinite(e_inv) & np.isfinite(e_tab) & (e_inv > 0) & (e_tab > 0)
        win = int(np.sum(e_inv[both] < e_tab[both]))
        print("%-38s tol %-6g %-4s | photons %6d | inversion better on %6d (%.1f%%) | "
              "median: inv %.3g, table %.3g"
              % (quantity, tol, unit, int(both.sum()), win,
                 100.0 * win / max(int(both.sum()), 1),
                 float(np.median(e_inv[both])), float(np.median(e_tab[both]))))
        paths.append(_row(ns, x, z, e_inv, e_tab, quantity, unit, tol, inv_label, fname, extra,
                          table_note=tnote, inv_text=itxt, tab_text=ttxt))
    return _compose(paths, OUT_DIR / "m5b_arrival_state.png")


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
    if "--arrival" in sys.argv:
        _arrival_figure(ns, d, legs, x, z, ho, hp, th, te_exact, s_ex, L_ex)
        return
    # `table_note`/`extra` carry the gate verdict onto the panels themselves, so the figure cannot
    # be read as "both pass" or "both fail": these are the per-photon counts of the 98 499.
    rows = [
        ("path length", "m", PATH_TOL_M, inv128, np.abs(legs[128]["s"] - s_ex),
         masked(np.abs(d["table_ds_m"])), "m5b_row_path.png",
         " [gate |ds| <= 1 cm to 200 km: 0 fails]",
         " [gate |ds| <= 1 cm to 200 km: 2 434 fails]", "", ""),
        ("optical path", "m", OPT_TOL_M, inv128, np.abs(legs[128]["L"] - L_ex),
         masked(np.abs(d["table_dL_m"])), "m5b_row_optical.png",
         " [6 fails of 98 499, all s > 200 km]",
         " [gate: L_opt <= 3 cm at every photon - 495 fails]", "", ""),
        ("optical path", "m", OPT_TOL_M, inv256, np.abs(legs[256]["L"] - L_ex),
         masked(np.abs(d["table_dL_m"])), "m5b_row_optical256.png",
         " [passes the gate: 0 fails]", " [gate: L_opt <= 3 cm at every photon - 495 fails]",
         "", ""),
        ("direction", "urad", ZEN_TOL_URAD, inv128, np.abs(dte_urad),
         masked(np.abs(d["table_ddir_urad"])), "m5b_row_direction.png",
         " [local zenith at the emission point]", " [interpolated Phi]",
         "direction is NOT solved:\n  theta_emit = atan2(p, sqrt(du (2p+du)))\n"
         "  node-independent: 24 = 128 = 256 nodes, bit-identical\n"
         "  2.2e-3 urad = spline-vs-tracer residual, not quadrature",
         "exactly 0 on 79 981 of 98 499 photons,\n  up to 43.3 urad where the Phi interpolation shows\n"
         "  (the leg has no counterpart to this error)"),
        ("position", "m", POS_TOL_M, inv128, pos_equiv_m,
         masked(np.abs(d["table_dE_m"])), "m5b_row_position.png",
         " [s*dtheta_emit: a direction diagnostic, NOT a reconstruction]",
         " [reconstruction; gate dropped (Q2) - 1 cm is a reference, not a gate]",
         "the emission position is an INPUT\n  this panel is s x delta_theta, max 5.4e-5 m\n"
         "  (it inherits the direction row's exactness)",
         "reconstructed from the interpolated field:\n  10 708 photons over 1 cm, max 281 m\n"
         "  (near-vertical rays)"),
    ]

    paths = []
    for quantity, unit, tol, inv_label, e_inv, e_tab, fname, extra, tnote, itxt, ttxt in rows:
        e_inv = np.asarray(e_inv, float)
        e_tab = np.asarray(e_tab, float)
        both = np.isfinite(e_inv) & np.isfinite(e_tab) & (e_inv > 0) & (e_tab > 0)
        win = int(np.sum(e_inv[both] < e_tab[both]))
        print("%-13s tol %-6g %-4s | photons compared %4d | inversion better on %4d (%.1f%%)"
              % (quantity, tol, unit, int(both.sum()), win, 100.0 * win / max(int(both.sum()), 1)))
        paths.append(_row(ns, x, z, e_inv, e_tab, quantity, unit, tol, inv_label, fname, extra,
                          table_note=tnote, inv_text=itxt, tab_text=ttxt))

    _compose(paths, OUT_PNG)


if __name__ == "__main__":
    main()

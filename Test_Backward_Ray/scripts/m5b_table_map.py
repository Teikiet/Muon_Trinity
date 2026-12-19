"""M5b map data: the forward inversion vs the curve table on the same photons.

Builds a photon sample that FILLS the emission plane (x_p, h_p) — up to two photons per log
cell of a 20 x 16 grid — and, for each sampled photon, measures

  * the curve table at that photon's own (theta, h_obs, h_p): one dedicated table per photon
    (n_p = 500, heights = [h_p], the extinction table loaded for its panel splits), build timed
    and excluded from the per-photon cost, exactly as in `scripts/m5b_headtohead.py` stage B;
  * the forward inversion, as the production leg at 24 / 64 / 128 / 256 nodes and as the
    inverse (position -> theta), on the SAME photons.

Writes `plot/m5b_table_vs_inversion.npz` for `scripts/m5b_plot_map.py`.

Run on CHPC (the per-photon builds are the heavy part):

    sbatch slurm/m5b_table_map.sbatch
"""
from __future__ import annotations

import math
import os
import sys
import time
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))

from scripts.m5b_headtohead import TABLE_N_P, _run_jobs      # noqa: E402
from tbr import forward_inversion as fi                      # noqa: E402

PHOTONS = Path(os.environ.get("TBR_M5B_PHOTONS",
                          str(ROOT / "random_photons_exact.npz")))
OUT_NPZ = Path(os.environ.get("TBR_M5B_MAP_NPZ",
                              str(ROOT / "plot" / "m5b_table_vs_inversion.npz")))

PER_BIN = int(os.environ.get("M5B_MAP_PER_BIN", 2))
# M5B_MAP_ALL=1 uses EVERY photon in the plane instead of the stratified sample.  With the numba
# builds (and the per-worker model cache) a dedicated table per photon is affordable: ~0.02 s each
# for the upward branch and ~0.02 s for the downward one, against 10-25 s / 1.8 s in pure Python.
ALL_PHOTONS = os.environ.get("M5B_MAP_ALL", "0") not in ("0", "", "false", "False")
N_X_BINS = int(os.environ.get("M5B_MAP_NX", 30))
N_Z_BINS = int(os.environ.get("M5B_MAP_NZ", 25))
X_LOG_MIN_KM, X_LOG_MAX_KM = 1.0, 2000.0
Z_LOG_MIN_KM, Z_LOG_MAX_KM = 1.0, 130.0
LEG_NODES = (24, 64, 128, 256)


def sample_indices(rec):
    """Up to PER_BIN photons per log cell of the emission plane, BOTH branches.

    `h_p >= 1.6 km` (just above the ground) and no upper-branch restriction: the below-detector
    photons (sight zenith > 90 deg, up to 145.9 deg in this record) are served by a
    `DownwardTable` built at that photon's own observer and emission altitude, exactly as the
    upper branch is served by a `BackwardTable` (see `scripts/m5b_headtohead.py::_build_table`).
    """
    ho = rec["obs_h_km"].astype(float)
    hp = rec["end_h_km"].astype(float)
    xp = rec["end_x_meridian_km"].astype(float)
    keep = (hp >= 1.6) & (hp <= 119.9) & (xp >= X_LOG_MIN_KM) & (xp <= X_LOG_MAX_KM)
    ids = np.flatnonzero(keep)
    if ALL_PHOTONS:
        return ids
    xe = np.geomspace(X_LOG_MIN_KM, X_LOG_MAX_KM, N_X_BINS + 1)
    ze = np.geomspace(Z_LOG_MIN_KM, Z_LOG_MAX_KM, N_Z_BINS + 1)
    ix = np.clip(np.searchsorted(xe, xp[ids], side="right") - 1, 0, N_X_BINS - 1)
    iz = np.clip(np.searchsorted(ze, hp[ids], side="right") - 1, 0, N_Z_BINS - 1)
    cell = ix * N_Z_BINS + iz
    order = np.argsort(cell, kind="stable")
    cell_s, ids_s = cell[order], ids[order]
    pick = []
    start = 0
    while start < cell_s.size:
        end = start
        while end < cell_s.size and cell_s[end] == cell_s[start]:
            end += 1
        group = ids_s[start:end]
        if group.size > PER_BIN:                      # spread within the cell
            group = group[np.linspace(0, group.size - 1, PER_BIN).astype(int)]
        pick.extend(int(i) for i in group)
        start = end
    return np.asarray(sorted(pick), dtype=int)


def main():
    t0 = time.perf_counter()
    with np.load(PHOTONS) as z:
        rec = {k: z[k] for k in z.files}
    idx = sample_indices(rec)
    ho = rec["obs_h_km"].astype(float)[idx]
    hp = rec["end_h_km"].astype(float)[idx]
    xp = rec["end_x_meridian_km"].astype(float)[idx]
    th = rec["zenith_deg"].astype(float)[idx]
    az = rec["azimuth_deg"].astype(float)[idx]
    s_ex = rec["path_length_km"][idx] * 1000.0
    L_ex = rec["path_length_optical_km"][idx] * 1000.0
    n = idx.size
    print("sample: %d photons%s; above detector %d, below %d"
          % (n, " (ALL photons in the plane)" if ALL_PHOTONS
             else " in %d x %d log cells (<= %d per cell)" % (N_X_BINS, N_Z_BINS, PER_BIN),
             int(np.sum(hp >= ho)), int(np.sum(hp < ho))), flush=True)
    print("sight zenith range %.2f-%.2f deg" % (th.min(), th.max()), flush=True)
    theta_max_deg = float(max(150.0, np.max(th) + 2.0))

    # ---- the inversion on the same photons (no build, so it is cheap)
    legs = {}
    for nodes in LEG_NODES:
        fi.QUAD_NODES = nodes
        fi._QUAD_X, fi._QUAD_W = np.polynomial.legendre.leggauss(nodes)
        t1 = time.perf_counter()
        _, _, s, L, ok, br = fi.forward_state_leg(ho, hp, th)
        legs[nodes] = dict(ds=s - s_ex, dL=L - L_ex,
                           us=1e6 * (time.perf_counter() - t1) / max(idx.size, 1),
                           ok=ok, branch=br)
    fi.QUAD_NODES = 24
    fi._QUAD_X, fi._QUAD_W = np.polynomial.legendre.leggauss(24)
    _, _, s_i, L_i, ok_i, _ = fi.forward_state(ho, hp, xp)
    print("inversion: leg us/photon %s" % {n: round(legs[n]["us"], 2) for n in LEG_NODES},
          flush=True)

    # ---- the curve table, one build per photon
    jobs = [(int(i), float(ho[k]) * 1000.0, float(hp[k]) * 1000.0, float(th[k]), float(az[k]),
             TABLE_N_P, [float(hp[k]) * 1000.0], theta_max_deg) for k, i in enumerate(idx)]
    t1 = time.perf_counter()
    out = _run_jobs(jobs)
    print("table: %d builds in %.1f s wall (%d above / %d below the detector)"
          % (len(jobs), time.perf_counter() - t1,
             int(sum(1 for o in out if o.get("branch") == "up")),
             int(sum(1 for o in out if o.get("branch") == "down"))), flush=True)

    n = idx.size
    tab = dict(ds=np.full(n, np.nan), dL=np.full(n, np.nan), dE=np.full(n, np.nan),
               ddir=np.full(n, np.nan), build_s=np.full(n, np.nan),
               lookup_us=np.full(n, np.nan), valid=np.zeros(n, bool))
    for k, o in enumerate(out):
        tab["build_s"][k] = o["build_s"]
        tab["lookup_us"][k] = o["lookup_us"]
        tab["valid"][k] = bool(o["valid"])
        if not o["valid"]:
            continue
        E_rec = np.array([rec["end_x_km"][idx[k]], rec["end_y_km"][idx[k]],
                          rec["end_z_km"][idx[k]]]) * 1000.0
        d_rec = np.array([rec["end_dir_x"][idx[k]], rec["end_dir_y"][idx[k]],
                          rec["end_dir_z"][idx[k]]])
        d_rec = d_rec / np.linalg.norm(d_rec)
        ub = np.asarray(o["u_backward"])
        tab["dE"][k] = float(np.linalg.norm(np.asarray(o["E"]) - E_rec))
        tab["ds"][k] = o["L"] - s_ex[k]
        tab["dL"][k] = o["Lopt"] - L_ex[k]
        # acos returns RADIANS: x 1e6 gives urad.  (The first version of this script
        # multiplied degrees by 3600*1e6, i.e. 206 265x too large.)
        tab["ddir"][k] = math.acos(min(1.0, max(-1.0, float(np.dot(ub, d_rec))))) * 1e6

    OUT_NPZ.parent.mkdir(parents=True, exist_ok=True)
    np.savez_compressed(
        OUT_NPZ, idx=idx, h_obs_km=ho, h_p_km=hp, x_p_km=xp, theta_deg=th,
        s_exact_m=s_ex, L_exact_m=L_ex,
        table_ds_m=tab["ds"], table_dL_m=tab["dL"], table_dE_m=tab["dE"],
        table_ddir_urad=tab["ddir"], table_build_s=tab["build_s"],
        table_lookup_us=tab["lookup_us"], table_valid=tab["valid"],
        leg_ds_m=np.stack([legs[nn]["ds"] for nn in LEG_NODES]),
        leg_dL_m=np.stack([legs[nn]["dL"] for nn in LEG_NODES]),
        leg_ok=np.stack([legs[nn]["ok"] for nn in LEG_NODES]),
        leg_branch=legs[LEG_NODES[0]]["branch"], leg_nodes=np.asarray(LEG_NODES),
        leg_us_per_photon=np.asarray([legs[nn]["us"] for nn in LEG_NODES]),
        inverse_ds_m=s_i - s_ex, inverse_dL_m=L_i - L_ex, inverse_ok=ok_i,
        table_n_p=np.int64(TABLE_N_P))
    print("wrote %s" % OUT_NPZ, flush=True)

    v = tab["valid"] & np.isfinite(tab["dL"])
    for nodes in LEG_NODES:
        e_leg = np.abs(legs[nodes]["dL"])[v]
        e_tab = np.abs(tab["dL"])[v]
        win = int(np.sum(e_leg < e_tab))
        print("leg %3d vs table: leg better on %d/%d (%.1f%%) | max |dL| leg %.3g m, table %.3g m"
              % (nodes, win, int(v.sum()), 100.0 * win / max(int(v.sum()), 1),
                 e_leg.max(), e_tab.max()), flush=True)
    print("total wall %.1f s" % (time.perf_counter() - t0), flush=True)


if __name__ == "__main__":
    main()

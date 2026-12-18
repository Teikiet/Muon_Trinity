"""M5b: the like-for-like head-to-head on the M5 photon record.

Table lookup, ExactTracer and the forward inversion on IDENTICAL photons, one atmosphere
model (primary), no 990-cell control grid, no production-model arrays.

Stages
  A  inversion (position -> theta, the M5 stress test) and the production shape
     (theta known -> one leg, no root find) on all 20 000 photons, vs the tracer
  B  the table at each photon's own (theta, h_obs, h_p): per-photon build (cold, timed,
     excluded from the per-photon cost), lookup warm; position / direction / s / L_opt
  C  the table's node convergence on a few photons
  D  the production-shape table (10 stored heights, between-height lookup)
  E  the cost table with every yardstick named

Outputs: results/M5b_headtohead.csv and results/M5b_headtohead.npz, plus stdout tables.

Run with the conda python (see Trinity_CORSIKA8_Handoff.md 9.2):
  PY=/uufs/chpc.utah.edu/common/home/u1520754/miniconda3/bin/python
  $PY scripts/m5b_headtohead.py
"""
from __future__ import annotations

import csv
import math
import os
import sys
import time
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))

from tbr import forward_inversion as fi                       # noqa: E402
from tbr.atmosphere import Extinction                         # noqa: E402
from tbr.backward_table import BackwardTable                   # noqa: E402
from tbr.model import make_model                               # noqa: E402
from tbr.paths import ABS_FILE                                 # noqa: E402

PHOTONS = ROOT / "random_photons_exact.npz"
OUT_CSV = ROOT / "results" / "M5b_headtohead.csv"
# The per-photon npz is ~14 MB, which does not belong in git: point TBR_M5B_NPZ at
# scratch on CHPC (the Slurm script does), otherwise it lands next to the CSV.
OUT_NPZ = Path(os.environ.get("TBR_M5B_NPZ", str(ROOT / "results" / "M5b_headtohead.npz")))

N_TABLE = int(os.environ.get("M5B_N_TABLE", 200))      # per-photon table builds
N_CONV = int(os.environ.get("M5B_N_CONV", 3))
N_SHAPE = int(os.environ.get("M5B_N_SHAPE", 3))
N_PROC = int(os.environ.get("M5B_N_PROC", 16))
TABLE_N_P = int(os.environ.get("M5B_TABLE_NP", 500))
SEED = 20261217

# the production heights of config/heights.txt (M4's stored heights)
PROD_HEIGHTS_M = np.array([3500, 5000, 7000, 10000, 15000, 20000, 30000, 50000, 80000,
                           119900.0])

_EX = None
_MODEL = None


def extinction():
    global _EX
    if _EX is None:
        _EX = Extinction.from_file(ABS_FILE)
    return _EX


def primary_model():
    """One `make_model("primary")` per worker process.

    The model is read-only inside a table (the numba kernel copies its arrays), so caching it
    removes the ~0.3-0.5 s of spline/profile construction that would otherwise be paid per
    photon when a dedicated table is built for every photon in the record.
    """
    global _MODEL
    if _MODEL is None:
        _MODEL = make_model("primary")
    return _MODEL


def load_record():
    z = np.load(PHOTONS)
    return {k: z[k] for k in z.files}


def pct(a):
    a = np.abs(np.asarray(a, dtype=float))
    return " ".join("%9.3g" % v for v in np.percentile(a, (50, 95, 100)))


def stage_a(rec):
    """Inversion (stress test) and the production leg, both on the whole record."""
    ho = rec["obs_h_km"].astype(float)
    hp = rec["end_h_km"].astype(float)
    th = rec["zenith_deg"].astype(float)
    xp = rec["end_x_meridian_km"].astype(float)
    s_ex = rec["path_length_km"] * 1000.0
    L_ex = rec["path_length_optical_km"] * 1000.0
    te_ex = rec["end_local_zenith_deg"].astype(float)
    p_ex = rec["p_km"] * 1000.0
    n = ho.size
    d2u = np.pi / 180 * 1e6

    rows = []
    t0 = time.perf_counter()
    th_i, te_i, s_i, L_i, ok_i, _ = fi.forward_state(ho, hp, xp)
    t_inv = time.perf_counter() - t0

    out = {}
    for name, panels, nodes in (("leg24", 1, 24), ("leg64", 1, 64), ("leg128", 1, 128),
                                ("leg8x24", 8, 24)):
        fi.QUAD_NODES = nodes
        fi._QUAD_X, fi._QUAD_W = np.polynomial.legendre.leggauss(nodes)
        t0 = time.perf_counter()
        _, te_l, s_l, L_l, ok_l, br = fi.forward_state_leg(ho, hp, th, panels=panels)
        dt = time.perf_counter() - t0
        out[name] = dict(us=1e6 * dt / n, th=th, te=te_l, s=s_l, L=L_l, ok=ok_l, br=br)
    fi.QUAD_NODES = 24
    fi._QUAD_X, fi._QUAD_W = np.polynomial.legendre.leggauss(24)

    print("=== stage A: %d photons, model %s ===" % (n, fi.model_label(fi.exact_model)))
    print("inverse (position -> theta, brent): %8.2f us/photon   refusals %d"
          % (1e6 * t_inv / n, int((~ok_i).sum())))
    print("  |dtheta| [urad] %s | |dte| %s | |ds| [m] %s | |dL_opt| [m] %s"
          % (pct((th_i - th) * d2u), pct((te_i - te_ex) * d2u), pct(s_i - s_ex),
             pct(L_i - L_ex)))
    for name, d in out.items():
        print("%-8s: %8.2f us/photon   refusals %d" % (name, d["us"], int((~d["ok"]).sum())))
        print("  |ds| [m] %s | |dL_opt| [m] %s | |dte| [urad] %s"
              % (pct(d["s"] - s_ex), pct(d["L"] - L_ex), pct((d["te"] - te_ex) * d2u)))
    ti = fi.theta_from_invariant(ho, p_ex)
    ti = np.where(out["leg24"]["br"] == 2, 180.0 - ti, ti)
    print("theta_from_invariant vs the tracer's launch zenith [urad]: %s" % pct((ti - th) * d2u))

    np.savez_compressed(
        OUT_NPZ,
        h_obs_km=ho, h_p_km=hp, x_p_km=xp, theta_deg=th, p_km=rec["p_km"],
        theta_inv_deg=th_i, theta_emit_inv_deg=te_i, s_inv_m=s_i, L_inv_m=L_i, ok_inv=ok_i,
        theta_leg24_deg=out["leg24"]["th"], theta_emit_leg24_deg=out["leg24"]["te"],
        s_leg24_m=out["leg24"]["s"], L_leg24_m=out["leg24"]["L"],
        branch_leg24=out["leg24"]["br"],
        s_leg128_m=out["leg128"]["s"], L_leg128_m=out["leg128"]["L"],
        s_exact_m=s_ex, L_exact_m=L_ex, theta_emit_exact_deg=te_ex,
        us_per_photon_inverse=1e6 * t_inv / n,
        us_per_photon_leg24=out["leg24"]["us"], us_per_photon_leg64=out["leg64"]["us"],
        us_per_photon_leg128=out["leg128"]["us"], us_per_photon_leg8x24=out["leg8x24"]["us"])
    rows.append(dict(stage="A", case="inverse", n=n, us_per_photon=1e6 * t_inv / n,
                     ds_max_m=float(np.abs(s_i - s_ex).max()),
                     dL_max_m=float(np.abs(L_i - L_ex).max())))
    for name, d in out.items():
        rows.append(dict(stage="A", case=name, n=n, us_per_photon=d["us"],
                         ds_max_m=float(np.abs(d["s"] - s_ex).max()),
                         dL_max_m=float(np.abs(d["L"] - L_ex).max())))
    return rows


def _run_jobs(jobs):
    """Run the table jobs over a process pool.

    Two things matter for throughput when a dedicated table is built per photon:
    * `NUMBA_NUM_THREADS=1` in the workers.  The kernel uses `prange`, so with 16 worker processes
      and the default 16 threads each we would put ~256 threads on 16 cores; pinning the kernel to
      one thread per worker is *faster* in this pattern (measured: 19 ms vs 28 ms per job).
    * a chunksize above 1, so the pool is not paying a dispatch round-trip per photon.
    """
    from concurrent.futures import ProcessPoolExecutor
    chunk = int(os.environ.get("M5B_CHUNK", 8))
    with ProcessPoolExecutor(max_workers=N_PROC) as pool:
        return list(pool.map(_table_worker, jobs, chunksize=max(1, chunk)))


def stage_bcd(rec, rows):
    ho = rec["obs_h_km"].astype(float)
    hp = rec["end_h_km"].astype(float)
    th = rec["zenith_deg"].astype(float)
    az = rec["azimuth_deg"].astype(float)

    # ---- B: the table at each photon's OWN (theta, h_obs, h_p), n_h = 1
    pick = _sample_indices(rec, N_TABLE)
    jobs = [(int(i), float(ho[i]) * 1000.0, float(hp[i]) * 1000.0, float(th[i]), float(az[i]),
             TABLE_N_P, [float(hp[i]) * 1000.0]) for i in pick]
    t0 = time.perf_counter()
    out = _run_jobs(jobs)
    wall = time.perf_counter() - t0
    tab = _errors(rec, out, pick)
    ok = [r for r in tab if r["valid"]]
    bad = [r for r in tab if not r["valid"]]
    print("\n=== stage B: table at each photon's own (theta, h_obs, h_p); n_p=%d, n_h=1 ==="
          % TABLE_N_P)
    print("photon sample %d (upper branch, h_p quantiles + the 10 largest theta); wall %.1f s"
          % (pick.size, wall))
    print("answered %d, refused %d %s" % (len(ok), len(bad), sorted({r["status"] for r in bad})))
    if ok:
        b = np.array([r["build_s"] for r in ok])
        lk = np.array([r["lookup_us"] for r in ok])
        print("cold build per table [s]: median %.2f  p95 %.2f  max %.2f"
              % (np.median(b), np.percentile(b, 95), b.max()))
        print("warm lookup [us]: median %.1f  p95 %.1f" % (np.median(lk), np.percentile(lk, 95)))
        for name, key, unit in (("position |dE|", "dpos_m", "m"), ("central |dphi|*r", "dphi_m", "m"),
                                ("geometric |ds|", "ds_m", "m"), ("optical |dL_opt|", "dL_m", "m"),
                                ("direction |d|", "ddir_urad", "urad")):
            print("  %-18s [%s] %s" % (name, unit, pct([r[key] for r in ok])))
        rows.extend(dict(stage="B", case="table_per_photon_build", n=len(ok),
                         build_s=r["build_s"], lookup_us=r["lookup_us"], dpos_m=r["dpos_m"],
                         dphi_m=r["dphi_m"], ds_m=r["ds_m"], dL_m=r["dL_m"],
                         ddir_urad=r["ddir_urad"], valid=r["valid"], status=r["status"],
                         h_p_km=r["h_p_km"], h_obs_km=r["h_obs_km"], n_p=TABLE_N_P, n_h=1,
                         idx=r["idx"]) for r in ok)

    # ---- C: node convergence of the table at fixed photons
    order = pick[np.argsort(hp[pick])]
    conv_pick = order[np.linspace(0, order.size - 1, N_CONV).astype(int)]
    jobs = [(int(i), float(ho[i]) * 1000.0, float(hp[i]) * 1000.0, float(th[i]), float(az[i]),
             n_p, [float(hp[i]) * 1000.0]) for i in conv_pick for n_p in (100, 200, 500, 1000)]
    out = _run_jobs(jobs)
    print("\n=== stage C: table node convergence (per-photon build, n_h = 1) ===")
    for k, o in enumerate(out):
        if o["valid"]:
            r = _errors(rec, [o], np.asarray([jobs[k][0]]))[0]
            print("  idx %5d h_p %7.2f km n_p %4d: build %7.2f s lookup %7.1f us "
                  "|dE| %9.4g m |ds| %9.4g m |dL| %9.4g m"
                  % (r["idx"], r["h_p_km"], o["n_p"], o["build_s"], o["lookup_us"],
                     r["dpos_m"], r["ds_m"], r["dL_m"]))
            rows.append(dict(stage="C", case="table_conv", n=1, build_s=o["build_s"],
                             lookup_us=o["lookup_us"], dpos_m=r["dpos_m"], dphi_m=r["dphi_m"],
                             ds_m=r["ds_m"], dL_m=r["dL_m"], ddir_urad=r["ddir_urad"],
                             valid=True, status=r["status"], h_p_km=r["h_p_km"],
                             h_obs_km=r["h_obs_km"], n_p=o["n_p"], n_h=1, idx=r["idx"]))
        else:
            print("  idx %5d n_p %4d: REFUSED %s" % (jobs[k][0], o["n_p"], o["status"]))

    # ---- D: the production shape (10 stored heights, between-height lookup)
    up = pick[hp[pick] > 3.5]
    shape_pick = up[np.linspace(0, up.size - 1, N_SHAPE).astype(int)] if up.size else pick[:0]
    jobs = [(int(i), float(ho[i]) * 1000.0, float(hp[i]) * 1000.0, float(th[i]), float(az[i]),
             TABLE_N_P, PROD_HEIGHTS_M) for i in shape_pick]
    out = _run_jobs(jobs)
    print("\n=== stage D: production-shape table (n_h=10 stored heights, between-height) ===")
    for k, o in enumerate(out):
        r = _errors(rec, [o], np.asarray([jobs[k][0]]))[0]
        if o["valid"]:
            print("  idx %5d h_p %7.2f km: build %7.2f s lookup %8.1f us |dE| %9.4g m "
                  "|ds| %9.4g m |dL| %9.4g m" % (r["idx"], r["h_p_km"], o["build_s"],
                                                  o["lookup_us"], r["dpos_m"], r["ds_m"],
                                                  r["dL_m"]))
            rows.append(dict(stage="D", case="table_production_shape", n=1,
                             build_s=o["build_s"], lookup_us=o["lookup_us"],
                             dpos_m=r["dpos_m"], dphi_m=r["dphi_m"], ds_m=r["ds_m"],
                             dL_m=r["dL_m"], ddir_urad=r["ddir_urad"], valid=True,
                             status=r["status"], h_p_km=r["h_p_km"],
                             h_obs_km=r["h_obs_km"], n_p=TABLE_N_P, n_h=len(PROD_HEIGHTS_M),
                             idx=r["idx"]))
        else:
            print("  idx %5d h_p %7.2f km: REFUSED %s"
                  % (jobs[k][0], hp[jobs[k][0]], o["status"]))
    return rows

def _build_table(ho_m, hp_m, th_deg, n_p, heights_m, theta_max_deg=150.0):
    """Build the table a photon needs, on whichever branch it is.

    `BackwardTable` for `h_p >= h_obs` (values from the numba kernel when available: the nodes
    are built directly and the Python `_build_values` is skipped), `DownwardTable` in
    `quadrature_mode="legacy"` - the fast regularised panels, not `scipy.integrate.quad` - for
    `h_p < h_obs`, the branch the earlier M5b stages could not cover because it needs its own
    stored heights.  `theta_max_deg` must exceed the photon's sight zenith (this record reaches
    145.9 deg); the downward grid is Chebyshev in xi = sqrt(cos(theta_c) - cos(theta)).
    """
    model = primary_model()
    ex = extinction()
    heights = np.asarray(heights_m, dtype=float)
    if float(hp_m) >= float(ho_m):
        # build_values=False: the values come from the kernel, so the Python build is skipped
        # entirely (that is what makes ~100 000 dedicated tables affordable).
        tab = BackwardTable(model, extinction=ex, n_p=4, heights=heights,
                            observer_asl_m=float(ho_m), build_values=False)
        tab.n_p = int(n_p)
        tab._build_nodes()
        try:
            from tbr.backward_table_numba import build_values_numba
            tab.direct, tab.grazing = build_values_numba(tab)
        except Exception:                                   # noqa: BLE001
            tab = BackwardTable(model, extinction=ex, n_p=int(n_p), heights=heights,
                                observer_asl_m=float(ho_m))
        return tab, "up"
    from tbr.backward_table import DownwardTable
    tab = DownwardTable(model, extinction=ex, n_p=4, heights=heights,
                        observer_asl_m=float(ho_m), theta_max_deg=float(theta_max_deg),
                        quadrature_mode="legacy", build_values=False)
    try:
        from tbr.backward_table_numba import build_values_numba_downward
        tab.values = build_values_numba_downward(tab, n_p=int(n_p))
    except Exception:                                       # noqa: BLE001
        tab = DownwardTable(model, extinction=ex, n_p=int(n_p), heights=heights,
                            observer_asl_m=float(ho_m), theta_max_deg=float(theta_max_deg),
                            quadrature_mode="legacy")
    return tab, "down"


def _table_worker(job):
    """One (photon, table configuration) job: build the table (cold), then one lookup."""

    """One (photon, table configuration) job: build the table (cold), then one lookup."""
    idx, ho_m, hp_m, th_deg, az_deg, n_p, heights_m = job[:7]
    theta_max_deg = float(job[7]) if len(job) > 7 else 150.0
    out = dict(idx=int(idx), n_p=int(n_p), n_h=len(heights_m), valid=False,
               status="exception", build_s=float("nan"), lookup_us=float("nan"), branch="?")
    try:
        t0 = time.perf_counter()
        tab, out["branch"] = _build_table(ho_m, hp_m, th_deg, n_p, heights_m, theta_max_deg)
        out["build_s"] = time.perf_counter() - t0
        t0 = time.perf_counter()
        res = tab.lookup(float(th_deg), float(hp_m), float(az_deg))
        out["lookup_us"] = (time.perf_counter() - t0) * 1e6
        out["valid"] = bool(res.get("valid"))
        out["status"] = str(res.get("status"))
        if out["valid"]:
            out.update(Phi=float(res["Phi"]), L=float(res["L"]), Lopt=float(res["Lopt"]),
                       E=[float(v) for v in res["E"]],
                       u_backward=[float(v) for v in res["u_backward"]],
                       tau=float(res["tau"]))
    except Exception as exc:                                   # noqa: BLE001
        out["status"] = "exception: %s" % exc
    return out


def _sample_indices(rec, count):
    """Stratified sample of the upper branch (h_p >= h_obs, 3.5 <= h_p <= 119.9 km),
    spread over the emission-altitude quantiles, plus the largest-sight-zenith photons."""
    ho = rec["obs_h_km"].astype(float)
    hp = rec["end_h_km"].astype(float)
    th = rec["zenith_deg"].astype(float)
    ok = (hp >= ho) & (hp >= 3.5) & (hp <= 119.9)
    ids = np.flatnonzero(ok)
    order = ids[np.argsort(hp[ids])]
    q = np.linspace(0, order.size - 1, count).astype(int)
    pick = list(order[q])
    top = ids[np.argsort(-th[ids])][:10]
    pick = sorted(set(int(i) for i in pick) | set(int(i) for i in top))
    return np.asarray(pick, dtype=int)


def _errors(rec, out, pick):
    """Table errors against the record (position, direction, s, L_opt) for the valid ones."""
    z = rec
    ho = z["obs_h_km"].astype(float)[pick]
    hp = z["end_h_km"].astype(float)[pick]
    xp = z["end_x_meridian_km"].astype(float)[pick]
    phi = z["end_phi_deg"].astype(float)[pick]
    s_ex = z["path_length_km"][pick] * 1000.0
    L_ex = z["path_length_optical_km"][pick] * 1000.0
    E_rec = np.stack([z["end_x_km"][pick], z["end_y_km"][pick], z["end_z_km"][pick]], 1) * 1000.0
    d_rec = np.stack([z["end_dir_x"][pick], z["end_dir_y"][pick], z["end_dir_z"][pick]], 1)
    d_rec /= np.linalg.norm(d_rec, axis=1, keepdims=True)
    rows = []
    for k, o in enumerate(out):
        if not o["valid"]:
            rows.append(dict(idx=int(pick[k]), valid=False, status=o["status"],
                             build_s=o["build_s"], lookup_us=o["lookup_us"]))
            continue
        pos = np.asarray(o["E"]) - E_rec[k]
        dpos = float(np.linalg.norm(pos))
        ub = np.asarray(o["u_backward"])
        # radians -> urad (an earlier draft multiplied degrees by 3600*1e6, which inflated
        # every direction residual by 206 265x; the table's direction is analytic from p).
        dang = math.acos(min(1.0, max(-1.0, float(np.dot(ub, d_rec[k]))))) * 1e6
        rows.append(dict(idx=int(pick[k]), valid=True, status=o["status"],
                         build_s=o["build_s"], lookup_us=o["lookup_us"],
                         dpos_m=dpos, dphi_m=math.radians(math.degrees(o["Phi"]) - phi[k])
                         * (6371.0 + hp[k]) * 1000.0,
                         ds_m=o["L"] - s_ex[k], dL_m=o["Lopt"] - L_ex[k], ddir_urad=dang,
                         h_p_km=float(hp[k]), h_obs_km=float(ho[k]), x_p_km=float(xp[k])))
    return rows


def stage_g(rec, rows):
    """The table on the leg's hardest photons.

    Stage B's stratified 210-photon sample did not contain the photons that dominate the
    128-node leg's error, so the tail was never compared like-for-like.  This stage picks the
    ten largest |dL_opt| of the 128-node leg plus the five worst |ds| with s <= 200 km, builds
    one table per photon (same configuration as stage B), and prints the table's error next to
    the leg's error at 24 / 64 / 128 / 256 nodes on the SAME photons.
    """
    ho = rec["obs_h_km"].astype(float)
    hp = rec["end_h_km"].astype(float)
    th = rec["zenith_deg"].astype(float)
    az = rec["azimuth_deg"].astype(float)
    s_ex = rec["path_length_km"] * 1000.0
    L_ex = rec["path_length_optical_km"] * 1000.0

    legs = {}
    for nodes in (24, 64, 128, 256):
        fi.QUAD_NODES = nodes
        fi._QUAD_X, fi._QUAD_W = np.polynomial.legendre.leggauss(nodes)
        legs[nodes] = fi.forward_state_leg(ho, hp, th)
    fi.QUAD_NODES = 24
    fi._QUAD_X, fi._QUAD_W = np.polynomial.legendre.leggauss(24)

    pick = set(np.argsort(-np.abs(legs[128][3] - L_ex))[:10].tolist())
    near = np.flatnonzero(s_ex <= 2e5)
    pick |= set(near[np.argsort(-np.abs(legs[128][2][near] - s_ex[near]))][:5].tolist())
    pick = np.asarray(sorted(int(i) for i in pick))

    jobs = [(int(i), float(ho[i]) * 1000.0, float(hp[i]) * 1000.0, float(th[i]), float(az[i]),
             TABLE_N_P, [float(hp[i]) * 1000.0]) for i in pick]
    out = _run_jobs(jobs)

    print("\n=== stage G: the table on the leg's hardest photons (n_p=%d, n_h=1) ===" % TABLE_N_P)
    print("   the 210-photon stage-B sample missed these; this is the tail check")
    print("%6s %8s %9s %10s | %-26s | %s" % ("idx", "h_p", "theta", "s [km]",
                                             "table |dE| |ds| |dL| [m]",
                                             "leg |ds| at 24/64/128/256 [m]"))
    for k, o in enumerate(out):
        i = jobs[k][0]
        legtxt = " ".join("%9.3g" % abs(legs[n][2][i] - s_ex[i]) for n in (24, 64, 128, 256))
        if o["valid"]:
            r = _errors(rec, [o], np.asarray([i]))[0]
            print("%6d %8.2f %9.4f %10.1f | %9.4g %9.4g %9.4g | %s"
                  % (i, hp[i], th[i], s_ex[i] / 1e3, r["dpos_m"], r["ds_m"], r["dL_m"], legtxt))
            rows.append(dict(stage="G", case="table_hard_tail", n=1, idx=i,
                             build_s=o["build_s"], lookup_us=o["lookup_us"],
                             dpos_m=r["dpos_m"], dphi_m=r["dphi_m"], ds_m=r["ds_m"],
                             dL_m=r["dL_m"], ddir_urad=r["ddir_urad"], valid=True,
                             status=r["status"], h_p_km=float(hp[i]), h_obs_km=float(ho[i]),
                             n_p=TABLE_N_P, n_h=1))
        else:
            print("%6d %8.2f %9.4f %10.1f | REFUSED %-16s | %s"
                  % (i, hp[i], th[i], s_ex[i] / 1e3, o["status"], legtxt))
    return rows


def domain_audit(rec):
    ho = rec["obs_h_km"].astype(float)
    hp = rec["end_h_km"].astype(float)
    th = rec["zenith_deg"].astype(float)
    up = hp >= ho
    print("=== domain audit: the record is not the shape a table takes ===")
    print("photons %d | distinct h_obs %d (%.4f-%.4f km) | distinct h_p %d | distinct theta %d"
          % (ho.size, np.unique(ho).size, ho.min(), ho.max(), np.unique(hp).size,
             np.unique(np.round(th, 6)).size))
    print("upper branch (h_p >= h_obs) %d | lower branch %d | h_p in [1.5,3.5) km %d | "
          "h_p > 119.9 km %d | ended on the ground %d"
          % (int(up.sum()), int((~up).sum()), int(((hp >= 1.5) & (hp < 3.5)).sum()),
             int((hp > 119.9).sum()), int((rec["status"] == "ground").sum())))
    print("the table's observer altitude is a BUILD input (one table serves one h_obs), so the")
    print("record's own (theta, h_obs) pairs need one cold build per distinct h_obs - measured")
    print("in stage B, where the builds are timed and then excluded from the per-photon cost.")


def cost_table(rows):
    """Every yardstick named: the table the decision block must be rebuilt on."""
    print("\n=== cost table (per photon unless stated) ===")
    print("%-40s %14s  %s" % ("route", "cost", "source"))
    cited = [
        ("C++ traceCurvedGround (table + integration)", "0.449 us", "corsika README 13.2"),
        ("C++ CurvedRayTable bare lookup", "0.32 us", "corsika README 13.2"),
        ("C++ telescope-plane table lookup", "2.5 us", "corsika README 13.2"),
        ("C++ legacy exact curved trace (mu=0.5)", "16.74 us", "corsika README 13.2"),
        ("C++ table build (once, cached on disk)", "29.5 s / 214 MB", "corsika README 13.2"),
        ("forward inversion, numpy, brent cap 30", "318 us", "Result.md M5"),
        ("ExactTracer (python, this record)", "6373 us", "Result.md M5"),
    ]
    for name, cost, src in cited:
        print("%-40s %14s  %s" % (name, cost, src))
    for r in rows:
        if r.get("stage") == "A":
            print("%-40s %14s  %s" % (r["case"] + " (numpy, this run)",
                                      "%.2f us" % r["us_per_photon"], "M5b stage A"))
    for stage, label in (("B", "table, per-photon build (cold)"),
                         ("D", "table, production shape (n_h=10)")):
        sel = [r for r in rows if r.get("stage") == stage]
        if sel:
            print("%-40s %14s  %s" % (label, "%.2f s" % float(np.median([r["build_s"] for r in sel])),
                                      "M5b stage %s median" % stage))
            print("%-40s %14s  %s" % (label + ", warm lookup",
                                      "%.1f us" % float(np.median([r["lookup_us"] for r in sel])),
                                      "M5b stage %s median" % stage))


FIELDS = ("stage", "case", "n", "idx", "us_per_photon", "build_s", "lookup_us", "n_p", "n_h",
          "h_p_km", "h_obs_km", "dpos_m", "dphi_m", "ds_m", "dL_m", "ddir_urad", "valid",
          "status")


def write_csv(rows):
    OUT_CSV.parent.mkdir(parents=True, exist_ok=True)
    with OUT_CSV.open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=FIELDS, extrasaction="ignore")
        w.writeheader()
        for r in rows:
            w.writerow(r)
    print("\nwrote %s (%d rows) and %s" % (OUT_CSV.name, len(rows), OUT_NPZ.name))


def main():
    t0 = time.perf_counter()
    rec = load_record()
    domain_audit(rec)
    rows = stage_a(rec)
    rows = stage_bcd(rec, rows)
    rows = stage_g(rec, rows)
    cost_table(rows)
    write_csv(rows)
    print("total wall %.1f s" % (time.perf_counter() - t0))


if __name__ == "__main__":
    main()

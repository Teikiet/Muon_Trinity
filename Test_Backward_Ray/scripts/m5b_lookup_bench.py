"""M5b: the lookup-only cost, measured the way a table is actually used.

The map figure times **one lookup on a freshly built table** (`_table_worker` in
`scripts/m5b_headtohead.py`), which is this benchmark's protocol - one dedicated table per photon -
but it is not how a table is used: in production a table is built once and then queried many times,
and the first query on a fresh table also pays first-call costs (cold caches on the value arrays it
has just written).  On the leg side the figure's number is a **vectorized batch** (98 499 photons in
one call), while a production loop calls it once per photon.

This script separates all of that:

  * first lookup on a fresh table (what the figure plots),
  * steady-state lookup on the same table (the reuse case),
at a stored height (the figures' configuration) and between stored heights (the production shape,
10 heights from `config/heights.txt`), plus the leg both batched and one photon per call.

Run (conda python; see Trinity_CORSIKA8_Handoff.md 9.2):

    PY=/uufs/chpc.utah.edu/common/home/u1520754/miniconda3/bin/python
    TBR_M5B_MAP_NPZ=/scratch/general/vast/u1520754/tbr/M5b_table_vs_inversion.npz \\
        $PY scripts/m5b_lookup_bench.py

Outputs: `results/M5b_lookup_bench.csv` plus a stdout table.  No Slurm needed: ~200 builds at
0.037 s plus a few thousand lookups.
"""
from __future__ import annotations

import csv
import os
import sys
import time
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))

from tbr import forward_inversion as fi                              # noqa: E402
from scripts.m5b_headtohead import _build_table, PROD_HEIGHTS_M      # noqa: E402

NPZ = Path(os.environ.get("TBR_M5B_MAP_NPZ",
                          str(ROOT / "plot" / "m5b_table_vs_inversion.npz")))
PHOTONS = ROOT / "random_photons_exact.npz"
OUT_CSV = ROOT / "results" / "M5b_lookup_bench.csv"

TABLE_N_P = 500
N_TABLES = int(os.environ.get("M5B_BENCH_TABLES", 200))     # stratified stored-height tables
N_REPEAT = int(os.environ.get("M5B_BENCH_REPEAT", 20))      # lookups per table, steady state
N_LEG_CALLS = int(os.environ.get("M5B_BENCH_LEG", 300))     # photons for the per-call leg timing
LEG_NODES = (24, 128, 256)
BETWEEN_M = (25000.0, 40000.0, 65000.0, 100000.0, 118000.0)  # heights between stored ones


def _pcts(a):
    a = np.asarray(a, float)
    return tuple(np.percentile(a, [5, 50, 95]))


def _stored_height(d, rec, rng, sel):
    """First lookup on a fresh table vs steady state on the same table (stored height)."""
    ho = d["h_obs_km"].astype(float)
    hp = d["h_p_km"].astype(float)
    th = d["theta_deg"].astype(float)
    az = rec["azimuth_deg"].astype(float)[d["idx"].astype(int)]
    rows = []
    for k in sel:
        tab, branch = _build_table(float(ho[k]) * 1000.0, float(hp[k]) * 1000.0, float(th[k]),
                                   TABLE_N_P, [float(hp[k]) * 1000.0], 150.0)
        t0 = time.perf_counter()
        tab.lookup(float(th[k]), float(hp[k]) * 1000.0, float(az[k]))
        first_us = (time.perf_counter() - t0) * 1e6
        # stay inside the table's own domain: +-5 deg around the photon's own sight zenith
        ths = np.clip(th[k] + rng.uniform(-5.0, 5.0, N_REPEAT), 0.2, 89.8)
        ts = np.empty(N_REPEAT)
        for j, tq in enumerate(ths):
            a = time.perf_counter()
            tab.lookup(float(tq), float(hp[k]) * 1000.0, float(az[k]))
            ts[j] = (time.perf_counter() - a) * 1e6
        rows.append(dict(kind="stored_height", branch=branch, h_p_km=float(hp[k]),
                         theta_deg=float(th[k]), first_us=first_us,
                         steady_p5_us=float(np.percentile(ts, 5)),
                         steady_med_us=float(np.median(ts)),
                         steady_p95_us=float(np.percentile(ts, 95))))
    return rows


def _between_heights(d, rec, rng, sel):
    """The production shape: 10 stored heights, queries BETWEEN them (the slow branch)."""
    ho = d["h_obs_km"].astype(float)
    th = d["theta_deg"].astype(float)
    az = rec["azimuth_deg"].astype(float)[d["idx"].astype(int)]
    rows = []
    for k in sel:
        tab, branch = _build_table(float(ho[k]) * 1000.0, 20000.0, float(th[k]),
                                   TABLE_N_P, PROD_HEIGHTS_M, 150.0)
        for hq in BETWEEN_M:
            t0 = time.perf_counter()
            tab.lookup(float(th[k]), hq, float(az[k]))
            first_us = (time.perf_counter() - t0) * 1e6
            ts = np.empty(N_REPEAT)
            for j in range(N_REPEAT):
                a = time.perf_counter()
                tab.lookup(float(np.clip(th[k] + rng.uniform(-5.0, 5.0), 0.2, 89.8)), hq,
                           float(az[k]))
                ts[j] = (time.perf_counter() - a) * 1e6
            rows.append(dict(kind="between_heights", branch=branch, h_p_km=float(hq),
                             theta_deg=float(th[k]), first_us=first_us,
                             steady_p5_us=float(np.percentile(ts, 5)),
                             steady_med_us=float(np.median(ts)),
                             steady_p95_us=float(np.percentile(ts, 95))))
    return rows


def _leg(d, rng):
    """The leg batched (the figure's number) and one photon per call (a production loop)."""
    ho = d["h_obs_km"].astype(float)
    hp = d["h_p_km"].astype(float)
    th = d["theta_deg"].astype(float)
    sel = rng.choice(ho.size, min(N_LEG_CALLS, ho.size), replace=False)
    rows = []
    for nodes in LEG_NODES:
        fi.QUAD_NODES = nodes
        fi._QUAD_X, fi._QUAD_W = np.polynomial.legendre.leggauss(nodes)
        t0 = time.perf_counter()
        fi.forward_state_leg(ho, hp, th)                      # one call, whole record
        batch_us = (time.perf_counter() - t0) * 1e6 / ho.size
        i0 = int(sel[0])
        fi.forward_state_leg(ho[i0:i0 + 1], hp[i0:i0 + 1], th[i0:i0 + 1])     # warm up
        ts = np.empty(sel.size)
        for j, i in enumerate(sel):
            a = time.perf_counter()
            fi.forward_state_leg(ho[i:i + 1], hp[i:i + 1], th[i:i + 1])
            ts[j] = (time.perf_counter() - a) * 1e6
        rows.append(dict(kind="leg_%d_nodes" % nodes, branch="n/a", h_p_km=float("nan"),
                         theta_deg=float("nan"), first_us=batch_us,
                         steady_p5_us=float(np.percentile(ts, 5)),
                         steady_med_us=float(np.median(ts)),
                         steady_p95_us=float(np.percentile(ts, 95))))
    fi.QUAD_NODES = 24
    fi._QUAD_X, fi._QUAD_W = np.polynomial.legendre.leggauss(24)
    return rows


def main():
    if not NPZ.exists():
        raise SystemExit("%s not found; run slurm/m5b_table_map.sbatch first" % NPZ)
    with np.load(NPZ) as z:
        d = {k: z[k] for k in z.files}
    with np.load(PHOTONS) as z:
        rec = {k: z[k] for k in z.files}
    rng = np.random.default_rng(20261217)

    # stratified over the emission plane, so the timing sample is not one corner
    order = np.lexsort((d["theta_deg"].astype(float), d["h_p_km"].astype(float)))
    sel = order[np.linspace(0, order.size - 1, N_TABLES).astype(int)]

    rows = _stored_height(d, rec, rng, sel)
    rows += _between_heights(d, rec, rng, sel[:max(2, N_TABLES // 40)])
    rows += _leg(d, rng)

    print("lookup cost: one table built per configuration, then REUSED (%d lookups each)" % N_REPEAT)
    print("  %-22s %-8s %10s %10s %10s %10s" %
          ("kind", "branch", "first[us]", "p5[us]", "median[us]", "p95[us]"))
    for kind in ("stored_height", "between_heights", "leg_24_nodes", "leg_128_nodes",
                 "leg_256_nodes"):
        sub = [r for r in rows if r["kind"] == kind]
        if not sub:
            continue
        print("  %-22s %-8s %10.1f %10.1f %10.1f %10.1f"
              % (kind, sub[0]["branch"],
                 np.median([r["first_us"] for r in sub]),
                 np.median([r["steady_p5_us"] for r in sub]),
                 np.median([r["steady_med_us"] for r in sub]),
                 np.median([r["steady_p95_us"] for r in sub])))
    print("  leg rows: 'first[us]' is the BATCHED per-photon cost (the figure's number); the steady")
    print("  columns are ONE PHOTON PER CALL, which is what a production loop pays.")

    OUT_CSV.parent.mkdir(parents=True, exist_ok=True)
    with OUT_CSV.open("w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=["kind", "branch", "h_p_km", "theta_deg", "first_us",
                                           "steady_p5_us", "steady_med_us", "steady_p95_us"])
        w.writeheader()
        for r in rows:
            w.writerow(r)
    print("wrote %s" % OUT_CSV)


if __name__ == "__main__":
    main()


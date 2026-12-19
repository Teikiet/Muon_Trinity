"""M5b: the per-photon gate accounting, as a repo script (reviewer task #1).

The gate (Plan.md, reviewer decision Q2) is `L_opt <= 3 cm` at EVERY photon, geometric `s` to 1 cm
up to ~200 km, and the position gate dropped.  A gate of that form has to be quoted as a COUNT of
failing photons, not as a percentile - so this script reports, per configuration, how many photons
fail, how many of those are inside the 200 km qualifier, and the worst case; then it names the
photons that cause each failure (record row, altitude, sight zenith, path length, and whether the
photon belongs to the `is_returning_sample`).

It runs on the map npz written by `scripts/m5b_table_map.py`, so the table numbers are the same
measurements the figures are drawn from.

    PY=/uufs/chpc.utah.edu/common/home/u1520754/miniconda3/bin/python
    TBR_M5B_PHOTONS=$PWD/random_photons_numba_with_returns.npz \\
    TBR_M5B_MAP_NPZ=$SCRATCH/tbr/M5b_table_vs_inversion_numawr.npz \\
        $PY scripts/m5b_gate.py

Outputs `results/M5b_gate.csv` (one row per configuration) and `results/M5b_gate_worst.csv` (the
worst photons per configuration), plus a stdout table.
"""
from __future__ import annotations

import csv
import os
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))

from tbr import forward_inversion as fi                              # noqa: E402

NPZ = Path(os.environ.get("TBR_M5B_MAP_NPZ",
                          str(ROOT / "plot" / "m5b_table_vs_inversion.npz")))
PHOTONS = Path(os.environ.get("TBR_M5B_PHOTONS",
                              str(ROOT / "random_photons_exact.npz")))
# Overridable, so the accounting of several records can coexist in results/ and each quoted number
# has a file behind it.
OUT_CSV = Path(os.environ.get("TBR_M5B_GATE_CSV", str(ROOT / "results" / "M5b_gate.csv")))
OUT_WORST = Path(os.environ.get("TBR_M5B_GATE_WORST", str(ROOT / "results" / "M5b_gate_worst.csv")))

TOL_LOPT_M = 3.0e-2           # L_opt <= 3 cm at every photon
TOL_S_M = 1.0e-2              # geometric s to 1 cm ...
NEAR_KM = 200.0               # ... up to ~200 km (Q5: does L_opt carry the same qualifier?)
LEG_NODES = (24, 128, 256)
N_WORST = 8


def main():
    if not NPZ.exists():
        raise SystemExit("%s not found; run scripts/m5b_table_map.py first" % NPZ)
    with np.load(NPZ) as z:
        d = {k: z[k] for k in z.files}
    with np.load(PHOTONS) as z:
        rec = {k: z[k] for k in z.files}

    ridx = d["idx"].astype(int)
    ho = d["h_obs_km"].astype(float)
    hp = d["h_p_km"].astype(float)
    th = d["theta_deg"].astype(float)
    s_ex = d["s_exact_m"].astype(float)
    L_ex = d["L_exact_m"].astype(float)
    near = s_ex <= NEAR_KM * 1e3
    valid = d["table_valid"].astype(bool)
    ret = (np.asarray(rec["is_returning_sample"], bool)[ridx]
           if "is_returning_sample" in rec else np.zeros(ridx.size, bool))

    legs = {}
    for nodes in LEG_NODES:
        fi.QUAD_NODES = nodes
        fi._QUAD_X, fi._QUAD_W = np.polynomial.legendre.leggauss(nodes)
        _, _, s, L, ok, _ = fi.forward_state_leg(ho, hp, th)
        legs[nodes] = (s, L)
    fi.QUAD_NODES = 24
    fi._QUAD_X, fi._QUAD_W = np.polynomial.legendre.leggauss(24)

    print("record %s | npz %s" % (PHOTONS.name, NPZ.name))
    print("%d photons in the plane (%d returning) | %d at s <= %.0f km | %d above / %d below"
          % (ridx.size, int(ret.sum()), int(near.sum()), NEAR_KM,
             int((hp >= ho).sum()), int((hp < ho).sum())))

    rows, worst_rows = [], []

    def account(name, dL, ds):
        dL = np.abs(np.asarray(dL, float))
        ds = np.abs(np.asarray(ds, float))
        out = {}
        for key, v, tol in (("L_opt", dL, TOL_LOPT_M), ("s", ds, TOL_S_M)):
            fail = v > tol
            out[key] = (int(fail.sum()), int((fail & near).sum()), float(v.max()))
        rows.append(dict(config=name,
                         lopt_fail=out["L_opt"][0], lopt_fail_near=out["L_opt"][1],
                         lopt_max_m=out["L_opt"][2],
                         s_fail=out["s"][0], s_fail_near=out["s"][1], s_max_m=out["s"][2]))
        print("  %-9s | L_opt > 3 cm: %5d (%6.3f %%), of those s<=200 km: %5d | max %.4g m"
              % (name, out["L_opt"][0], 100.0 * out["L_opt"][0] / dL.size,
                 out["L_opt"][1], out["L_opt"][2]))
        print("  %-9s | |ds|  > 1 cm: %5d (%6.3f %%), of those s<=200 km: %5d | max %.4g m"
              % ("", out["s"][0], 100.0 * out["s"][0] / ds.size, out["s"][1], out["s"][2]))
        return out

    print("\nper-photon gate accounting (%d photons):" % ridx.size)
    account("table", d["table_dL_m"], d["table_ds_m"])
    for nodes in LEG_NODES:
        account("leg %d" % nodes, legs[nodes][1] - L_ex, legs[nodes][0] - s_ex)

    # ---- which photons cause each failure: the reviewer's question about the worst case
    print("\nworst photons per configuration (record row, h_p, theta, s, |dL_opt|, sample):")
    cases = [("table", np.abs(np.asarray(d["table_dL_m"], float)))]
    cases += [("leg_%d" % n, np.abs(legs[n][1] - L_ex)) for n in LEG_NODES]
    for name, v in cases:
        print("  %s:" % name)
        for k in np.argsort(v)[::-1][:N_WORST]:
            if v[k] <= TOL_LOPT_M:
                break
            print("    row %6d  h_p %7.2f km  theta %8.3f deg  s %8.1f km  |dL_opt| %.4g m  %s"
                  % (ridx[k], hp[k], th[k], s_ex[k] / 1e3, v[k],
                     "returning" if ret[k] else "base"))
            worst_rows.append(dict(config=name, record_row=int(ridx[k]), h_p_km=float(hp[k]),
                                   theta_deg=float(th[k]), s_km=float(s_ex[k] / 1e3),
                                   dL_opt_m=float(v[k]), returning=bool(ret[k])))

    # ---- the extra quantities the figures carry
    dE = np.abs(np.asarray(d["table_dE_m"], float))[valid]
    ddir = np.abs(np.asarray(d["table_ddir_urad"], float))
    print("\ntable: |dE| > 1 cm on %d of %d (max %.4g m) | direction exactly 0 on %d, max %.2f urad"
          % (int((dE > 1e-2).sum()), dE.size, dE.max(), int((ddir == 0).sum()), ddir.max()))
    print("table: build median %.4f s | first-lookup median %.1f us"
          % (float(np.median(d["table_build_s"])), float(np.median(d["table_lookup_us"]))))
    print("leg: us/photon %s" % {int(n): round(float(u), 1)
                                 for n, u in zip(d["leg_nodes"], d["leg_us_per_photon"])})

    OUT_CSV.parent.mkdir(parents=True, exist_ok=True)
    with OUT_CSV.open("w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=["config", "lopt_fail", "lopt_fail_near", "lopt_max_m",
                                           "s_fail", "s_fail_near", "s_max_m"])
        w.writeheader()
        for r in rows:
            w.writerow(r)
    with OUT_WORST.open("w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=["config", "record_row", "h_p_km", "theta_deg", "s_km",
                                           "dL_opt_m", "returning"])
        w.writeheader()
        for r in worst_rows:
            w.writerow(r)
    print("\nwrote %s and %s" % (OUT_CSV, OUT_WORST))


if __name__ == "__main__":
    main()

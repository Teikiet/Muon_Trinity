"""M5b stage H: why does the curve table fail on 495 short near-horizontal photons?

The whole-record map (`scripts/m5b_table_map.py`) shows the table exceeding the reviewer's
`L_opt <= 3 cm` on **495 of 98 499** photons.  Every one of them sits at `s <= 37.4 km` with the
emission 0-0.7 km above a 3.0-3.1 km detector and a near-horizontal sight line (theta 88.9-90.0
deg, 488 of the 495 above 89), where the table's error is 0.736 m on a 1.4 km leg (5e-4 relative)
and `dL_opt ~ ds` to five digits - i.e. purely geometric.  The map build stores a height at the
photon's own `h_p` (`heights=[h_p]`), so this is NOT the between-height interpolation.

The question this stage answers: is that a **node-budget** failure of the table's own path
quadrature (it converges with `n_p`) or a **structural** one at short near-horizontal legs (it does
not)?  It matters because the two have different owners: a node budget is a knob, a structural
limit is a limit.

Method.  Take the worst of the 495 spread over the error range and rebuild each table at
`n_p` = 500 / 1000 / 2000 / 4000 with the map's own configuration (`heights=[h_p]`, primary model,
extinction off), so the only thing that changes is the path-node count.  Three photons from the
same regime that already *pass* are carried as controls, and the forward inversion's leg is
evaluated on the same photons for reference.

Run (conda python; see Trinity_CORSIKA8_Handoff.md 9.2):

    PY=/uufs/chpc.utah.edu/common/home/u1520754/miniconda3/bin/python
    TBR_M5B_MAP_NPZ=/scratch/general/vast/u1520754/tbr/M5b_table_vs_inversion.npz \\
        $PY scripts/m5b_stage_h.py

Outputs: `results/M5b_stage_h.csv` plus a stdout table.  No Slurm needed: a few dozen builds at
~0.04 s each.
"""
from __future__ import annotations

import csv
import os
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))

from tbr import forward_inversion as fi                        # noqa: E402
from scripts.m5b_headtohead import _run_jobs                    # noqa: E402

NPZ = Path(os.environ.get("TBR_M5B_MAP_NPZ",
                          str(ROOT / "plot" / "m5b_table_vs_inversion.npz")))
PHOTONS = Path(os.environ.get("TBR_M5B_PHOTONS",
                          str(ROOT / "random_photons_exact.npz")))
OUT_CSV = ROOT / "results" / "M5b_stage_h.csv"

TOL_M = 3.0e-2
N_P_LADDER = (500, 1000, 2000, 4000)
N_WORST = 12                     # of the 495
N_CONTROL = 3
LEG_NODES = (128, 256)


def pick(d):
    """The photons to rebuild: the worst of the 495 (spread over the error range), plus controls.

    Controls are taken from the SAME regime (the table's failing corner) but on the passing side,
    nearest the 3 cm boundary - the strongest test that the ladder is not just resolving a
    non-converging corner in general.
    """
    dL = np.abs(d["table_dL_m"].astype(float))
    hp = d["h_p_km"].astype(float)
    th = d["theta_deg"].astype(float)
    s_km = d["s_exact_m"].astype(float) / 1e3
    fail = dL > TOL_M
    corner = (s_km <= 40.0) & (hp >= 3.0) & (hp <= 3.75) & (th >= 88.9) & (th <= 90.0)
    order = np.flatnonzero(fail)[np.argsort(dL[fail])[::-1]]
    worst = order[np.linspace(0, order.size - 1, N_WORST).astype(int)]
    near = np.flatnonzero(corner & ~fail)
    control = near[np.argsort(dL[near])[::-1][:N_CONTROL]]
    return (np.concatenate([worst, control]),
            np.array(["fail"] * worst.size + ["control"] * control.size))


def main():
    if not NPZ.exists():
        raise SystemExit("%s not found; run slurm/m5b_table_map.sbatch first" % NPZ)
    with np.load(NPZ) as z:
        d = {k: z[k] for k in z.files}
    with np.load(PHOTONS) as z:
        rec = {k: z[k] for k in z.files}

    ids, kind = pick(d)
    print("stage H: %d of the %d failing photons + %d controls from the same corner"
          % (int((kind == "fail").sum()),
             int((np.abs(d["table_dL_m"]) > TOL_M).sum()), int((kind == "control").sum())))

    # `ids` are POSITIONS in the map npz; the photon's row in the photon record is `d["idx"][ids]`.
    # Everything looked up in `rec` must use the RECORD index.  The first version of this script
    # used `ids` for the azimuth, which silently took another photon's azimuth (harmless for `L_opt`
    # under spherical symmetry, but wrong), and printed positions as if they were record indices.
    ridx = d["idx"].astype(int)[ids]
    ho = d["h_obs_km"].astype(float)[ids]
    hp = d["h_p_km"].astype(float)[ids]
    th = d["theta_deg"].astype(float)[ids]
    az = rec["azimuth_deg"].astype(float)[ridx]
    s_ex = d["s_exact_m"].astype(float)[ids]
    L_ex = d["L_exact_m"].astype(float)[ids]
    # round-trip: the record row named in the CSV must be the photon the npz describes
    if not np.allclose(rec["end_h_km"].astype(float)[ridx], hp, rtol=0.0, atol=1e-9):
        raise SystemExit("idx/h_p mismatch: d['idx'] does not name the photon in the npz")

    # the inversion leg on the same photons, for reference
    legs = {}
    for nodes in LEG_NODES:
        fi.QUAD_NODES = nodes
        fi._QUAD_X, fi._QUAD_W = np.polynomial.legendre.leggauss(nodes)
        _, _, _, L, ok, _ = fi.forward_state_leg(ho, hp, th)
        legs[nodes] = np.abs(L - L_ex)
    fi.QUAD_NODES = 24
    fi._QUAD_X, fi._QUAD_W = np.polynomial.legendre.leggauss(24)

    jobs = [(int(ridx[k]), float(ho[k]) * 1000.0, float(hp[k]) * 1000.0, float(th[k]),
             float(az[k]), int(n_p), [float(hp[k]) * 1000.0], 150.0)
            for k in range(ids.size) for n_p in N_P_LADDER]
    out = _run_jobs(jobs)

    dL = {n_p: np.full(ids.size, np.nan) for n_p in N_P_LADDER}
    for k, o in enumerate(out):
        row = k // len(N_P_LADDER)
        if o["valid"]:
            dL[N_P_LADDER[k % len(N_P_LADDER)]][row] = abs(float(o["Lopt"]) - L_ex[row])

    print("\n  %-7s %-8s %8s %9s %9s | %s | %s"
          % ("idx", "kind", "h_p[km]", "theta", "s[km]",
             "  ".join("n_p=%-6d" % n for n in N_P_LADDER), "leg128/256 [m]"))
    for r in range(ids.size):
        print("  %-7d %-8s %8.2f %9.4f %9.1f | %s | %.2e / %.2e"
              % (ridx[r], kind[r], hp[r], th[r], s_ex[r] / 1e3,
                 "  ".join("%9.3e" % dL[n][r] for n in N_P_LADDER),
                 legs[128][r], legs[256][r]))

    isfail = kind == "fail"
    print("\n  convergence (over the %d failing photons):" % int(isfail.sum()))
    for n_p in N_P_LADDER:
        v = dL[n_p][isfail]
        print("    n_p=%-5d max %.4e m  median %.4e m  (n=%d)"
              % (n_p, np.nanmax(v), np.nanmedian(v), int(np.isfinite(v).sum())))
    for n_p in N_P_LADDER:
        print("    control n_p=%-5d max %.4e m" % (n_p, np.nanmax(dL[n_p][~isfail])))

    OUT_CSV.parent.mkdir(parents=True, exist_ok=True)
    with OUT_CSV.open("w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["idx", "kind", "h_p_km", "theta_deg", "s_km"]
                   + ["table_np%d_m" % n for n in N_P_LADDER]
                   + ["leg128_m", "leg256_m"])
        for r in range(ids.size):
            w.writerow([int(ridx[r]), kind[r], "%.6f" % hp[r], "%.8f" % th[r],
                        "%.6f" % (s_ex[r] / 1e3)]
                       + ["%.6e" % dL[n][r] for n in N_P_LADDER]
                       + ["%.6e" % legs[128][r], "%.6e" % legs[256][r]])
    print("wrote %s" % OUT_CSV)


if __name__ == "__main__":
    main()

"""M3: generate the 10^5-pair backward control set, one zenith angle per task.

  python3 scripts/gen_control.py --model primary --task 37
  python3 scripts/gen_control.py --model production --task 37 --out-root DIR

Grid (fixed, committed): config/theta.txt (100 nodes: 60 uniform in cos over
0-85 deg then 40 uniform in theta over 85-92), config/phi.txt (100 nodes
0-180 deg), config/heights.txt (10 heights, top 119900 m).

Per task: ONE theta, all 100 phi, all 10 heights.  One backward trace per
(theta, phi) with `h_targets = HEIGHTS` records every production height in a
single pass, so an emission point is guaranteed to connect to the observer.

Per pair it writes: E (the crossing position), the local direction at E, L,
L_opt, tau, plus theta, phi, h, p, r_t, status - and the **model variant in the
file header** (Result.md M3), because the primary and secondary models differ by
tens of metres at grazing incidence.

status is per pair:
  valid           the ray reached that production height
  ground-blocked  it hit the ground first (theta > ~91.74 deg at 2944 m, and a
                  blocked ray still appears - it is a row with a status, not a
                  missing row)
  failed          it neither reached the height nor hit the ground (max_path /
                  max_steps) - expected to be empty, and reported as such

Output: <out-root>/control/<model>/theta_<idx>.npz, with a 0-d `meta` string
holding the full header.  The task exits 0 immediately if its output exists, so
a preempted guest job can be resubmitted without redoing work (Plan.md 5).
"""
import argparse
import sys
import time
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))

from tbr.atmosphere import EARTH_RADIUS_M, Extinction  # noqa: E402
from tbr.exact_tracer import (  # noqa: E402
    GROUND_ASL_M, OBSERVER_ASL_M, ExactTracer)
from tbr.model import MODELS, make_model, model_label  # noqa: E402
from tbr.paths import ABS_FILE, OUT_ROOT, REPO_ROOT  # noqa: E402

WAVELENGTH_NM = 400.0
FLOAT_KEYS = ("theta", "phi", "h", "ex", "ey", "ez", "ux", "uy", "uz",
              "L", "Lopt", "tau", "p", "rt")


def read_grid(name):
    """A committed config grid: one number per line, `#` comments stripped."""
    out = []
    for line in (REPO_ROOT / "config" / name).read_text().splitlines():
        line = line.split("#", 1)[0].strip()
        if line:
            out.append(float(line))
    return out


def theta_nodes():
    return read_grid("theta.txt")


def phi_nodes():
    return read_grid("phi.txt")


def heights():
    return read_grid("heights.txt")


def out_path(out_root, kind, task, tag=""):
    sub = "control" if not tag else f"control_{tag}"
    return Path(out_root) / sub / kind / f"theta_{task:03d}.npz"


def build_meta(kind, label, task, theta, n_phi, hs, counts, wall_s, statuses,
               tag="", atol_tau=1e-3, tol_radius_m=1e-4):
    return "\n".join([
        "Test_Backward_Ray M3 control set - backward ray table control pairs",
        f"model          : {kind}",
        f"model_label    : {label}",
        f"tag            : {tag or '(M3 default)'}",
        f"task           : {task}   (one zenith angle; array 0-99)",
        f"theta_deg      : {theta:.9f}",
        f"phi_nodes      : {n_phi}  (0..180 deg, config/phi.txt)",
        f"heights_m      : {' '.join(f'{h:g}' for h in hs)}",
        f"pairs          : {len(counts)} rows = 1 theta x {n_phi} phi x {len(hs)} h",
        f"valid          : {counts.count('valid')}",
        f"ground_blocked : {counts.count('ground-blocked')}",
        f"failed         : {counts.count('failed')}",
        f"trace_statuses : {statuses}",
        f"observer_asl_m : {OBSERVER_ASL_M}",
        f"ground_asl_m   : {GROUND_ASL_M}",
        f"earth_radius_m : {EARTH_RADIUS_M}",
        f"wavelength_nm  : {WAVELENGTH_NM}   dispersion: off (f_phase = f_group = 1)",
        f"atmosphere     : {ABS_FILE.name} extinction on (tau is a path integral)",
        f"atol_tau       : {atol_tau:g}",
        f"tol_radius_m   : {tol_radius_m:g}",
        f"runtime_s      : {wall_s:.3f}",
        f"generated_by   : scripts/gen_control.py  (python RK4 control tracer)",
    ])


def generate(kind, task, out_root, overwrite=False, extinction=None, tag="",
             atol_tau=1e-3, tol_radius_m=1e-4, theta_range=None):
    thetas, phis, hs = theta_nodes(), phi_nodes(), heights()
    if not 0 <= task < len(thetas):
        raise SystemExit(f"--task must be in [0, {len(thetas) - 1}]")
    theta = thetas[task]
    if theta_range and not (theta_range[0] <= theta <= theta_range[1]):
        print(f"[{kind} task {task}] theta={theta:.4f} outside --theta-range "
              f"{theta_range} - nothing to do")
        return 0
    path = out_path(out_root, kind, task, tag)
    if path.exists() and not overwrite:
        print(f"[{kind} task {task}] {path} exists - nothing to do")
        return 0

    ex = extinction if extinction is not None else Extinction.from_file(ABS_FILE)
    model = make_model(kind, ex, WAVELENGTH_NM)
    tracer = ExactTracer(model, atol_tau=atol_tau)
    t0 = time.time()
    rows, statuses = [], []
    for phi in phis:
        r = tracer.trace_backward(theta, phi, h_targets=hs,
                                  tol_radius_m=tol_radius_m)
        statuses.append(r.status)
        for h in hs:
            c = r.crossing(h)
            if c is not None:
                rows.append((theta, phi, "valid", r.p, r.r_t,
                             h, c.x[0], c.x[1], c.x[2], c.u[0], c.u[1], c.u[2],
                             c.L, c.L_opt, c.tau))
            else:
                rows.append((theta, phi,
                             "ground-blocked" if r.status == "ground" else "failed",
                             r.p, r.r_t, h, np.nan, np.nan, np.nan,
                             np.nan, np.nan, np.nan, np.nan, np.nan, np.nan))
    wall_s = time.time() - t0

    arr = {k: np.array([row[i] for row in rows]) for i, k in enumerate(
        ("theta", "phi", "status", "p", "rt", "h", "ex", "ey", "ez",
         "ux", "uy", "uz", "L", "Lopt", "tau"))}
    counts = [row[2] for row in rows]
    meta = build_meta(kind, model_label(model), task, theta, len(phis), hs,
                      counts, wall_s, ",".join(sorted(set(statuses))),
                      tag=tag, atol_tau=atol_tau, tol_radius_m=tol_radius_m)
    path.parent.mkdir(parents=True, exist_ok=True)
    np.savez_compressed(path, meta=np.array(meta), runtime_s=np.array(wall_s),
                        **arr)
    print(f"[{kind} task {task}] theta={theta:.4f}  valid={counts.count('valid')} "
          f"blocked={counts.count('ground-blocked')} failed={counts.count('failed')} "
          f" r_t={arr['rt'][0] - EARTH_RADIUS_M:.1f} m a.s.l.  {wall_s:.2f} s"
          f"  -> {path}")
    return 0


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--model", choices=list(MODELS), default="primary")
    ap.add_argument("--task", type=int, required=False,
                    help="zenith index in config/theta.txt (Slurm array id)")
    ap.add_argument("--out-root", default=None,
                    help=f"output root (default {OUT_ROOT})")
    ap.add_argument("--overwrite", action="store_true")
    ap.add_argument("--list-tasks", action="store_true",
                    help="print task -> theta and exit")
    ap.add_argument("--tag", default="",
                    help="output tag: control_<tag>/ instead of control/ (M4)")
    ap.add_argument("--atol-tau", type=float, default=1e-3,
                    help="tracer tolerance for tau (M3 shipped 1e-3)")
    ap.add_argument("--tol-radius", type=float, default=1e-4,
                    help="radius-crossing tolerance [m] (M3 shipped 1e-4)")
    ap.add_argument("--theta-range", type=float, nargs=2, default=None,
                    metavar=("LO", "HI"),
                    help="only generate tasks with LO <= theta <= HI")
    args = ap.parse_args(argv)

    if args.list_tasks:
        for i, th in enumerate(theta_nodes()):
            if args.theta_range and not (args.theta_range[0] <= th
                                         <= args.theta_range[1]):
                continue
            print(f"{i}\t{th:.9f}")
        return 0
    if args.task is None:
        ap.error("--task is required (or use --list-tasks)")
    return generate(args.model, args.task, args.out_root or OUT_ROOT,
                    args.overwrite, tag=args.tag, atol_tau=args.atol_tau,
                    tol_radius_m=args.tol_radius, theta_range=args.theta_range)


if __name__ == "__main__":
    raise SystemExit(main())

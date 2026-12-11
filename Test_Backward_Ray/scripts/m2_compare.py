"""M2b: compare the python tracer against the standalone C++ DP5 reference, on
BOTH atmosphere models.

  python3 scripts/m2_compare.py                  # both models
  python3 scripts/m2_compare.py --model primary  # just the primary reference

  -> results/M2_cpp_compare.csv          (model stamped; both variants in one file)
  -> results/M2_cpp_rows_<model>.csv     (the raw C++ rows, one file per model)
  -> ref/rays.txt                        (the 20 rays both sides integrate)

One model, two integrators
--------------------------
The C++ side (`ref/dp5_ref.cpp`) integrates **the same model function** as the
python side, stepped by the C++'s own Dopri5; the python side uses adaptive RK4
with step doubling.  Nothing about the *model* is left to differ:

  primary     `ref/spline50.txt` -- 50 nodes, denominator 3, analytic dS/dh
              <-> `tbr.model.AtmosphereModel`
  production  the CHER_DUMP_TABLE dump through `cc::RefractiveIndexTable`
              <-> `tbr.exact_tracer.AtmFast`

so the agreement bounds the two integrators, which is what the 1 cm / 0.01 ns
gate is about.  `production` is retained only to measure how far the C++ as
built is from the primary reference (Result.md M2b).
"""
import argparse
import subprocess
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(ROOT / "scripts"))

from tbr.exact_tracer import (  # noqa: E402
    C_LIGHT, ExactTracer, arrival_direction, observer_position)
from tbr.model import MODELS, PRIMARY, PRODUCTION, make_model, model_label  # noqa: E402
from tbr.paths import ABS_FILE, CPP_DUMP  # noqa: E402

THETAS = [0.0, 5.0, 15.0, 30.0, 45.0, 60.0, 70.0, 80.0, 84.0, 86.0,
          88.0, 89.0, 90.0, 90.5, 91.0, 91.2, 91.5, 91.6, 91.7, 92.0]
HEIGHTS = []
for _line in (ROOT / "config" / "heights.txt").read_text().splitlines():
    _line = _line.split("#", 1)[0].strip()
    if _line:
        HEIGHTS.append(float(_line))

SPLINE_FILE = ROOT / "ref" / "spline50.txt"


def write_rays(path):
    x0 = observer_position()
    lines = []
    for i, th in enumerate(THETAS):
        u = -arrival_direction(th, 0.0)
        lines.append(" ".join([str(i), f"{x0[0]:.12g}", f"{x0[1]:.12g}", f"{x0[2]:.12g}",
                               f"{u[0]:.12g}", f"{u[1]:.12g}", f"{u[2]:.12g}",
                               str(len(HEIGHTS))] + [f"{h:.12g}" for h in HEIGHTS]))
    path.write_text("\n".join(lines) + "\n")
    return path


def cpp_model_input(kind):
    """The file the C++ reference reads for this model."""
    if kind == PRIMARY:
        from dump_spline import write_spline_file
        return write_spline_file(SPLINE_FILE)
    return CPP_DUMP


def cpp_model_flag(kind):
    return "spline" if kind == PRIMARY else "production"


def run_cpp(kind, binp, rays, out, tol_scale=1.0):
    cmd = [str(binp), str(cpp_model_input(kind)), str(rays), str(out),
           "--model", cpp_model_flag(kind),
           f"--tol-scale={tol_scale:.12g}"]
    subprocess.run(cmd, check=True)
    rows = {}
    with open(out) as fh:
        for line in fh:
            if not line.strip() or line.lstrip().startswith("#"):
                continue
            p = line.split()
            if len(p) < 13 or p[0] == "id":
                continue
            rows[(int(p[0]), round(float(p[1]), 6))] = [float(v) for v in p[2:]]
    return rows


def run_python(kind, ex):
    tr = ExactTracer(make_model(kind, ex, 400.0))
    rows = []
    for i, th in enumerate(THETAS):
        r = tr.trace_backward(th, 0.0, h_targets=HEIGHTS)
        for c in r.crossings:
            rows.append(dict(id=i, h=c.h_asl_m, x=c.x[0], y=c.x[1], z=c.x[2],
                             ux=c.u[0], uy=c.u[1], uz=c.u[2], L=c.L, Lopt=c.L_opt,
                             steps=r.steps, status=r.status))
    return rows


def compare(kind, ex, binp, rays):
    """(rows, summary dict) for one model.  rows: theta, h, drho, dt_ns, dL, steps."""
    label = model_label(make_model(kind, ex, 400.0))
    cpp_out = ROOT / "results" / f"M2_cpp_rows_{kind}.csv"
    cpp = run_cpp(kind, binp, rays, cpp_out)
    py = run_python(kind, ex)

    rows = []
    for r in py:
        key = (r["id"], round(r["h"], 6))
        if key not in cpp:
            continue
        # cpp columns after the id/h pair: x y z ux uy uz L Lopt steps rejected evals
        c = cpp[key]
        drho = float(np.linalg.norm(np.array([r["x"] - c[0], r["y"] - c[1],
                                              r["z"] - c[2]])))
        dt_ns = abs(r["Lopt"] - c[7]) / C_LIGHT * 1e9
        rows.append((THETAS[r["id"]], r["h"], drho, dt_ns, r["L"] - c[6],
                     r["steps"], int(c[8])))
    return rows, label


def print_summary(kind, label, rows):
    print(f"\n=== model {kind}: {label}")
    print(f"rays compared: {len(rows)} (of {len(THETAS)} x {len(HEIGHTS)} = "
          f"{len(THETAS) * len(HEIGHTS)} pairs)")
    if not rows:
        return
    d = np.array([[r[2], r[3], r[4]] for r in rows])
    for j, nm in enumerate(("|drho| [m]", "|dt| [ns]", "|dL| [m]")):
        print(f"  {nm:11s} median {np.median(d[:, j]):.3e}  "
              f"p99 {np.percentile(d[:, j], 99):.3e}  max {d[:, j].max():.3e}")
    for th in (0.0, 30.0, 85.0, 90.5, 91.0, 91.6):
        sel = [r for r in rows if abs(r[0] - th) < 1e-9]
        if sel:
            print(f"  theta={th:5.1f}: max |drho| {max(s[2] for s in sel):.3e} m, "
                  f"max |dt| {max(s[3] for s in sel):.3e} ns, "
                  f"max |dL| {max(abs(s[4]) for s in sel):.3e} m, "
                  f"steps py {sel[0][5]} / cpp {sel[0][6]}")


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--model", choices=list(MODELS) + ["both"], default="both")
    args = ap.parse_args(argv)

    kinds = list(MODELS) if args.model == "both" else [args.model]
    if PRODUCTION in kinds and not CPP_DUMP.exists():
        print(f"missing C++ dump {CPP_DUMP}; run scripts/dump_cpp_table.sh first")
        return 2
    binp = ROOT / "ref" / "dp5_ref"
    if not binp.exists():
        print(f"missing {binp}; build it with the line in its header comment")
        return 2

    from tbr.atmosphere import Extinction
    ex = Extinction.from_file(ABS_FILE)
    rays = write_rays(ROOT / "ref" / "rays.txt")

    all_rows = []
    for kind in kinds:
        rows, label = compare(kind, ex, binp, rays)
        print_summary(kind, label, rows)
        for r in rows:
            all_rows.append((kind,) + r)

    out = ROOT / "results" / "M2_cpp_compare.csv"
    out.parent.mkdir(parents=True, exist_ok=True)
    with open(out, "w") as fh:
        fh.write("# Test_Backward_Ray M2b - python tracer vs standalone C++ DP5 "
                 "reference, one model two integrators\n")
        fh.write("# gate: |drho| < 1 cm and |dt| < 0.01 ns for every ray\n")
        fh.write("model,theta_deg,h_asl_m,d_rho_m,d_t_ns,d_L_m,py_steps,cpp_steps\n")
        for kind, t, h, drho, dt, dL, s1, s2 in all_rows:
            fh.write(f"{kind},{t:.3f},{h:.1f},{drho:.6e},{dt:.6e},{dL:.6e},{s1},{s2}\n")
    print(f"\nwrote {out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

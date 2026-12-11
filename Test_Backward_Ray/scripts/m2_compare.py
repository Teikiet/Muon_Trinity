"""M2: compare the python tracer against the standalone C++ DP5 reference.

  python3 scripts/m2_compare.py            # ~20 s
  -> ref/rays.txt, $SCRATCH-free: results/M2_cpp_compare.csv, prints the summary

The C++ side (ref/dp5_ref.cpp) integrates the SAME refractive-index table as the
production binary (it reads the CHER_DUMP_TABLE dump) with the C++'s own
Dopri5 stepper; the python side uses adaptive RK4 with step doubling.  Two
independent integrators on one model, so the agreement bounds either.
"""
import subprocess
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))

from tbr.atmosphere import AtmProfile, Extinction, spline_eval  # noqa: E402
from tbr.exact_tracer import (  # noqa: E402
    C_LIGHT, OBSERVER_ASL_M, ExactTracer, arrival_direction, observer_position)
from tbr.paths import ABS_FILE, ATM_FILE, CPP_DUMP  # noqa: E402

THETAS = [0.0, 5.0, 15.0, 30.0, 45.0, 60.0, 70.0, 80.0, 84.0, 86.0,
          88.0, 89.0, 90.0, 90.5, 91.0, 91.2, 91.5, 91.6, 91.7, 92.0]
HEIGHTS = []
for _line in (ROOT / "config" / "heights.txt").read_text().splitlines():
    _line = _line.split("#", 1)[0].strip()
    if _line:
        HEIGHTS.append(float(_line))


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


def run_python(atm, ex):
    tr = ExactTracer(atm, ex, wavelength_nm=400.0)
    rows = []
    for i, th in enumerate(THETAS):
        r = tr.trace_backward(th, 0.0, h_targets=HEIGHTS)
        for c in r.crossings:
            rows.append(dict(id=i, h=c.h_asl_m, x=c.x[0], y=c.x[1], z=c.x[2],
                             ux=c.u[0], uy=c.u[1], uz=c.u[2], L=c.L, Lopt=c.L_opt,
                             steps=r.steps, status=r.status))
    return rows


def main():
    if not CPP_DUMP.exists():
        print(f"missing C++ dump {CPP_DUMP}; run scripts/dump_cpp_table.sh first")
        return 2
    binp = ROOT / "ref" / "dp5_ref"
    if not binp.exists():
        print(f"missing {binp}; build it with:\n"
              "  g++ -O3 -std=c++17 -I ~/corsika -o ref/dp5_ref ref/dp5_ref.cpp")
        return 2

    rays = write_rays(ROOT / "ref" / "rays.txt")
    cpp_out = ROOT / "results" / "M2_cpp_rows.csv"
    subprocess.run([str(binp), str(CPP_DUMP), str(rays), str(cpp_out)], check=True)

    atm = AtmProfile.from_file(ATM_FILE)
    ex = Extinction.from_file(ABS_FILE)
    py = run_python(atm, ex)

    cpp = {}
    with open(cpp_out) as fh:
        next(fh)
        for line in fh:
            p = line.split()
            if len(p) < 13:
                continue
            cpp[(int(p[0]), round(float(p[1]), 6))] = [float(v) for v in p[2:]]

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

    out = ROOT / "results" / "M2_cpp_compare.csv"
    with open(out, "w") as fh:
        fh.write("theta_deg,h_asl_m,d_rho_m,d_t_ns,d_L_m,py_steps,cpp_steps\n")
        for t, h, drho, dt, dL, s1, s2 in rows:
            fh.write(f"{t:.3f},{h:.1f},{drho:.6e},{dt:.6e},{dL:.6e},{s1},{s2}\n")

    print(f"rays compared: {len(rows)} (of {len(THETAS)} x {len(HEIGHTS)} = "
          f"{len(THETAS)*len(HEIGHTS)} pairs)")
    if rows:
        d = np.array([[r[2], r[3], r[4]] for r in rows])
        for j, nm in enumerate(("|drho| [m]", "|dt| [ns]", "|dL| [m]")):
            print(f"  {nm:11s} median {np.median(d[:, j]):.3e}  "
                  f"p99 {np.percentile(d[:, j], 99):.3e}  max {d[:, j].max():.3e}")
        for th in (0.0, 30.0, 85.0, 90.5, 91.6):
            sel = [r for r in rows if abs(r[0] - th) < 1e-9]
            if sel:
                print(f"  theta={th:5.1f}: max |drho| {max(s[2] for s in sel):.3e} m, "
                      f"max |dt| {max(s[3] for s in sel):.3e} ns, "
                      f"max |dL| {max(abs(s[4]) for s in sel):.3e} m")
    print(f"wrote {out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

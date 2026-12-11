"""M2b: the measurements the reviewer asked for, on the PRIMARY model.

  python3 scripts/m2b_primary.py           # theta = 90.5 and 91, all ten heights

  -> results/M2b_primary_convergence.csv    python(scale) vs C++(same scale)
  -> results/M2b_primary_invariant.csv      p conservation through the perigee
  -> results/M2b_primary_vs_production.csv  "how far is the current C++" gap
  -> results/M2b_summary.txt                the headline numbers (feeds Result.md)

Three questions, three tables
-----------------------------
1. Convergence: the shipped tolerances must put |drho| and |dt| inside the
   1 cm / 0.01 ns gate *on the smooth model*, and tightening them must make
   things better, not worse (M2's finding was that no tolerance could fix the
   kinked production derivative - that is the property that changed here).
2. `p` conservation: n r sin(psi) must survive the perigee (target 1e-9 rel).
3. Model gap: primary vs production at the same (theta, h), both traced with the
   same python integrator at a tight tolerance, so the number is the *model*
   difference and not an integrator artefact.
"""
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(ROOT / "scripts"))

from m2_compare import HEIGHTS, run_cpp  # noqa: E402
from tbr.atmosphere import EARTH_RADIUS_M, Extinction  # noqa: E402
from tbr.exact_tracer import (  # noqa: E402
    C_LIGHT, ExactTracer, arrival_direction, observer_position, p_invariant)
from tbr.model import PRIMARY, PRODUCTION, make_model, model_label  # noqa: E402
from tbr.paths import ABS_FILE  # noqa: E402

THETAS = [90.5, 91.0]
SCALES = (1e3, 1e2, 1e1, 1.0)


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


def trace(kind, ex, theta, scale=1.0):
    model = make_model(kind, ex, 400.0)
    tr = ExactTracer(model, atol_pos=1e-4 * scale, atol_dir=1e-13 * scale,
                     atol_tau=1e-3, rtol=1e-11 * scale)
    return tr.trace_backward(theta, 0.0, h_targets=HEIGHTS)


def crossing_table(model, theta, scale=1e-2):
    """{h_asl_m: Crossing} of one model at a tight tolerance."""
    tr = ExactTracer(model, atol_pos=1e-4 * scale, atol_dir=1e-13 * scale,
                     atol_tau=1e-3, rtol=1e-11 * scale)
    r = tr.trace_backward(theta, 0.0, h_targets=HEIGHTS)
    return {round(c.h_asl_m, 6): c for c in r.crossings}


def perigee_drift(model, theta, scale=1.0, stop_h_m=119900.0):
    """Worst RELATIVE p drift of the integrator along the ray, up to `stop_h_m`.

    Reported next to `RayResult.p_drift` because that metric also covers the
    overshoot steps *past the model's top node*, where the above-grid policy sets
    n-1 = 0 and `p` therefore jumps by up to 1e-10 (a **model** edge, not an
    integrator error).  M2's "<= 9.8e-10 including the perigee" and M2b's
    "<= 1.0e-10" are both that jump; this number is the perigee itself.
    """
    tr = ExactTracer(model, atol_pos=1e-4 * scale, atol_dir=1e-13 * scale,
                     atol_tau=1e-3, rtol=1e-11 * scale)
    x0 = observer_position()
    u0 = -arrival_direction(theta, 0.0)
    p0 = p_invariant(model, x0, u0)
    y = [float(x0[0]), float(x0[1]), float(x0[2]),
         float(u0[0]), float(u0[1]), float(u0[2]), 0.0, 0.0]
    h = max(tr.h_min, min(1.0, tr._limit(tr._r(y))))
    worst = 0.0
    for _ in range(200000):
        h = min(h, tr._limit(tr._r(y)))
        yn, err = tr._try_step(y, h)
        if err > 1.0:
            h *= max(0.1, tr.safety * err ** -0.2)
            continue
        rn = tr._r(yn)
        if rn <= EARTH_RADIUS_M or (rn - EARTH_RADIUS_M) > stop_h_m:
            break
        worst = max(worst, abs(p_invariant(model, yn[0:3], yn[3:6]) - p0) / p0)
        y = yn
        h *= tr._grow(err)
    return worst


def production_variants(ex):
    """The production model, and the 'spline fixed, slope still stepped' variant.

    The decomposition matters for the C++ fix (M2c): it separates the h^2/6
    spline defect from the per-10 m-cell constant slope.
    """
    from tbr.atmosphere import AtmProfile
    from tbr.exact_tracer import AtmFast
    from tbr.paths import ATM_FILE
    return {
        "production": make_model(PRODUCTION, ex, 400.0),
        "spline3_stepped": AtmFast(AtmProfile.from_file(ATM_FILE, spline_denominator=3.0),
                                   ex, 400.0),
    }


def convergence_line(ex, binp, rays, theta, theta_idx, scale):
    """(python(scale), C++(scale)) on the primary model, one row per height."""
    out = ROOT / "results" / f"M2b_cpp_rows_primary_{theta:g}_{scale:g}.csv"
    cpp = run_cpp(PRIMARY, binp, rays, out, tol_scale=scale)
    r = trace(PRIMARY, ex, theta, scale)
    rows = []
    for c in r.crossings:
        key = (theta_idx, round(c.h_asl_m, 6))
        if key not in cpp:
            continue
        v = cpp[key]
        rows.append(dict(theta=theta, h=c.h_asl_m, tol_scale=scale,
                         d_rho_m=float(np.linalg.norm(c.x - np.array(v[0:3]))),
                         d_t_ns=abs(c.L_opt - v[7]) / C_LIGHT * 1e9,
                         py_steps=r.steps, cpp_steps=int(v[8]),
                         py_L=c.L, cpp_L=v[6]))
    return rows


def main():
    ex = Extinction.from_file(ABS_FILE)
    binp = ROOT / "ref" / "dp5_ref"
    if not binp.exists():
        print(f"missing {binp}; build it with the line in its header comment")
        return 2
    rays = write_rays(ROOT / "ref" / "rays_m2b.txt")
    label = model_label(make_model(PRIMARY, ex, 400.0))

    # ---- 1. convergence vs tolerance, python vs the C++ on the SAME model ------
    conv = []
    for theta_idx, theta in enumerate(THETAS):
        for scale in SCALES:
            conv.extend(convergence_line(ex, binp, rays, theta, theta_idx, scale))

    # ---- 2. p through the perigee, 3. the production-vs-primary gap ------------
    inv, gap = [], []
    model = make_model(PRIMARY, ex, 400.0)
    for theta in THETAS:
        r_py = trace(PRIMARY, ex, theta)                # shipped tolerances
        inv.append(dict(theta=theta, p=r_py.p, p_drift=r_py.p_drift,
                        p_drift_abs=r_py.p_drift_abs, r_t_asl_m=r_py.r_t - EARTH_RADIUS_M,
                        p_drift_perigee=perigee_drift(model, theta),
                        p_drift_perigee_tight=perigee_drift(model, theta, 1e-2),
                        steps=r_py.steps, status=r_py.status))
        ref = crossing_table(model, theta)
        for variant, other in production_variants(ex).items():
            for hk, c2 in crossing_table(other, theta).items():
                c = ref.get(hk)
                if c is None:
                    continue
                gap.append(dict(theta=theta, variant=variant, h=c.h_asl_m,
                                d_rho_m=float(np.linalg.norm(c.x - c2.x)),
                                d_t_ns=abs(c.L_opt - c2.L_opt) / C_LIGHT * 1e9,
                                d_L_m=c.L - c2.L))

    # ---- write -----------------------------------------------------------------
    res = ROOT / "results"
    res.mkdir(parents=True, exist_ok=True)
    with open(res / "M2b_primary_convergence.csv", "w") as fh:
        fh.write(f"# primary model: {label}\n")
        fh.write("# python RK4 vs standalone C++ DP5 on the SAME model; tol_scale\n")
        fh.write("# multiplies BOTH sides' tolerances (1.0 = shipped settings)\n")
        fh.write("model,theta_deg,h_asl_m,tol_scale,d_rho_m,d_t_ns,py_steps,cpp_steps,"
                 "py_L_m,cpp_L_m\n")
        for x in conv:
            fh.write(f"primary,{x['theta']:.3f},{x['h']:.1f},{x['tol_scale']:.0e},"
                     f"{x['d_rho_m']:.6e},{x['d_t_ns']:.6e},{x['py_steps']},"
                     f"{x['cpp_steps']},{x['py_L']:.6f},{x['cpp_L']:.6f}\n")
    with open(res / "M2b_primary_invariant.csv", "w") as fh:
        fh.write(f"# p = n r sin(psi) through the perigee; primary model: {label}\n")
        fh.write("# p_drift_perigee: worst relative drift along the ray up to the\n")
        fh.write("# 119.9 km production height (the perigee itself, no overshoot)\n")
        fh.write("theta_deg,p_m,p_drift,p_drift_abs,r_t_asl_m,p_drift_perigee,"
                 "p_drift_perigee_tight,steps,status\n")
        for x in inv:
            fh.write(f"{x['theta']:.3f},{x['p']:.9f},{x['p_drift']:.6e},"
                     f"{x['p_drift_abs']:.6e},{x['r_t_asl_m']:.3f},"
                     f"{x['p_drift_perigee']:.6e},{x['p_drift_perigee_tight']:.6e},"
                     f"{x['steps']},{x['status']}\n")
    with open(res / "M2b_primary_vs_production.csv", "w") as fh:
        fh.write("# primary vs a production variant at the same (theta, h), same\n")
        fh.write("# python integrator, tight tolerance -> the MODEL gap\n")
        fh.write("# variant=spline3_stepped separates the h^2/6 spline defect from\n")
        fh.write("# the per-10 m-cell constant slope (both are in 'production')\n")
        fh.write("theta_deg,variant,h_asl_m,d_rho_m,d_t_ns,d_L_m\n")
        for x in gap:
            fh.write(f"{x['theta']:.3f},{x['variant']},{x['h']:.1f},"
                     f"{x['d_rho_m']:.6e},{x['d_t_ns']:.6e},{x['d_L_m']:.6e}\n")

    # ---- summary ---------------------------------------------------------------
    shipped = [x for x in conv if x["tol_scale"] == 1.0]
    drho_max = max(x["d_rho_m"] for x in shipped)
    dt_max = max(x["d_t_ns"] for x in shipped)
    loose = [x for x in conv if x["tol_scale"] == SCALES[0]]
    lines = [
        "Test_Backward_Ray M2b - primary model at the grazing angles",
        f"model          : {label}",
        f"angles         : {THETAS} deg x {len(HEIGHTS)} heights "
        f"({int(HEIGHTS[0])}..{int(HEIGHTS[-1])} m)",
        "",
        "GATE, python(shipped) vs C++ DP5 on the same smooth model:",
        f"  |drho| max {drho_max:.3e} m  (target < 1e-2 m)",
        f"  |dt|   max {dt_max:.3e} ns (target < 1e-2 ns)",
        "  -> %s with %.0fx / %.0fx margin" % (
            "PASS" if drho_max < 1e-2 and dt_max < 1e-2 else "FAIL",
            1e-2 / drho_max, 1e-2 / dt_max),
        "",
        "Same comparison at the loosest tolerance (tol_scale 1e3):",
        f"  |drho| max {max(x['d_rho_m'] for x in loose):.3e} m, "
        f"|dt| max {max(x['d_t_ns'] for x in loose):.3e} ns",
        "",
        "p conservation through the perigee (relative drift, target < 1e-9):",
    ]
    for x in inv:
        lines.append(f"  theta={x['theta']:.1f}: r_t = {x['r_t_asl_m']:.1f} m a.s.l., "
                     f"p = {x['p']:.6f} m, drift {x['p_drift']:.3e} "
                     f"(perigee only {x['p_drift_perigee']:.3e}, "
                     f"{x['p_drift_perigee_tight']:.3e} tight), steps {x['steps']}")
    lines += ["", "Production vs primary at the same points (the MODEL gap):"]
    for variant in ("production", "spline3_stepped"):
        sel = [x for x in gap if x["variant"] == variant]
        if not sel:
            continue
        lines.append(f"  [{variant}] max {max(x['d_rho_m'] for x in sel):.3e} m, "
                     f"max {max(x['d_t_ns'] for x in sel):.3e} ns "
                     f"(h = {sel[0]['h']:.0f} .. {sel[-1]['h']:.0f} m)")
    text = "\n".join(lines) + "\n"
    (res / "M2b_summary.txt").write_text(text)
    print(text)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

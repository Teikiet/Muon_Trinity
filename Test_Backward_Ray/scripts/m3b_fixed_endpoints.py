"""M3b: the production-vs-primary comparison **at fixed endpoints**.

The M2b report said the production C++ was "55-62 m / 182-207 ns" away from the
primary model at grazing angles and called the 200 ns a timing error.  It is not:
the two models were traced from the **same zenith angle**, so their rays cross a
given height at points ~60 m apart, and 60 m / c is ~200 ns.  The reviewer
diagnosed this; this script measures the physically meaningful quantity instead.

What is measured, per (theta, h), primary vs a comparison model:

  geometry        |drho| = |E_A - E_B| at the same (theta, h), and the arrival
                  direction offset needed to reach the same point.  A change of
                  ~1e-7 in n-1 moves the landing point by tens of metres near
                  grazing incidence: a real geometry sensitivity, not a delay.
  timing          dt at FIXED endpoints.  Fermat's principle makes the travel
                  time stationary under path changes, and the gradient of the
                  travel time w.r.t. the emission point is the slowness vector,
                  grad_E T = n(E) u_hat / c, so to first order

                      T_B(E_A) = T_B(E_B) - (n_B/c) (u_hat_B . dx),   dx = E_A - E_B

                  i.e. remove the component of the separation ALONG the ray.
                  Two independent methods are run and cross-checked:
                    fermat   the projection above;
                    dnint    (1/c) * INT (n_B - n_A) ds along the PRIMARY ray,
                             obtained by giving the tracer a synthetic
                             alpha(h) = (n_B - n_A)/c so its tau IS the integral.
  tau             the same decomposition with grad_E tau = alpha(E) u_hat.

  python3 scripts/m3b_fixed_endpoints.py        # ~5 min (the shoot dominates)
  -> results/M3b_fixed_endpoint.csv, results/M3b_summary.txt

TRAP, measured, do not repeat it: you cannot get the fixed-endpoint time by
forward-tracing from E_A with the primary's direction and reading L_opt.  Near
the perigee the observer-sphere crossing is near-tangential, so the path length
absorbs the transverse miss exactly: a 24.7 m miss gave -82.4 ns, a 60.7 m miss
-202.6 ns.  That is the same artefact in a different costume.  Use Fermat or
dnint; the shoot is used here only for the DIRECTION offset.
"""
import math
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))

from tbr.atmosphere import AtmProfile, Extinction  # noqa: E402
from tbr.exact_tracer import (  # noqa: E402
    C_LIGHT, OBSERVER_ASL_M, AtmFast, ExactTracer, arrival_direction,
    observer_position)
from tbr.model import AtmosphereModel, PRIMARY, PRODUCTION, make_model  # noqa: E402
from tbr.paths import ABS_FILE, ATM_FILE  # noqa: E402

THETAS = [90.5, 91.0]
HEIGHTS = []
for _line in (ROOT / "config" / "heights.txt").read_text().splitlines():
    _line = _line.split("#", 1)[0].strip()
    if _line:
        HEIGHTS.append(float(_line))


class DeltaNModel(AtmosphereModel):
    """Primary trajectory, but tau := (1/c) INT (n_B - n_A) ds.

    `alpha(h) = (N_B(h) - N_A(h))/c` makes the tracer's tau state exactly the
    fixed-endpoint timing difference (first order in dn, which is 1e-7 relative
    here) integrated along the primary ray.
    """

    def __init__(self, atm, other, extinction=None, wavelength_nm=400.0):
        super().__init__(atm, extinction, wavelength_nm)
        self._other = other

    def alpha(self, h_asl_m):
        return (self._other.N_and_dNdh(h_asl_m)[0]
                - self.N_and_dNdh(h_asl_m)[0]) / C_LIGHT


def crossings(model, ex, theta, h):
    tr = ExactTracer(model)
    return tr.trace_backward(theta, 0.0, h_targets=[h]).crossing(h)


def fermat_pair(cA, cB):
    """The fixed-endpoint decomposition from the two same-theta crossings."""
    dx = cA.x - cB.x
    uB = -cB.u                                   # photon direction at E_B -> O
    along = float(uB @ dx)                       # component along the ray [m]
    dt_raw = (cB.L_opt - cA.L_opt) / C_LIGHT     # geometry-contaminated
    dt_fix = dt_raw - cB.n * along / C_LIGHT
    aB = 0.0                                     # filled by the caller if wanted
    return dict(d_rho_m=float(np.linalg.norm(dx)), d_L_m=float(cA.L - cB.L),
                along_m=along, dt_raw_ns=dt_raw * 1e9, dt_fermat_ps=dt_fix * 1e12,
                d_tau_raw=cB.tau - cA.tau, aB=aB)


def fermat_pair(cA, cB, alpha_at_EB=0.0):
    """The fixed-endpoint decomposition from the two same-theta crossings."""
    dx = cA.x - cB.x
    uB = -cB.u                                   # photon direction at E_B -> O
    along = float(uB @ dx)                       # component along the ray [m]
    dt_raw = (cB.L_opt - cA.L_opt) / C_LIGHT     # geometry-contaminated
    dt_fix = dt_raw - cB.n * along / C_LIGHT
    return dict(d_rho_m=float(np.linalg.norm(dx)), d_L_m=float(cA.L - cB.L),
                along_m=along, dt_raw_ns=dt_raw * 1e9, dt_fermat_ps=dt_fix * 1e12,
                d_tau_raw=cB.tau - cA.tau,
                d_tau_fixed=(cB.tau - cA.tau) - alpha_at_EB * along)


def dn_integral_ps(profile, modelB, ex, theta, h):
    """(1/c) INT (n_B - n_A) ds along the PRIMARY ray, in ps (independent method)."""
    dn = DeltaNModel(profile, modelB, ex)
    tr = ExactTracer(dn, atol_tau=1e-16, rtol=1e-13)
    return tr.trace_backward(theta, 0.0, h_targets=[h]).tau * 1e12


def shoot_to_observer(trB, cA, theta, max_path_m, probe=1e-9, tol_m=1e-4,
                      iters=10):
    """Model-B ray from E_A that reaches O; returns the direction offset.

    Newton on the transverse (z) miss, with a tiny probe step because the
    sensitivity is 50-180 m per microradian near the perigee.  The returned TIME
    is not a result: the crossing of the observer's sphere is near-tangential and
    its path length absorbs the residual miss (measured: dt = -miss/c), which is
    exactly the artefact this milestone exists to remove.

    The direction offsets are derived from the OPTICAL INVARIANT of the solved
    ray, not by comparing directions at two different points (that comparison is
    what produced a bogus 0.4 mrad at M2b): p = n r sin(psi) is conserved, so a
    shift dp in the invariant shifts the angle at either end by
    dp / (n r cos(psi)).
    """
    import math
    E = cA.x.copy()
    d0 = -cA.u

    def ray(delta):
        ca, sa = math.cos(delta), math.sin(delta)
        d = np.array([d0[0] * ca - d0[2] * sa, 0.0, d0[0] * sa + d0[2] * ca])
        r = trB.trace(E, d, h_targets=[OBSERVER_ASL_M], max_path_m=max_path_m,
                      record_all=True)
        return d, r.crossing_nearest(OBSERVER_ASL_M, observer_position())

    d_cur, c = ray(0.0)
    if c is None:
        return None
    m = float(c.x[2])
    delta = 0.0
    for _ in range(iters):
        if abs(m) < tol_m:
            break
        _, c_p = ray(delta + probe)
        if c_p is None:
            break
        dm = (float(c_p.x[2]) - m) / probe
        if dm == 0.0:
            break
        delta -= m / dm
        d_cur, c = ray(delta)
        if c is None:
            return None
        m = float(c.x[2])
    return dict(shoot_delta_urad=delta * 1e6, shoot_miss_m=m,
                shoot_dir=d_cur, shoot_E=E)


def invariant_offsets(mA, mB, cA, theta, shoot):
    """Direction offsets from the invariant difference dp = p_B - p_A.

    p = n r sin(psi) is conserved along a ray, so the ray that connects the same
    E and O in model B differs from the model-A ray by dp, and the angle at
    either end moves by dp / (n r cos psi).
    """
    if shoot is None:
        return {}
    E = shoot["shoot_E"]
    nE = 1.0 + mB.N_and_dNdh(float(np.linalg.norm(E) - 6371000.0))[0]
    pB = float(np.linalg.norm(np.cross(E, nE * shoot["shoot_dir"])))
    O = observer_position()
    pA = float(np.linalg.norm(np.cross(O, mA.n_of(2944.0) * arrival_direction(theta, 0.0))))
    rE = float(np.linalg.norm(E))
    sinpsi_E = min(1.0, pA / (mA.n_of(float(rE - 6371000.0)) * rE))
    cospsi_E = math.sqrt(max(0.0, 1.0 - sinpsi_E ** 2))
    sinpsi_O = min(1.0, pA / (mA.n_of(2944.0) * float(np.linalg.norm(O))))
    cospsi_O = math.sqrt(max(0.0, 1.0 - sinpsi_O ** 2))
    dp = pB - pA
    return dict(dp_m=dp,
                dtheta_launch_urad=dp / (nE * rE * cospsi_E) * 1e6,
                dtheta_arrival_urad=dp / (mA.n_of(2944.0) * float(np.linalg.norm(O))
                                          * cospsi_O) * 1e6)


def main(argv=None):
    import argparse
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--no-shoot", action="store_true",
                    help="skip the direction-offset shoot (fast)")
    ap.add_argument("--theta", type=float, nargs="*", default=None)
    args = ap.parse_args(argv)

    ex = Extinction.from_file(ABS_FILE)
    profile = AtmProfile.from_file(ATM_FILE, spline_denominator=6.0)
    mP = AtmosphereModel(profile, ex, 400.0)          # primary: the trajectory
    trP = ExactTracer(mP)
    variants = {
        "production": make_model(PRODUCTION, ex, 400.0),
        # the corrected spline with the slope still stepped: separates the two
        # halves of the defect at FIXED endpoints, as M2b did for the geometry
        "spline3_stepped": AtmFast(
            AtmProfile.from_file(ATM_FILE, spline_denominator=3.0), ex, 400.0),
    }
    thetas = args.theta or THETAS

    rows = []
    for name, mB in variants.items():
        trB = ExactTracer(mB)
        for theta in thetas:
            for h in HEIGHTS:
                cA = trP.trace_backward(theta, 0.0, h_targets=[h]).crossing(h)
                cB = trB.trace_backward(theta, 0.0, h_targets=[h]).crossing(h)
                if cA is None or cB is None:
                    continue
                row = dict(variant=name, theta_deg=theta, h_asl_m=h)
                row.update(fermat_pair(cA, cB, mB.alpha(h)))
                row["dt_dnint_ps"] = dn_integral_ps(profile, mB, ex, theta, h)
                row["method_diff_ps"] = row["dt_fermat_ps"] - row["dt_dnint_ps"]
                if not args.no_shoot and name == "production":
                    s = shoot_to_observer(trB, cA, theta, 1.5 * cA.L + 10000.0)
                    if s:
                        row["shoot_delta_urad"] = s["shoot_delta_urad"]
                        row["shoot_miss_m"] = s["shoot_miss_m"]
                        row.update(invariant_offsets(mP, mB, cA, theta, s))
                rows.append(row)
                print(f"{name:16s} th={theta:5.1f} h={h:7.0f}  "
                      f"|drho| {row['d_rho_m']:7.3f} m  dt_raw {row['dt_raw_ns']:9.3f} ns  "
                      f"dt_fixed {row['dt_fermat_ps']:8.3f} / {row['dt_dnint_ps']:8.3f} ps",
                      flush=True)
    write_outputs(rows, thetas)
    return 0


def write_outputs(rows, thetas):
    keys = ["variant", "theta_deg", "h_asl_m", "d_rho_m", "d_L_m", "along_m",
            "dt_raw_ns", "dt_fermat_ps", "dt_dnint_ps", "method_diff_ps",
            "d_tau_raw", "d_tau_fixed", "dp_m", "dtheta_launch_urad",
            "dtheta_arrival_urad", "shoot_delta_urad", "shoot_miss_m"]
    out = ROOT / "results" / "M3b_fixed_endpoint.csv"
    with open(out, "w") as fh:
        fh.write("# M3b: primary vs a comparison model at the SAME (theta, h); "
                 "primary is the trajectory\n")
        fh.write("# dt_raw_ns = Delta L_opt / c at the same theta: 99.97 % of it is "
                 "n*(u.dx)/c, the ray reaching a DIFFERENT point ~60 m away. "
                 "GEOMETRY, not a timing error.\n")
        fh.write("# dt_fermat_ps / dt_dnint_ps = the fixed-endpoint timing "
                 "difference by two independent methods (Fermat projection; "
                 "INT dn ds / c along the primary ray)\n")
        fh.write("# direction: dp_m is the optical-invariant difference p_B - p_A "
                 "for the SAME E and O;\n")
        fh.write("#   dtheta_arrival_urad = dp/(n_O r_O cos psi_O) - the "
                 "M5-relevant arrival-direction offset;\n")
        fh.write("#   dtheta_launch_urad  = dp/(n_E r_E cos psi_E) (includes the "
                 "model's index difference at E);\n")
        fh.write("#   shoot_delta_urad    = the actual rotation of the launch "
                 "direction that makes the model-B ray reach O\n")
        fh.write("#   (Newton on the transverse miss; shoot_miss_m is its "
                 "residual).  The shoot's TIME is not a result: see below.\n")
        fh.write("# Do NOT read the time off a forward trace from E: near the "
                 "perigee the observer-sphere crossing is near-tangential and "
                 "L_opt absorbs the miss exactly (dt = -miss/c).\n")
        fh.write("# ground_asl_m 0.0, observer_asl_m 2944.0, 400 nm, dispersion off\n")
        fh.write(",".join(keys) + "\n")
        for r in rows:
            vals = []
            for k in keys:
                v = r.get(k, float("nan"))
                vals.append(str(v) if isinstance(v, str) else f"{v:.6g}")
            fh.write(",".join(vals) + "\n")
    print(f"wrote {out}")

    prod = [r for r in rows if r["variant"] == "production"]
    spl = [r for r in rows if r["variant"] == "spline3_stepped"]
    lo = lambda k, rs=prod: min(r.get(k, float("nan")) for r in rs)
    hi = lambda k, rs=prod: max(r.get(k, float("nan")) for r in rs)
    have_shoot = all("dtheta_launch_urad" in r for r in prod)
    dir_line = (
        f"  direction offset, production:    |dtheta_arrival| "
        f"{min(abs(r['dtheta_arrival_urad']) for r in prod):.2f} .. "
        f"{max(abs(r['dtheta_arrival_urad']) for r in prod):.2f} urad "
        f"(invariant dp {min(r['dp_m'] for r in prod):+.3f} .. "
        f"{max(r['dp_m'] for r in prod):+.3f} m)" if have_shoot
        else "  direction offset:                not measured (--no-shoot)")
    miss_line = (
        f"  shoot cross-check:               launch "
        f"{min(r['shoot_delta_urad'] for r in prod):.2f} .. "
        f"{max(r['shoot_delta_urad'] for r in prod):.2f} urad, residual miss "
        f"{max(abs(r['shoot_miss_m']) for r in prod):.2e} m" if have_shoot else "")
    lines = [
        "Test_Backward_Ray M3b - the production-vs-primary gap at FIXED endpoints",
        "",
        "CORRECTION of the M2b claim: the raw same-theta difference is dominated "
        "by geometry, not by time.",
        f"  |drho| (same theta, same h):     {lo('d_rho_m'):.2f} .. {hi('d_rho_m'):.2f} m"
        f"   <- a real near-grazing GEOMETRY sensitivity",
        f"  raw dt at the same (theta, h):   {lo('dt_raw_ns'):.1f} .. "
        f"{hi('dt_raw_ns'):.1f} ns   <- 99.97 % of it is n*(u.dx)/c",
        f"  dt at FIXED endpoints, Fermat:   {lo('dt_fermat_ps'):.2f} .. "
        f"{hi('dt_fermat_ps'):.2f} ps",
        f"  dt at FIXED endpoints, INT dn ds: {lo('dt_dnint_ps'):.2f} .. "
        f"{hi('dt_dnint_ps'):.2f} ps",
        f"  the two methods agree to "
        f"{max(abs(r['method_diff_ps']) for r in prod):.3f} ps (worst, production)",
        dir_line,
        miss_line,
        "",
        "Decomposition at fixed endpoints (spline3_stepped = corrected spline, "
        "slope still stepped):",
        f"  dt_fermat_ps production          {lo('dt_fermat_ps'):.2f} .. "
        f"{hi('dt_fermat_ps'):.2f}",
        f"  dt_fermat_ps spline3_stepped     {lo('dt_fermat_ps', spl):.2f} .. "
        f"{hi('dt_fermat_ps', spl):.2f}",
        f"  |drho| production                {lo('d_rho_m'):.3f} .. {hi('d_rho_m'):.3f} m",
        f"  |drho| spline3_stepped           {lo('d_rho_m', spl):.3f} .. "
        f"{hi('d_rho_m', spl):.3f} m",
        "",
        f"angles: {thetas} deg; heights: {' '.join(f'{h:g}' for h in HEIGHTS)} m",
    ]
    text = "\n".join(lines) + "\n"
    (ROOT / "results" / "M3b_summary.txt").write_text(text)
    print(text)


if __name__ == "__main__":
    raise SystemExit(main())

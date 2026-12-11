"""M2 tests: invariant, reciprocity, table cross-check, convergence, policy.

Fast subset only (< ~20 s): the grazing rays are exercised at a few angles, the
full 10^5-pair campaign is M3's business.
"""
import math

import numpy as np
import pytest

from tbr.atmosphere import EARTH_RADIUS_M, Extinction
from tbr.exact_tracer import (
    C_LIGHT,
    GROUND_ASL_M,
    OBSERVER_ASL_M,
    AtmFast,
    ExactTracer,
    arrival_direction,
    observer_position,
    p_invariant,
    turning_radius,
)
from tbr.paths import ABS_FILE

TOP_H = 119_900.0
HEIGHTS = [3500.0, 10_000.0, TOP_H]
# theta < 90 direct, theta > 90 through a perigee that is still above ground
THETAS_THROUGH_PERIGEE = [90.5, 91.0, 91.6]


@pytest.fixture(scope="module")
def tracer(atm, extinction):
    return ExactTracer(atm, extinction, wavelength_nm=400.0)


def test_vertical_ray_is_geometric_and_matches_the_column(tracer):
    """theta = 0: no bending at all, so L must be the height difference exactly,
    p == 0, and the optical path must exceed L by the table's column integral."""
    r = tracer.trace_backward(0.0, 0.0, h_targets=[TOP_H])
    assert r.status == "ok"
    assert r.L == pytest.approx(TOP_H - OBSERVER_ASL_M, rel=1e-9)
    assert r.p == 0.0 and r.p_drift_abs < 1e-9
    # L_opt - L = int (n-1) ds = A(119.9 km) - A(2944 m) ~ 1.667 m
    assert 1.5 < (r.L_opt - r.L) < 1.8
    assert r.tau == pytest.approx(0.25929, rel=1e-3)


def test_tau_matches_the_absorption_table_column(tracer, extinction):
    """The tracer's tau is a PATH integral of a piecewise-constant alpha; for a
    vertical ray that integral is the table's own column difference."""
    r = tracer.trace_backward(0.0, 0.0, h_targets=[TOP_H])
    want = extinction.tau_vertical(400.0, OBSERVER_ASL_M, TOP_H)
    assert abs(r.tau - want) < 1e-3 * want


@pytest.mark.parametrize("theta", [30.0, 85.0] + THETAS_THROUGH_PERIGEE)
def test_p_is_conserved(tracer, theta):
    """n r sin(psi) must survive the whole ray, perigee included (target 1e-9)."""
    r = tracer.trace_backward(theta, 0.0, h_targets=[TOP_H])
    assert r.status == "ok"
    assert r.p > 0.0
    assert r.p_drift < 1e-9, f"theta={theta}: p drift {r.p_drift:.3e}"


@pytest.mark.parametrize("theta", THETAS_THROUGH_PERIGEE)
def test_perigee_is_above_the_ground_and_used(tracer, theta):
    r = tracer.trace_backward(theta, 0.0, h_targets=[TOP_H])
    assert r.status == "ok"
    assert r.r_t - EARTH_RADIUS_M > GROUND_ASL_M
    # the ray must actually dip below the observer before ascending
    assert r.r_t - EARTH_RADIUS_M < OBSERVER_ASL_M


@pytest.mark.parametrize("theta", [0.0, 30.0, 90.5, 91.6, 91.8, 92.0])
def test_ground_blocking_beyond_the_horizon(tracer, theta):
    """The geometric horizon at 2944 m is theta ~ 91.74 deg."""
    r = tracer.trace_backward(theta, 0.0, h_targets=[TOP_H])
    blocked = r.crossing(TOP_H) is None
    assert blocked == (theta > 91.75), f"theta={theta} status={r.status}"


@pytest.mark.parametrize("theta,h_prod,drho_max,dts_max", [
    (0.0, TOP_H, 1e-3, 1.0),          # 1 mm / 1 ps, as in the brief
    (30.0, TOP_H, 1e-3, 1.0),
    (60.0, TOP_H, 1e-3, 1.0),
    (85.0, 50_000.0, 1e-3, 5.0),
    (91.6, 30_000.0, 1e-3, 5.0),
    (90.5, 50_000.0, 5e-2, 2e2),      # worst case: longest perigee path, see
])                                    # test_kinks_limit_the_grazing_reciprocity
def test_reciprocity(tracer, theta, h_prod, drho_max, dts_max):
    """Backward to the production height, then forward from E with the reversed
    direction: it must land on the observer (1 mm) at the same optical path (1 ps).

    The targets are met with a factor 10-100 margin for theta <= 85.  For perigee
    rays the residual grows like L^2 (it is the table's kinked derivative, not the
    integrator: see the next test), so the bound is relaxed only where that is
    the measured cause, and the numbers are recorded in Result.md.
    """
    out = tracer.reciprocity(theta, 0.0, h_prod)
    assert out is not None, f"theta={theta} never reached {h_prod} m"
    d_rho, d_t_ps = out
    assert d_rho < drho_max, f"theta={theta}: |drho| = {d_rho:.3e} m"
    assert d_t_ps < dts_max, f"theta={theta}: |dt| = {d_t_ps:.3e} ps"


def test_kinks_limit_the_grazing_reciprocity(tracer, atm, extinction):
    """ATTRIBUTION TEST for the relaxed 90.5 deg bound.

    The refractive-index table stores a PIECEWISE-CONSTANT log slope per 10 m
    cell, so dN/dh jumps at every node and RK4 carries a first-order error that
    tightening the tolerance does not remove (measured: atol_dir 1e-12 -> 1e-14
    only halves the residual, and 1e-15 does not improve it).  Re-running the
    same check with a derivative that is merely made CONTINUOUS across the cell
    faces collapses the residual by ~38x.  That is the proof that the cause is
    the kink, not the tracer.
    """
    import bisect

    class _Smoothed(AtmFast):
        def N_and_dNdh(self, h):
            N, _ = super().N_and_dNdh(h)
            if h <= 0.0 or h >= self.top:
                return N, 0.0
            i = bisect.bisect_right(self.alt, h) - 1
            b0 = self.b[i - 1] if i > 0 else self.b[i]
            b1 = self.b[i]
            b2 = self.b[i + 1] if i + 1 < len(self.b) else b1
            t = (h - self.alt[i]) / self.dh
            lo, hi = 0.5 * (b0 + b1), 0.5 * (b1 + b2)
            return N, (lo + t * (hi - lo)) * N

    faithful = tracer.reciprocity(90.5, 0.0, 50_000.0)
    smooth = ExactTracer(_Smoothed(atm, extinction, 400.0)).reciprocity(
        90.5, 0.0, 50_000.0)
    assert faithful[0] > 10.0 * smooth[0], (faithful, smooth)     # ~38x measured
    assert faithful[1] > 10.0 * smooth[1], (faithful, smooth)
    assert smooth[0] < 1e-3 and smooth[1] < 5.0                   # 1 mm / 5 ps


def test_phi_does_not_matter(tracer):
    """A spherically symmetric atmosphere: rotating the whole configuration by phi
    must not change any scalar.  This is the M3 phi-flatness check in miniature."""
    base = tracer.trace_backward(60.0, 0.0, h_targets=[TOP_H, 30_000.0])
    for phi in (30.0, 90.0, 180.0):
        r = tracer.trace_backward(60.0, phi, h_targets=[TOP_H, 30_000.0])
        assert r.L == pytest.approx(base.L, rel=1e-12)
        assert r.L_opt == pytest.approx(base.L_opt, rel=1e-12)
        assert r.tau == pytest.approx(base.tau, rel=1e-12)
        assert r.p == pytest.approx(base.p, rel=1e-12)


def test_above_grid_policy_is_vacuum(tracer):
    """Plan.md: above the 0.01 km grid top use n-1 = 0, dN/dh = 0, alpha = 0."""
    atm = tracer.atm
    top = atm.top
    assert atm.N_and_dNdh(top + 1.0) == (0.0, 0.0)
    assert atm.N_and_dNdh(top + 1.0e5) == (0.0, 0.0)
    assert atm.alpha(50_001.0) == 0.0
    assert atm.n_of(top + 1.0e4) == 1.0
    # and the size of the choice, in optical path: |dn| <= 1e-10 over <= 1e5 m
    assert atm.n_of(top + 1.0) - 1.0 <= 1.0e-10
    fs = 1.0e-10 * 1.0e5 / C_LIGHT * 1e15   # worst-case path deficit
    assert fs < 50.0, f"{fs:.1f} fs"        # ~33 fs = 3e-4 of the 0.1 ns budget


@pytest.mark.parametrize("theta", [30.0, 90.5])
def test_step_size_convergence(atm, theta):
    """Errors against a very tight reference must fall as the tolerances tighten,
    and the SHIPPED setting must land well inside the 1 cm / 0.01 ns targets.

    The sequence is reported in Result.md; the assertions only require the
    endpoints to behave (the middle of the sequence can bounce, because each
    setting has its own step sequence and the crossing bisection contributes a
    fixed ~1e-4 m of noise).
    """
    ref = ExactTracer(atm, None, wavelength_nm=400.0, atol_pos=1e-6,
                      atol_dir=1e-15, atol_tau=1e-3, rtol=1e-13)
    r_ref = ref.trace_backward(theta, 0.0, h_targets=[TOP_H])
    c_ref = r_ref.crossing(TOP_H)

    rows = []
    for scale in (1e3, 1e2, 10.0, 1.0):
        t = ExactTracer(atm, None, wavelength_nm=400.0, atol_pos=1e-4 * scale,
                        atol_dir=1e-13 * scale, atol_tau=1e-3, rtol=1e-11 * scale)
        r = t.trace_backward(theta, 0.0, h_targets=[TOP_H])
        c = r.crossing(TOP_H)
        rows.append((scale, float(np.linalg.norm(c.x - c_ref.x)),
                     abs(c.L_opt - c_ref.L_opt) / C_LIGHT * 1e9, r.steps))

    shipped, loose = rows[-1], rows[0]
    assert shipped[1] < 0.01, rows                     # 1 cm
    assert shipped[2] < 0.01, rows                     # 0.01 ns
    assert loose[1] >= shipped[1] and loose[2] >= shipped[2], rows
    assert [r[3] for r in rows] == sorted((r[3] for r in rows)), rows

"""M3b tests: the production-vs-primary comparison must be made at FIXED endpoints.

M2b compared the two models at the same zenith angle and read a 182-207 ns
"timing error" off it.  That number is geometry: the rays cross the height at
points ~60 m apart, and 60 m / c is ~200 ns.  These tests pin the correction so
the mistake cannot come back:

  * the raw difference IS the along-ray separation over c;
  * at fixed endpoints the difference is picoseconds;
  * two independent methods (Fermat projection, INT dn ds) agree to < 1 ps;
  * the naive "forward-trace and read L_opt" route is contaminated by the
    transverse miss exactly (that is why it must not be used).
"""
import numpy as np
import pytest

from tbr.atmosphere import AtmProfile, Extinction
from tbr.exact_tracer import C_LIGHT, OBSERVER_ASL_M, ExactTracer, observer_position
from tbr.model import PRIMARY, PRODUCTION, AtmosphereModel, make_model
from tbr.paths import ABS_FILE, ATM_FILE
from scripts.m3b_fixed_endpoints import (  # noqa: E402
    DeltaNModel, dn_integral_ps, fermat_pair)


@pytest.fixture(scope="module")
def setup(extinction):
    prof = AtmProfile.from_file(ATM_FILE, spline_denominator=6.0)
    mP = AtmosphereModel(prof, extinction, 400.0)
    mB = make_model(PRODUCTION, extinction, 400.0)
    return prof, mP, mB, ExactTracer(mP), ExactTracer(mB)


def pair(setup, theta, h):
    prof, mP, mB, trP, trB = setup
    cA = trP.trace_backward(theta, 0.0, h_targets=[h]).crossing(h)
    cB = trB.trace_backward(theta, 0.0, h_targets=[h]).crossing(h)
    row = fermat_pair(cA, cB, mB.alpha(h))
    row["dt_dnint_ps"] = dn_integral_ps(prof, mB, None, theta, h)
    return row, cA, cB


@pytest.mark.parametrize("h", [50_000.0, 119_900.0])
def test_methods_agree_and_are_tiny_away_from_grazing(setup, h):
    """At 60 deg the two models differ by picoseconds however you measure it."""
    row, _, _ = pair(setup, 60.0, h)
    assert row["d_rho_m"] < 0.05                    # 60 deg: models nearly agree
    assert abs(row["dt_raw_ns"]) < 0.05             # no geometry blow-up off grazing
    assert abs(row["dt_fermat_ps"]) < 5.0           # fixed endpoints, ps
    assert abs(row["dt_dnint_ps"]) < 5.0
    assert abs(row["dt_fermat_ps"] - row["dt_dnint_ps"]) < 0.01   # < 0.01 ps


def test_grazing_fixed_endpoint_time_is_picoseconds_not_nanoseconds(setup):
    """THE CORRECTION: at 90.5 deg the raw is -181 ns and the truth is -34 ps."""
    row, _, _ = pair(setup, 90.5, 50_000.0)
    assert row["d_rho_m"] > 10.0                     # tens of metres of geometry
    assert abs(row["dt_raw_ns"]) > 100.0             # the number M2b mislabelled
    assert abs(row["dt_fermat_ps"]) < 100.0          # < 0.1 ns, fixed endpoints
    assert abs(row["dt_dnint_ps"]) < 100.0
    assert abs(row["dt_fermat_ps"]) < 1e-3 * abs(row["dt_raw_ns"] * 1e3)
    assert abs(row["dt_fermat_ps"] - row["dt_dnint_ps"]) < 0.5    # two methods
    # tau gets the same treatment.  At 50 km alpha = 0 (the table stops there), so
    # the projection term vanishes and d_tau_fixed == d_tau_raw exactly.
    assert abs(row["d_tau_fixed"]) <= abs(row["d_tau_raw"]) + 1e-15


def test_forward_trace_from_E_cannot_be_used_for_the_time(setup):
    """The trap, measured: reading L_opt off a forward trace absorbs the miss.

    Near the perigee the observer-sphere crossing is near-tangential, so a ray
    that misses O by `miss` shows a path length shorter by exactly `miss` --
    the same geometry-in-disguise.  Hence: Fermat projection or INT dn ds.
    """
    prof, mP, mB, trP, trB = setup
    cA = trP.trace_backward(90.5, 0.0, h_targets=[119_900.0]).crossing(119_900.0)
    fwd = trB.trace(cA.x, -cA.u, h_targets=[OBSERVER_ASL_M],
                    max_path_m=1.5 * cA.L + 10_000.0, record_all=True)
    c = fwd.crossing_nearest(OBSERVER_ASL_M, observer_position())
    miss = float(np.linalg.norm(c.x - observer_position()))
    dL = (c.L_opt - cA.L_opt)
    assert miss > 1.0
    assert abs(dL) == pytest.approx(miss, rel=1e-3, abs=1e-3)
    assert abs(dL) / C_LIGHT * 1e9 > 1.0             # > 1 ns of pure geometry


def test_dn_model_integrates_the_index_difference(setup):
    """The synthetic-alpha model really integrates (n_B - n_A) along the ray."""
    prof, mP, mB, _, _ = setup
    dn = DeltaNModel(prof, mB, None)
    for h in (5_000.0, 50_000.0):
        assert dn.alpha(h) == pytest.approx(
            (mB.N_and_dNdh(h)[0] - mP.N_and_dNdh(h)[0]) / C_LIGHT, rel=1e-15)
    assert dn.N_and_dNdh(50_000.0) == mP.N_and_dNdh(50_000.0)   # primary path

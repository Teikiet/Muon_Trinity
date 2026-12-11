"""M2b tests: the primary atmosphere model (corrected spline, analytic slope).

The point of this module is the *model*, so most tests compare it against an
independent evaluator (scipy's natural cubic spline) or against the production
model it replaces, rather than against itself.

Quick map:
  the model is right            -> matches scipy's CubicSpline, matches the M1
                                   helper, its dN/dh IS dN/dh
  the kink is gone              -> no step at any 10 m face (A/B against AtmFast)
  the defect is reproduced      -> 0 at file nodes, 0.036 in ln N between them
  the interface is compatible   -> ExactTracer takes either model
  the payoff                    -> reciprocity at 90.5 deg meets 1 mm / 1 ps
"""
import math

import numpy as np
import pytest
from scipy.interpolate import CubicSpline

from tbr.atmosphere import EARTH_RADIUS_M, AtmProfile, spline_eval
from tbr.exact_tracer import AtmFast, ExactTracer, is_model
from tbr.model import (
    MODELS,
    MODEL_LABEL,
    PRIMARY,
    PRODUCTION,
    SPLINE_DENOMINATOR,
    AtmosphereModel,
    make_model,
    model_label,
    spline_S_and_dS,
)
from tbr.paths import ATM_FILE

TOP_H = 119_900.0


@pytest.fixture(scope="module")
def primary(atm):
    return AtmosphereModel(atm)


@pytest.fixture(scope="module")
def production(atm):
    return AtmFast(atm)


def test_matches_scipy_natural_cubic(primary, atm):
    """Independent evaluator: S is the natural cubic spline, S' its derivative.

    scipy is a third implementation (not the C++ transcription), so a sign or
    index slip in the analytic derivative cannot hide.
    """
    cs = CubicSpline(atm.alt_km, atm.ln_n_minus_1, bc_type="natural")
    grid = np.linspace(0.0, 120.0, 2001)
    S, dS = spline_S_and_dS(atm.alt_km, atm.ln_n_minus_1, atm.spline_c, grid)
    assert np.abs(S - cs(grid)).max() < 1e-12
    assert np.abs(dS - cs.derivative()(grid) / 1000.0).max() < 1e-14
    assert SPLINE_DENOMINATOR == 3.0


def test_scalar_and_vectorised_agree(primary, atm):
    """The hot-loop method and the vectorised evaluator are the same function."""
    rng = np.random.default_rng(7)
    for h_km in rng.uniform(1e-6, 119.999, 200):
        S, dS = primary.S_and_dS(h_km * 1000.0)
        Sv, dSv = spline_S_and_dS(atm.alt_km, atm.ln_n_minus_1, atm.spline_c, h_km)
        assert S == pytest.approx(Sv, rel=1e-15, abs=1e-15)
        assert dS == pytest.approx(dSv, rel=1e-13, abs=1e-18)


def test_N_is_the_m1_spline_raised(primary, atm):
    """N(h) = exp(S(h)) with the M1 helper's denominator-3 evaluation."""
    grid = np.linspace(1.0, 119_900.0, 500)
    want = np.exp(spline_eval(atm.alt_km, atm.ln_n_minus_1, atm.spline_c,
                              grid / 1000.0, denominator=3.0))
    got = np.array([primary.N_and_dNdh(h)[0] for h in grid])
    assert np.abs(got / want - 1.0).max() < 1e-14


def test_dndh_is_continuous_where_the_production_grid_steps(atm):
    """The M2 finding, killed - A/B on the 10 m faces of the production grid.

    Probed exactly ON the faces: the primary model's measured jump shrinks with
    the probe offset (it is the spline's own curvature -> a CONTINUOUS
    derivative); the production model's does not - it sits at ~5.9 whatever the
    offset, which is precisely the kink M2 blamed for the grazing residual.
    """
    m = AtmosphereModel(atm)
    p = AtmFast(atm)
    faces = range(10, 120_000, 50)          # every 5th of the 12000 faces

    def worst(model, delta):
        w = 0.0
        for f in faces:
            _, d0 = model.N_and_dNdh(f - delta)
            _, d1 = model.N_and_dNdh(f + delta)
            w = max(w, abs(d1 - d0) / max(abs(d0), 1e-30))
        return w

    pri_lo, pri_hi = worst(m, 1e-3), worst(m, 1e-6)
    prod_lo, prod_hi = worst(p, 1e-3), worst(p, 1e-6)
    assert pri_hi <= 2.0e-3 * pri_lo          # shrinks with the offset
    assert pri_hi < 1e-5                           # and is gone
    assert prod_hi > 0.5, (prod_lo, prod_hi)       # the production kink
    assert prod_hi == pytest.approx(prod_lo, rel=0.1)


def test_dndh_is_the_derivative_of_N(primary):
    """5-point central difference of S vs the analytic dS, at random heights."""
    rng = np.random.default_rng(11)
    worst = 0.0
    for h in rng.uniform(10.0, 119_000.0, 60):
        e = 0.5                                   # metres
        f = np.array([primary.S_and_dS(h + k * e)[0] for k in (-2, -1, 1, 2)])
        fd = (f[0] - 8.0 * f[1] + 8.0 * f[2] - f[3]) / (12.0 * e)
        worst = max(worst, abs(fd - primary.S_and_dS(h)[1]) / abs(primary.S_and_dS(h)[1]))
    assert worst < 1e-6, worst


def test_primary_vs_production_is_the_recorded_spline_defect(primary, production, atm):
    """The two models disagree by exactly the M1 defect, and nowhere else.

    0 at the file's own nodes (both reproduce y there), up to ~0.036 in ln N
    between them, worst near 102 km.  This is a *recorded* property, not a bug:
    the M1 gate keeps comparing the production variant for the same reason.
    """
    grid = np.linspace(0.5, 119.5, 4001)
    dln = np.array([abs(math.log(primary.N_and_dNdh(h * 1000.0)[0])
                        - math.log(production.N_and_dNdh(h * 1000.0)[0]))
                    for h in grid])
    assert 0.03 < dln.max() < 0.04                        # the measured 0.036
    assert 101_000.0 < grid[int(dln.argmax())] * 1000.0 < 103_000.0
    # ... and at the file's own nodes the two models touch exactly
    for node in atm.alt_km:
        h = float(node) * 1000.0
        assert primary.N_and_dNdh(h)[0] == pytest.approx(
            production.N_and_dNdh(h)[0], rel=1e-12)


def test_above_grid_policy_matches_atmfast(primary, production):
    """Same edges as AtmFast: N0 below, vacuum above; alpha is literally shared."""
    assert primary.top == 120_000.0
    assert primary.N_and_dNdh(-1.0) == (primary.N0, 0.0)
    assert primary.N_and_dNdh(0.0) == (primary.N0, 0.0)
    assert primary.N_and_dNdh(primary.top) == (0.0, 0.0)
    assert primary.N_and_dNdh(primary.top + 1.0e5) == (0.0, 0.0)
    assert primary.n_of(primary.top + 1.0) == 1.0
    for h in np.linspace(2000.0, 119_000.0, 200):
        assert primary.alpha(h) == production.alpha(h)


def test_make_model_builds_the_documented_variants(extinction):
    """Defaults, kinds, labels, and production == the C++ as built."""
    pri = make_model()
    assert pri.kind == PRIMARY and isinstance(pri, AtmosphereModel)
    prod = make_model(PRODUCTION, extinction, 400.0)
    assert prod.kind == PRODUCTION and isinstance(prod, AtmFast)
    assert prod.label == MODEL_LABEL[PRODUCTION]
    assert make_model(PRIMARY, extinction, 400.0).label == MODEL_LABEL[PRIMARY]
    assert model_label(prod) == MODEL_LABEL[PRODUCTION]
    assert set(MODELS) == {PRIMARY, PRODUCTION}
    # production must be bit-identical to the AtmFast the M1/M2 gates use
    ref = AtmFast(AtmProfile.from_file(ATM_FILE))
    for h in np.linspace(0.0, 119_990.0, 300):
        assert prod.N_and_dNdh(h) == ref.N_and_dNdh(h)
    with pytest.raises(ValueError):
        make_model("nope")


def test_tracer_accepts_either_model(extinction):
    """`ExactTracer` takes a model object as well as an AtmProfile, unchanged."""
    assert is_model(make_model(PRODUCTION, extinction, 400.0))
    assert is_model(make_model(PRIMARY, extinction, 400.0))
    assert not is_model(AtmProfile.from_file(ATM_FILE))
    for kind in MODELS:
        tr = ExactTracer(make_model(kind, extinction, 400.0))
        r = tr.trace_backward(0.0, 0.0, h_targets=[TOP_H])
        assert r.status == "ok"
        assert r.L == pytest.approx(TOP_H - 2944.0, abs=1e-3)
        assert r.p == 0.0 and r.p_drift_abs < 1e-9
        # theta > 90: the perigee is used, and p survives it
        rg = tr.trace_backward(90.5, 0.0, h_targets=[TOP_H])
        assert rg.status == "ok" and rg.p_drift < 1e-9


def test_primary_reciprocity_meets_the_brief(extinction):
    """THE M2b PAYOFF: with the smooth model the relaxed grazing bound is gone.

    Production was 3.8e-2 m / 125 ps at 90.5 deg; the primary model is three
    orders better, i.e. inside the brief's own 1 mm / 1 ps with margin - so the
    grazing gate now counts as passed for the model the table will use.
    """
    pri = ExactTracer(make_model(PRIMARY, extinction, 400.0))
    prod = ExactTracer(make_model(PRODUCTION, extinction, 400.0))
    for theta, h_prod in ((90.5, 50_000.0), (91.0, 30_000.0)):
        d_rho, d_t_ps = pri.reciprocity(theta, 0.0, h_prod)
        assert d_rho < 1e-3, (theta, d_rho)          # 1 mm, as the brief asks
        assert d_t_ps < 1.0, (theta, d_t_ps)         # 1 ps
        p_rho, p_t = prod.reciprocity(theta, 0.0, h_prod)
        assert p_rho > 100.0 * d_rho and p_t > 100.0 * d_t_ps


def test_primary_is_much_cheaper_at_grazing_incidence(extinction):
    """No kink also means no step-size floor: ~10x fewer steps at 90.5 deg."""
    pri = ExactTracer(make_model(PRIMARY, extinction, 400.0))
    prod = ExactTracer(make_model(PRODUCTION, extinction, 400.0))
    a = pri.trace_backward(90.5, 0.0, h_targets=[TOP_H])
    b = prod.trace_backward(90.5, 0.0, h_targets=[TOP_H])
    assert a.steps * 5 < b.steps, (a.steps, b.steps)
    # same physics, different cost: the two MODELS differ by ~61 m here (measured,
    # Result.md M2b), which is why the primary one is the reference.
    assert abs(a.L - b.L) < 100.0


def test_phi_flatness_holds_for_the_primary_model(extinction):
    """M3's azimuth check in miniature, on the model that will generate the set.

    Measured spreads over phi (rel): L and L_opt 1e-10, p 2e-16 -- the rotation
    only changes floating-point rounding, so the adaptive step sequence is
    identical (151 steps for every phi).  tau is looser, 5e-6, and that is the
    EXTRINSIC cause in miniature: alpha is piecewise constant per 1 km slab, so a
    rounding-level shift of where a big step crosses a slab boundary moves the
    quadrature slightly.  It is still 200x inside the 1% tau target, and M3
    reports the real spreads for the 100-node azimuth grid.
    """
    tr = ExactTracer(make_model(PRIMARY, extinction, 400.0))
    base = tr.trace_backward(60.0, 0.0, h_targets=[TOP_H, 30_000.0])
    for phi in (30.0, 90.0, 180.0):
        r = tr.trace_backward(60.0, phi, h_targets=[TOP_H, 30_000.0])
        assert r.steps == base.steps
        assert r.L == pytest.approx(base.L, rel=1e-9)
        assert r.L_opt == pytest.approx(base.L_opt, rel=1e-9)
        assert r.p == pytest.approx(base.p, rel=1e-12)
        assert r.tau == pytest.approx(base.tau, rel=1e-4)


def test_the_m1_gate_still_sees_the_production_variant(atm):
    """Guard: the default profile is the C++ as built (denominator 6.0).

    The primary model deliberately differs from the C++ table between nodes, so
    `tests/test_atmosphere_vs_cpp.py` must keep getting the production profile.
    """
    grid = atm.fine_alt_km[::40]           # exact nodes of the 0.01 km grid
    want = spline_eval(atm.alt_km, atm.ln_n_minus_1, atm.spline_c, grid,
                       denominator=6.0)
    got = np.array([float(np.asarray(atm.ln_n_at_alt_km(h)).ravel()[0])
                    for h in grid])
    assert np.abs(got - want).max() < 1e-12
    assert AtmProfile.from_file(ATM_FILE).fine_alt_km.size == 12000
    assert EARTH_RADIUS_M == 6_371_000.0

    with pytest.raises(ValueError):
        make_model("nope")


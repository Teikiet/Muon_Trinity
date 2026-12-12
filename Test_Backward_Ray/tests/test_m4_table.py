"""M4a tests: what is verified about the table (and nothing more).

The table's QUADRATURE and its VALIDITY rule are verified here; the
interpolation across p near native theta = 90 deg is NOT yet good enough and is
documented as such in Result.md M4 - these tests deliberately do not claim it.
"""
import math

import numpy as np
import pytest

from tbr.atmosphere import EARTH_RADIUS_M, Extinction
from tbr.backward_table import BackwardTable
from tbr.exact_tracer import C_LIGHT, OBSERVER_ASL_M, ExactTracer
from tbr.model import make_model
from tbr.paths import ABS_FILE

HEIGHTS = [3500.0, 5000.0, 7000.0, 10000.0, 15000.0, 20000.0, 30000.0,
           50000.0, 80000.0, 119900.0]


@pytest.fixture(scope="module")
def table(extinction):
    return BackwardTable(make_model("primary", extinction, 400.0), extinction,
                         n_p=101, heights=HEIGHTS)


@pytest.fixture(scope="module")
def tracer(extinction):
    return ExactTracer(make_model("primary", extinction, 400.0))


def test_vertical_ray_is_exact(table, tracer):
    """theta = 0: no bending, so L = h - h_obs, Phi = 0, and tau is the column."""
    r = table.lookup(0.0, 119900.0)
    c = tracer.trace_backward(0.0, 0.0, h_targets=[119900.0]).crossing(119900.0)
    assert r["Phi"] == pytest.approx(0.0, abs=1e-12)
    assert abs(r["L"] - c.L) < 1e-3
    assert abs(r["Lopt"] - c.L_opt) / C_LIGHT * 1e9 < 0.05      # < 0.05 ns
    assert r["tau"] == pytest.approx(c.tau, rel=1e-2)


@pytest.mark.parametrize("theta", [85.0, 90.5, 91.0, 91.475, 91.65, 92.0])
def test_validity_matches_the_tracer(table, tracer, theta):
    """The analytic rule (theta < 90, or perigee above the ground) is the
    tracer's rule: no refusals, no false accepts, anywhere in the band."""
    r = tracer.trace_backward(theta, 0.0, h_targets=[3500.0])
    ctrl = "valid" if r.crossing(3500.0) is not None else "ground-blocked"
    assert table.status(theta) == ctrl


def test_quadrature_is_exact_at_the_nodes(table):
    """At its own nodes the lookup reproduces the stored quadrature exactly, so
    the residual seen elsewhere is interpolation, not the quadrature."""
    for theta_nodes, values in ((table.direct_theta_deg, table.direct),
                                (table.grazing_theta_deg, table.grazing)):
        for i in (1, 30, 60, table.n_p - 1):
            r = table.lookup(float(theta_nodes[i]), 119900.0)
            assert r["Phi"] == pytest.approx(values[i, -1, 0], rel=1e-10)
            assert r["Lopt"] == pytest.approx(values[i, -1, 2], rel=1e-10)


def test_regularisation_removes_the_perigee_singularity(table):
    """B(0) from the series equals 2 p q'(r_t), the series is quadratic in v^2,
    and the direct form agrees where its cancellation is tolerable (v >= 0.1 m).
    At v = 1 mm the direct form is useless - q^2 - p^2 is a 1e-6 relative
    difference of 4e13 - which is exactly why the series exists."""
    p = table.q_obs * math.sin(math.radians(89.5))
    r_t = table.turning_radius(p)
    qp = table.qp(r_t)
    qpp = table.qpp(r_t)
    assert table.B(0.0, r_t, p) == pytest.approx(2.0 * p * qp, rel=1e-12)
    for v in (1e-4, 1e-3, 1e-2):
        series = 2.0 * p * qp + (qp * qp + p * qpp) * v * v
        assert table.B(v, r_t, p) == pytest.approx(series, rel=1e-12)
    for v in (0.1, 1.0, 10.0):
        direct = (table.q(r_t + v * v) ** 2 - p * p) / (v * v)
        # the series is truncated at O(v^4), so the two agree to that order
        assert table.B(v, r_t, p) == pytest.approx(direct, rel=5e-3)


def test_ground_blocking_starts_at_the_refracted_horizon(table):
    """91.602 deg, not the geometric 91.74: refraction bends a grazing ray into
    the ground.  The table and the tracer agree, and the switch is sharp."""
    assert table.status(91.5) == "valid"
    assert table.status(91.7) == "ground-blocked"
    q_ratio = table.q_ground / table.q_obs
    assert math.degrees(math.asin(q_ratio)) == pytest.approx(88.398, abs=2e-3)
    assert 180.0 - math.degrees(math.asin(q_ratio)) == pytest.approx(91.602, abs=2e-3)


def test_no_extrapolation(table, monkeypatch):
    """Every accepted lookup must interpolate within its node range."""
    import tbr.backward_table as backward_table

    original = backward_table.lagrange4

    def checked(xs, ys, x):
        assert xs[0] <= x <= xs[-1], (xs[0], x, xs[-1])
        return original(xs, ys, x)

    monkeypatch.setattr(backward_table, "lagrange4", checked)
    horizon = 180.0 - math.degrees(math.asin(table.q_ground / table.q_obs))
    for theta in (0.0, 88.0, 90.0, 90.5, horizon - 1e-5):
        for height in HEIGHTS:
            result = table.lookup(theta, height)
            assert result["valid"]
            assert all(np.isfinite(result[k]) for k in ("Phi", "L", "Lopt", "tau"))


def test_pieces_do_not_cross_ninety(table, monkeypatch):
    import tbr.backward_table as backward_table
    original = backward_table.lagrange4
    current_piece = [None]
    def checked(xs, ys, x):
        assert xs is (table.u_nodes if current_piece[0] == "direct" else table.w_nodes)
        return original(xs, ys, x)
    monkeypatch.setattr(backward_table, "lagrange4", checked)
    for theta in (0.1, 89.0, 89.999, 90.001, 90.5, 91.5):
        current_piece[0] = "direct" if theta < 90 else "grazing"
        assert table.lookup(theta, 3500.)["piece"] == current_piece[0]
    def fail(*args):
        raise AssertionError("endpoint must use a node directly")
    monkeypatch.setattr(backward_table, "lagrange4", fail)
    assert table.lookup(90., 3500.)["Phi"] == table.direct[0, 0, 0]
    assert table.lookup(0., 3500.)["Phi"] == table.direct[-1, 0, 0]


def test_reach_limit_lookup(table):
    horizon = math.degrees(math.acos(table.cos_limit))
    for theta in np.linspace(0., horizon - 1e-7, 101):
        assert table.lookup(theta, 3500.)["valid"]
    for theta in np.linspace(horizon + 1e-7, 92., 101):
        assert not table.lookup(theta, 3500.)["valid"]


def test_join_distance_counts_actual_node_intervals(table):
    from scripts.m4b2_convergence import join_distance
    n = table.n_p
    for i in (0, 1, 3, 30):
        theta = float(table.direct_theta_deg[i])
        assert join_distance(theta, n, table.cos_limit) == pytest.approx(i, abs=1e-9)
        theta = float(table.grazing_theta_deg[-1-i])
        assert join_distance(theta, n, table.cos_limit) == pytest.approx(i, abs=1e-8)


def test_lagrange4_reproduces_cubic_on_uneven_nodes():
    from tbr.backward_table import lagrange4
    xs = np.array([-1.0, -0.61, -0.2, 0.17, 0.55, 0.91, 1.4])
    cubic = lambda x: 0.7 - 1.2*x + 0.3*x*x - 0.8*x*x*x
    for x in np.linspace(xs[0], xs[-1], 101):
        assert lagrange4(xs, cubic(xs), float(x)) == pytest.approx(cubic(x), abs=3e-14)

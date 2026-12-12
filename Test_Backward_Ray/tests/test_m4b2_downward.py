"""Downward pre-perigee reachability and interpolation checks."""
import math
import numpy as np
import pytest
from tbr.backward_table import BackwardTable, DownwardTable
from tbr.exact_tracer import ExactTracer, C_LIGHT
from tbr.model import make_model

@pytest.fixture(scope='module')
def down(extinction):
    model = make_model('primary', extinction, 400.)
    return DownwardTable(model, extinction, n_p=100, heights=[0., 500., 2000.])


def test_downward_reach_and_ground(down):
    for j, height in enumerate(down.heights):
        critical = math.degrees(math.acos(down.cos_critical[j]))
        assert not down.lookup(critical-1e-5, height)['valid']
        assert down.lookup(critical+1e-5, height)['valid']
        assert down.xi_nodes[j, 0] == 0.
    assert down.lookup(95., -1.)['status'] == 'ground-blocked'
    assert not down.lookup(90., 500.)['valid']
    assert not down.lookup(95.01, 500.)['valid']


def test_no_downward_extrapolation(down, monkeypatch):
    import tbr.backward_table as module
    original = module.lagrange4
    def check(xs, ys, x):
        assert xs[0] <= x <= xs[-1]
        return original(xs, ys, x)
    monkeypatch.setattr(module, 'lagrange4', check)
    for height in down.heights:
        for theta in np.linspace(90.01, 95., 100):
            result = down.lookup(theta, height)
            if result['valid']:
                assert np.isfinite(result['Lopt'])


def test_downward_matches_independent_trace(down):
    tracer = ExactTracer(down.model, atol_tau=1e-6)
    for theta, height in ((92., 0.), (92., 500.), (94., 2000.)):
        tab = down.lookup(theta, height)
        hit = tracer.trace_backward(theta, 0., h_targets=[height], tol_radius_m=1e-5).crossing(height)
        assert tab['valid'] and hit is not None
        assert np.linalg.norm(tab['E'] - hit.x) < 0.01
        assert abs(tab['Lopt'] - hit.L_opt)/C_LIGHT*1e9 < 0.1
        assert tab['tau']/hit.tau == pytest.approx(1., abs=0.01)


def test_branch_selection(extinction):
    model = make_model('primary', extinction, 400.)
    table = BackwardTable(model, extinction, n_p=8, heights=[3500.],
                          downward_heights=[500.], downward_n_p=20)
    assert table.lookup(89., 3500.)['piece'] == 'direct'
    assert not table.lookup(89., 500.)['valid']
    assert table.lookup(92., 500.)['piece'] == 'downward'
    assert not table.lookup(92., 3500.)['valid']
    assert table.lookup(95., -1.)['status'] == 'ground-blocked'


def test_downward_quadrature_order_does_not_change_upward(extinction):
    model = make_model('primary', extinction, 400.)
    a = BackwardTable(model, extinction, n_p=8, heights=[3500.],
                      downward_heights=[0.], downward_n_p=8, downward_n_gauss=8)
    b = BackwardTable(model, extinction, n_p=8, heights=[3500.],
                      downward_heights=[0.], downward_n_p=8, downward_n_gauss=16)
    assert np.array_equal(a.direct, b.direct)
    assert np.array_equal(a.grazing, b.grazing)
    assert a.n_gauss == b.n_gauss == 8


def test_downward_explicit_critical_cosines(down):
    alt = DownwardTable(down.model, down.extinction, n_p=8,
                        heights=down.heights, critical_cosines=down.cos_critical)
    assert np.array_equal(alt.cos_critical, down.cos_critical)
    assert alt.lookup(92., 500.)['valid']
    with pytest.raises(ValueError, match='critical_cosines'):
        DownwardTable(down.model, down.extinction, n_p=8,
                      heights=down.heights, critical_cosines=[0.])

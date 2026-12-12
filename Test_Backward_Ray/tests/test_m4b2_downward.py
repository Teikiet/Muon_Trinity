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


def test_downward_splits_at_spline_and_extinction_knots(down):
    p = down.q_obs*math.sin(math.radians(92.))
    rt = down.turning_radius(p)
    v_lo = math.sqrt(down.r_ground-rt)
    v_hi = math.sqrt(down.r_obs-rt)
    edges = down._downward_edges(rt, v_lo, v_hi)
    heights = [rt+v*v-6371000. for v in edges]
    assert heights[0] == pytest.approx(0., abs=1e-8)
    assert heights[-1] == pytest.approx(2944., abs=1e-8)
    for knot in (1000., 2000.):
        assert any(abs(h-knot) < 1e-8 for h in heights)


def test_floor_aware_order_classification():
    from scripts.m4b2d_order import classify_order
    assert classify_order(20., 5., 1.) == ('at floor', None)
    result, order = classify_order(96., 6., 1.)
    assert result == 'pass' and order == pytest.approx(4.)
    result, order = classify_order(12., 6., 1.)
    assert result == 'fail' and order == pytest.approx(1.)
    with pytest.raises(ValueError):
        classify_order(-1., 1., 0.)


def test_ground_refusal_and_physical_descending_path(extinction, monkeypatch):
    model = make_model('primary', extinction, 400.)
    original = model.N_and_derivs
    def physical_only(h):
        assert h >= 0., f'model evaluated below sea level: {h}'
        return original(h)
    monkeypatch.setattr(model, 'N_and_derivs', physical_only)
    table = DownwardTable(model, extinction, n_p=8, heights=[0., 500.])
    assert table.lookup(95., -0.01)['status'] == 'ground-blocked'
    assert table.q_obs*math.sin(math.radians(95.)) < table.q_ground
    assert table.lookup(95., 0.)['valid']


def test_analytic_sea_gap_matches_high_precision(down):
    import mpmath as mp
    mp.mp.dps = 50
    qo, qg = mp.mpf(down.q_obs), mp.mpf(down.q_ground)
    cc = -mp.sqrt(1-(qg/qo)**2)
    ng = mp.mpf(down.n_of(down.r_ground))
    for x in (1e-8, 1e-7, 1e-6, 3e-4):
        xi=mp.mpf(x); z=xi*xi
        p=qo*mp.sqrt(1-(cc-z)**2)
        expected=qo*qo*z*(z-2*cc)/((qg+p)*ng)
        assert down.sea_level_gap(x) == pytest.approx(float(expected), rel=1e-11)


def test_sea_first_panel_matches_50_digit_reference(down):
    import csv
    from pathlib import Path
    from tbr.atmosphere import EARTH_RADIUS_M
    from tbr.exact_tracer import C_LIGHT
    path=Path(__file__).resolve().parent.parent/'results/M4b2e_reference.csv'
    with path.open() as f:
        ref=next(r for r in csv.DictReader(f) if r['name']=='probe_1e-08')
    xi=float(ref['xi']); gap=down.sea_level_gap(xi)
    ct=down.cos_critical[0]-xi*xi
    p=down.q_obs*math.sqrt(1-ct*ct)
    rt=down.turning_radius(p)
    for tol in (1e-12,1e-13):
        down.quadrature_rtol=tol
        value=down._downward_integrate(rt,p,math.sqrt(gap),math.sqrt(2944+gap),ground_gap=gap)
        assert abs(value[0]-float(ref['Phi_rad']))*EARTH_RADIUS_M < 1e-6
        assert abs(value[2]/C_LIGHT*1e9-float(ref['time_ns']))*1000 < .01
        assert abs(value[3]-float(ref['tau'])) < 1e-9


def test_reference_floor_combines_independent_estimates():
    from scripts.m4b2f_floor import reference_floor
    assert reference_floor(0., 2e-7, 1e-7) == 2e-7
    assert reference_floor(3e-7, 2e-7, 1e-7) == 3e-7
    assert reference_floor(0., 0., 4e-7) == 4e-7
    with pytest.raises(ValueError):
        reference_floor(0., 0., 0.)
    with pytest.raises(ValueError):
        reference_floor(-1., 1., 1.)


def test_multi_angle_floor_uses_maximum_and_rejects_too_few():
    from scripts.m4b2g_floor import multi_angle_floor
    assert multi_angle_floor(0., 2e-7, [1e-8, 3e-7, 2e-8, 4e-8, 5e-8]) == 3e-7
    assert multi_angle_floor(4e-7, 2e-7, [1e-8]*5) == 4e-7
    with pytest.raises(ValueError, match='at least five'):
        multi_angle_floor(0., 1e-7, [1e-8]*4)
    with pytest.raises(ValueError):
        multi_angle_floor(0., 0., [0.]*5)

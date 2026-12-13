"""Stored-node height extension, including the downward turning boundary."""
import numpy as np
import pytest

from tbr.backward_table import BackwardTable, DownwardTable
from tbr.exact_tracer import ExactTracer, C_LIGHT
from tbr.model import make_model


@pytest.fixture(scope='module')
def tables(extinction):
    model = make_model('primary', extinction, 400.)
    up = BackwardTable(model, extinction, n_p=32, heights=[3500., 5000., 7000., 10000.])
    down = DownwardTable(model, extinction, n_p=64, heights=[0., 250., 500., 1000., 1500., 2000., 2500., 2900.])
    return model, up, down


def test_midpoint_vertical_against_independent_tracer(tables):
    model, up, _ = tables
    result = up.lookup(0., 4250.)
    hit = ExactTracer(model, atol_tau=1e-9).trace_backward(0., 0., h_targets=[4250.], tol_radius_m=1e-7).crossing(4250.)
    assert result['valid'] and result['height_method'] == 'stored-node-physical-segment'
    assert np.linalg.norm(result['E']-hit.x) < .01
    assert abs(result['Lopt']-hit.L_opt)/C_LIGHT*1e9 < .1
    assert .99 <= result['tau']/hit.tau <= 1.01


def test_downward_reachability_and_no_extrapolation(tables):
    _, up, down = tables
    assert not down.lookup(91.5, 125.)['valid']
    assert down.lookup(91.5, 375.)['valid']
    assert not down.lookup(91.5, -1.)['valid']
    assert down.lookup(91.5, 2920.)['status'] == 'outside-table'
    assert up.lookup(85., 3499.)['status'] == 'outside-table'
    assert up.lookup(85., 10001.)['status'] == 'outside-table'
    assert not down.lookup(89., 375.)['valid']


def test_exact_height_does_not_use_segment(tables, monkeypatch):
    _, up, down = tables
    def forbidden(*args, **kwargs):
        raise AssertionError('exact height must use original angular lookup')
    monkeypatch.setattr(up, '_lookup_between_heights', forbidden)
    monkeypatch.setattr(down, '_lookup_between_heights', forbidden)
    assert up.lookup(85., 5000.)['valid']
    assert down.lookup(91.5, 1000.)['valid']

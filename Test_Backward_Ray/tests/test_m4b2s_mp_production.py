import mpmath as mp
import pytest
from tbr.model import make_model
from tbr.mp_production_rk import trace
from scripts.m4b2p_independent import references


def test_mp_production_rk_vertical_crossing_matches_independent_quadrature(extinction):
    model=make_model('production',extinction,400.)
    got=trace(model,0.,[3500.],digits=35)['crossings'][3500.]
    ref=references(0.,[3500.],points=8,digits=40)[3500.]
    assert abs(got['x']-ref['x'])<mp.mpf('1e-6')
    assert abs(got['z']-ref['z'])<mp.mpf('1e-12')
    assert abs(got['Lopt']-ref['Lopt'])<mp.mpf('1e-5')


def test_mp_production_rk_refuses_ground_blocked_ray(extinction):
    model=make_model('production',extinction,400.)
    result=trace(model,92.,[3500.],digits=35)
    assert result['status']=='ground' and not result['crossings']

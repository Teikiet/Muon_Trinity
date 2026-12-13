import math
import numpy as np
import pytest
from tbr.grazing_split import GrazingSplit


def test_split_adds_segments_and_rotates_position_and_direction():
    class Table:
        r_obs=6373944.;q_obs=r_obs
        def q(self,r):return r
        def lookup(self,theta,h,phi=0.):
            return dict(valid=True,status='valid',piece='grazing' if theta>90 else 'direct',
                        Phi=.02,L=20.,Lopt=21.,tau=.3)
    calls=[]
    def dip(theta):calls.append(theta);return (.01,10.,11.,.2)
    obj=GrazingSplit(Table(),segment=dip)
    r=obj.lookup(91.,5000.,90.)
    assert r['Phi']==pytest.approx(.03) and r['L']==30 and r['Lopt']==32 and r['tau']==.5
    assert r['complementary_theta_deg']==89.
    assert r['E'][1]==pytest.approx((6371000.+5000.)*math.sin(.03))
    assert abs(r['E'][2])<1e-8
    assert np.linalg.norm(r['u_backward'])==pytest.approx(1.)
    obj.lookup(91.,7000.,0.)
    assert calls==[91.]


def test_direct_and_below_observer_paths_are_passed_through():
    class Table:
        r_obs=6373944.
        def lookup(self,theta,h,phi=0.):return dict(valid=True,status='original',piece='downward' if h<2944 else 'direct')
    def forbidden(_):raise AssertionError('branch must not call dip')
    obj=GrazingSplit(Table(),segment=forbidden)
    assert obj.lookup(80.,5000.)['status']=='original'
    assert obj.lookup(91.,1000.)['piece']=='downward'

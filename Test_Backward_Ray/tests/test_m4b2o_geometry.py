import math
import pytest
from tbr.spherical_correction import straight_crossing


def test_straight_radial_and_horizontal_crossings():
    R=6373944.
    phi,s=straight_crossing(R,R+1000.,1.)
    assert phi == 0 and s == pytest.approx(1000.)
    phi,s=straight_crossing(R,R+1000.,0.)
    assert s == pytest.approx(math.sqrt(1000.*(2*R+1000.)))
    assert phi == pytest.approx(math.atan2(s,R))


def test_inward_outward_crossings_are_distinct_and_misses_are_refused():
    R=6373944.;c=math.cos(math.radians(92.));target=R-100.
    inward=straight_crossing(R,target,c,'inward');outward=straight_crossing(R,target,c,'outward')
    assert inward is not None and outward is not None and inward[1]<outward[1]
    assert straight_crossing(R,R-5000.,c,'inward') is None
    assert straight_crossing(R,R-100.,abs(c),'inward') is None


def test_vacuum_correction_reconstructs_straight_ray_and_retains_tau():
    import numpy as np
    from tbr.spherical_correction import SphericalCorrection
    class VacuumTable:
        r_obs=6373944.;heights=np.array([80000.]);u_nodes=np.array([0.,.25,.5,1.])
        w_nodes=np.array([0.,.1,.2,.3]);cos_limit=-.03;q_obs=r_obs
        def q(self,r):return r
        def lookup(self,theta,h,phi):
            return dict(valid=True,status='valid',piece='direct',tau=.123,Phi=0.,L=0.,Lopt=0.)
    t=VacuumTable();r=6371000.+80000.
    node=[straight_crossing(t.r_obs,r,float(c)) for c in t.u_nodes]
    t.direct=np.array([[[p,s,s,.123]] for p,s in node]);t.grazing=np.zeros((4,1,4))
    answer=SphericalCorrection(t).lookup(45.,80000.,90.)
    phi,length=straight_crossing(t.r_obs,r,math.cos(math.radians(45.)))
    assert not answer['correction_fallback']
    assert answer['Phi']==pytest.approx(phi,abs=1e-15)
    assert answer['Lopt']==pytest.approx(length,abs=1e-9)
    assert answer['tau']==.123
    assert answer['E'][1]==pytest.approx(r*math.sin(phi))
    assert abs(answer['E'][2])<1e-8


def test_no_matching_straight_crossing_uses_refracted_fallback():
    import numpy as np
    from tbr.spherical_correction import SphericalCorrection
    class MissTable:
        r_obs=6373944.;heights=np.array([0.]);u_nodes=np.array([0.,.25,.5,1.])
        w_nodes=np.array([0.,.1,.2,.3]);cos_limit=-.03
        direct=np.zeros((4,1,4));grazing=np.zeros((4,1,4))
        def lookup(self,theta,h,phi):return dict(valid=True,status='valid',piece='grazing',tau=.2)
    answer=SphericalCorrection(MissTable()).lookup(91.,0.)
    assert answer['valid'] and answer['tau']==.2
    assert answer['correction_fallback']
    assert answer['fallback_reason']=='straight_crossing_unavailable'

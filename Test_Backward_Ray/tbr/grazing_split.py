"""Experimental production grazing lookup with a query-angle dipping segment."""
import bisect
import functools
import math
import mpmath as mp
import numpy as np
from .atmosphere import EARTH_RADIUS_M
from .exact_tracer import C_LIGHT


def production_dip(model, extinction, theta_deg, observer_h=2944., wavelength_nm=400.):
    """Two perigee-to-observer legs, split at production and extinction knots."""
    def calculate(points,digits):
        with mp.workdps(digits):
            R=mp.mpf(EARTH_RADIUS_M);obs=mp.mpf(float(observer_h));c=mp.cos(mp.mpf(float(theta_deg))*mp.pi/180)
            alts=[mp.mpf(v) for v in model.alt];ys=[mp.mpf(v) for v in model.lnN];bs=[mp.mpf(v) for v in model.b]
            def n(h):
                if h<=0:return 1+mp.mpf(model.N0)
                k=min(bisect.bisect_right(model.alt,float(h))-1,len(bs)-1)
                return 1+mp.exp(ys[k]+bs[k]*(h-alts[k]))
            def q(h):return (R+h)*n(h)
            p=q(obs)*mp.sqrt(1-c*c);lo=mp.mpf(0);hi=obs
            if p<=q(lo):raise ValueError('grazing ray intersects ground')
            for _ in range(digits*4):
                mid=(lo+hi)/2
                if q(mid)<p:lo=mid
                else:hi=mid
            turn=(lo+hi)/2
            edges=sorted(set([turn,obs]+[v for v in alts if turn<v<obs]+
                         [mp.mpf(float(v)) for v in extinction.heights_m if turn<v<obs]))
            nodes,weights=mp.gauss_quadrature(points,'legendre');total=[mp.mpf(0)]*4
            for a,b in zip(edges[:-1],edges[1:]):
                va=mp.sqrt(a-turn);vb=mp.sqrt(b-turn);mid=(va+vb)/2;half=(vb-va)/2
                alpha=mp.mpf(extinction.alpha(wavelength_nm,float((a+b)/2)))
                for node,weight in zip(nodes,weights):
                    v=mid+half*node;h=turn+v*v;r=R+h;nn=n(h);qq=r*nn
                    factor=half*weight*2*v/mp.sqrt((qq-p)*(qq+p))
                    for i,value in enumerate((p/r,qq,nn*qq,alpha*qq)):total[i]+=2*factor*value
            return total
    coarse=calculate(6,40)
    with mp.workdps(50):
        for points in (8,12,16,24,32):
            fine=calculate(points,50)
            if abs(fine[0]-coarse[0])*mp.mpf(6490900)<mp.mpf('1e-7') and abs(fine[2]-coarse[2])/C_LIGHT*10**9<mp.mpf('1e-4') and abs(fine[3]-coarse[3])<mp.mpf('1e-9'):
                return tuple(float(x) for x in fine)
            coarse=fine
    raise ArithmeticError('dipping segment quadrature did not converge')


class GrazingSplit:
    """Separate experimental adapter; exact-height direct and lower branches pass through."""
    def __init__(self,table,segment=None):
        self.table=table
        source=segment or (lambda theta:production_dip(table.model,table.extinction,theta,
                                      table.r_obs-EARTH_RADIUS_M,table.wavelength_nm))
        self._segment=functools.lru_cache(maxsize=512)(source)

    def lookup(self,theta_deg,h_asl_m,phi_deg=0.):
        t=self.table;theta=float(theta_deg);h=float(h_asl_m)
        original=t.lookup(theta,h,phi_deg)
        if not original['valid'] or theta<=90. or h<=t.r_obs-EARTH_RADIUS_M:
            return original
        out=t.lookup(180.-theta,h,0.)
        if not out['valid']:
            return original
        dip=self._segment(theta)
        values={name:float(a+out[name]) for name,a in zip(('Phi','L','Lopt','tau'),dip)}
        az=math.radians(float(phi_deg));r=EARTH_RADIUS_M+h
        radial=np.array([1.,0.,0.]);tangent=np.array([0.,math.sin(az),math.cos(az)])
        E=r*(math.cos(values['Phi'])*radial+math.sin(values['Phi'])*tangent)
        rhat=E/r;that=tangent-float(tangent@rhat)*rhat;that/=np.linalg.norm(that)
        p=t.q_obs*math.sin(math.radians(theta));s=min(1.,p/t.q(r));u=math.sqrt(max(0.,1.-s*s))*rhat+s*that
        result=dict(original);result.update(values);result.update(E=E,x=E[0],y=E[1],z=E[2],
               u_backward=u,u_photon=-u,t_ns=values['Lopt']/C_LIGHT*1e9,
               split_used=True,complementary_theta_deg=180.-theta)
        return result

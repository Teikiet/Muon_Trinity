"""Experimental stored-node correction to a spherical straight ray.

The underlying refracted table supplies reachability, tau, and the original
fallback. This adapter never mutates its table or its angular nodes.
"""
import math
import numpy as np
from .atmosphere import EARTH_RADIUS_M
from .backward_table import lagrange4
from .exact_tracer import C_LIGHT


def straight_crossing(r_observer, r_target, cos_theta, branch='outward'):
    """Shell angle and forward distance on the requested straight-ray branch."""
    c=float(cos_theta);r0=float(r_observer);r=float(r_target)
    if not -1. <= c <= 1. or branch not in ('inward','outward'):
        raise ValueError('invalid direction or shell branch')
    disc=(r-r0)*(r+r0)+r0*r0*c*c
    if disc < 0:
        return None
    root=math.sqrt(disc)
    s=-r0*c+(root if branch=='outward' else -root)
    if s < 0:
        return None
    sine=math.sqrt(max(0.,1.-c*c))
    return math.atan2(s*sine,r0+s*c),s


class SphericalCorrection:
    """Read-only correction lookup on a pre-existing upward table."""
    def __init__(self, table):
        self.table=table

    def lookup(self, theta_deg, h_asl_m, phi_deg=0.):
        t=self.table;theta=float(theta_deg);h=float(h_asl_m)
        result=t.lookup(theta,h,phi_deg)
        if not result['valid']:
            result['correction_fallback']=False
            return result
        j=int(np.argmin(abs(t.heights-h)))
        if abs(t.heights[j]-h)>1e-6 or result.get('piece')=='downward':
            result['correction_fallback']=True;result['fallback_reason']='unsupported_height_or_branch'
            return result
        ct=math.cos(math.radians(theta));r=EARTH_RADIUS_M+h
        direct=theta<=90.
        xs=t.u_nodes if direct else t.w_nodes
        ys=t.direct[:,j,:] if direct else t.grazing[:,j,:]
        x=ct if direct else math.sqrt(ct-t.cos_limit)
        if theta==90.:x=0.
        query=straight_crossing(t.r_obs,r,ct,'outward')
        start=int(np.clip(np.searchsorted(xs,x)-1,0,len(xs)-4))
        ids=list(range(start,start+4))
        nodes=[]
        for k in ids:
            cc=float(xs[k]) if direct else float(t.cos_limit+xs[k]*xs[k])
            nodes.append(straight_crossing(t.r_obs,r,cc,'outward'))
        if query is None or any(v is None for v in nodes) or not np.isfinite(ys[ids]).all():
            result['correction_fallback']=True;result['fallback_reason']='straight_crossing_unavailable'
            return result
        local=xs[ids];node=np.asarray(nodes)
        phi=query[0]+lagrange4(local,ys[ids,0]-node[:,0],x)
        L=query[1]+lagrange4(local,ys[ids,1]-node[:,1],x)
        Lopt=query[1]+lagrange4(local,ys[ids,2]-node[:,1],x)
        az=math.radians(float(phi_deg));radial=np.array([1.,0.,0.]);tangent=np.array([0.,math.sin(az),math.cos(az)])
        E=r*(math.cos(phi)*radial+math.sin(phi)*tangent)
        rhat=E/r;tE=tangent-float(tangent@rhat)*rhat;tE/=np.linalg.norm(tE)
        p=t.q_obs*math.sin(math.radians(theta));sinpsi=min(1.,p/t.q(r));u=math.sqrt(max(0.,1.-sinpsi*sinpsi))*rhat+sinpsi*tE
        result.update(Phi=phi,L=L,Lopt=Lopt,E=E,x=E[0],y=E[1],z=E[2],u_backward=u,u_photon=-u,
                      t_ns=Lopt/C_LIGHT*1e9,correction_fallback=False,
                      correction_nodes=' '.join(map(str,ids)),straight_phi=query[0],straight_L=query[1])
        return result

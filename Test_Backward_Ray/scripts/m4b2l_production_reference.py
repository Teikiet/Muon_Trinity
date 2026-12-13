"""High-precision production-model radial quadrature split at each 10-m knot."""
import bisect
import csv
import math
import sys
import time
from pathlib import Path
import mpmath as mp
import numpy as np
ROOT=Path(__file__).resolve().parent.parent
sys.path.insert(0,str(ROOT))
from scripts.m4b2k_checks import table, comparison, write
from tbr.atmosphere import Extinction
from tbr.exact_tracer import C_LIGHT
from tbr.model import make_model
from tbr.paths import ABS_FILE


def solve(digits=40,n_gauss=8):
    with mp.workdps(digits):
        ex=Extinction.from_file(ABS_FILE);m=make_model('production',ex,400.)
        R=mp.mpf(6371000);H=mp.mpf(2944);target=mp.mpf(119900)
        alts=[mp.mpf(v) for v in m.alt];lns=[mp.mpf(v) for v in m.lnN];slopes=[mp.mpf(v) for v in m.b]
        def n(h):
            if h<=0:return 1+mp.mpf(m.N0)
            if h>=alts[-1]:return mp.mpf(1)
            k=min(bisect.bisect_right(m.alt,float(h))-1,len(slopes)-1)
            return 1+mp.exp(lns[k]+slopes[k]*(h-alts[k]))
        def q(h):return (R+h)*n(h)
        angle=mp.mpf(float(91.125))*mp.pi/180
        p=q(H)*mp.sin(angle)
        lo=mp.mpf(0);hi=H
        for _ in range(digits*4):
            mid=(lo+hi)/2
            if q(mid)<p:lo=mid
            else:hi=mid
        ht=(lo+hi)/2
        nodes,weights=mp.gauss_quadrature(n_gauss,'legendre')
        def integral(end):
            edges=[ht]+[x for x in alts if ht<x<end]+[end]
            accphi=mp.mpf(0);accopt=mp.mpf(0)
            for aa,bb in zip(edges[:-1],edges[1:]):
                va=mp.sqrt(aa-ht);vb=mp.sqrt(bb-ht);mid=(va+vb)/2;half=(vb-va)/2
                for x,w in zip(nodes,weights):
                    v=mid+half*x;h=ht+v*v;radius=R+h;nn=n(h);qq=radius*nn
                    den=mp.sqrt((qq-p)*(qq+p));factor=2*v/den
                    accphi+=half*w*p/radius*factor
                    accopt+=half*w*nn*qq*factor
            return accphi,accopt
        f0,l0=integral(H);f1,l1=integral(target);phi=f0+f1;opt=l0+l1
        radius=R+target
        return dict(x=radius*mp.cos(phi),z=radius*mp.sin(phi),Lopt=opt,phi=phi,turning_h=ht,p=p)


def main():
    start=time.time();a=solve(40,6);b=solve(50,8)
    mp.mp.dps=50
    print('quadrature stability m',mp.nstr(mp.sqrt((a['x']-b['x'])**2+(a['z']-b['z'])**2),12),'time',time.time()-start,flush=True)
    ex=Extinction.from_file(ABS_FILE);t=table('production',ex);look=t.lookup(91.125,119900.)
    with np.load('/tmp/m4b2k/production_controls/91.125000000.npz') as z:c=z['data'][-1]
    impact=t.q_obs*math.sin(math.radians(91.125))
    _,direct=t.quadrature(impact,6371000.+119900.)
    radius=6371000.+119900.
    rows=[]
    for label,x,z,L in [('quadrature_40d_6point',a['x'],a['z'],a['Lopt']),('table',look['E'][0],look['E'][2],look['Lopt']),('table_direct_at_query',radius*math.cos(direct[0]),radius*math.sin(direct[0]),direct[2]),('RK_control',c[0],c[2],c[6])]:
        pos=mp.sqrt((mp.mpf(float(x))-b['x'])**2+(mp.mpf(float(z))-b['z'])**2) if label!='quadrature_40d_6point' else mp.sqrt((x-b['x'])**2+(z-b['z'])**2)
        dt=abs(mp.mpf(float(L))-b['Lopt'])/C_LIGHT*mp.mpf(10)**9 if label!='quadrature_40d_6point' else abs(L-b['Lopt'])/C_LIGHT*mp.mpf(10)**9
        rows.append(dict(method=label,theta_deg=91.125,h_asl_m=119900.,phi_deg=0.,branch='upward_after_perigee',atmosphere='production_10m_log_linear',observer_h_m=2944.,position_error_m=mp.nstr(pos,20),raw_time_error_ns=mp.nstr(dt,20),x_m=mp.nstr(x,30),z_m=mp.nstr(z,30),Lopt_m=mp.nstr(L,30),reference_x_m=mp.nstr(b['x'],30),reference_z_m=mp.nstr(b['z'],30),reference_Lopt_m=mp.nstr(b['Lopt'],30),reference_turning_h_m=mp.nstr(b['turning_h'],20)))
    write('M4b2l_production_reference.csv',rows)
    print(rows,flush=True)

if __name__=='__main__':main()

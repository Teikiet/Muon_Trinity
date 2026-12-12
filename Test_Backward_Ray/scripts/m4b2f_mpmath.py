"""Independent high-precision endpoint references at one worst cell per height."""
import csv
import math
import sys
from pathlib import Path
import mpmath as mp
import numpy as np
ROOT=Path(__file__).resolve().parent.parent
sys.path.insert(0,str(ROOT))
from scripts.m4b2_downward import HEIGHTS,ANGLES
from tbr.atmosphere import Extinction,EARTH_RADIUS_M
from tbr.exact_tracer import C_LIGHT
from tbr.model import make_model
from tbr.paths import ABS_FILE

ex=Extinction.from_file(ABS_FILE);m=make_model('primary',ex,400.)
with np.load('/tmp/tbr_m4b2f_controls_all.npz',allow_pickle=False) as z:control=z['control']
with (ROOT/'results/M4b2e_gate_by_height.csv').open() as f:
    cells=[r for r in csv.DictReader(f) if r['nodes_per_height']=='500']
R=mp.mpf(EARTH_RADIUS_M);H=mp.mpf(2944);C=mp.mpf(C_LIGHT)

def solve(theta,h,dps):
    with mp.workdps(dps):
        ys=[mp.mpf(x) for x in m.lnN]; cs=[mp.mpf(x) for x in m.c]
        ns=[mp.mpf(x) for x in m.alt_km]
        def N(hh):
            if hh<=0:return mp.exp(ys[0])
            x=hh/1000;k=min(max(int(np.searchsorted(m.alt_km,float(x),side='right'))-1,0),len(ns)-2)
            w=ns[k+1]-ns[k];a=(ns[k+1]-x)/w;b=(x-ns[k])/w
            return mp.exp(a*ys[k]+b*ys[k+1]+((a**3-a)*cs[k]+(b**3-b)*cs[k+1])*w*w/3)
        def q(hh):return (R+hh)*(1+N(hh))
        p=q(H)*mp.sin(mp.mpf(theta)*mp.pi/180)
        if p <= q(mp.mpf(0)):
            ht=p/(1+N(0))-R
        else:
            lo=mp.mpf(0);hi=mp.mpf(h)
            for _ in range(250):
                mid=(lo+hi)/2
                if q(mid)<p:lo=mid
                else:hi=mid
            ht=(lo+hi)/2
        va=mp.sqrt(max(mp.mpf(0),mp.mpf(h)-ht));vb=mp.sqrt(H-ht)
        bounds=[va,vb]
        for hh in sorted(set([float(v)*1000 for v in m.alt_km]+list(ex.heights_m))):
            if h<hh<2944:bounds.append(mp.sqrt(mp.mpf(hh)-ht))
        bounds=sorted(set(bounds))
        def parts(v):
            hh=ht+v*v;r=R+hh;nn=1+N(hh);qq=r*nn;g=mp.sqrt((qq-p)*(qq+p))
            return 2*p*v/(r*g),2*nn*qq*v/g
        phi=mp.mpf(0);Lopt=mp.mpf(0);tau=mp.mpf(0)
        for a,b in zip(bounds[:-1],bounds[1:]):
            alpha=mp.mpf(ex.alpha(400.,float(ht+(a*a+b*b)/2)))
            phi+=mp.quad(lambda v:parts(v)[0],[a,b])
            Lopt+=mp.quad(lambda v:parts(v)[1],[a,b])
            tau+=alpha*mp.quad(lambda v:parts(v)[1]/(1+N(ht+v*v)),[a,b])
        radius=R+mp.mpf(h)
        return radius*mp.cos(phi),radius*mp.sin(phi),Lopt,tau

rows=[]
for cell in cells:
    h=float(cell['h_asl_m']);theta=float(cell['worst_theta'])
    a=solve(theta,h,55);b=solve(theta,h,70)
    i=int(np.argmin(abs(ANGLES-theta)));j=int(np.flatnonzero(HEIGHTS==h)[0]);r=control[i,j]
    error=mp.sqrt((mp.mpf(float(r[0]))-b[0])**2+(mp.mpf(float(r[2]))-b[1])**2)
    precision=mp.sqrt((a[0]-b[0])**2+(a[1]-b[1])**2)
    rows.append(dict(h_asl_m=h,theta_deg=theta,reference_x_m=mp.nstr(b[0],25),
                     reference_z_m=mp.nstr(b[1],25),reference_Lopt_m=mp.nstr(b[2],25),
                     reference_tau=mp.nstr(b[3],25),tracer_vs_mpmath_m=mp.nstr(error,15),
                     mpmath_55_vs_70_m=mp.nstr(precision,15),
                     tracer_time_error_ps=mp.nstr(abs(mp.mpf(float(r[6]))-b[2])/C*mp.mpf('1e12'),15),
                     tracer_tau_error=mp.nstr(abs(mp.mpf(float(r[7]))-b[3]),15)))
    print(h,theta,'tracer difference m',mp.nstr(error,8),'mp precision',mp.nstr(precision,5),flush=True)
out=ROOT/'results/M4b2f_mpmath_samples.csv'
with out.open('w',newline='') as f:
    w=csv.DictWriter(f,rows[0].keys(),lineterminator='\n');w.writeheader();w.writerows(rows)
with out.open() as f:assert len(list(csv.DictReader(f)))==8

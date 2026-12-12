"""Replay float-selected RK steps in high precision to isolate tracer errors."""
import csv
import math
import sys
from pathlib import Path
import mpmath as mp
import numpy as np
ROOT=Path(__file__).resolve().parent.parent
sys.path.insert(0,str(ROOT))
from scripts.m4b2h_math import solve,model,R,N,knots,ys,cs
from tbr.exact_tracer import ExactTracer,arrival_direction

class RecordingTracer(ExactTracer):
    def __init__(self,*args,**kwargs):
        super().__init__(*args,**kwargs);self.accepted=[]
    def _try_step(self,y,h):
        yout,err=super()._try_step(y,h)
        if err<=1:self.accepted.append(h)
        return yout,err

def deriv(h):
    x=h/1000;k=min(max(int(np.searchsorted(model.alt_km,float(x),side='right'))-1,0),len(knots)-2)
    w=knots[k+1]-knots[k];a=(knots[k+1]-x)/w;b=(x-knots[k])/w
    return N(h)*((ys[k+1]-ys[k])/w+w/3*(-(3*a*a-1)*cs[k]+(3*b*b-1)*cs[k+1]))/1000

def rhs(y):
    x,z,ux,uz=y;r=mp.sqrt(x*x+z*z);n=1+N(r-R);dn=deriv(r-R)
    dot=(ux*x+uz*z)*dn/r
    return [ux,uz,(dn*x/r-dot*ux)/n,(dn*z/r-dot*uz)/n]
def rk4(y,h):
    k1=rhs(y);k2=rhs([y[i]+h*k1[i]/2 for i in range(4)])
    k3=rhs([y[i]+h*k2[i]/2 for i in range(4)]);k4=rhs([y[i]+h*k3[i] for i in range(4)])
    return [y[i]+h*(k1[i]+2*k2[i]+2*k3[i]+k4[i])/6 for i in range(4)]
def richardson(y,h):
    full=rk4(y,h);half=rk4(rk4(y,h/2),h/2)
    return [half[i]+(half[i]-full[i])/15 for i in range(4)]

def replay(steps,theta,h,mode,initialization):
    ang=mp.mpf(theta)*mp.pi/180
    if initialization=='float_launch':
        u=-arrival_direction(theta,0.0)
        u=u/math.sqrt(float(u@u))
        ux,uz=mp.mpf(float(u[0])),mp.mpf(float(u[2]))
    else:
        ux,uz=mp.cos(ang),mp.sin(ang)
    y=[R+2944,mp.mpf(0),ux,uz]
    for step in steps[:-1]:y=richardson(y,mp.mpf(step))
    lo=mp.mpf(0);hi=mp.mpf(steps[-1]);target=R+h
    land=rk4 if mode=='single_rk4' else richardson
    for _ in range(130):
        mid=(lo+hi)/2;z=land(y,mid);radius=mp.sqrt(z[0]*z[0]+z[1]*z[1])
        if radius>target:lo=mid
        else:hi=mid
    return land(y,(lo+hi)/2)

with (ROOT/'results/M4b2g_mpmath_failures.csv').open() as f:cells=list(csv.DictReader(f))
rows=[]
for h in (2500.,2900.):
    row=max((r for r in cells if float(r['h_asl_m'])==h),key=lambda r:float(r['tracer_vs_mpmath_m']))
    theta=float(row['theta_deg']);ref=solve(h,theta=theta)
    tracer=RecordingTracer(model,atol_pos=1e-7,atol_dir=1e-16,atol_tau=1e-9,rtol=1e-14)
    ray=tracer.trace_backward(theta,0.,h_targets=[h],tol_radius_m=1e-8);hit=ray.crossing(h)
    if hit is None or len(tracer.accepted)!=ray.steps:raise RuntimeError('failed to record accepted steps')
    for initialization in ('exact_angle','float_launch'):
        for mode in ('single_rk4','richardson'):
            point=replay(tracer.accepted,theta,mp.mpf(h),mode,initialization)
            err=mp.sqrt((point[0]-ref['x'])**2+(point[1]-ref['z'])**2)
            rows.append(dict(h_asl_m=h,theta_deg=theta,initialization=initialization,
                             mode=mode,accepted_steps=ray.steps,
                             last_full_step_m=tracer.accepted[-1],mp_replay_error_m=mp.nstr(err,20),
                             float_tracer_error_m=row['tracer_vs_mpmath_m']))
            print(h,initialization,mode,'last_step',tracer.accepted[-1],'mp error',mp.nstr(err,10),flush=True)
out=ROOT/'results/M4b2h_replay.csv'
with out.open('w',newline='') as f:
    w=csv.DictWriter(f,rows[0].keys(),lineterminator='\n');w.writeheader();w.writerows(rows)
with out.open() as f:assert len(list(csv.DictReader(f)))==8

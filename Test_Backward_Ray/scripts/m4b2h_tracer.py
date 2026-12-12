"""Tracer floor decomposition using high-precision invariant references."""
import csv
import math
import sys
from pathlib import Path
import mpmath as mp
import numpy as np
ROOT=Path(__file__).resolve().parent.parent
sys.path.insert(0,str(ROOT))
from scripts.m4b2h_math import solve,model,R,N
from tbr.exact_tracer import ExactTracer,observer_position,arrival_direction,C_LIGHT

with (ROOT/'results/M4b2g_mpmath_failures.csv').open() as f:cells=list(csv.DictReader(f))
settings=[('loose',1e-11,1e-4,1e-13,1e-6,1e-5,20000.),
          ('reference',1e-14,1e-7,1e-16,1e-9,1e-8,20000.),
          ('crossing_coarse',1e-14,1e-7,1e-16,1e-9,1e-4,20000.),
          ('crossing_tighter',1e-14,1e-7,1e-16,1e-9,1e-10,20000.),
          ('integration_tighter',5e-15,5e-8,5e-17,1e-10,1e-8,20000.),
          ('max_step_500m',1e-14,1e-7,1e-16,1e-9,1e-8,500.),
          ('max_step_200m',1e-14,1e-7,1e-16,1e-9,1e-8,200.),
          ('max_step_100m',1e-14,1e-7,1e-16,1e-9,1e-8,100.)]
rows=[]
for h in (2500.,2900.):
    sample=max((r for r in cells if float(r['h_asl_m'])==h),key=lambda r:float(r['tracer_vs_mpmath_m']))
    theta=float(sample['theta_deg']);truth=solve(h,theta=theta)
    for label,rtol,atolpos,atoldir,atoltau,cross_tol,hmax in settings:
        tr=ExactTracer(model,rtol=rtol,atol_pos=atolpos,atol_dir=atoldir,atol_tau=atoltau,h_max=hmax)
        ray=tr.trace_backward(theta,0.,h_targets=[h],tol_radius_m=cross_tol)
        hit=ray.crossing(h)
        if hit is None:raise RuntimeError(f'missing tracer hit {h}, {theta}')
        launch=solve(h,p_override=ray.p)
        dx=mp.mpf(float(hit.x[0]));dz=mp.mpf(float(hit.x[2]))
        error=mp.sqrt((dx-truth['x'])**2+(dz-truth['z'])**2)
        p_effect=mp.sqrt((launch['x']-truth['x'])**2+(launch['z']-truth['z'])**2)
        residual=mp.sqrt((dx-launch['x'])**2+(dz-launch['z'])**2)
        radial=mp.sqrt(dx*dx+dz*dz)-(R+h)
        u0=mp.mpf(float(hit.u[0]));u2=mp.mpf(float(hit.u[2]))
        radius=mp.sqrt(dx*dx+dz*dz)
        p_hit=(1+N(radius-R))*abs(dx*u2-dz*u0)/mp.sqrt(u0*u0+u2*u2)
        hit_invariant_reference=solve(h,p_override=p_hit)
        hit_invariant_effect=mp.sqrt((hit_invariant_reference['x']-truth['x'])**2+
                                     (hit_invariant_reference['z']-truth['z'])**2)
        hit_invariant_residual=mp.sqrt((dx-hit_invariant_reference['x'])**2+
                                       (dz-hit_invariant_reference['z'])**2)
        rows.append(dict(h_asl_m=h,theta_deg=theta,setting=label,rtol=rtol,atol_pos=atolpos,
                         atol_dir=atoldir,atol_tau=atoltau,crossing_tol_m=cross_tol,h_max_m=hmax,
                         tracer_vs_theta_reference_m=mp.nstr(error,18),
                         float_invariant_vs_theta_m=mp.nstr(p_effect,18),
                         tracer_vs_float_invariant_reference_m=mp.nstr(residual,18),
                         initial_invariant_difference_m=mp.nstr(mp.mpf(ray.p)-truth['p'],18),
                         crossing_radial_residual_m=mp.nstr(radial,18),
                         crossing_invariant_difference_m=mp.nstr(p_hit-truth['p'],18),
                         crossing_invariant_effect_m=mp.nstr(hit_invariant_effect,18),
                         residual_after_crossing_invariant_m=mp.nstr(hit_invariant_residual,18),
                         worst_relative_invariant_drift=ray.p_drift,steps=ray.steps,
                         rejected=ray.rejected,reference_turning_height_m=mp.nstr(truth['turning_h'],18)))
        print(h,theta,label,'error',mp.nstr(error,8),'p effect',mp.nstr(p_effect,8),
              'p residual',mp.nstr(residual,8),'radial',mp.nstr(radial,8),
              'hit invariant effect',mp.nstr(hit_invariant_effect,8),
              'remaining',mp.nstr(hit_invariant_residual,8),flush=True)
out=ROOT/'results/M4b2h_tracer.csv'
with out.open('w',newline='') as f:
    w=csv.DictWriter(f,rows[0].keys(),lineterminator='\n');w.writeheader();w.writerows(rows)
with out.open() as f:assert len(list(csv.DictReader(f)))==16

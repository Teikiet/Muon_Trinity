"""Validate independent MP-RK and revise the two height floors at existing angles."""
import csv
import sys
from pathlib import Path
import mpmath as mp
ROOT=Path(__file__).resolve().parent.parent
sys.path.insert(0,str(ROOT))
from scripts.m4b2h_math import solve
from tbr.atmosphere import Extinction
from tbr.exact_tracer import C_LIGHT
from tbr.model import make_model
from tbr.mp_rk_control import trace
from tbr.paths import ABS_FILE
mp.mp.dps=60

def read(name):
    with (ROOT/'results'/name).open() as f:return list(csv.DictReader(f))
def write(name,rows):
    out=ROOT/'results'/name
    with out.open('w',newline='') as f:
        w=csv.DictWriter(f,rows[0].keys(),lineterminator='\n');w.writeheader();w.writerows(rows)
    with out.open() as f:assert len(list(csv.DictReader(f)))==len(rows)

def position_difference(a,b):
    return mp.sqrt((a['x']-b['x'])**2+(a['z']-b['z'])**2)

ex=Extinction.from_file(ABS_FILE);model=make_model('primary',ex,400.)
old=read('M4b2g_mpmath_failures.csv')
f_samples=read('M4b2f_mpmath_samples.csv')
original_floors=read('M4b2g_floors.csv')
validation=[]
for h in (2500.,2900.):
    row=max((r for r in old if float(r['h_asl_m'])==h),key=lambda r:float(r['tracer_vs_mpmath_m']))
    theta=float(row['theta_deg']);quad=solve(h,theta=theta)
    control=trace(model,ex,theta,h,rtol='1e-19',digits=50)
    delta=position_difference(control,quad)
    validation.append(dict(h_asl_m=h,theta_deg=theta,position_difference_m=mp.nstr(delta,25),
                           Lopt_difference_m=mp.nstr(abs(control['Lopt']-quad['Lopt']),25),
                           tau_difference=mp.nstr(abs(control['tau']-quad['tau']),25),
                           crossing_radial_residual_m=mp.nstr(control['crossing_radial_residual'],25),
                           steps=control['steps'],rejected=control['rejected'],
                           control_rtol=control['rtol'],digits=control['digits']))
    print('validation',h,theta,'position',mp.nstr(delta,8),'steps',control['steps'],flush=True)
    if delta>mp.mpf('1e-10') or abs(control['Lopt']-quad['Lopt'])>mp.mpf('1e-10') or abs(control['tau']-quad['tau'])>mp.mpf('1e-12'):
        write('M4b2i_validation.csv',validation)
        raise SystemExit('STOP: MP-RK validation failed')
write('M4b2i_validation.csv',validation)

# Preserve every prior 2g reference angle plus the original one-per-height 2f samples.
inputs={(float(r['h_asl_m']),float(r['theta_deg'])):r for r in old}
for r in f_samples:
    h=float(r['h_asl_m'])
    if h in (2500.,2900.):inputs[(h,float(r['theta_deg']))]=r
assert len(inputs)==41
rows=[]
for k,((h,theta),r) in enumerate(sorted(inputs.items()),1):
    a=trace(model,ex,theta,h,rtol='1e-19',digits=50)
    b=trace(model,ex,theta,h,rtol='1e-21',digits=55)
    quad=dict(x=mp.mpf(r['reference_x_m']),z=mp.mpf(r['reference_z_m']))
    retrace=position_difference(a,b);quad_delta=position_difference(b,quad)
    rounded=dict(x=mp.mpf(float(b['x'])),z=mp.mpf(float(b['z'])))
    scored_delta=position_difference(rounded,quad)
    rows.append(dict(h_asl_m=h,theta_deg=theta,x_m=mp.nstr(b['x'],35),z_m=mp.nstr(b['z'],35),
                     Lopt_m=mp.nstr(b['Lopt'],35),tau=mp.nstr(b['tau'],35),
                     rk_tolerance_pair_m=mp.nstr(retrace,25),rk_vs_quadrature_m=mp.nstr(quad_delta,25),
                     scored_reference_vs_quadrature_m=mp.nstr(scored_delta,25),
                     reference_steps=a['steps'],tight_steps=b['steps'],
                     radial_residual_m=mp.nstr(b['crossing_radial_residual'],20)))
    if k%5==0:print('MP-RK reference angles',k,'/',len(inputs),flush=True)
write('M4b2i_reference_angles.csv',rows)
original_by_h={float(r['h_asl_m']):r for r in original_floors}
floors=[]
for h in sorted(original_by_h):
    oldrow=original_by_h[h]
    if h in (2500.,2900.):
        group=[r for r in rows if r['h_asl_m']==h]
        tolerance=mp.mpf(oldrow['tolerance_pair_m'])
        tracer=max(mp.mpf(r['rk_tolerance_pair_m']) for r in group)
        mpmath=max(mp.mpf(r['scored_reference_vs_quadrature_m']) for r in group)
        f_old=next(r for r in f_samples if float(r['h_asl_m'])==h)
        mpmath=max(mpmath,mp.mpf(f_old['mpmath_55_vs_70_m']))
        terms={'node_tolerance_pair':tolerance,'independent_tracer_retrace':tracer,'mpmath_reference':mpmath}
        dominant=max(terms,key=terms.get);value=terms[dominant]
        floors.append(dict(h_asl_m=h,tolerance_pair_m=mp.nstr(tolerance,25),
                           tracer_retrace_m=mp.nstr(tracer,25),mpmath_reference_m=mp.nstr(mpmath,25),
                           floor_m=mp.nstr(value,25),dominant=dominant,reference_angles=len(group),
                           revised=True))
    else:
        terms={'node_tolerance_pair':float(oldrow['tolerance_pair_m']),
               'independent_tracer_retrace':float(oldrow['tracer_retrace_m']),
               'mpmath_reference':float(oldrow['mpmath_max_m'])}
        dominant=max(terms,key=terms.get)
        floors.append(dict(h_asl_m=h,tolerance_pair_m=terms['node_tolerance_pair'],
                           tracer_retrace_m=terms['independent_tracer_retrace'],
                           mpmath_reference_m=terms['mpmath_reference'],floor_m=terms[dominant],
                           dominant=dominant,reference_angles=oldrow['mpmath_new_angles'],revised=False))
write('M4b2i_floors.csv',floors)
print('revised floors',[(r['h_asl_m'],r['floor_m'],r['dominant']) for r in floors if r['revised']],flush=True)

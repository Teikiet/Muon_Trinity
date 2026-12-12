"""Consistent independent tracer floors across the full downward control grid."""
import csv
import sys
from pathlib import Path
import numpy as np
ROOT=Path(__file__).resolve().parent.parent
sys.path.insert(0,str(ROOT))
from scripts.m4b2_downward import ANGLES, HEIGHTS, controls
from tbr.atmosphere import Extinction
from tbr.exact_tracer import ExactTracer,C_LIGHT
from tbr.model import make_model
from tbr.paths import ABS_FILE

ex=Extinction.from_file(ABS_FILE);model=make_model('primary',ex,400.)
old=controls(model)['control'];data=np.full_like(old,np.nan)
a=ExactTracer(model,atol_pos=1e-7,atol_dir=1e-16,atol_tau=1e-9,rtol=1e-14)
b=ExactTracer(model,atol_pos=5e-8,atol_dir=5e-17,atol_tau=1e-10,rtol=5e-15)
rows=[dict(h_asl_m=h,position_floor_m=0.,time_floor_ns=0.,tau_floor=0.,
           max_previous_difference_m=0.,samples=0) for h in HEIGHTS]
for i,theta in enumerate(ANGLES):
    x=a.trace_backward(theta,0.,h_targets=HEIGHTS,tol_radius_m=1e-8)
    y=b.trace_backward(theta,0.,h_targets=HEIGHTS,tol_radius_m=1e-8)
    for j,h in enumerate(HEIGHTS):
        p=x.crossing(h);q=y.crossing(h)
        valid=p is not None and float(p.x@p.u)<0
        other=q is not None and float(q.x@q.u)<0
        previous=bool(np.isfinite(old[i,j,8]))
        if valid != other or valid != previous:
            raise RuntimeError(f'tracer reachability changed: {theta}, {h}, {valid}, {other}, {previous}')
        if not valid:continue
        data[i,j]=(*p.x,*p.u,p.L_opt,p.tau,1.)
        row=rows[j]
        row['position_floor_m']=max(row['position_floor_m'],np.linalg.norm(p.x-q.x))
        row['time_floor_ns']=max(row['time_floor_ns'],abs(p.L_opt-q.L_opt)/C_LIGHT*1e9)
        row['tau_floor']=max(row['tau_floor'],abs(p.tau-q.tau))
        row['max_previous_difference_m']=max(row['max_previous_difference_m'],np.linalg.norm(p.x-old[i,j,:3]))
        row['samples']+=1
    if i%50==0:print('tracer angle',i,'/',len(ANGLES),flush=True)
out=ROOT/'results/M4b2f_tracer_floors.csv'
with out.open('w',newline='') as f:
    w=csv.DictWriter(f,rows[0].keys(),lineterminator='\n');w.writeheader();w.writerows(rows)
with out.open() as f:assert len(list(csv.DictReader(f)))==8
np.savez_compressed('/tmp/tbr_m4b2f_controls_all.npz',control=data)
with np.load('/tmp/tbr_m4b2f_controls_all.npz',allow_pickle=False) as z:assert z['control'].shape==old.shape
print(out.read_text())

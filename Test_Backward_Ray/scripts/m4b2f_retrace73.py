"""Tighten the 73 previously outside-control-floor cells and retrace them."""
import csv
import sys
from pathlib import Path
import numpy as np
ROOT=Path(__file__).resolve().parent.parent
sys.path.insert(0,str(ROOT))
from scripts.m4b2_downward import ANGLES, HEIGHTS, controls
from tbr.atmosphere import Extinction
from tbr.exact_tracer import ExactTracer, C_LIGHT
from tbr.model import make_model
from tbr.paths import ABS_FILE

with (ROOT/'results/M4b2e_orders_500_1000.csv').open() as f:
    selected=[r for r in csv.DictReader(f) if r['classification']=='fail'
              and r['below_5_tracer_floor']=='False']
assert len(selected)==73
ex=Extinction.from_file(ABS_FILE);model=make_model('primary',ex,400.)
old=controls(model)['control'];ref=old.copy()
tight=ExactTracer(model,atol_pos=1e-7,atol_dir=1e-16,atol_tau=1e-9,rtol=1e-14)
retry=ExactTracer(model,atol_pos=5e-8,atol_dir=5e-17,atol_tau=1e-10,rtol=5e-15)
rows=[]
for theta in sorted({float(r['theta_deg']) for r in selected}):
    requested=sorted({float(r['h_asl_m']) for r in selected if float(r['theta_deg'])==theta})
    a=tight.trace_backward(theta,0.,h_targets=requested,tol_radius_m=1e-8)
    b=retry.trace_backward(theta,0.,h_targets=requested,tol_radius_m=1e-8)
    i=int(np.argmin(abs(ANGLES-theta)))
    for h in requested:
        j=int(np.flatnonzero(HEIGHTS==h)[0]);x=a.crossing(h);y=b.crossing(h)
        if x is None or y is None:
            raise RuntimeError(f'missing tighter crossing {theta}, {h}')
        oldpoint=old[i,j,:3].copy();ref[i,j]=(*x.x,*x.u,x.L_opt,x.tau,1.)
        rows.append(dict(theta_deg=theta,h_asl_m=h,previous_to_tight_m=np.linalg.norm(oldpoint-x.x),
                         tight_to_retrace_m=np.linalg.norm(x.x-y.x),
                         tight_to_retrace_time_ns=abs(x.L_opt-y.L_opt)/C_LIGHT*1e9,
                         tight_to_retrace_tau=abs(x.tau-y.tau)))
assert len(rows)==73
out=ROOT/'results/M4b2f_retrace73.csv'
with out.open('w',newline='') as f:
    w=csv.DictWriter(f,rows[0].keys(),lineterminator='\n');w.writeheader();w.writerows(rows)
with out.open() as f:assert len(list(csv.DictReader(f)))==73
np.savez_compressed('/tmp/tbr_m4b2f_controls.npz',control=ref)
with np.load('/tmp/tbr_m4b2f_controls.npz',allow_pickle=False) as z:assert z['control'].shape==old.shape
print('cells',len(rows),'max old-to-tight',max(r['previous_to_tight_m'] for r in rows),
      'max tight-retrace',max(r['tight_to_retrace_m'] for r in rows))

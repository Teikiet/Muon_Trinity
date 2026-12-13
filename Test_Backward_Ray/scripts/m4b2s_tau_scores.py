"""Score split optical depths against independent production quadrature."""
import csv
import sys
from pathlib import Path
import numpy as np
ROOT=Path(__file__).resolve().parent.parent
sys.path.insert(0,str(ROOT))
from scripts.gen_control import heights
from scripts.m4b2k_checks import write


def main():
    with (ROOT/'results/M4b2s_sweep.csv').open() as f:rows=list(csv.DictReader(f))
    with (ROOT/'results/M4b2s_tau_reference.csv').open() as f:refs={(float(r['theta_deg']),float(r['h_asl_m'])):float(r['reference_tau']) for r in csv.DictReader(f)}
    if len(refs)!=990:raise RuntimeError('incomplete tau references')
    out=[];controls={}
    for r in rows:
        if not r['position_m']:continue
        th=float(r['theta_deg']);h=float(r['h_asl_m'])
        if th not in controls:
            with np.load(f'/tmp/m4b2k/production_controls/{th:.9f}.npz') as z:controls[th]=z['data']
        control=controls[th][heights().index(h)][7];ref=refs[th,h];value=float(r['tau_ratio'])*control
        ratio=value/ref
        out.append(dict(theta_deg=th,h_asl_m=h,branch=r['branch'],candidate_tau=value,reference_tau=ref,
                 independent_tau_ratio=ratio,independent_tau_fail=not .99<=ratio<=1.01,
                 official_tau_ratio=r['tau_ratio'],official_tau_fail=r['official_tau_fail']))
    write('M4b2s_tau_scores.csv',out)
    for branch in ('grazing','direct'):
        a=[x for x in out if x['branch']==branch];worst=max(a,key=lambda x:abs(x['independent_tau_ratio']-1))
        print(branch,'failures',sum(x['independent_tau_fail'] for x in a),'worst',worst,flush=True)

if __name__=='__main__':main()

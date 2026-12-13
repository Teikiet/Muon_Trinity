"""Rescore split lookups only where MP RK was validated against quadrature."""
import csv
import sys
from pathlib import Path
import numpy as np
ROOT=Path(__file__).resolve().parent.parent
sys.path.insert(0,str(ROOT))
from scripts.gen_control import heights
from scripts.m4b2k_checks import comparison,write
from tbr.atmosphere import Extinction
from tbr.backward_table import BackwardTable
from tbr.grazing_split import GrazingSplit
from tbr.model import make_model
from tbr.paths import ABS_FILE


def main():
    hs=heights();ex=Extinction.from_file(ABS_FILE);t=BackwardTable(make_model('production',ex,400.),ex,n_p=4,heights=hs);t.n_p=2000;t._build_nodes()
    with np.load(ROOT/'results/M4b2q_production_2000.npz') as z:t.direct=z['direct'];t.grazing=z['grazing']
    split=GrazingSplit(t)
    with (ROOT/'results/M4b2s_sweep.csv').open() as f:sweep=list(csv.DictReader(f))
    with (ROOT/'results/M4b2s_mp_rk.csv').open() as f:rk={(float(r['theta_deg']),float(r['h_asl_m'])):r for r in csv.DictReader(f)}
    rows=[]
    for r in sweep:
        if not r['position_m']:continue
        theta=float(r['theta_deg']);h=float(r['h_asl_m']);mpref=rk.get((theta,h))
        if mpref is None or str(mpref['validated'])!='True':
            rows.append(dict(theta_deg=theta,h_asl_m=h,branch=r['branch'],status='blocked',position_m='',raw_time_ns='',tau_ratio='',direction_urad='',
              position_fail='',time_fail='',tau_fail='',direction_fail='',original_official_position_m=r['position_m'],original_official_time_ns=r['raw_time_ns']))
            continue
        c=np.array([float(mpref['mp_x_m']),0.,float(mpref['mp_z_m']),float(mpref['mp_ux']),0.,float(mpref['mp_uz']),float(mpref['mp_Lopt_m']),float(mpref['mp_tau'])])
        score=comparison(split.lookup(theta,h),c)
        rows.append(dict(theta_deg=theta,h_asl_m=h,branch=r['branch'],status='validated',position_m=score['position_m'],raw_time_ns=score['raw_time_ns'],
             tau_ratio=score['tau_ratio'],direction_urad=score['direction_urad'],position_fail=score['position_m']>.01,
             time_fail=score['raw_time_ns']>=.1,tau_fail=not .99<=score['tau_ratio']<=1.01,direction_fail=score['direction_urad']>=1.,
             original_official_position_m=r['position_m'],original_official_time_ns=r['raw_time_ns']))
    write('M4b2s_corrected_rk_scores.csv',rows)
    summary=[]
    for branch in ('direct','grazing'):
        sub=[r for r in rows if r['branch']==branch and r['status']=='validated']
        if not sub:continue
        for metric,fail in [('position_m','position_fail'),('raw_time_ns','time_fail'),('direction_urad','direction_fail'),('tau_ratio','tau_fail')]:
            worst=max(sub,key=lambda r:abs(float(r[metric])-1) if metric=='tau_ratio' else float(r[metric]))
            summary.append(dict(branch=branch,metric=metric,cells=len(sub),failures=sum(r[fail] is True for r in sub),
                worst_value=worst[metric],theta_deg=worst['theta_deg'],h_asl_m=worst['h_asl_m']))
    if summary:write('M4b2s_corrected_rk_summary.csv',summary)
    for branch in ('direct','grazing'):
        v=[r for r in rows if r['branch']==branch];good=[r for r in v if r['status']=='validated']
        print(branch,'validated',len(good),'blocked',len(v)-len(good),
              'fails',[(k,sum(r[k] is True for r in good)) for k in ('position_fail','time_fail','tau_fail','direction_fail')],flush=True)

if __name__=='__main__':main()

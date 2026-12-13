"""Bounded production-resolution decision using the unmodified builder and lookup."""
import csv
import time
import sys
from pathlib import Path
import numpy as np
ROOT=Path(__file__).resolve().parent.parent
sys.path.insert(0,str(ROOT))
from scripts.gen_control import heights
from scripts.m4b2k_checks import comparison,write
from tbr.atmosphere import Extinction
from tbr.backward_table import BackwardTable
from tbr.model import make_model
from tbr.paths import ABS_FILE

CACHE=Path('/tmp/m4b2k')


def passes(row):
    if row['wrong_refusal'] or row['false_accept']:
        return False, 'reachability', '0 mismatches'
    if not row['control_valid']:
        return True, '', ''
    for key,ok,limit in (('position_m',row['position_m']<=.01,'<= 0.01 m'),
                         ('raw_time_ns',row['raw_time_ns']<.1,'< 0.1 ns'),
                         ('tau_ratio',.99<=row['tau_ratio']<=1.01,'0.99 to 1.01'),
                         ('direction_urad',row['direction_urad']<1.,'< 1 µrad')):
        if not ok:return False,key,limit
    return True,'',''


def main():
    with np.load(CACHE/'production.npz',allow_pickle=False) as z:
        N=int(z['grazing'].shape[0])
        assert N==int(z['direct'].shape[0])
    print('2m source nodes per piece',N,flush=True)
    with (ROOT/'results/M4b2k_production.csv').open(newline='') as f:baseline=list(csv.DictReader(f))
    oldfails=[]
    for r in baseline:
        failed=(r['wrong_refusal']=='True' or r['false_accept']=='True' or
                (r['control_valid']=='True' and (float(r['position_m'])>.01 or
                 float(r['raw_time_ns'])>=.1 or not .99<=float(r['tau_ratio'])<=1.01 or
                 float(r['direction_urad'])>=1.)))
        if failed:oldfails.append((float(r['theta_deg']),float(r['h_asl_m'])))
    print('baseline failure union',len(oldfails),flush=True)
    controls={}
    for r in baseline:
        theta=float(r['theta_deg'])
        if theta not in controls:
            with np.load(CACHE/f'production_controls/{theta:.9f}.npz',allow_pickle=False) as z:
                controls[theta]=z['data']
    hs=heights();ex=Extinction.from_file(ABS_FILE);model=make_model('production',ex,400.)
    first=(91.125,119900.);prior=[first]+[v for v in oldfails if v!=first]
    allcases=[(float(r['theta_deg']),float(r['h_asl_m'])) for r in baseline]
    summaries=[]
    for n in (2*N,4*N):
        print('building candidate',n,flush=True)
        start=time.time();t=BackwardTable(model,ex,n_p=n,heights=hs);wall=time.time()-start
        print('built',n,'seconds',wall,'MB',t.memory_bytes/1e6,flush=True)
        rows=[];seen=set();failure=None
        for theta,h in prior+allcases:
            if (theta,h) in seen:continue
            seen.add((theta,h));ref=controls[theta][hs.index(h)]
            row=dict(nodes_per_piece=n,theta_deg=theta,h_asl_m=h,**comparison(t.lookup(theta,h),ref))
            ok,metric,limit=passes(row);row.update(passes=ok,failed_metric=metric,limit=limit)
            rows.append(row)
            if not ok:
                failure=row;break
        write(f'M4b2n_cells_{n}.csv',rows)
        summaries.append(dict(baseline_nodes_per_piece=N,candidate_nodes_per_piece=n,
                              build_s=wall,memory_mb=t.memory_bytes/1e6,scored_cells=len(rows),
                              original_failure_union=len(oldfails),verdict='fail' if failure else 'pass',
                              failed_theta_deg=failure['theta_deg'] if failure else '',
                              failed_height_m=failure['h_asl_m'] if failure else '',
                              failed_metric=failure['failed_metric'] if failure else '',
                              failed_value=failure.get(failure['failed_metric'],'') if failure else '',
                              limit=failure['limit'] if failure else '',
                              frozen_arrays_changed=False))
        write('M4b2n_summary.csv',summaries)
        print('candidate result',summaries[-1],flush=True)
        if not failure:
            print('PASS: candidate cleared full original production comparison',flush=True);break
        if n==4*N: print('STOP: 4N fails',flush=True)

if __name__=='__main__':main()

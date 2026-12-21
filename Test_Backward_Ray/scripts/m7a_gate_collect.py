#!/usr/bin/env python3
"""Check gate-A shards for exact row coverage and write separate record CSVs."""
import argparse,csv,json
from pathlib import Path
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
p=argparse.ArgumentParser(description=__doc__);p.add_argument('--work-dir',type=Path,required=True);a=p.parse_args()
if (a.work_dir/'STOP').exists():
    print('GATE A FAILED:',(a.work_dir/'STOP').read_text());raise SystemExit(1)
summaries=[]
for name,filename in [('canonical','random_photons_numba_with_returns.npz'),('exact','random_photons_exact.npz')]:
    with np.load(ROOT/filename) as r:
        hp=r['end_h_km'];x=r['end_x_meridian_km'];expected=set(np.flatnonzero((hp>=1.6)&(hp<=119.9)&(x>=1)&(x<=2000)).tolist())
    rows=[]
    for binid in range(1,101):
        path=a.work_dir/f'{name}_bin_{binid:03}.csv'
        if not path.exists():raise SystemExit(f'NOT RUN: missing {path}')
        with path.open() as f:rows.extend(csv.DictReader(f))
    ids=[int(r['record_row']) for r in rows]
    if len(ids)!=len(set(ids)) or set(ids)!=expected:raise SystemExit(f'NOT COMPLETE: {name}: rows={len(ids)} unique={len(set(ids))} expected={len(expected)}')
    rows.sort(key=lambda r:int(r['record_row']))
    out=ROOT/'results'/f'M7a_gate_{name}_20261220.csv'
    with out.open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
    count={s:sum(r['outcome']==s for r in rows) for s in ('pass','fail','refused','ref-fail')}
    if sum(count.values())!=len(rows):raise SystemExit('unknown outcome')
    answered=[abs(float(r['optical_error_m'])) for r in rows if r['outcome'] in ('pass','fail')]
    reasons={}
    for r in rows:
        if r['outcome']=='refused':reasons[r['c8_status']]=reasons.get(r['c8_status'],0)+1
    summaries.append(dict(record=filename,rows=len(rows),**count,worst_error_m=max(answered,default=float('nan')),refusal_reasons=json.dumps(reasons,sort_keys=True),gate='pass' if count['fail']==0 else 'fail'))
with (ROOT/'results/M7a_gate_summary_20261220.csv').open('w',newline='') as f:
    w=csv.DictWriter(f,fieldnames=list(summaries[0]));w.writeheader();w.writerows(summaries)
for summary in summaries:print(summary)

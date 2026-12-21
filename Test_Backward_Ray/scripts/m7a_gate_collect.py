#!/usr/bin/env python3
"""Check gate-A shards for exact row coverage and write separate reports."""
import argparse,csv,json
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
ROOT=Path(__file__).resolve().parents[1]
p=argparse.ArgumentParser(description=__doc__);p.add_argument('--work-dir',type=Path,required=True);a=p.parse_args()
if (a.work_dir/'STOP').exists():
    failed=json.loads((a.work_dir/'STOP').read_text())
    with (ROOT/'results/M7a_gate_failure_20261220.csv').open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(failed));w.writeheader();w.writerow(failed)
    print('GATE A FAILED:',failed);raise SystemExit(1)
summaries=[]; plotted=[]
for name,filename in [('canonical','random_photons_numba_with_returns.npz'),('exact','random_photons_exact.npz')]:
    with np.load(ROOT/filename) as r:
        hp=r['end_h_km'];x=r['end_x_meridian_km'];expected=set(np.flatnonzero((hp>=1.6)&(hp<=119.9)&(x>=1)&(x<=2000)).tolist())
        keys=['obs_h_km','end_h_km','zenith_deg','azimuth_deg','path_length_km']+[f'{part}_{axis}{suffix}' for part in ('start','end') for suffix in ('_km',) for axis in 'xyz']+[f'{part}_dir_{axis}' for part in ('start','end') for axis in 'xyz']
        geometry={k:np.array(r[k]) for k in keys}
    rows=[]
    for binid in range(1,101):
        path=a.work_dir/f'{name}_bin_{binid:03}.csv'
        if not path.exists():raise SystemExit(f'NOT RUN: missing {path}')
        with path.open() as f:rows.extend(csv.DictReader(f))
    ids=[int(r['record_row']) for r in rows]
    if len(ids)!=len(set(ids)) or set(ids)!=expected:raise SystemExit(f'NOT COMPLETE: {name}: rows={len(ids)} unique={len(set(ids))} expected={len(expected)}')
    rows.sort(key=lambda r:int(r['record_row']))
    for row in rows:
        i=int(row['record_row'])
        for key,array in geometry.items():row[key]=float(array[i])
    out=ROOT/'results'/f'M7a_gate_{name}_20261220.csv'
    with out.open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
    count={s:sum(r['outcome']==s for r in rows) for s in ('pass','fail','refused','ref-fail')}
    if sum(count.values())!=len(rows):raise SystemExit('unknown outcome')
    answered=[r for r in rows if r['outcome'] in ('pass','fail')]
    errors=np.array([abs(float(r['optical_error_m'])) for r in answered])
    worst=sorted(answered,key=lambda r:abs(float(r['optical_error_m'])),reverse=True)[:20]
    if worst:
        with (ROOT/'results'/f'M7a_gate_worst_{name}_20261220.csv').open('w',newline='') as f:
            w=csv.DictWriter(f,fieldnames=list(worst[0]));w.writeheader();w.writerows(worst)
    reasons={}
    for r in rows:
        if r['outcome']=='refused':reasons[r['c8_status']]=reasons.get(r['c8_status'],0)+1
    summaries.append(dict(record=filename,rows=len(rows),**count,worst_error_m=float(errors.max()) if errors.size else float('nan'),p999_error_m=float(np.percentile(errors,99.9)) if errors.size else float('nan'),p99_error_m=float(np.percentile(errors,99)) if errors.size else float('nan'),refusal_reasons=json.dumps(reasons,sort_keys=True),gate='pass' if count['fail']==0 else 'fail'))
    plotted.append((name,np.array([r['path_length_km'] for r in answered]),np.array([r['zenith_deg'] for r in answered]),errors))
with (ROOT/'results/M7a_gate_summary_20261220.csv').open('w',newline='') as f:
    w=csv.DictWriter(f,fieldnames=list(summaries[0]));w.writeheader();w.writerows(summaries)
fig,axes=plt.subplots(2,2,figsize=(10,7),constrained_layout=True)
for row,(name,distance,zenith,errors) in enumerate(plotted):
    for ax,x,label in ((axes[row,0],distance,'Path length [km]'),(axes[row,1],zenith,'Sight zenith [deg]')):
        ax.scatter(x,np.maximum(errors,1e-12),s=1,alpha=.25);ax.set_yscale('log');ax.axhline(.03,color='red');ax.set_xlabel(label);ax.set_ylabel('|optical-path error| [m]');ax.set_title(name)
fig.savefig(ROOT/'results/M7a_gate_error_20261220.png',dpi=150)
for summary in summaries:print(summary)

#!/usr/bin/env python3
"""Collect >90-degree exploratory DOPRI5 reference shards after completion."""
import argparse,collections,csv
from pathlib import Path
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
p=argparse.ArgumentParser(description=__doc__);p.add_argument('--work-dir',type=Path,required=True);a=p.parse_args()
summary=[]
for name in ('canonical','exact'):
    with (ROOT/'results'/f'M7a_gt90_{name}_20261223.csv').open() as f:lookup={int(r['record_row']):r for r in csv.DictReader(f)}
    rows=[]
    for i in range(1,101):
        pth=a.work_dir/f'{name}_bin_{i:03}.csv'
        if not pth.exists():raise SystemExit(f'NOT COMPLETE: missing {pth}')
        with pth.open() as f:rows.extend(csv.DictReader(f))
    ids=[int(r['record_row']) for r in rows]
    if len(ids)!=len(set(ids)) or set(ids)!=set(lookup):raise SystemExit(f'NOT COMPLETE: {name} got {len(ids)} rows, expected {len(lookup)}')
    rows.sort(key=lambda r:int(r['record_row']))
    for row in rows:
        source=lookup[int(row['record_row'])]
        for key in ('zenith_deg','source_height_km','observer_height_km','path_km','geometry','plane_status'):
            row[key]=source[key]
    with (ROOT/'results'/f'M7a_gt90_dopri5_{name}_20261223.csv').open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
    for geom in ('all','source-above-observer','source-below-observer'):
        subset=[row for row in rows if geom=='all' or row['geometry']==geom]
        count=collections.Counter(row['outcome'] for row in subset)
        reasons=collections.Counter(row['c8_status'] for row in subset if row['outcome']=='refused')
        errors=np.array([abs(float(row['optical_error_m'])) for row in subset if row['outcome'] in ('pass','fail')])
        summary.append(dict(record=name,geometry=geom,rows=len(subset),passed=count['pass'],failed=count['fail'],refused=count['refused'],reference_failed=count['ref-fail'],refusal_reasons=';'.join(f'{k}:{v}' for k,v in sorted(reasons.items())),worst_optical_error_m=float(errors.max()) if errors.size else ''))
with (ROOT/'results/M7a_gt90_dopri5_summary_20261223.csv').open('w',newline='') as f:
    w=csv.DictWriter(f,fieldnames=list(summary[0]));w.writeheader();w.writerows(summary)
for row in summary:print(row)

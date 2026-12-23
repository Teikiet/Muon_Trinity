#!/usr/bin/env python3
"""Summarize completed rows before the gate-A stop; not a full-record result."""
import argparse, collections, csv
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1]
p=argparse.ArgumentParser(description=__doc__)
p.add_argument('--work-dir',type=Path,required=True)
p.add_argument('--output',type=Path,default=ROOT/'results/M7a_gate_partial_20261223.csv')
a=p.parse_args()
fields=['record','bin_files','processed','pass','fail','refused','ref_fail','refusal_reasons','worst_abs_optical_m']
with a.output.open('w',newline='') as f:
    w=csv.DictWriter(f,fieldnames=fields);w.writeheader()
    for record in ('canonical','exact'):
        paths=sorted(a.work_dir.glob(f'{record}_bin_*.csv'));rows=[]
        for path in paths:
            with path.open() as source:rows.extend(csv.DictReader(source))
        outcomes=collections.Counter(row['outcome'] for row in rows)
        reasons=collections.Counter(row['c8_status'] for row in rows if row['outcome']=='refused')
        answered=[abs(float(row['optical_error_m'])) for row in rows if row['outcome'] in ('pass','fail')]
        row=dict(record=record,bin_files=len(paths),processed=len(rows),**{key:outcomes[key] for key in ('pass','fail','refused')},ref_fail=outcomes['ref-fail'],refusal_reasons=';'.join(f'{key}:{value}' for key,value in sorted(reasons.items())),worst_abs_optical_m=max(answered) if answered else '')
        w.writerow(row);print(row)

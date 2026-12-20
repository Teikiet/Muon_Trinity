#!/usr/bin/env python3
"""Exercise both C8 profile connections on the same recorded launch vectors.

This is a connectivity check: the record has varying observation heights, while
one C8 table has one fixed observation sphere. It is not an accuracy comparison.
"""
import argparse
import subprocess
import sys
from pathlib import Path
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
p = argparse.ArgumentParser(description=__doc__)
p.add_argument('--driver', required=True, type=Path)
p.add_argument('--work', required=True, type=Path)
p.add_argument('--count', type=int, default=100)
a = p.parse_args()
a.work.mkdir(parents=True, exist_ok=True)
r = np.load(ROOT / 'random_photons_numba_with_returns.npz')
idx = np.linspace(0, len(r['end_x_km']) - 1, a.count, dtype=int)
xyz = np.column_stack([r[f'end_{axis}_km'][idx] * 1000 for axis in 'xyz'])
direction = -np.column_stack([r[f'end_dir_{axis}'][idx] for axis in 'xyz'])
queries = np.column_stack([xyz, direction, np.ones((len(idx), 2))])
query_path = a.work / 'queries.txt'
np.savetxt(query_path, queries, fmt='%.17g')
for model in ('primary', 'production'):
    profile = a.work / f'{model}.txt'
    subprocess.run([sys.executable, str(ROOT / 'scripts/m7a_export_profile.py'), model, str(profile)], check=True)
    with query_path.open('rb') as inputs, (ROOT / 'results' / f'M7a_{model}_smoke_20261220.csv').open('wb') as out:
        subprocess.run([str(a.driver), str(profile), '3000'], stdin=inputs, stdout=out, check=True)
    print(f'{model}: wrote {len(idx)} query results', flush=True)

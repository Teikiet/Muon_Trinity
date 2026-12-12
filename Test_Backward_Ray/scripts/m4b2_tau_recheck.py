"""Recheck stored table tau values against the regenerated tight controls."""
import csv
import sys
from pathlib import Path
import numpy as np
ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))
from scripts.m4_table import load_control
from scripts.m4b2_tight_broad import CACHE

ctrl, _ = load_control('primary', 'TIGHT')
lookup = {}
for path in sorted(CACHE.glob('theta_*.npz')):
    with np.load(path, allow_pickle=False) as z:
        for theta, h, tau in zip(z['theta'], z['h'], z['tau']):
            lookup[(round(float(theta), 7), float(h))] = float(tau)
for theta, phi, h, tau, status in zip(ctrl['theta'], ctrl['phi'], ctrl['h'],
                                       ctrl['tau'], ctrl['status']):
    if phi == 0 and status == 'valid':
        lookup[(round(float(theta), 7), float(h))] = float(tau)
results = []
for n in (250, 500, 1000, 2000, 4000, 8000):
    prefix = 'M4b2_' if n < 1000 else 'M4b2_cont_'
    path = ROOT / f'results/{prefix}cells_{n}.csv'
    if not path.exists():
        continue
    with path.open() as stream:
        cells = list(csv.DictReader(stream))
    ratios = [float(r['tau']) / lookup[(round(float(r['theta_deg']), 7), float(r['h_asl_m']))]
              for r in cells if r['tau']]
    results.append(dict(nodes_per_piece=n, tau_min=min(ratios), tau_max=max(ratios),
                        valid_cells=len(ratios)))
out = ROOT / 'results/M4b2_cont_tau_by_count.csv'
with out.open('w', newline='') as stream:
    writer = csv.DictWriter(stream, results[0].keys(), lineterminator='\n')
    writer.writeheader()
    writer.writerows(results)
with out.open() as stream:
    assert len(list(csv.DictReader(stream))) == len(results)
print(out.read_text())

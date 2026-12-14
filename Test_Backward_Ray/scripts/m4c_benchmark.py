"""Reproducible M4c lookup benchmark on retained production arrays."""
import csv
import statistics
import sys
import time
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))
from scripts.gen_control import heights
from scripts.m4b2k_checks import write
from tbr.atmosphere import Extinction
from tbr.backward_table import BackwardTable
from tbr.grazing_split import GrazingSplit
from tbr.model import make_model
from tbr.paths import ABS_FILE


def percentile(values, q):
    return float(np.percentile(np.asarray(values, dtype=float), q, method='linear'))


def main():
    hs = heights(); ex = Extinction.from_file(ABS_FILE)
    table = BackwardTable(make_model('production', ex, 400.), ex, n_p=4, heights=hs)
    table.n_p = 2000; table._build_nodes()
    with np.load(ROOT / 'results/M4b2q_production_2000.npz') as data:
        table.direct, table.grazing = data['direct'], data['grazing']
    with (ROOT / 'results/M4b2s_sweep.csv').open() as f:
        grazing = [(float(r['theta_deg']), float(r['h_asl_m'])) for r in csv.DictReader(f)
                   if r['branch'] == 'grazing']
    zeniths = sorted({theta for theta, _ in grazing})
    rows = []
    # Five cold samples/zenith: clear only the dip cache, preserving identical table inputs.
    for kind in ('original_cold', 'split_cold'):
        values = []
        for theta in zeniths:
            h = next(h for th, h in grazing if th == theta)
            split = GrazingSplit(table)
            for _ in range(5):
                if kind == 'split_cold': split._segment.cache_clear()
                start = time.perf_counter_ns()
                (split.lookup(theta, h) if kind == 'split_cold' else table.lookup(theta, h))
                values.append((time.perf_counter_ns() - start) / 1000.)
        rows.append(dict(case=kind, samples=len(values), median_us=statistics.median(values),
            p95_us=percentile(values, 95), calls_per_s=1e6 / statistics.median(values)))
    # Cached dip: all heights in each zenith group, repeated five times.
    for kind in ('original_reused', 'split_reused'):
        values = []
        for theta in zeniths:
            split = GrazingSplit(table); split.lookup(theta, 3500.)
            for _, h in [(th, h) for th, h in grazing if th == theta]:
                for _ in range(5):
                    start = time.perf_counter_ns()
                    (split.lookup(theta, h) if kind == 'split_reused' else table.lookup(theta, h))
                    values.append((time.perf_counter_ns() - start) / 1000.)
        rows.append(dict(case=kind, samples=len(values), median_us=statistics.median(values),
            p95_us=percentile(values, 95), calls_per_s=1e6 / statistics.median(values)))
    write('M4c_benchmark.csv', rows)
    for row in rows: print(row)


if __name__ == '__main__':
    main()

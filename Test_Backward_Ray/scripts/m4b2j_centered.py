"""Early-exit experiment: centered Lagrange stencil in the actual lookup."""
import csv
import math
import sys
from pathlib import Path
from unittest.mock import patch

import numpy as np

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))
from scripts.m4b2_downward import HEIGHTS
from scripts.m4b2d_order import classify_order
from scripts.m4b2i_decision import read, score_lookup, write
from tbr.atmosphere import Extinction
from tbr.backward_table import DownwardTable
from tbr.model import make_model
from tbr.paths import ABS_FILE

CASES = ((2500., 90.98997493734336), (2900., 90.41353383458646))


def indices(xs, x, centered):
    left = np.searchsorted(xs, x) - 1
    start = int(np.clip(left - int(centered), 0, len(xs) - 4))
    return tuple(range(start, start + 4))


def centered_lagrange4(xs, ys, x):
    nodes = indices(xs, x, True)
    total = 0.0
    for k in nodes:
        weight = 1.0
        for m in nodes:
            if m != k:
                weight *= (x - xs[m]) / (xs[k] - xs[m])
        total += weight * ys[k]
    return float(total)


def main():
    refs = {(float(r['h_asl_m']), float(r['theta_deg'])): r
            for r in read('M4b2i_reference_angles.csv')}
    floors = {float(r['h_asl_m']): float(r['floor_m']) for r in read('M4b2i_floors.csv')}
    ex = Extinction.from_file(ABS_FILE)
    model = make_model('primary', ex, 400.)
    tables = {}
    for n in (500, 1000, 2000):
        with np.load(f'/tmp/tbr_m4b2e/downward_{n}.npz', allow_pickle=False) as z:
            table = DownwardTable(model, ex, n_p=4, heights=HEIGHTS)
            table.n_p = n
            table.values, table.xi_nodes, table.cos_critical = z['values'], z['xi_nodes'], z['cos_critical']
            tables[n] = table
    comparison = []
    for h, theta in CASES:
        j = int(np.flatnonzero(HEIGHTS == h)[0])
        for n, table in tables.items():
            x = math.sqrt(table.cos_critical[j] - math.cos(math.radians(theta)))
            old = indices(table.xi_nodes[j], x, False)
            new = indices(table.xi_nodes[j], x, True)
            comparison.append(dict(h_asl_m=h, theta_deg=theta, nodes=n, xi=x,
                                   current_indices=' '.join(map(str, old)),
                                   centered_indices=' '.join(map(str, new)), same=old == new))
    write('M4b2j_stencils.csv', comparison)
    if any(all(r['same'] for r in comparison if r['h_asl_m'] == h) for h, _ in CASES):
        print('STOP: existing lookup already uses centered stencil for a failing ray')
        return
    rows, orders = [], []
    for h, theta in CASES:
        ref = refs[h, theta]
        reference = dict(E=np.array([float(ref['x_m']), 0., float(ref['z_m'])]),
                         Lopt=float(ref['Lopt_m']), tau=float(ref['tau']))
        prev = None
        for n, table in tables.items():
            with patch('tbr.backward_table.lagrange4', centered_lagrange4):
                result = table.lookup(theta, h)
            if not result['valid']:
                raise RuntimeError('wrong refusal')
            error, time, tau = score_lookup(result, reference)
            rows.append(dict(h_asl_m=h, theta_deg=theta, nodes=n, floor_m=floors[h],
                             position_error_m=error, raw_time_error_ns=time, tau_ratio=tau,
                             position_pass=error <= .01, time_pass=time < .1,
                             tau_pass=.99 <= tau <= 1.01, valid=result['valid']))
            write('M4b2j_cells.csv', rows)
            if error > .01 or time >= .1 or not .99 <= tau <= 1.01:
                print('STOP: absolute gate failure', rows[-1]); return
            if prev is not None:
                status, order = classify_order(prev['position_error_m'], error, floors[h])
                orders.append(dict(h_asl_m=h, theta_deg=theta, from_nodes=prev['nodes'], to_nodes=n,
                                   previous_error_m=prev['position_error_m'], error_m=error,
                                   floor_m=floors[h], classification=status, order=order))
                write('M4b2j_orders.csv', orders)
                print(orders[-1], flush=True)
                if status == 'fail':
                    print('STOP: eligible order below three', flush=True); return
            prev = rows[-1]
    print('Two rays do not settle the gate; full control scoring is required.')


if __name__ == '__main__':
    main()

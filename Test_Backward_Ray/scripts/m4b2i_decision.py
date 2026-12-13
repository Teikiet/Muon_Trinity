"""Score two existing-table lookup cells against the independent MP RK control."""
import csv
import math
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))
from scripts.m4b2_downward import HEIGHTS
from scripts.m4b2d_order import classify_order
from tbr.atmosphere import Extinction
from tbr.backward_table import DownwardTable
from tbr.exact_tracer import C_LIGHT
from tbr.model import make_model
from tbr.paths import ABS_FILE


def score_lookup(result, reference):
    """Use the existing gate's float64 vector, raw time, and tau calculations."""
    position = np.linalg.norm(result['E'] - reference['E'])
    time = abs(result['Lopt'] - reference['Lopt']) / C_LIGHT * 1e9
    tau = result['tau'] / reference['tau']
    return position, time, tau


def nodal_product(x, nodes):
    if len(nodes) != 4:
        raise ValueError('four saved Lagrange nodes required')
    return abs(math.prod(x - node for node in nodes))


def read(name):
    with (ROOT / 'results' / name).open(newline='') as f:
        return list(csv.DictReader(f))


def write(name, rows):
    path = ROOT / 'results' / name
    with path.open('w', newline='') as f:
        writer = csv.DictWriter(f, fieldnames=rows[0].keys(), lineterminator='\n')
        writer.writeheader()
        writer.writerows(rows)
    assert len(read(name)) == len(rows)


def main():
    references = {(float(r['h_asl_m']), float(r['theta_deg'])): r
                  for r in read('M4b2i_reference_angles.csv')}
    floors = {float(r['h_asl_m']): float(r['floor_m']) for r in read('M4b2i_floors.csv')}
    saved = read('M4b2h_interpolation_nodes.csv')
    cases = [(2500., 90.98997493734336), (2900., 90.41353383458646)]
    extinction = Extinction.from_file(ABS_FILE)
    model = make_model('primary', extinction, 400.)
    rows = []
    for n in (500, 1000, 2000):
        with np.load(f'/tmp/tbr_m4b2e/downward_{n}.npz', allow_pickle=False) as cache:
            table = DownwardTable(model, extinction, n_p=4, heights=HEIGHTS)
            table.n_p = n
            table.values = cache['values']
            table.xi_nodes = cache['xi_nodes']
            table.cos_critical = cache['cos_critical']
        for h, theta in cases:
            ref = references[h, theta]
            reference = dict(E=np.array([float(ref['x_m']), 0., float(ref['z_m'])]),
                             Lopt=float(ref['Lopt_m']), tau=float(ref['tau']))
            lookup = table.lookup(theta, h)
            if not lookup['valid']:
                raise RuntimeError(f'wrong refusal: {h}, {theta}, {n}')
            error, time, tau = score_lookup(lookup, reference)
            j = int(np.flatnonzero(HEIGHTS == h)[0])
            xi = math.sqrt(max(0., table.cos_critical[j] - math.cos(math.radians(theta))))
            stencil = [float(r['xi']) for r in saved if float(r['h_asl_m']) == h
                       and float(r['theta_deg']) == theta and r['case'] == 'worst'
                       and int(r['nodes_per_height']) == n]
            rows.append(dict(h_asl_m=h, theta_deg=theta, nodes_per_height=n, xi=xi,
                             floor_m=floors[h], position_error_m=error, raw_time_error_ns=time,
                             tau_ratio=tau, position_pass=error <= .01, time_pass=time < .1,
                             tau_pass=.99 <= tau <= 1.01, control_valid=True,
                             table_valid=lookup['valid'], lagrange_error_factor=nodal_product(xi, stencil)))
    write('M4b2i_decision_cells.csv', rows)
    orders = []
    for h, theta in cases:
        cells = {r['nodes_per_height']: r for r in rows if r['h_asl_m'] == h}
        for a, b in ((500, 1000), (1000, 2000)):
            first, second = cells[a], cells[b]
            status, order = classify_order(first['position_error_m'], second['position_error_m'], floors[h])
            ratio = first['position_error_m'] / second['position_error_m']
            predicted = first['lagrange_error_factor'] / second['lagrange_error_factor']
            orders.append(dict(h_asl_m=h, theta_deg=theta, from_nodes=a, to_nodes=b,
                               error_from_m=first['position_error_m'], error_to_m=second['position_error_m'],
                               floor_m=floors[h], classification=status, order=order,
                               observed_error_ratio=ratio, predicted_factor_ratio=predicted,
                               predicted_factor_order=math.log2(predicted)))
    write('M4b2i_decision_orders.csv', orders)
    for r in orders:
        print(r, flush=True)
    if not any(r['classification'] == 'fail' for r in orders):
        raise RuntimeError('two cells do not settle the decision; full control scoring remains necessary')


if __name__ == '__main__':
    main()

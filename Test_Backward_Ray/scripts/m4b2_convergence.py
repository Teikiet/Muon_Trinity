"""Split-grid primary-model convergence; stop when the reviewer rule requires."""
import csv
import math
import sys
from pathlib import Path
import numpy as np
ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))
from scripts.m4_table import cells_for, load_control, per_theta
from scripts.gen_control import heights, theta_nodes
from scripts.m4b2_tight_broad import CACHE
from tbr.atmosphere import Extinction
from tbr.backward_table import BackwardTable
from tbr.model import make_model
from tbr.paths import ABS_FILE


def write_rows(path, rows):
    fields = list(dict.fromkeys(k for row in rows for k in row))
    with path.open('w', newline='') as stream:
        writer = csv.DictWriter(stream, fields, lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    with path.open() as stream:
        checked = list(csv.DictReader(stream))
    if len(checked) != len(rows):
        raise RuntimeError(f"incomplete CSV write: {path}")


def join_distance(theta, n, cos_limit):
    """Number of actual Chebyshev node intervals from the 90-degree endpoint."""
    edge = (1.0 - np.cos(np.pi * np.arange(n) / (n - 1))) / 2.0
    if theta <= 90.0:
        nodes, x, reverse = edge, math.cos(math.radians(theta)), False
    else:
        nodes = math.sqrt(-cos_limit) * edge
        x = math.sqrt(max(0.0, math.cos(math.radians(theta)) - cos_limit))
        reverse = True
    i = int(np.clip(np.searchsorted(nodes, x) - 1, 0, n - 2))
    index = i + (x - nodes[i]) / (nodes[i + 1] - nodes[i])
    return (n - 1 - index) if reverse else index


def main():
    files = sorted(CACHE.glob("theta_*.npz"))
    expected = sum(theta < 85.0 for theta in theta_nodes())
    if len(files) != expected:
        raise SystemExit(f"tight broad control incomplete: {len(files)}/{expected}")
    tight, _ = load_control('primary', 'TIGHT')
    broad = {k: [] for k in tight}
    for path in files:
        with np.load(path, allow_pickle=False) as row:
            for k in broad:
                broad[k].append(row[k])
    controls = {k: np.concatenate((*broad[k], tight[k][tight['theta'] >= 85.0]))
                for k in broad}
    thetas = sorted({round(float(t), 9) for t in controls['theta']})
    ex = Extinction.from_file(ABS_FILE)
    model = make_model('primary', ex, 400.)
    summaries, height_rows = [], []
    previous = 0.02866866773931645  # 500-node grazing worst, same tight control
    with (ROOT / 'results/M4b2_worst_by_height.csv').open() as stream:
        old_height_rows = list(csv.DictReader(stream))
    q_observer = model.N_and_derivs(2944.)[0] + 1.0
    q_ground = model.N_and_derivs(0.)[0] + 1.0
    cos_limit = -math.sqrt(1.0 - ((q_ground * 6371000.) /
                                  (q_observer * (6371000. + 2944.)))**2)
    for row in old_height_rows:
        n = int(row['nodes_per_piece'])
        row['node_spacings_from_90'] = join_distance(float(row['worst_theta_deg']), n, cos_limit)
        height_rows.append(row)
    for n in (1000, 2000, 4000, 8000):
        table = BackwardTable(model, ex, n_p=n, heights=heights())
        rows = cells_for(table, controls, thetas)
        for row in rows:
            row['nodes_per_piece'] = n
        write_rows(ROOT / f'results/M4b2_cont_cells_{n}.csv', rows)
        write_rows(ROOT / f'results/M4b2_cont_85_92_{n}.csv',
                   [r for r in rows if 85.0 <= r['theta_deg'] <= 92.0])
        write_rows(ROOT / f'results/M4b2_cont_band_{n}.csv',
                   [r for r in rows if 91.4 <= r['theta_deg'] <= 91.62])
        for h in heights():
            candidates = [r for r in rows if r['h_asl_m'] == h and 'd_rho_m' in r]
            worst = max(candidates, key=lambda r: r['d_rho_m'])
            height_rows.append(dict(nodes_per_piece=n, h_asl_m=h,
                                    worst_theta_deg=worst['theta_deg'],
                                    position_m=worst['d_rho_m'], time_ns=worst['dt_ns'],
                                    node_spacings_from_90=join_distance(worst['theta_deg'], n, table.cos_limit)))
        write_rows(ROOT / 'results/M4b2_cont_worst_by_height.csv', height_rows)
        valid = [r for r in rows if 'd_rho_m' in r]
        worst = max(valid, key=lambda r: r['d_rho_m'])
        pos = worst['d_rho_m']
        order = math.log2(previous / pos) if previous else None
        band = [r for r in valid if r['theta_deg'] >= 85.]
        refs = sum(r['refused'] for r in rows)
        false = sum(r['false_accept'] for r in rows)
        ratio_low = min(r['tau_ratio_min'] for r in valid)
        ratio_high = max(r['tau_ratio_max'] for r in valid)
        summary = dict(nodes_per_piece=n, total_entries=2*n*len(heights()),
                       build_s=table.build_time_s, memory_mb=table.memory_bytes/1e6,
                       position_m=pos, worst_theta=worst['theta_deg'],
                       worst_height=worst['h_asl_m'],
                       time_ns=max(r['dt_ns'] for r in valid),
                       position_85_92_m=max(r['d_rho_m'] for r in band),
                       time_85_92_ns=max(r['dt_ns'] for r in band),
                       tau_min=ratio_low, tau_max=ratio_high, order=order,
                       refusals=refs, false_accepts=false,
                       node_spacings_from_90=join_distance(worst['theta_deg'], n, table.cos_limit))
        summaries.append(summary)
        write_rows(ROOT / 'results/M4b2_cont_convergence.csv', summaries)
        print(summary, flush=True)
        if order is not None and order < 3.0:
            print('STOP: convergence order below three', flush=True)
            break
        if summary['node_spacings_from_90'] <= 3.0:
            print('STOP: worst cell within three node spacings of the join', flush=True)
            break
        if table.build_time_s > 600 or table.memory_bytes > 50e6:
            print('STOP: build time or memory limit exceeded', flush=True)
            break
        if pos <= 1.1e-5:
            print('STOP: position error at tracer floor', flush=True)
            break
        if (n >= 2000 and pos <= .01 and summary['time_ns'] < .1 and
                ratio_low >= .99 and ratio_high <= 1.01 and not refs and not false):
            print('ABSOLUTE GATE PASSED; evaluate all other required gates', flush=True)
            break
        previous = pos

if __name__ == '__main__':
    main()

"""Primary downward pre-perigee control and endpoint-Chebyshev gate study."""
import csv
import math
import sys
from pathlib import Path
import numpy as np
ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))
from tbr.atmosphere import Extinction
from tbr.backward_table import DownwardTable
from tbr.exact_tracer import ExactTracer, C_LIGHT
from tbr.model import make_model
from tbr.paths import ABS_FILE

HEIGHTS = np.array([0., 250., 500., 1000., 1500., 2000., 2500., 2900.])
ANGLES = np.linspace(90., 95., 400)
CACHE = Path('/tmp/tbr_m4b2b_downward_tighter_primary.npz')

def controls(model):
    if CACHE.exists():
        with np.load(CACHE, allow_pickle=False) as file:
            return {k: file[k] for k in file.files}
    result = np.full((len(ANGLES), len(HEIGHTS), 9), np.nan)
    floor = np.zeros(len(HEIGHTS))
    normal = ExactTracer(model, atol_pos=1e-6, atol_dir=1e-15, atol_tau=1e-8, rtol=1e-13)
    tighter = ExactTracer(model, atol_pos=1e-7, atol_dir=1e-16, atol_tau=1e-9, rtol=1e-14)
    for i, theta in enumerate(ANGLES):
        a = normal.trace_backward(theta, 0., h_targets=HEIGHTS, tol_radius_m=1e-7)
        b = tighter.trace_backward(theta, 0., h_targets=HEIGHTS, tol_radius_m=1e-8)
        for j, h in enumerate(HEIGHTS):
            x, y = a.crossing(h), b.crossing(h)
            if x is None or np.dot(x.x, x.u) >= 0:
                continue
            if y is None or np.dot(y.x, y.u) >= 0:
                raise RuntimeError(f'tighter tracer disagrees at {theta}, {h}')
            result[i,j] = (*x.x, *x.u, x.L_opt, x.tau, 1.)
            floor[j] = max(floor[j], np.linalg.norm(x.x-y.x))
        if i % 50 == 0:
            print(f'control angle {i}/{len(ANGLES)}', flush=True)
    np.savez_compressed(CACHE, control=result, position_floor=floor)
    with np.load(CACHE, allow_pickle=False) as file:
        return {k: file[k] for k in file.files}

def write(path, rows):
    with path.open('w', newline='') as stream:
        writer = csv.DictWriter(stream, rows[0].keys(), lineterminator='\n')
        writer.writeheader(); writer.writerows(rows)
    with path.open() as stream:
        assert len(list(csv.DictReader(stream))) == len(rows)


def main():
    ex = Extinction.from_file(ABS_FILE)
    model = make_model('primary', ex, 400.)
    data = controls(model)
    control, floor = data['control'], data['position_floor']
    summaries = []
    prev = {}
    for n in (500, 1000, 2000):
        table = DownwardTable(model, ex, n_p=n, heights=HEIGHTS, quadrature_mode="legacy")
        cells, by_height = [], []
        for j, h in enumerate(HEIGHTS):
            for i, theta in enumerate(ANGLES):
                test = table.lookup(theta, h)
                c = control[i,j]
                cvalid = np.isfinite(c[8])
                row = dict(nodes_per_height=n, theta_deg=theta, h_asl_m=h,
                           control_valid=cvalid, table_valid=test['valid'],
                           table_status=test['status'], position_m='', time_ns='',
                           tau_ratio='', direction_urad='')
                if cvalid and test['valid']:
                    row.update(position_m=np.linalg.norm(test['E']-c[:3]),
                               time_ns=abs(test['Lopt']-c[6])/C_LIGHT*1e9,
                               tau_ratio=test['tau']/c[7],
                               direction_urad=1e6*math.atan2(np.linalg.norm(np.cross(test['u_backward'],c[3:6])),np.dot(test['u_backward'],c[3:6])))
                cells.append(row)
            group = [r for r in cells if r['h_asl_m']==h and r['position_m']!='']
            worst = max(group,key=lambda r:r['position_m'])
            err = worst['position_m']
            order = math.log2(prev[h]/err) if h in prev and min(prev[h],err)>3*floor[j] else ''
            by_height.append(dict(nodes_per_height=n, h_asl_m=h, position_m=err,
                                  worst_theta=worst['theta_deg'], floor_m=floor[j],
                                  order=order, time_ns=max(r['time_ns'] for r in group),
                                  tau_min=min(r['tau_ratio'] for r in group),
                                  tau_max=max(r['tau_ratio'] for r in group)))
            prev[h] = err
        valid = [r for r in cells if r['position_m']!='']
        refused = sum(r['control_valid'] and not r['table_valid'] for r in cells)
        false = sum(not r['control_valid'] and r['table_valid'] for r in cells)
        row = dict(nodes_per_height=n, total_entries=n*len(HEIGHTS),
                   build_s=table.build_time_s, memory_mb=table.memory_bytes/1e6,
                   max_position_m=max(r['position_m'] for r in valid),
                   max_time_ns=max(r['time_ns'] for r in valid),
                   tau_min=min(r['tau_ratio'] for r in valid),
                   tau_max=max(r['tau_ratio'] for r in valid),
                   refusals=refused, false_accepts=false)
        summaries.append(row)
        write(ROOT / f'results/M4b2b_down_cells_{n}.csv', cells)
        write(ROOT / f'results/M4b2b_down_band_{n}.csv',
              [r for r in cells if 91.4 <= r['theta_deg'] <= 91.62])
        write(ROOT / f'results/M4b2b_down_height_{n}.csv', by_height)
        write(ROOT / 'results/M4b2b_down_convergence.csv', summaries)
        print(row, flush=True)
        measured_orders = [r['order'] for r in by_height if r['order'] != '']
        if measured_orders and min(measured_orders) < 3.:
            print('STOP: measured downward order below three', flush=True)
            break
        if refused or false or row['max_position_m'] > .01 or row['max_time_ns'] >= .1 or row['tau_min'] < .99 or row['tau_max'] > 1.01:
            print('STOP: downward gate failed', flush=True)
            break

if __name__ == '__main__':
    main()

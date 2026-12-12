"""Split-grid primary-model convergence; stop when the reviewer rule requires."""
import csv
import math
import sys
from pathlib import Path
import numpy as np
ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))
from scripts.m4_table import cells_for, load_control, per_theta
from scripts.gen_control import heights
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


def main():
    broad, _ = load_control('primary')
    tight, _ = load_control('primary', 'TIGHT')
    controls = {k: np.concatenate((broad[k][broad['theta'] < 85.0],
                                   tight[k][tight['theta'] >= 85.0])) for k in broad}
    thetas = sorted({round(float(t), 9) for t in controls['theta']})
    ex = Extinction.from_file(ABS_FILE)
    model = make_model('primary', ex, 400.)
    summaries, height_rows = [], []
    previous = None
    for n in (250, 500, 1000, 2000, 4000, 8000):
        table = BackwardTable(model, ex, n_p=n, heights=heights())
        rows = cells_for(table, controls, thetas)
        for row in rows:
            row['nodes_per_piece'] = n
        write_rows(ROOT / f'results/M4b2_cells_{n}.csv', rows)
        for h in heights():
            candidates = [r for r in rows if r['h_asl_m'] == h and 'd_rho_m' in r]
            worst = max(candidates, key=lambda r: r['d_rho_m'])
            height_rows.append(dict(nodes_per_piece=n, h_asl_m=h,
                                    worst_theta_deg=worst['theta_deg'],
                                    position_m=worst['d_rho_m'], time_ns=worst['dt_ns']))
        write_rows(ROOT / 'results/M4b2_worst_by_height.csv', height_rows)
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
                       refusals=refs, false_accepts=false)
        summaries.append(summary)
        write_rows(ROOT / 'results/M4b2_convergence.csv', summaries)
        print(summary, flush=True)
        if order is not None and order < 3.0:
            print('STOP: convergence order below three', flush=True)
            break
        # The review identified 89.0--90.8 degrees as the near-90 problem band.
        if 89.0 <= worst['theta_deg'] <= 90.8:
            print('STOP: worst cell remains in the near-90 problem band', flush=True)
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

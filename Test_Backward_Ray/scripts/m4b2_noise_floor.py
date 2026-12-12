"""Tighter phi=0 broad retraces plus existing grazing noise-floor measurements."""
import csv
import sys
from pathlib import Path
import numpy as np
ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))
from scripts.gen_control import heights
from scripts.m4b2_tight_broad import CACHE
from tbr.atmosphere import Extinction
from tbr.exact_tracer import ExactTracer, C_LIGHT
from tbr.model import make_model
from tbr.paths import ABS_FILE

ex = Extinction.from_file(ABS_FILE)
tracer = ExactTracer(make_model('primary', ex, 400.), atol_pos=1e-6,
                     atol_dir=1e-15, atol_tau=1e-8, rtol=1e-13)
with (ROOT / 'results/M4b_noise_floor.csv').open() as stream:
    old = {float(r['h_asl_m']): r for r in csv.DictReader(stream)}
rows = {h: {'h_asl_m': h, 'grazing_position_m': float(old[h]['position_m']),
            'broad_position_m': 0., 'broad_time_ns': 0., 'broad_tau_abs': 0.,
            'broad_samples': 0} for h in heights()}
for path in sorted(CACHE.glob('theta_*.npz')):
    with np.load(path, allow_pickle=False) as c:
        theta = float(c['theta'][0])
        trace = tracer.trace_backward(theta, 0., h_targets=heights(), tol_radius_m=1e-7)
        for i, h in enumerate(heights()):
            hit = trace.crossing(h)
            if hit is None:
                raise RuntimeError(f'missing crossing: {theta}, {h}')
            point = np.array([c[k][i] for k in ('ex', 'ey', 'ez')])
            row = rows[h]
            row['broad_position_m'] = max(row['broad_position_m'], np.linalg.norm(point-hit.x))
            row['broad_time_ns'] = max(row['broad_time_ns'], abs(c['Lopt'][i]-hit.L_opt)/C_LIGHT*1e9)
            row['broad_tau_abs'] = max(row['broad_tau_abs'], abs(c['tau'][i]-hit.tau))
            row['broad_samples'] += 1
out = ROOT / 'results/M4b2_cont_noise_floor.csv'
with out.open('w', newline='') as stream:
    writer = csv.DictWriter(stream, rows[next(iter(rows))].keys(), lineterminator='\n')
    writer.writeheader()
    writer.writerows(rows.values())
with out.open() as stream:
    reread = list(csv.DictReader(stream))
assert len(reread) == len(heights())
print(out.read_text())

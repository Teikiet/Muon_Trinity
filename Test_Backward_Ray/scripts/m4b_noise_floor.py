"""Compare the existing primary grazing control with tighter retraces."""
import csv
import sys
from pathlib import Path
import numpy as np
ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))
from scripts.m4_table import load_control
from scripts.gen_control import heights
from tbr.atmosphere import Extinction
from tbr.model import make_model
from tbr.exact_tracer import ExactTracer, C_LIGHT
from tbr.paths import ABS_FILE

ex = Extinction.from_file(ABS_FILE)
tracer = ExactTracer(make_model('primary', ex, 400.0), atol_pos=1e-6,
                     atol_dir=1e-15, atol_tau=1e-8, rtol=1e-13)
ctrl, _ = load_control('primary', 'TIGHT')
rows = {h: dict(h_asl_m=h, position_m=0., time_ns=0., tau_abs=0., samples=0)
        for h in heights()}
for theta in np.unique(ctrl['theta']):
    trace = tracer.trace_backward(theta, 0., h_targets=heights(), tol_radius_m=1e-7)
    for h in heights():
        hit = trace.crossing(h)
        mask = ((ctrl['theta'] == theta) & (ctrl['phi'] == 0.) &
                (ctrl['h'] == h) & (ctrl['status'] == 'valid'))
        if hit is None or not mask.any():
            continue
        i = np.flatnonzero(mask)[0]
        row = rows[h]
        point = np.array([ctrl[k][i] for k in ('ex', 'ey', 'ez')])
        row['position_m'] = max(row['position_m'], np.linalg.norm(point - hit.x))
        row['time_ns'] = max(row['time_ns'], abs(ctrl['Lopt'][i] - hit.L_opt) / C_LIGHT * 1e9)
        row['tau_abs'] = max(row['tau_abs'], abs(ctrl['tau'][i] - hit.tau))
        row['samples'] += 1
    print(f'{theta:.3f}', flush=True)
with (ROOT / 'results/M4b_noise_floor.csv').open('w', newline='') as f:
    writer = csv.DictWriter(f, fieldnames=list(next(iter(rows.values()))))
    writer.writeheader()
    writer.writerows(rows.values())

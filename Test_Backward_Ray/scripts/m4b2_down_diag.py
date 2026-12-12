"""Compare downward sea-level quadrature orders against a tighter RK4 trace."""
import csv
import math
import sys
from pathlib import Path
import numpy as np
ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))
from tbr.atmosphere import Extinction, EARTH_RADIUS_M
from tbr.backward_table import DownwardTable
from tbr.exact_tracer import ExactTracer
from tbr.model import make_model
from tbr.paths import ABS_FILE

ex = Extinction.from_file(ABS_FILE)
model = make_model('primary', ex, 400.)
table = DownwardTable(model, ex, n_p=8, heights=[0.], quadrature_mode="legacy")
theta = 91.60401002506265
trace = ExactTracer(model, atol_pos=1e-6, atol_dir=1e-15, atol_tau=1e-8, rtol=1e-13)
hit = trace.trace_backward(theta, 0., h_targets=[0.], tol_radius_m=1e-7).crossing(0.)
p = table.q_obs * math.sin(math.radians(theta))
rt = table.turning_radius(p)
v0 = math.sqrt(max(0., table.r_ground-rt))
vo = math.sqrt(table.r_obs-rt)
rows = []
for n in (8, 16, 32, 64, 128):
    table.n_gauss = n
    vals = table.integrate(rt, p, v0, vo)
    E = (EARTH_RADIUS_M * np.array([math.cos(vals[0]), 0., math.sin(vals[0])]))
    rows.append(dict(theta_deg=theta, h_asl_m=0., n_gauss=n,
                     formal_turning_asl_m=rt-EARTH_RADIUS_M,
                     position_error_m=np.linalg.norm(E-hit.x)))
out = ROOT / 'results/M4b2_down_quadrature.csv'
with out.open('w', newline='') as stream:
    writer = csv.DictWriter(stream, rows[0].keys(), lineterminator='\n')
    writer.writeheader(); writer.writerows(rows)
with out.open() as stream:
    assert len(list(csv.DictReader(stream))) == len(rows)
print(out.read_text())

"""Quadrature convergence at stored nodes nearest the previous ten worst cells."""
import csv
import math
import sys
from pathlib import Path
import numpy as np
ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))
from tbr.atmosphere import Extinction, EARTH_RADIUS_M
from tbr.backward_table import DownwardTable
from tbr.exact_tracer import C_LIGHT
from tbr.model import make_model
from tbr.paths import ABS_FILE
from scripts.m4b2_downward import HEIGHTS

with (ROOT/'results/M4b2_down_cells_500.csv').open() as stream:
    old = [r for r in csv.DictReader(stream) if r['position_m']]
worst = sorted(old, key=lambda r: float(r['position_m']), reverse=True)[:10]
ex = Extinction.from_file(ABS_FILE)
model = make_model('primary', ex, 400.)
table = DownwardTable(model, ex, n_p=500, heights=HEIGHTS, quadrature_mode="legacy")
rows = []
for rank, cell in enumerate(worst, 1):
    h, query = float(cell['h_asl_m']), float(cell['theta_deg'])
    j = int(np.flatnonzero(HEIGHTS == h)[0])
    x = math.sqrt(table.cos_critical[j] - math.cos(math.radians(query)))
    i = int(np.argmin(abs(table.xi_nodes[j] - x)))
    xi = table.xi_nodes[j, i]
    ct = table.cos_critical[j] - xi*xi
    theta = math.degrees(math.acos(ct))
    rh = EARTH_RADIUS_M + h
    p = table.q_obs * math.sqrt(max(0., 1.-ct*ct))
    rt = table.turning_radius(p)
    if i == 0:
        p, rt = table.q(rh), rh
    vh, vo = math.sqrt(max(0., rh-rt)), math.sqrt(max(0., table.r_obs-rt))
    values = {}
    for n in (8, 16, 32, 64):
        table.n_gauss = n
        values[n] = table.integrate(rt, p, vh, vo)
    ref = values[64]
    for n, v in values.items():
        rows.append(dict(rank=rank, query_theta_deg=query, h_asl_m=h, node_index=i,
                         node_theta_deg=theta, n_gauss=n, phi=v[0], L=v[1],
                         Lopt=v[2], tau=v[3], position_delta_m=abs(v[0]-ref[0])*rh,
                         time_delta_ps=abs(v[2]-ref[2])/C_LIGHT*1e12))
out = ROOT/'results/M4b2b_node_convergence.csv'
with out.open('w', newline='') as stream:
    writer = csv.DictWriter(stream, rows[0].keys(), lineterminator='\n')
    writer.writeheader(); writer.writerows(rows)
with out.open() as stream:
    assert len(list(csv.DictReader(stream))) == 40
for n in (8, 16, 32):
    subset = [r for r in rows if r['n_gauss'] == n]
    print(n, 'max_position_m', max(r['position_delta_m'] for r in subset),
          'max_time_ps', max(r['time_delta_ps'] for r in subset))

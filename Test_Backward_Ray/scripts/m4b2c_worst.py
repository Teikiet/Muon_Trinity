"""Locate worst downward cells relative to each height's xi endpoint."""
import csv
import math
import sys
from pathlib import Path
import numpy as np
ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))
from tbr.atmosphere import Extinction, EARTH_RADIUS_M
from tbr.model import make_model
from tbr.paths import ABS_FILE
from scripts.m4b2_downward import HEIGHTS

ex = Extinction.from_file(ABS_FILE)
model = make_model('primary', ex, 400.)
q = lambda h: (1. + model.N_and_derivs(h)[0]) * (EARTH_RADIUS_M + h)
rows = []
for n in (1000, 2000):
    with (ROOT / f'results/M4b2b_down_cells_{n}.csv').open() as f:
        cells = [r for r in csv.DictReader(f) if r['position_m']]
    for h in HEIGHTS:
        cc = -math.sqrt(1. - (q(h)/q(2944.))**2)
        xmax = math.sqrt(cc-math.cos(math.radians(95.)))
        nodes = xmax * (1. - np.cos(np.pi*np.arange(n)/(n-1))) / 2.
        candidates = [r for r in cells if float(r['h_asl_m']) == h]
        for rank, r in enumerate(sorted(candidates, key=lambda x:float(x['position_m']), reverse=True)[:5], 1):
            th = float(r['theta_deg'])
            xi = math.sqrt(max(0., cc-math.cos(math.radians(th))))
            i = int(np.clip(np.searchsorted(nodes, xi)-1, 0, n-2))
            intervals = i + (xi-nodes[i])/(nodes[i+1]-nodes[i])
            rows.append(dict(nodes_per_height=n, h_asl_m=h, rank=rank, theta_deg=th,
                             xi=xi, node_intervals_from_edge=intervals,
                             position_error_m=r['position_m'], time_error_ns=r['time_ns']))
out = ROOT/'results/M4b2c_worst_cells.csv'
with out.open('w', newline='') as f:
    writer = csv.DictWriter(f, rows[0].keys(), lineterminator='\n')
    writer.writeheader(); writer.writerows(rows)
with out.open() as f:
    assert len(list(csv.DictReader(f))) == len(rows) == 80
print(out.read_text()[:1300])

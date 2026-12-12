"""Matching 1000-node rebuilds for each downward floor experiment."""
import csv
import sys
from pathlib import Path
import numpy as np
ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))
from tbr.atmosphere import Extinction
from tbr.backward_table import DownwardTable
from tbr.model import make_model
from tbr.paths import ABS_FILE
from scripts.m4b2_downward import ANGLES, HEIGHTS, controls
from scripts.m4b2c_floor import write

ex = Extinction.from_file(ABS_FILE)
model = make_model('primary', ex, 400.)
data = controls(model)
with (ROOT/'results/M4b2c_critical_angles.csv').open() as stream:
    critical = [float(r['new_cos']) for r in csv.DictReader(stream)]
for label, order, crit in [('old32',32,None),('old64',64,None),('tight16',16,critical)]:
    table = DownwardTable(model, ex, n_p=1000, heights=HEIGHTS, n_gauss=order,
                          critical_cosines=crit, quadrature_mode="legacy")
    rows = []
    for j,h in enumerate(HEIGHTS):
        vals = []
        for i,theta in enumerate(ANGLES):
            c=data['control'][i,j]
            if not np.isfinite(c[8]):
                continue
            r=table.lookup(theta,h)
            if not r['valid']:
                raise RuntimeError(f'refusal: {label}, {theta}, {h}')
            vals.append((np.linalg.norm(r['E']-c[:3]),theta))
        err,theta=max(vals)
        rows.append(dict(rule=label,nodes_per_height=1000,h_asl_m=h,
                         worst_theta=theta,max_position_m=err,
                         tracer_floor_m=data['position_floor'][j]))
    write(ROOT/f'results/M4b2c_height_{label}_1000.csv',rows)
    print(label,'1000 nodes',[(r['h_asl_m'],r['max_position_m']) for r in rows],flush=True)

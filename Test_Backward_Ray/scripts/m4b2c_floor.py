"""Separate quadrature-order and critical-angle effects in downward tables."""
import csv
import math
import sys
from pathlib import Path
import mpmath as mp
import numpy as np
ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))
from tbr.atmosphere import Extinction, EARTH_RADIUS_M
from tbr.backward_table import DownwardTable
from tbr.exact_tracer import C_LIGHT
from tbr.model import make_model
from tbr.paths import ABS_FILE
from scripts.m4b2_downward import ANGLES, HEIGHTS, controls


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
    control = data['control']
    q = lambda h: (1.+model.N_and_derivs(h)[0])*(EARTH_RADIUS_M+h)
    mp.mp.dps = 80
    qo = mp.mpf(q(2944.))
    critical, root_rows = [], []
    for h in HEIGHTS:
        qh = mp.mpf(q(h))
        new_angle = mp.pi - mp.asin(qh/qo)
        new_cos = -mp.sqrt(1 - (qh/qo)**2)
        old_cos = -math.sqrt(1-(float(qh)/float(qo))**2)
        old_angle = math.acos(old_cos)
        critical.append(float(new_cos))
        root_rows.append(dict(h_asl_m=h, old_theta_rad=repr(old_angle),
                              tightened_theta_rad=mp.nstr(new_angle, 30),
                              difference_rad=mp.nstr(new_angle-mp.mpf(old_angle), 16),
                              old_cos=repr(old_cos), new_cos=repr(float(new_cos))))
    write(ROOT/'results/M4b2c_critical_angles.csv', root_rows)
    tables, summaries = {}, []
    for rule, order, crit in [('old16',16,None),('old32',32,None),
                              ('old64',64,None),('tight16',16,critical)]:
        table = DownwardTable(model, ex, n_p=2000, heights=HEIGHTS,
                              n_gauss=order, critical_cosines=crit, quadrature_mode="legacy")
        tables[rule] = table
        cells, byheight = [], []
        for j,h in enumerate(HEIGHTS):
            for i,theta in enumerate(ANGLES):
                result = table.lookup(theta,h)
                c = control[i,j]; valid = bool(np.isfinite(c[8]))
                row = dict(rule=rule, theta_deg=theta, h_asl_m=h,
                           control_valid=valid, table_valid=result['valid'],
                           position_m='', time_ns='', tau_ratio='')
                if valid and result['valid']:
                    row.update(position_m=np.linalg.norm(result['E']-c[:3]),
                               time_ns=abs(result['Lopt']-c[6])/C_LIGHT*1e9,
                               tau_ratio=result['tau']/c[7])
                cells.append(row)
            validrows = [r for r in cells if r['h_asl_m']==h and r['position_m']!='']
            worst = max(validrows,key=lambda r:r['position_m'])
            byheight.append(dict(rule=rule, h_asl_m=h, worst_theta=worst['theta_deg'],
                                 max_position_m=worst['position_m'],
                                 max_time_ns=max(r['time_ns'] for r in validrows),
                                 tracer_floor_m=data['position_floor'][j]))
        validrows = [r for r in cells if r['position_m']!='']
        summary = dict(rule=rule, nodes_per_height=2000, build_s=table.build_time_s,
                       max_position_m=max(r['position_m'] for r in validrows),
                       max_time_ns=max(r['time_ns'] for r in validrows),
                       tau_min=min(r['tau_ratio'] for r in validrows),
                       tau_max=max(r['tau_ratio'] for r in validrows),
                       refusals=sum(r['control_valid'] and not r['table_valid'] for r in cells),
                       false_accepts=sum(not r['control_valid'] and r['table_valid'] for r in cells))
        summaries.append(summary)
        write(ROOT/f'results/M4b2c_cells_{rule}.csv', cells)
        write(ROOT/f'results/M4b2c_height_{rule}.csv', byheight)
        write(ROOT/'results/M4b2c_summary.csv', summaries)
        print(summary, flush=True)
    nodes=[]
    for label in ('old16','old32'):
        a,b=tables[label],tables['old64']
        for j,h in enumerate(HEIGHTS):
            for i in range(2000):
                va,vb=a.values[j,i],b.values[j,i]
                nodes.append(dict(rule=label, reference='old64', h_asl_m=h, node_index=i,
                                  xi=a.xi_nodes[j,i],
                                  position_delta_m=abs(va[0]-vb[0])*(EARTH_RADIUS_M+h),
                                  time_delta_ps=abs(va[2]-vb[2])/C_LIGHT*1e12,
                                  tau_delta=abs(va[3]-vb[3])))
    write(ROOT/'results/M4b2c_all_node_stability.csv', nodes)
    for label in ('old16','old32'):
        selected=[r for r in nodes if r['rule']==label]
        print(label,'node max position',max(r['position_delta_m'] for r in selected),
              'time ps',max(r['time_delta_ps'] for r in selected),flush=True)

if __name__ == '__main__':
    main()

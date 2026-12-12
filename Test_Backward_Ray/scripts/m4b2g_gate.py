"""Downward control gate with the user-defined tolerance-pair floors."""
import csv
import math
import sys
from pathlib import Path
import numpy as np
ROOT=Path(__file__).resolve().parent.parent
sys.path.insert(0,str(ROOT))
from tbr.atmosphere import Extinction
from tbr.backward_table import DownwardTable
from tbr.exact_tracer import C_LIGHT
from tbr.model import make_model
from tbr.paths import ABS_FILE
from scripts.m4b2_downward import HEIGHTS, ANGLES, controls
from scripts.m4b2d_order import classify_order
from scripts.m4b2e_validate_nodes import CACHE, write


def intervals(xs, x):
    i=int(np.clip(np.searchsorted(xs,x)-1,0,len(xs)-2))
    return i+(x-xs[i])/(xs[i+1]-xs[i])


def main():
    with (ROOT/'results/M4b2e_node_summary.csv').open() as stream:
        checked=list(csv.DictReader(stream))
    if len(checked) != 3 or any(int(row['failed']) for row in checked):
        raise SystemExit('node acceptance incomplete or failed; gate must not run')
    with (ROOT/'results/M4b2e_reference.csv').open() as stream:
        refs=list(csv.DictReader(stream))
    if len(refs)!=11 or any(r[f'fixed_status_{tol}']!='ok' or
            float(r[f'fixed_position_error_m_{tol}'])>=1e-6 or
            float(r[f'fixed_time_error_ps_{tol}'])>=.01 or
            float(r[f'fixed_tau_error_{tol}'])>=1e-9
            for r in refs for tol in ('1e-12','1e-13')):
        raise SystemExit('mpmath node-reference acceptance failed')
    ex=Extinction.from_file(ABS_FILE);model=make_model('primary',ex,400.)
    with np.load('/tmp/tbr_m4b2f_controls_all.npz',allow_pickle=False) as z:
        control=z['control']
    with (ROOT/'results/M4b2g_mpmath_failures.csv').open() as f:
        high_precision=list(csv.DictReader(f))
    for sample in high_precision:
        theta=float(sample['theta_deg']);h=float(sample['h_asl_m'])
        i=int(np.argmin(abs(ANGLES-theta)));j=int(np.flatnonzero(HEIGHTS==h)[0])
        control[i,j,0]=float(sample['reference_x_m']);control[i,j,1]=0.
        control[i,j,2]=float(sample['reference_z_m']);control[i,j,6]=float(sample['reference_Lopt_m'])
        control[i,j,7]=float(sample['reference_tau'])
    with (ROOT/'results/M4b2g_floors.csv').open() as f:
        floor_rows={float(r['h_asl_m']):r for r in csv.DictReader(f)}
    tracer_floor=np.array([float(floor_rows[float(h)]['tracer_retrace_m']) for h in HEIGHTS])
    caches={}
    for n in (500,1000,2000):
        with np.load(CACHE/f'downward_{n}.npz',allow_pickle=False) as z:
            caches[n]={k:z[k] for k in z.files}
    floors=np.array([float(floor_rows[float(h)]['floor_m']) for h in HEIGHTS])
    previous=None; height_summaries=[]; any_at_floor=False
    for n in (500,1000,2000):
        table=DownwardTable(model,ex,n_p=4,heights=HEIGHTS)
        c=caches[n];table.n_p=n;table.values=c['values'];table.xi_nodes=c['xi_nodes'];table.cos_critical=c['cos_critical']
        rows=[]
        for j,h in enumerate(HEIGHTS):
            for i,theta in enumerate(ANGLES):
                result=table.lookup(theta,h); ref=control[i,j]; valid=bool(np.isfinite(ref[8]))
                row=dict(nodes_per_height=n,h_asl_m=h,theta_deg=theta,
                         control_valid=valid,table_valid=result['valid'],status=result['status'],
                         xi='',node_intervals_from_edge='',position_error_m='',time_error_ns='',
                         tau_ratio='',floor_m=floors[j],tracer_floor_m=tracer_floor[j])
                if valid and result['valid']:
                    xi=math.sqrt(max(0.,table.cos_critical[j]-math.cos(math.radians(theta))))
                    row.update(xi=xi,node_intervals_from_edge=intervals(table.xi_nodes[j],xi),
                               position_error_m=np.linalg.norm(result['E']-ref[:3]),
                               time_error_ns=abs(result['Lopt']-ref[6])/C_LIGHT*1e9,
                               tau_ratio=result['tau']/ref[7])
                rows.append(row)
        write(ROOT/f'results/M4b2g_cells_{n}.csv',rows)
        write(ROOT/f'results/M4b2g_band_{n}.csv',
              [r for r in rows if 91.4 <= r['theta_deg'] <= 91.62])
        worst_rows=[];bad=False
        for j,h in enumerate(HEIGHTS):
            group=[r for r in rows if r['h_asl_m']==h and r['position_error_m']!='']
            group.sort(key=lambda r:r['position_error_m'],reverse=True)
            for rank,r in enumerate(group[:5],1):
                worst_rows.append(dict(nodes_per_height=n,h_asl_m=h,rank=rank,
                                       theta_deg=r['theta_deg'],xi=r['xi'],
                                       node_intervals_from_edge=r['node_intervals_from_edge'],
                                       position_error_m=r['position_error_m']))
            tr=[r['tau_ratio'] for r in group]
            height_summaries.append(dict(nodes_per_height=n,h_asl_m=h,floor_m=floors[j],
              tracer_floor_m=tracer_floor[j],max_position_m=group[0]['position_error_m'],
              worst_theta=group[0]['theta_deg'],worst_xi=group[0]['xi'],
              worst_intervals=group[0]['node_intervals_from_edge'],
              max_time_ns=max(r['time_error_ns'] for r in group),
              max_tau_abs_error=max(abs(x-1.) for x in tr),
              cells_above_5floor=sum(r['position_error_m']>5*floors[j] for r in group)))
            if group[0]['position_error_m']>.01 or max(r['time_error_ns'] for r in group)>=.1 or min(tr)<.99 or max(tr)>1.01:
                bad=True
        write(ROOT/f'results/M4b2g_worst_{n}.csv',worst_rows)
        write(ROOT/'results/M4b2g_gate_by_height.csv',height_summaries)
        refused=sum(r['control_valid'] and not r['table_valid'] for r in rows)
        false=sum(not r['control_valid'] and r['table_valid'] for r in rows)
        if table.lookup(95.,-1.)['valid']:
            raise RuntimeError('source below sea level was accepted')
        sea=max((r for r in rows if r['h_asl_m']==0 and r['position_error_m']!=''),
                key=lambda r:r['position_error_m'])
        print('gate',n,'refusals',refused,'false accepts',false,'sea worst',sea,flush=True)
        if bad or refused or false or sea['node_intervals_from_edge']<=3:
            print('STOP: absolute, reachability, or sea-level edge gate failed',flush=True);return
        if previous is not None:
            old={(r['h_asl_m'],r['theta_deg']):r for r in previous};orders=[]
            for r in rows:
                if r['position_error_m']=='':continue
                p=old[(r['h_asl_m'],r['theta_deg'])]
                status,order=classify_order(p['position_error_m'],r['position_error_m'],r['floor_m'])
                orders.append(dict(from_nodes=n//2,to_nodes=n,h_asl_m=r['h_asl_m'],
                     theta_deg=r['theta_deg'],floor_m=r['floor_m'],previous_error_m=p['position_error_m'],
                     error_m=r['position_error_m'],classification=status,order='' if order is None else order,
                     tracer_floor_m=r['tracer_floor_m'],
                     below_5_tracer_floor=bool(min(p['position_error_m'],r['position_error_m'])<=5*r['tracer_floor_m'])))
            write(ROOT/f'results/M4b2g_orders_{n//2}_{n}.csv',orders)
            failing=[r for r in orders if r['classification']=='fail']
            atfloor=sum(r['classification']=='at floor' for r in orders)
            any_at_floor = any_at_floor or bool(atfloor)
            print('order',n//2,n,'failures',len(failing),'at floor',atfloor,
                  'failures within independent tracer noise',sum(r['below_5_tracer_floor'] for r in failing),flush=True)
            if failing:
                print('STOP: per-cell order below three',flush=True);return
        previous=rows
    print('Sampled absolute gates pass; order remains unmeasured at floor'
          if any_at_floor else 'Sampled absolute and order gates pass',flush=True)

if __name__=='__main__':main()

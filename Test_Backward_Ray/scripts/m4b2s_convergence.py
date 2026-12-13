"""Recheck 500/1000/2000 experimental grazing split against cached quadrature."""
import csv
import math
import sys
from pathlib import Path
import mpmath as mp
import numpy as np
ROOT=Path(__file__).resolve().parent.parent
sys.path.insert(0,str(ROOT))
from scripts.gen_control import heights
from scripts.m4b2d_order import classify_order
from scripts.m4b2k_checks import write
from tbr.atmosphere import Extinction
from tbr.backward_table import BackwardTable
from tbr.grazing_split import GrazingSplit
from tbr.model import make_model
from tbr.paths import ABS_FILE


def main():
    mp.mp.dps=50;hs=heights();ex=Extinction.from_file(ABS_FILE);model=make_model('production',ex,400.)
    with (ROOT/'results/M4b2s_sweep.csv').open() as f:grid=[r for r in csv.DictReader(f) if r['branch']=='grazing']
    with (ROOT/'results/M4b2q_references.csv').open() as f:refs={(float(r['theta_deg']),float(r['h_asl_m'])):r for r in csv.DictReader(f)}
    floors={h:max(1e-9,max(float(refs[float(r['theta_deg']),h]['reference_stability_m']) for r in grid if float(r['h_asl_m'])==h)) for h in hs}
    errors={};rows=[]
    for n,path in ((500,Path('/tmp/m4b2k/production_500_2s.npz')),(1000,Path('/tmp/m4b2k/production.npz')),(2000,ROOT/'results/M4b2q_production_2000.npz')):
        t=BackwardTable(model,ex,n_p=4,heights=hs);t.n_p=n;t._build_nodes()
        with np.load(path) as z:t.direct=z['direct'];t.grazing=z['grazing']
        split=GrazingSplit(t)
        for r in grid:
            theta=float(r['theta_deg']);h=float(r['h_asl_m']);ref=refs[theta,h];out=split.lookup(theta,h)
            dx=mp.mpf(float(out['E'][0]))-mp.mpf(ref['reference_x_m']);dz=mp.mpf(float(out['E'][2]))-mp.mpf(ref['reference_z_m'])
            err=float(mp.sqrt(dx*dx+dz*dz));errors[n,theta,h]=err
            rows.append(dict(nodes_per_piece=n,theta_deg=theta,h_asl_m=h,position_error_m=err,reference_floor_m=floors[h]))
        print('convergence node count',n,'scored',len(grid),flush=True)
    write('M4b2s_convergence_cells.csv',rows)
    orders=[]
    for a,b in ((500,1000),(1000,2000)):
        for r in grid:
            theta=float(r['theta_deg']);h=float(r['h_asl_m']);e0=errors[a,theta,h];e1=errors[b,theta,h];status,order=classify_order(e0,e1,floors[h])
            orders.append(dict(from_nodes=a,to_nodes=b,theta_deg=theta,h_asl_m=h,previous_error_m=e0,error_m=e1,
                               reference_floor_m=floors[h],classification=status,order='' if order is None else order))
    write('M4b2s_convergence_orders.csv',orders)
    summary=[];previous=None
    for n in (500,1000,2000):
        group=[r for r in rows if r['nodes_per_piece']==n]
        worst=max(group,key=lambda r:r['position_error_m']);value=worst['position_error_m']
        summary.append(dict(nodes_per_piece=n,worst_theta_deg=worst['theta_deg'],worst_height_m=worst['h_asl_m'],
                            worst_position_m=value,order_of_worst_magnitudes='' if previous is None else math.log2(previous/value)))
        previous=value
    write('M4b2s_convergence_summary.csv',summary)
    for a,b in ((500,1000),(1000,2000)):
        sub=[r for r in orders if r['from_nodes']==a]
        print('order',a,b,'fail',sum(r['classification']=='fail' for r in sub),'pass',sum(r['classification']=='pass' for r in sub),'floor',sum(r['classification']=='at floor' for r in sub),flush=True)

if __name__=='__main__':main()

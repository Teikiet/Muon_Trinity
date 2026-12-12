"""Build each downward grid twice and check every node against tighter GK."""
import csv
import math
import sys
from pathlib import Path
import numpy as np
ROOT=Path(__file__).resolve().parent.parent
sys.path.insert(0,str(ROOT))
from tbr.atmosphere import Extinction, EARTH_RADIUS_M
from tbr.backward_table import DownwardTable
from tbr.exact_tracer import C_LIGHT
from tbr.model import make_model
from tbr.paths import ABS_FILE
from scripts.m4b2_downward import HEIGHTS

CACHE=Path('/tmp/tbr_m4b2d')

def write(path, rows):
    with path.open('w',newline='') as f:
        w=csv.DictWriter(f,rows[0].keys(),lineterminator='\n');w.writeheader();w.writerows(rows)
    with path.open() as f: assert len(list(csv.DictReader(f)))==len(rows)

def main():
    CACHE.mkdir(parents=True,exist_ok=True)
    ex=Extinction.from_file(ABS_FILE); model=make_model('primary',ex,400.)
    summary=[]
    for n in (500,1000,2000):
        try:
            a=DownwardTable(model,ex,n_p=n,heights=HEIGHTS,quadrature_rtol=1e-12,sea_gap_fix=False)
            print(f'{n}: baseline built in {a.build_time_s:.1f} s',flush=True)
            b=DownwardTable(model,ex,n_p=n,heights=HEIGHTS,quadrature_rtol=1e-13,sea_gap_fix=False)
            print(f'{n}: tighter built in {b.build_time_s:.1f} s',flush=True)
        except ArithmeticError as e:
            write(ROOT/'results/M4b2d_node_failure.csv',[dict(nodes_per_height=n,error=str(e))])
            print('STOP: adaptive quadrature failed',e,flush=True)
            return
        rows=[]; floors=[]
        for j,h in enumerate(HEIGHTS):
            for i,xi in enumerate(a.xi_nodes[j]):
                va,vb=a.values[j,i],b.values[j,i]
                theta=math.degrees(math.acos(a.cos_critical[j]-xi*xi))
                dr=abs(va[0]-vb[0])*(EARTH_RADIUS_M+h)
                dt=abs(va[2]-vb[2])/C_LIGHT*1e12
                da=abs(va[3]-vb[3])
                rows.append(dict(nodes_per_height=n,h_asl_m=h,node_index=i,xi=xi,
                                 theta_deg=theta,position_delta_m=dr,time_delta_ps=dt,
                                 tau_delta=da,phi_baseline=va[0],phi_tighter=vb[0],
                                 Lopt_baseline=va[2],Lopt_tighter=vb[2],
                                 tau_baseline=va[3],tau_tighter=vb[3],
                                 passes=bool(dr<1e-6 and dt<.01 and da<1e-9)))
            floors.append(max(r['position_delta_m'] for r in rows if r['h_asl_m']==h))
        write(ROOT/f'results/M4b2d_node_agreement_{n}.csv',rows)
        worst=max(rows,key=lambda r:r['position_delta_m'])
        summary.append(dict(nodes_per_height=n,nodes=len(rows),build_s=a.build_time_s,
                            tighter_build_s=b.build_time_s,memory_bytes=a.memory_bytes,
                            max_position_delta_m=worst['position_delta_m'],
                            max_time_delta_ps=max(r['time_delta_ps'] for r in rows),
                            max_tau_delta=max(r['tau_delta'] for r in rows),
                            worst_h_m=worst['h_asl_m'],worst_xi=worst['xi'],
                            worst_theta_deg=worst['theta_deg'],
                            failed=sum(not r['passes'] for r in rows)))
        write(ROOT/'results/M4b2d_node_summary.csv',summary)
        print('node agreement',summary[-1],flush=True)
        if summary[-1]['failed']:
            print('STOP: node agreement failed',flush=True)
            return
        np.savez_compressed(CACHE/f'downward_{n}.npz',values=a.values,
                            xi_nodes=a.xi_nodes,cos_critical=a.cos_critical,
                            floors=np.asarray(floors),heights=HEIGHTS)
        with np.load(CACHE/f'downward_{n}.npz',allow_pickle=False) as z:
            assert z['values'].shape==(len(HEIGHTS),n,4)
    print('All downward node grids meet tolerance-pair acceptance',flush=True)

if __name__=='__main__':main()

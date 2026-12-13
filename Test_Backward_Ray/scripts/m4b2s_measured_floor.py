"""Reclassify convergence using measured MP-control/reference floor components."""
import csv
import sys
from pathlib import Path
ROOT=Path(__file__).resolve().parent.parent
sys.path.insert(0,str(ROOT))
from scripts.m4b2d_order import classify_order
from scripts.m4b2k_checks import write


def main():
    with (ROOT/'results/M4b2s_mp_rk.csv').open() as f:mp=list(csv.DictReader(f))
    with (ROOT/'results/M4b2q_references.csv').open() as f:refs=list(csv.DictReader(f))
    with (ROOT/'results/M4b2s_convergence_cells.csv').open() as f:cells=list(csv.DictReader(f))
    heights=sorted({float(r['h_asl_m']) for r in mp});floors=[];floor={}
    for h in heights:
        m=max(float(r['quadrature_position_difference_m']) for r in mp if float(r['h_asl_m'])==h)
        q=max(float(r['reference_stability_m']) for r in refs if float(r['h_asl_m'])==h);floor[h]=max(m,q)
        floors.append(dict(h_asl_m=h,mp_vs_quadrature_m=m,quadrature_stability_m=q,measured_lower_bound_floor_m=floor[h],candidate_tolerance_pair='not_measured'))
    write('M4b2s_measured_floor.csv',floors)
    lookup={(int(r['nodes_per_piece']),float(r['theta_deg']),float(r['h_asl_m'])):float(r['position_error_m']) for r in cells}
    thetas=sorted({float(r['theta_deg']) for r in cells});rows=[]
    for a,b in ((500,1000),(1000,2000)):
        for h in heights:
            for th in thetas:
                old=lookup[a,th,h];new=lookup[b,th,h];status,order=classify_order(old,new,floor[h])
                rows.append(dict(from_nodes=a,to_nodes=b,theta_deg=th,h_asl_m=h,previous_error_m=old,error_m=new,measured_lower_bound_floor_m=floor[h],classification=status,order='' if order is None else order))
    write('M4b2s_convergence_measured_floor.csv',rows)
    for a,b in ((500,1000),(1000,2000)):
        sub=[r for r in rows if r['from_nodes']==a]
        print(a,b,{k:sum(r['classification']==k for r in sub) for k in ('pass','fail','at floor')})

if __name__=='__main__':main()

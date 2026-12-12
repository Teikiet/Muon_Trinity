"""Summarise per-height tolerance-pair differences from the node checks."""
import csv
from pathlib import Path
ROOT=Path(__file__).resolve().parent.parent
rows=[]
for n in (500,1000,2000):
    with (ROOT/f'results/M4b2d_node_agreement_{n}.csv').open() as f:
        data=list(csv.DictReader(f))
    for h in sorted({float(x['h_asl_m']) for x in data}):
        group=[x for x in data if float(x['h_asl_m'])==h]
        worst=max(group,key=lambda x:float(x['position_delta_m']))
        rows.append(dict(nodes_per_height=n,h_asl_m=h,floor_m=worst['position_delta_m'],
                         max_time_delta_ps=max(float(x['time_delta_ps']) for x in group),
                         max_tau_delta=max(float(x['tau_delta']) for x in group),
                         worst_node_index=worst['node_index'],worst_xi=worst['xi'],
                         worst_theta_deg=worst['theta_deg'],
                         failed=sum(x['passes']=='False' for x in group)))
out=ROOT/'results/M4b2d_node_floors.csv'
with out.open('w',newline='') as f:
    w=csv.DictWriter(f,rows[0].keys(),lineterminator='\n');w.writeheader();w.writerows(rows)
with out.open() as f:
    assert len(list(csv.DictReader(f)))==len(rows)==24
print(out.read_text())

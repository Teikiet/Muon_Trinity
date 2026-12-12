"""Summarise sampled gate and order statuses for the diagnostic run."""
import csv
from collections import Counter
from pathlib import Path
ROOT=Path(__file__).resolve().parent.parent
rows=[]
for n in (500,1000,2000):
    with (ROOT/f'results/M4b2g_cells_{n}.csv').open() as f:cells=list(csv.DictReader(f))
    valid=[r for r in cells if r['position_error_m']]
    worst=max(valid,key=lambda r:float(r['position_error_m']))
    row=dict(nodes_per_height=n,valid_cells=len(valid),max_position_m=worst['position_error_m'],
             worst_h_m=worst['h_asl_m'],worst_theta=worst['theta_deg'],
             max_raw_time_ns=max(float(r['time_error_ns']) for r in valid),
             tau_min=min(float(r['tau_ratio']) for r in valid),
             tau_max=max(float(r['tau_ratio']) for r in valid),
             wrong_refusals=sum(r['control_valid']=='True' and r['table_valid']=='False' for r in cells),
             false_accepts=sum(r['control_valid']=='False' and r['table_valid']=='True' for r in cells),
             order_pass='',order_fail='',at_floor='')
    if n>500:
        with (ROOT/f'results/M4b2g_orders_{n//2}_{n}.csv').open() as f:counts=Counter(r['classification'] for r in csv.DictReader(f))
        row.update(order_pass=counts['pass'],order_fail=counts['fail'],at_floor=counts['at floor'])
    rows.append(row)
out=ROOT/'results/M4b2g_gate_summary.csv'
with out.open('w',newline='') as f:
    w=csv.DictWriter(f,rows[0].keys(),lineterminator='\n');w.writeheader();w.writerows(rows)
with out.open() as f:assert len(list(csv.DictReader(f)))==3
print(out.read_text())

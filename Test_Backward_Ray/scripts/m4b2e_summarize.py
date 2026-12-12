"""Summarise the completed M4b-2e downward gate counts."""
import csv
from pathlib import Path
ROOT=Path(__file__).resolve().parent.parent
rows=[]
for n in (500,1000):
    with (ROOT/f'results/M4b2e_cells_{n}.csv').open() as f:
        cells=list(csv.DictReader(f))
    valid=[r for r in cells if r['position_error_m']]
    row=dict(nodes_per_height=n,valid_cells=len(valid),
             max_position_m=max(float(r['position_error_m']) for r in valid),
             max_time_ns=max(float(r['time_error_ns']) for r in valid),
             min_tau_ratio=min(float(r['tau_ratio']) for r in valid),
             max_tau_ratio=max(float(r['tau_ratio']) for r in valid),
             false_accepts=sum(r['control_valid']=='False' and r['table_valid']=='True' for r in cells),
             refusals=sum(r['control_valid']=='True' and r['table_valid']=='False' for r in cells),
             order_fails='',at_floor='',fails_within_independent_tracer_5floor='')
    if n==1000:
        with (ROOT/'results/M4b2e_orders_500_1000.csv').open() as f:orders=list(csv.DictReader(f))
        fails=[r for r in orders if r['classification']=='fail']
        row.update(order_fails=len(fails),at_floor=sum(r['classification']=='at floor' for r in orders),
                   fails_within_independent_tracer_5floor=sum(r['below_5_tracer_floor']=='True' for r in fails))
    rows.append(row)
out=ROOT/'results/M4b2e_gate_summary.csv'
with out.open('w',newline='') as f:
    w=csv.DictWriter(f,rows[0].keys(),lineterminator='\n');w.writeheader();w.writerows(rows)
with out.open() as f: assert len(list(csv.DictReader(f)))==2
print(out.read_text())

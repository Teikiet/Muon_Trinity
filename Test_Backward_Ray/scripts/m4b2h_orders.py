"""Summarise matched-grid interpolation errors and stencil-product scaling."""
import csv
import math
from pathlib import Path
ROOT=Path(__file__).resolve().parent.parent
with (ROOT/'results/M4b2h_interpolation.csv').open() as f:cells=list(csv.DictReader(f))
rows=[]
for h in (2500.,2900.):
    for case in ('worst','nearby'):
        g={int(r['nodes_per_height']):r for r in cells if float(r['h_asl_m'])==h and r['case']==case}
        for a,b in ((500,1000),(1000,2000)):
            e1=float(g[a]['interpolation_only_50digit_m']);e2=float(g[b]['interpolation_only_50digit_m'])
            p1=abs(float(g[a]['nodal_product']));p2=abs(float(g[b]['nodal_product']))
            rows.append(dict(h_asl_m=h,theta_deg=g[a]['theta_deg'],case=case,from_nodes=a,to_nodes=b,
                             error_from_m=e1,error_to_m=e2,order=math.log2(e1/e2),
                             product_order=math.log2(p1/p2),
                             fractional_cell_from=g[a]['fractional_cell'],fractional_cell_to=g[b]['fractional_cell'],
                             max_float64_difference_m=max(float(g[a]['float_vs_50digit_m']),float(g[b]['float_vs_50digit_m']))))
out=ROOT/'results/M4b2h_orders.csv'
with out.open('w',newline='') as f:
    w=csv.DictWriter(f,rows[0].keys(),lineterminator='\n');w.writeheader();w.writerows(rows)
with out.open() as f:assert len(list(csv.DictReader(f)))==8
print(out.read_text())

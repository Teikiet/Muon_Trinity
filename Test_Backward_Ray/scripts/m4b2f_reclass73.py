"""Record the new-floor classifications of the 73 previously flagged cells."""
import csv
from collections import Counter
from pathlib import Path
ROOT=Path(__file__).resolve().parent.parent
with (ROOT/'results/M4b2e_orders_500_1000.csv').open() as f:
    old=[r for r in csv.DictReader(f) if r['classification']=='fail' and r['below_5_tracer_floor']=='False']
with (ROOT/'results/M4b2f_orders_500_1000.csv').open() as f:
    new={(float(r['h_asl_m']),float(r['theta_deg'])):r for r in csv.DictReader(f)}
rows=[]
for x in old:
    y=new[(float(x['h_asl_m']),float(x['theta_deg']))]
    rows.append(dict(h_asl_m=x['h_asl_m'],theta_deg=x['theta_deg'],
                     old_floor_m=x['floor_m'],new_floor_m=y['floor_m'],
                     error_500_m=y['previous_error_m'],error_1000_m=y['error_m'],
                     classification=y['classification'],order=y['order']))
assert len(rows)==73
out=ROOT/'results/M4b2f_reclass73.csv'
with out.open('w',newline='') as f:
    w=csv.DictWriter(f,rows[0].keys(),lineterminator='\n');w.writeheader();w.writerows(rows)
with out.open() as f:assert len(list(csv.DictReader(f)))==73
print(Counter(r['classification'] for r in rows))

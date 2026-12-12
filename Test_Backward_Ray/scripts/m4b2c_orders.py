"""Compare matching 1000- and 2000-node downward experiments by height."""
import csv
import math
from pathlib import Path
ROOT = Path(__file__).resolve().parent.parent
rows = []
for rule in ('old16', 'old32', 'old64', 'tight16'):
    p = (ROOT/'results/M4b2b_down_height_1000.csv' if rule == 'old16'
         else ROOT/f'results/M4b2c_height_{rule}_1000.csv')
    with p.open() as f:
        previous = {float(r['h_asl_m']): r for r in csv.DictReader(f)}
    with (ROOT/f'results/M4b2c_height_{rule}.csv').open() as f:
        current = {float(r['h_asl_m']): r for r in csv.DictReader(f)}
    for h in sorted(previous):
        e1 = float(previous[h].get('position_m', previous[h].get('max_position_m')))
        e2 = float(current[h]['max_position_m'])
        floor = float(current[h]['tracer_floor_m'])
        rows.append(dict(rule=rule, h_asl_m=h, error_1000_m=e1, error_2000_m=e2,
                         tracer_floor_m=floor,
                         order=math.log2(e1/e2) if min(e1,e2) > 3*floor else 'not measurable'))
out = ROOT/'results/M4b2c_order_comparison.csv'
with out.open('w', newline='') as f:
    writer=csv.DictWriter(f, rows[0].keys(), lineterminator='\n')
    writer.writeheader();writer.writerows(rows)
with out.open() as f:
    assert len(list(csv.DictReader(f))) == len(rows) == 32
print(out.read_text()[-900:])

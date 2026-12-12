"""Build conservative per-height floors from three independent estimates."""
import csv
from pathlib import Path
from m4b2f_floor import reference_floor
ROOT=Path(__file__).resolve().parent.parent
with (ROOT/'results/M4b2e_node_floors.csv').open() as f:nodes=list(csv.DictReader(f))
with (ROOT/'results/M4b2f_tracer_floors.csv').open() as f:tracer=list(csv.DictReader(f))
with (ROOT/'results/M4b2f_mpmath_samples.csv').open() as f:mp=list(csv.DictReader(f))
rows=[]
for t in tracer:
    h=float(t['h_asl_m'])
    tol=max(float(r['floor_m']) for r in nodes if float(r['h_asl_m'])==h)
    sample=next(r for r in mp if float(r['h_asl_m'])==h)
    independent=float(t['position_floor_m'])
    mp_error=max(float(sample['tracer_vs_mpmath_m']),float(sample['mpmath_55_vs_70_m']))
    rows.append(dict(h_asl_m=h,tolerance_pair_m=tol,tracer_retrace_m=independent,
                     mpmath_reference_difference_m=mp_error,
                     floor_m=reference_floor(tol,independent,mp_error),
                     mpmath_sample_theta=sample['theta_deg'],
                     mpmath_55_vs_70_m=sample['mpmath_55_vs_70_m']))
out=ROOT/'results/M4b2f_floors.csv'
with out.open('w',newline='') as f:
    w=csv.DictWriter(f,rows[0].keys(),lineterminator='\n');w.writeheader();w.writerows(rows)
with out.open() as f:assert len(list(csv.DictReader(f)))==8
print(out.read_text())

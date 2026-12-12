"""List the 39 failures, derive multi-angle floors, and classify mpmath errors."""
import csv
import math
import sys
from collections import Counter
from pathlib import Path
import numpy as np
ROOT=Path(__file__).resolve().parent.parent
sys.path.insert(0,str(ROOT))
from scripts.m4b2g_floor import multi_angle_floor
from scripts.m4b2d_order import classify_order
from scripts.m4b2_downward import HEIGHTS

def read(name):
    with (ROOT/'results'/name).open() as f:return list(csv.DictReader(f))
def write(name,rows):
    with (ROOT/'results'/name).open('w',newline='') as f:
        w=csv.DictWriter(f,rows[0].keys(),lineterminator='\n');w.writeheader();w.writerows(rows)
    with (ROOT/'results'/name).open() as f:assert len(list(csv.DictReader(f)))==len(rows)

fail=[r for r in read('M4b2f_orders_500_1000.csv') if r['classification']=='fail']
mp={(float(r['h_asl_m']),float(r['theta_deg'])):r for r in read('M4b2g_mpmath_failures.csv')}
oldfloors={float(r['h_asl_m']):r for r in read('M4b2f_floors.csv')}
with np.load('/tmp/tbr_m4b2e/downward_500.npz',allow_pickle=False) as z:x500=z['xi_nodes']
with np.load('/tmp/tbr_m4b2e/downward_1000.npz',allow_pickle=False) as z:x1000=z['xi_nodes']
cells={}
for n in (500,1000):
    cells[n]={(float(r['h_asl_m']),float(r['theta_deg'])):r for r in read(f'M4b2f_cells_{n}.csv')}
floors=[]; floor_by_h={}
for h in HEIGHTS:
    o=oldfloors[float(h)];samples=[float(r['tracer_vs_mpmath_m']) for (hh,_),r in mp.items() if hh==h]
    mpmax=max([float(o['mpmath_reference_difference_m'])]+samples)
    floor=(multi_angle_floor(o['tolerance_pair_m'],o['tracer_retrace_m'],samples+[float(o['mpmath_reference_difference_m'])])
           if len(samples)>=5 else float(o['floor_m']))
    floor_by_h[float(h)]=floor
    floors.append(dict(h_asl_m=h,tolerance_pair_m=o['tolerance_pair_m'],tracer_retrace_m=o['tracer_retrace_m'],
                       mpmath_max_m=mpmax,mpmath_new_angles=len(samples),floor_m=floor))
write('M4b2g_floors.csv',floors)
rows=[]
for r in fail:
    h=float(r['h_asl_m']);theta=float(r['theta_deg']);j=int(np.flatnonzero(HEIGHTS==h)[0]);new=floor_by_h[h];old=oldfloors[h]
    c5=cells[500][(h,theta)];c1=cells[1000][(h,theta)];m=mp[(h,theta)]
    e5=float(r['previous_error_m']);e1=float(r['error_m']);em5=float(m['position_error_m_500']);em1=float(m['position_error_m_1000']);em2=float(m['position_error_m_2000'])
    c01,o01=classify_order(em5,em1,new);c12,o12=classify_order(em1,em2,new)
    rows.append(dict(h_asl_m=h,theta_deg=theta,xi=c1['xi'],
                     intervals_500=c5['node_intervals_from_edge'],intervals_1000=c1['node_intervals_from_edge'],
                     edge_spacing_500=x500[j,1]-x500[j,0],edge_spacing_1000=x1000[j,1]-x1000[j,0],
                     control_error_500_um=e5*1e6,control_error_1000_um=e1*1e6,
                     old_floor_m=old['floor_m'],tolerance_pair_m=old['tolerance_pair_m'],
                     independent_tracer_m=old['tracer_retrace_m'],prior_mpmath_m=old['mpmath_reference_difference_m'],
                     new_mpmath_max_m=next(x['mpmath_max_m'] for x in floors if x['h_asl_m']==h),new_floor_m=new,
                     control_error_over_new_floor_500=e5/new,control_error_over_new_floor_1000=e1/new,
                     measured_control_order=r['order'],mp_error_500_um=em5*1e6,mp_error_1000_um=em1*1e6,
                     mp_error_2000_um=em2*1e6,mp_error_over_floor_500=em5/new,mp_error_over_floor_1000=em1/new,
                     mp_error_over_floor_2000=em2/new,order_500_1000='' if o01 is None else o01,
                     order_status_500_1000=c01,order_1000_2000='' if o12 is None else o12,
                     order_status_1000_2000=c12,in_band=bool(91.4<=theta<=91.62)))
write('M4b2g_failures.csv',rows)
for n in ('500','1000','2000'):
 print('n',n,'<=10F',sum(float(r[f'mp_error_over_floor_{n}'])<=10 for r in rows),'>10F',sum(float(r[f'mp_error_over_floor_{n}'])>10 for r in rows))
for k in ('order_status_500_1000','order_status_1000_2000'):
 print(k,Counter(r[k] for r in rows))
print('height counts',Counter(r['h_asl_m'] for r in rows))
for h in (2500.,2900.):
 sub=[r for r in rows if r['h_asl_m']==h]
 print(h,'theta',min(r['theta_deg'] for r in sub),max(r['theta_deg'] for r in sub),
       'xi',min(float(r['xi']) for r in sub),max(float(r['xi']) for r in sub),
       'intervals1000',min(float(r['intervals_1000']) for r in sub),max(float(r['intervals_1000']) for r in sub),
       'band',sum(r['in_band'] for r in sub))

"""Compare identical downward stencils and maps in float64 and 60-digit arithmetic."""
import bisect
import csv
import math
import sys
from pathlib import Path
import mpmath as mp
import numpy as np
ROOT=Path(__file__).resolve().parent.parent
sys.path.insert(0,str(ROOT))
from scripts.m4b2h_math import solve,q,qo,model,extinction,R
from scripts.m4b2_downward import HEIGHTS
from tbr.backward_table import lagrange4

CASES=[(2500.,90.98997493734336,'worst'),(2500.,91.03997493734336,'nearby'),
       (2900.,90.41353383458646,'worst'),(2900.,90.46353383458646,'nearby')]

def lagrange_mp(xs,ys,x):
    return sum(ys[k]*mp.fprod((x-xs[j])/(xs[k]-xs[j]) for j in range(4) if j!=k) for k in range(4))
def write(name,rows):
    out=ROOT/'results'/name
    with out.open('w',newline='') as f:
        w=csv.DictWriter(f,rows[0].keys(),lineterminator='\n');w.writeheader();w.writerows(rows)
    with out.open() as f:assert len(list(csv.DictReader(f)))==len(rows)

tables={}
for n in (500,1000,2000):
    with np.load(f'/tmp/tbr_m4b2e/downward_{n}.npz',allow_pickle=False) as z:
        tables[n]={k:z[k] for k in z.files}
rows=[];node_rows=[];bounds=[]
for h,theta,kind in CASES:
    j=int(np.flatnonzero(HEIGHTS==h)[0]);truth=solve(h,theta=theta)
    refractive=[float(v)*1000 for v in model.alt_km if h<float(v)*1000<2944]
    extinction_edges=[float(v) for v in extinction.heights_m if h<float(v)<2944]
    bounds.append(dict(h_asl_m=h,theta_deg=theta,case=kind,source_h=h,observer_h=2944,
                       critical_theta_deg=math.degrees(math.acos(tables[500]['cos_critical'][j])),
                       refractivity_knots=';'.join(map(str,refractive)),
                       extinction_boundaries=';'.join(map(str,extinction_edges)),
                       path_crosses_boundary=bool(refractive or extinction_edges)))
    for n in (500,1000,2000):
        data=tables[n];xs=data['xi_nodes'][j];cc=float(data['cos_critical'][j]);
        x64=math.sqrt(cc-math.cos(math.radians(theta)))
        start=int(np.clip(np.searchsorted(xs,x64)-1,0,n-4))
        xmp=mp.sqrt(mp.mpf(cc)-mp.cos(mp.mpf(theta)*mp.pi/180))
        xnodes=[mp.mpf(float(xs[k])) for k in range(start,start+4)]
        y=[]
        for k in range(start,start+4):
            xi=mp.mpf(float(xs[k]));ct=mp.mpf(cc)-xi*xi
            v=solve(h,cosine=ct);y.append(v['phi'])
            node_rows.append(dict(h_asl_m=h,theta_deg=theta,case=kind,nodes_per_height=n,
                                  node_index=k,xi=float(xs[k]),node_theta_deg=mp.nstr(mp.acos(ct)*180/mp.pi,20),
                                  turning_h_asl_m=mp.nstr(v['turning_h'],20),
                                  reaches_source_before_turn=bool(v['turning_h']<h),
                                  phi_mp=mp.nstr(v['phi'],30),stored_phi=float(data['values'][j,k,0])))
        exact=lagrange_mp(xnodes,y,xmp)
        vector=np.zeros(n);vector[start:start+4]=[float(v) for v in y]
        arithmetic64=lagrange4(xs,vector,x64)
        exact_err=abs(exact-truth['phi'])*(R+h)
        float_err=abs(mp.mpf(arithmetic64)-truth['phi'])*(R+h)
        # Independently recompute the Chebyshev grid and map at high precision.
        cm=-mp.sqrt(1-(q(mp.mpf(h))/qo)**2)
        xmax=mp.sqrt(cm-mp.cos(95*mp.pi/180))
        idealnodes=[xmax*(1-mp.cos(mp.pi*k/(n-1)))/2 for k in range(n)]
        xideal=mp.sqrt(cm-mp.cos(mp.mpf(theta)*mp.pi/180))
        idealstart=max(0,min(n-4,bisect.bisect_left(idealnodes,xideal)-1))
        ix=idealnodes[idealstart:idealstart+4]
        iy=[solve(h,cosine=cm-v*v)['phi'] for v in ix]
        ideal=lagrange_mp(ix,iy,xideal)
        rows.append(dict(h_asl_m=h,theta_deg=theta,case=kind,nodes_per_height=n,
                         stencil_start=start,ideal_stencil_start=idealstart,
                         fractional_cell=(x64-xs[start])/(xs[start+1]-xs[start]),
                         nodal_product=mp.nstr(mp.fprod(xmp-u for u in xnodes),25),
                         interpolation_error_over_product=mp.nstr((exact-truth['phi'])/mp.fprod(xmp-u for u in xnodes),20),
                         xi_float64=x64,xi_50digit=mp.nstr(xmp,30),
                         interpolation_only_50digit_m=mp.nstr(exact_err,18),
                         interpolation_only_float64_m=mp.nstr(float_err,18),
                         float_vs_50digit_m=mp.nstr(abs(mp.mpf(arithmetic64)-exact)*(R+h),18),
                         ideal_50digit_grid_error_m=mp.nstr(abs(ideal-truth['phi'])*(R+h),18)))
        print(h,theta,n,'mp',mp.nstr(exact_err,8),'float',mp.nstr(float_err,8),
              'arithmetic',mp.nstr(abs(mp.mpf(arithmetic64)-exact)*(R+h),8),flush=True)
write('M4b2h_interpolation.csv',rows);write('M4b2h_interpolation_nodes.csv',node_rows);write('M4b2h_boundaries.csv',bounds)

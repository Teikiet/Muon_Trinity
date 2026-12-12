"""50-digit sea-level endpoint references for the 2000-node xi grid."""
import csv
import math
import sys
from functools import lru_cache
from pathlib import Path
import mpmath as mp
import numpy as np
ROOT=Path(__file__).resolve().parent.parent
sys.path.insert(0,str(ROOT))
from tbr.atmosphere import Extinction, EARTH_RADIUS_M
from tbr.backward_table import DownwardTable
from tbr.exact_tracer import C_LIGHT
from tbr.model import make_model
from tbr.paths import ABS_FILE

mp.mp.dps=50
ex=Extinction.from_file(ABS_FILE);model=make_model('primary',ex,400.)
t=DownwardTable(model,ex,n_p=4,heights=[0.])
R=mp.mpf(EARTH_RADIUS_M); HOBS=mp.mpf(2944); C=mp.mpf(C_LIGHT)
knots=[mp.mpf(v)*1000 for v in model.alt_km]
y=[mp.mpf(v) for v in model.lnN]; c=[mp.mpf(v) for v in model.c]
N0=mp.exp(y[0]);ng=1+N0

def refr(h):
    k=min(max(int(np.searchsorted(model.alt_km,float(h)/1000,side='right'))-1,0),len(knots)-2)
    x=h/1000; x1=knots[k]/1000; x2=knots[k+1]/1000; w=x2-x1
    a=(x2-x)/w;b=(x-x1)/w
    s=a*y[k]+b*y[k+1]+((a**3-a)*c[k]+(b**3-b)*c[k+1])*w*w/3
    return mp.exp(s)

qg=R*ng; qo=(R+HOBS)*(1+refr(HOBS));cc=-mp.sqrt(1-(qg/qo)**2)
xi_max=math.sqrt(t.cos_critical[0]-math.cos(math.radians(95.)))
xis=[(f'node_{i}',xi_max*(1-math.cos(math.pi*i/1999))/2) for i in range(6)]
xis += [(f'probe_{x:g}',x) for x in (1e-8,2e-8,1e-7,5e-7,1e-6)]
rows=[]
for name,x in xis:
    xi=mp.mpf(x); ct=cc-xi*xi
    p=qo*mp.sqrt(1-ct*ct)
    D=qo*qo*xi*xi*(xi*xi-2*cc)
    gap=D/((qg+p)*ng); v0=mp.sqrt(gap)
    bounds=[v0,mp.sqrt(gap+1000),mp.sqrt(gap+2000),mp.sqrt(gap+HOBS)]
    if v0>0:
        bounds.insert(1,min(v0*16,bounds[1]))
    bounds=sorted(set(bounds))
    @lru_cache(maxsize=100000)
    def base(v):
        h=v*v-gap
        N=refr(max(mp.mpf('0'),h));r=R+h
        dq=ng*(h+gap)+r*(N-N0)
        if v==0:
            _,d1,_=model.N_and_derivs(1e-8)
            qp=1+N0+R*mp.mpf(d1)
            ds=2*qg/mp.sqrt(2*qg*qp)
            return ds,ds/R,(1+N0)*ds
        root=mp.sqrt(dq*(2*p+dq));q=p+dq
        ds=2*q*v/root
        return ds,2*p*v/(r*root),(1+N)*ds
    totals=[mp.mpf(0)]*4
    for lo,hi in zip(bounds[:-1],bounds[1:]):
        mid=(lo*lo+hi*hi)/2-gap; alpha=mp.mpf(ex.alpha(400.,float(mid)))
        for k in range(3):
            totals[k]+=mp.quad(lambda v:base(v)[k], [lo,hi])
        totals[3]+=alpha*mp.quad(lambda v:base(v)[0],[lo,hi])
    old_ct=float(t.cos_critical[0])-x*x
    old_p=t.q_obs*math.sqrt(max(0.,1-old_ct*old_ct))
    old_rt=t.turning_radius(old_p) if x else t.r_ground
    old_gap=t.r_ground-old_rt
    analytic_gap=t.sea_level_gap(x)
    measured=[]; status=[]; fixed=[]; fixed_status=[]
    for tol in (1e-12,1e-13):
        try:
            t.quadrature_rtol=tol
            measured.append(t._downward_integrate(old_rt,old_p,math.sqrt(max(0.,old_gap)),math.sqrt(t.r_obs-old_rt)))
            status.append('ok')
        except ArithmeticError as e:
            measured.append(None);status.append(str(e))
        try:
            fixed.append(t._downward_integrate(old_rt,old_p,math.sqrt(analytic_gap),
                         math.sqrt(2944.+analytic_gap),ground_gap=analytic_gap))
            fixed_status.append('ok')
        except ArithmeticError as e:
            fixed.append(None);fixed_status.append(str(e))
    row=dict(name=name,xi=x,reference_gap_m=mp.nstr(gap,25),old_gap_m=old_gap,
             old_gap_relative_error='' if gap==0 else mp.nstr((mp.mpf(old_gap)-gap)/gap,12),
             analytic_gap_m=analytic_gap,
             analytic_gap_relative_error='' if gap==0 else mp.nstr((mp.mpf(analytic_gap)-gap)/gap,12),
             L_m=mp.nstr(totals[0],25),Phi_rad=mp.nstr(totals[1],25),
             time_ns=mp.nstr(totals[2]/C*mp.mpf('1e9'),25),tau=mp.nstr(totals[3],25))
    for tol,value,st in zip(('1e-12','1e-13'),measured,status):
        row[f'status_{tol}']=st
        row[f'L_error_m_{tol}']='' if value is None else float(abs(mp.mpf(value[1])-totals[0]))
        row[f'position_error_m_{tol}']='' if value is None else float(abs(mp.mpf(value[0])-totals[1])*R)
        row[f'time_error_ps_{tol}']='' if value is None else float(abs(mp.mpf(value[2])-totals[2])/C*mp.mpf('1e12'))
        row[f'tau_error_{tol}']='' if value is None else float(abs(mp.mpf(value[3])-totals[3]))
    for tol,value,st in zip(('1e-12','1e-13'),fixed,fixed_status):
        row[f'fixed_status_{tol}']=st
        row[f'fixed_L_error_m_{tol}']='' if value is None else float(abs(mp.mpf(value[1])-totals[0]))
        row[f'fixed_position_error_m_{tol}']='' if value is None else float(abs(mp.mpf(value[0])-totals[1])*R)
        row[f'fixed_time_error_ps_{tol}']='' if value is None else float(abs(mp.mpf(value[2])-totals[2])/C*mp.mpf('1e12'))
        row[f'fixed_tau_error_{tol}']='' if value is None else float(abs(mp.mpf(value[3])-totals[3]))
    rows.append(row);print(name,'gap',row['reference_gap_m'],'errors',row['fixed_position_error_m_1e-12'],row['fixed_time_error_ps_1e-12'],row['fixed_tau_error_1e-12'],flush=True)
out=ROOT/'results/M4b2e_reference.csv'
with out.open('w',newline='') as f:
 w=csv.DictWriter(f,rows[0].keys(),lineterminator='\n');w.writeheader();w.writerows(rows)
with out.open() as f: assert len(list(csv.DictReader(f)))==len(rows)==11

for row in rows:
    for tol in ('1e-12', '1e-13'):
        if (row[f'fixed_status_{tol}'] != 'ok' or
            row[f'fixed_position_error_m_{tol}'] >= 1e-6 or
            row[f'fixed_time_error_ps_{tol}'] >= .01 or
            row[f'fixed_tau_error_{tol}'] >= 1e-9):
            raise SystemExit(f'mpmath reference acceptance failed: {row["name"]}, {tol}')

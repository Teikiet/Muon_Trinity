"""High-precision checks of every failing ray and worst-cell stencils."""
import csv
import math
import sys
from pathlib import Path
import mpmath as mp
import numpy as np
ROOT=Path(__file__).resolve().parent.parent
sys.path.insert(0,str(ROOT))
from scripts.m4b2_downward import ANGLES,HEIGHTS
from scripts.m4b2g_floor import multi_angle_floor
from tbr.atmosphere import Extinction,EARTH_RADIUS_M
from tbr.backward_table import DownwardTable,lagrange4
from tbr.exact_tracer import C_LIGHT
from tbr.model import make_model
from tbr.paths import ABS_FILE

mp.mp.dps=60
ex=Extinction.from_file(ABS_FILE);model=make_model('primary',ex,400.)
with np.load('/tmp/tbr_m4b2f_controls_all.npz',allow_pickle=False) as z:control=z['control']
with (ROOT/'results/M4b2f_orders_500_1000.csv').open() as f:
    failed=[r for r in csv.DictReader(f) if r['classification']=='fail']
assert len(failed)==39
with (ROOT/'results/M4b2f_floors.csv').open() as f:
    oldfloors={float(r['h_asl_m']):r for r in csv.DictReader(f)}
with (ROOT/'results/M4b2f_mpmath_samples.csv').open() as f:
    prior_mp={float(r['h_asl_m']):r for r in csv.DictReader(f)}
tables={}
for n in (500,1000,2000):
    with np.load(f'/tmp/tbr_m4b2e/downward_{n}.npz',allow_pickle=False) as z:
        table=DownwardTable(model,ex,n_p=4,heights=HEIGHTS)
        table.n_p=n;table.values=z['values'];table.xi_nodes=z['xi_nodes'];table.cos_critical=z['cos_critical']
        tables[n]=table

R=mp.mpf(EARTH_RADIUS_M);H=mp.mpf(2944);C=mp.mpf(C_LIGHT)
ys=[mp.mpf(x) for x in model.lnN];cs=[mp.mpf(x) for x in model.c];knots=[mp.mpf(x) for x in model.alt_km]
def N(h):
    if h<=0:return mp.exp(ys[0])
    x=h/1000;k=min(max(int(np.searchsorted(model.alt_km,float(x),side='right'))-1,0),len(knots)-2)
    w=knots[k+1]-knots[k];a=(knots[k+1]-x)/w;b=(x-knots[k])/w
    return mp.exp(a*ys[k]+b*ys[k+1]+((a**3-a)*cs[k]+(b**3-b)*cs[k+1])*w*w/3)
def q(h):return (R+h)*(1+N(h))
qo=q(H);qg=q(mp.mpf(0))
def solve(h,theta=None,cosine=None):
    p=qo*(mp.sin(mp.mpf(theta)*mp.pi/180) if cosine is None else mp.sqrt(1-cosine*cosine))
    if p<=qg:ht=p/(1+N(0))-R
    else:
        lo=mp.mpf(0);hi=mp.mpf(h)
        if q(hi)<p:raise ValueError(f'unreachable reference {theta}, {h}')
        for _ in range(245):
            mid=(lo+hi)/2
            if q(mid)<p:lo=mid
            else:hi=mid
        ht=(lo+hi)/2
    va=mp.sqrt(max(mp.mpf(0),mp.mpf(h)-ht));vb=mp.sqrt(H-ht)
    bounds=[va,vb]
    for hh in sorted(set([float(v)*1000 for v in model.alt_km]+list(ex.heights_m))):
        if h<hh<2944:bounds.append(mp.sqrt(mp.mpf(hh)-ht))
    bounds=sorted(set(bounds));phi=mp.mpf(0);Lopt=mp.mpf(0);tau=mp.mpf(0)
    def parts(v):
        hh=ht+v*v;radius=R+hh;nn=1+N(hh);qq=radius*nn;g=mp.sqrt((qq-p)*(qq+p))
        return 2*p*v/(radius*g),2*nn*qq*v/g,2*qq*v/g
    for a,b in zip(bounds[:-1],bounds[1:]):
        alpha=mp.mpf(ex.alpha(400.,float(ht+(a*a+b*b)/2)))
        phi+=mp.quad(lambda v:parts(v)[0],[a,b])
        Lopt+=mp.quad(lambda v:parts(v)[1],[a,b])
        tau+=alpha*mp.quad(lambda v:parts(v)[2],[a,b])
    radius=R+mp.mpf(h)
    return dict(phi=phi,Lopt=Lopt,tau=tau,x=radius*mp.cos(phi),z=radius*mp.sin(phi))
def write(name,rows):
    with (ROOT/'results'/name).open('w',newline='') as f:
        w=csv.DictWriter(f,rows[0].keys(),lineterminator='\n');w.writeheader();w.writerows(rows)
    with (ROOT/'results'/name).open() as f:assert len(list(csv.DictReader(f)))==len(rows)

refs={};samples=[];errors_by_h={2500.:[],2900.:[]}
for number,r in enumerate(failed,1):
    h=float(r['h_asl_m']);theta=float(r['theta_deg']);i=int(np.argmin(abs(ANGLES-theta)));j=int(np.flatnonzero(HEIGHTS==h)[0])
    answer=solve(h,theta=theta);refs[(h,theta)]=answer;c=control[i,j]
    diff=mp.sqrt((mp.mpf(float(c[0]))-answer['x'])**2+(mp.mpf(float(c[2]))-answer['z'])**2)
    errors_by_h[h].append(float(diff))
    rec=dict(h_asl_m=h,theta_deg=theta,reference_x_m=mp.nstr(answer['x'],25),
             reference_z_m=mp.nstr(answer['z'],25),reference_Lopt_m=mp.nstr(answer['Lopt'],25),
             reference_tau=mp.nstr(answer['tau'],25),tracer_vs_mpmath_m=mp.nstr(diff,18),
             tracer_time_error_ps=mp.nstr(abs(mp.mpf(float(c[6]))-answer['Lopt'])/C*10**12,18),
             tracer_tau_error=mp.nstr(abs(mp.mpf(float(c[7]))-answer['tau']),18))
    for n in (500,1000,2000):
        result=tables[n].lookup(theta,h)
        if not result['valid']:raise RuntimeError(f'valid mpmath ray refused {n}, {theta}, {h}')
        e=mp.sqrt((mp.mpf(float(result['E'][0]))-answer['x'])**2+(mp.mpf(float(result['E'][2]))-answer['z'])**2)
        rec[f'position_error_m_{n}']=mp.nstr(e,18)
        rec[f'raw_time_error_ns_{n}']=mp.nstr(abs(mp.mpf(float(result['Lopt']))-answer['Lopt'])/C*10**9,18)
        rec[f'tau_ratio_{n}']=mp.nstr(mp.mpf(float(result['tau']))/answer['tau'],18)
    samples.append(rec)
    if number%10==0:print('mpmath reference cells',number,'/39',flush=True)
write('M4b2g_mpmath_failures.csv',samples)
newfloor={}
for h in (2500.,2900.):
    f=oldfloors[h];mp_errors=errors_by_h[h]+[float(f['mpmath_reference_difference_m'])]
    newfloor[h]=multi_angle_floor(f['tolerance_pair_m'],f['tracer_retrace_m'],mp_errors)
print('new floors',newfloor,flush=True)

stencils=[];diagnostics=[]
for h in (2500.,2900.):
    group=[r for r in samples if float(r['h_asl_m'])==h]
    mp_worst=max(group,key=lambda r:float(r['position_error_m_1000']))
    control_worst=max((r for r in failed if float(r['h_asl_m'])==h),key=lambda r:float(r['error_m']))
    for kind, theta in (('control_worst',float(control_worst['theta_deg'])),
                        ('mpmath_worst',float(mp_worst['theta_deg']))):
        answer=refs[(h,theta)];j=int(np.flatnonzero(HEIGHTS==h)[0])
        for n in (500,1000):
            table=tables[n];x=math.sqrt(table.cos_critical[j]-math.cos(math.radians(theta)));xs=table.xi_nodes[j]
            start=int(np.clip(np.searchsorted(xs,x)-1,0,n-4));nodephi=[]
            for k in range(start,start+4):
                xi=float(xs[k]);ct=mp.mpf(float(table.cos_critical[j]))-mp.mpf(xi)**2
                v=solve(h,cosine=ct);nodephi.append(float(v['phi']))
                stored=table.values[j,k];err=abs(mp.mpf(float(stored[0]))-v['phi'])*(R+h)
                stencils.append(dict(h_asl_m=h,query_type=kind,query_theta_deg=theta,nodes_per_height=n,node_index=k,xi=xi,
                                     theta_deg=mp.nstr(mp.acos(ct)*180/mp.pi,18),
                                     node_position_error_m=mp.nstr(err,18),
                                     node_time_error_ps=mp.nstr(abs(mp.mpf(float(stored[2]))-v['Lopt'])/C*10**12,18),
                                     node_tau_error=mp.nstr(abs(mp.mpf(float(stored[3]))-v['tau']),18),
                                     stored_phi=repr(float(stored[0])),reference_phi=mp.nstr(v['phi'],25)))
            interp_ref=lagrange4(xs,np.array([float(nodephi[k-start]) if start<=k<start+4 else 0. for k in range(n)]),x)
            interp_stored=lagrange4(xs,table.values[j,:,0],x)
            diagnostics.append(dict(h_asl_m=h,query_type=kind,query_theta_deg=theta,nodes_per_height=n,
                                    interpolation_only_m=abs(interp_ref-float(answer['phi']))*(EARTH_RADIUS_M+h),
                                    interpolated_node_error_m=abs(interp_stored-interp_ref)*(EARTH_RADIUS_M+h),
                                    total_phi_error_m=abs(interp_stored-float(answer['phi']))*(EARTH_RADIUS_M+h),
                                    floor_m=newfloor[h]))
write('M4b2g_stencil_nodes.csv',stencils);write('M4b2g_stencil_summary.csv',diagnostics)

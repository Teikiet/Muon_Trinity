#!/usr/bin/env python3
"""Measure sphere-to-plane straight-continuation error for candidate C8 bins.

Sample is the six rows of the reference convergence study. Each bin is an upper
edge, so descending rays normally reach it before their own observation plane.
The extra error compares straight and DOPRI5 continuation from the *same C8
sphere state*. A bin width is qualified only if every sampled ray has an
admitted continuation and both measured errors are under 1 mm. This does not
qualify C8 transport itself or the full record.
"""
import argparse,csv,io,math,subprocess,sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
import numpy as np
from scipy.integrate import solve_ivp
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT))
from tbr.atmosphere import EARTH_RADIUS_M
from tbr.model import make_model

R=EARTH_RADIUS_M

def group_run(task):
    width,edge,entries,driver,profile=task
    queries=''.join(' '.join(format(float(v),'.17g') for v in [*r['launch'],*r['direction'],1.,1.])+'\n' for r in entries)
    cp=subprocess.run([str(driver),str(profile),format(edge,'.17g')],input=queries,text=True,capture_output=True,check=True)
    results=list(csv.DictReader(io.StringIO(cp.stdout)))
    if len(results)!=len(entries):raise RuntimeError('driver output length mismatch')
    model=make_model('primary'); out=[]
    for item,c8 in zip(entries,results):
        row=dict(width_m=width,bin_altitude_m=edge,record_row=item['row'],observation_altitude_m=item['obs'],zenith_deg=item['zenith'],c8_status=c8['status'],continuation_status='not-run',extension_m='',straight_vs_dopri_landing_m='',straight_vs_dopri_optical_m='')
        if c8['status']!='hit':out.append(row);continue
        point=np.array([float(c8[k]) for k in ('x_m','y_m','z_m')]); u=np.array([float(c8[k]) for k in ('dx','dy','dz')]); normal=item['normal'];center=item['center']
        den=np.dot(u,normal)
        if abs(den)<1e-12:row['continuation_status']='parallel';out.append(row);continue
        length=float(np.dot(center-point,normal)/den)
        row['extension_m']=length
        if length<0:row['continuation_status']='backward';out.append(row);continue
        end=point+length*u
        n0=1+model.N_and_dNdh(np.linalg.norm(point)-R)[0];n1=1+model.N_and_dNdh(np.linalg.norm(end)-R)[0]
        def fun(_,y):
            pos=point+y[:3];radius=np.linalg.norm(pos); N,dn=model.N_and_dNdh(radius-R);d=y[3:6];grad=dn*pos/radius
            return np.r_[d,(grad-d*np.dot(d,grad))/(1+N),1+N]
        def plane(_,y):return np.dot(point-center,normal)+np.dot(y[:3],normal)
        plane.terminal=True
        sol=solve_ivp(fun,(0,max(1.0,2*length+1)),np.r_[np.zeros(3),u,0.],method='RK45',rtol=1e-12,atol=1e-11,max_step=1.0,events=plane)
        if not sol.success or len(sol.t_events[0])!=1:row['continuation_status']='ref-fail';out.append(row);continue
        y=sol.y_events[0][0]
        row.update(continuation_status='hit',straight_vs_dopri_landing_m=float(np.linalg.norm(point+y[:3]-end)),straight_vs_dopri_optical_m=float(y[6]-length*(n0+n1)/2))
        out.append(row)
    return out

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--driver',required=True,type=Path);p.add_argument('--profile',required=True,type=Path)
    p.add_argument('--workers',type=int,default=6);p.add_argument('--widths',type=float,nargs='+',default=[100,10,1,0.1])
    p.add_argument('--record',type=Path,default=ROOT/'random_photons_numba_with_returns.npz')
    p.add_argument('--rays',type=Path,default=ROOT/'results/M7a_height_bins_20261220.csv')
    p.add_argument('--summary',type=Path,default=ROOT/'results/M7a_height_bins_summary_20261220.csv')
    a=p.parse_args()
    with (ROOT/'results/M7a_convergence_level3_20261220.csv').open() as f:ids=[int(r['record_row']) for r in csv.DictReader(f)]
    with np.load(a.record) as z:
        entries=[]
        for i in ids:
            d=-np.array([z[f'end_dir_{k}'][i] for k in 'xyz']);d/=np.linalg.norm(d)
            normal=np.array([z[f'start_dir_{k}'][i] for k in 'xyz']);normal/=np.linalg.norm(normal)
            entries.append(dict(row=i,obs=float(z['obs_h_km'][i]*1000),zenith=float(z['zenith_deg'][i]),launch=np.array([z[f'end_{k}_km'][i]*1000 for k in 'xyz']),direction=d,center=np.array([z[f'start_{k}_km'][i]*1000 for k in 'xyz']),normal=normal))
    tasks=[]
    for width in a.widths:
        if width<=0:raise ValueError('bin width must be positive')
        groups={}
        for e in entries:
            edge=3000+math.ceil((e['obs']-3000)/width)*width
            groups.setdefault(edge,[]).append(e)
        tasks.extend((width,edge,group,a.driver.resolve(),a.profile.resolve()) for edge,group in groups.items())
    allrows=[]
    with ProcessPoolExecutor(max_workers=a.workers) as ex:
        for group in ex.map(group_run,tasks):
            allrows.extend(group);print('completed bin',group[0]['width_m'],group[0]['bin_altitude_m'],flush=True)
    fields=list(allrows[0])
    with a.rays.open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=fields);w.writeheader();w.writerows(allrows)
    with a.summary.open('w',newline='') as f:
        fields=['width_m','rays','c8_refused','continuation_refused_or_ref_fail','max_landing_extra_m','max_optical_extra_m','all_under_1mm']
        w=csv.DictWriter(f,fieldnames=fields);w.writeheader()
        for width in a.widths:
            subset=[r for r in allrows if r['width_m']==width];hits=[r for r in subset if r['continuation_status']=='hit']
            cr=sum(r['c8_status']!='hit' for r in subset);fail=len(subset)-cr-len(hits)
            imp=max((r['straight_vs_dopri_landing_m'] for r in hits),default=float('nan'));opt=max((abs(r['straight_vs_dopri_optical_m']) for r in hits),default=float('nan'))
            w.writerow(dict(width_m=width,rays=len(subset),c8_refused=cr,continuation_refused_or_ref_fail=fail,max_landing_extra_m=imp,max_optical_extra_m=opt,all_under_1mm=cr==0 and fail==0 and imp<.001 and opt<.001))
if __name__=='__main__':main()

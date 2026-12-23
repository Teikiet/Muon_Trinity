#!/usr/bin/env python3
"""Explore C8's un-routed >90 degree queries, independently of failed gate A.

Uses the primary profile and 1 m spheres: lower edge for emitters below the
observer and upper edge for emitters above it. Comparisons are
against the saved backward-traced records, not freshly converged forward DOPRI5;
straight continuation is an approximation. No result qualifies gate A.
"""
import argparse, collections, csv, io, math, subprocess, sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT))
from tbr.atmosphere import EARTH_RADIUS_M
from tbr.model import make_model


def worker(task):
    edge, entries, driver, profile = task
    query=''.join(' '.join(format(float(v),'.17g') for v in [*e['launch'],*e['direction'],1.,1.])+'\n' for e in entries)
    cp=subprocess.run([driver,profile,str(edge)],input=query,text=True,capture_output=True,check=True)
    answers=list(csv.DictReader(io.StringIO(cp.stdout)))
    if len(answers)!=len(entries):raise RuntimeError('wrong number of C8 answers')
    model=make_model('primary');out=[]
    for e,ans in zip(entries,answers):
        row=dict(record=e['record'],record_row=e['id'],bin_altitude_m=edge,zenith_deg=e['zenith'],source_height_km=e['height'],observer_height_km=e['obs'],path_km=e['path']/1000,geometry=e['geometry'],c8_status=ans['status'],reference_status='hit' if e['reached'] else 'ref-fail',plane_status='not-run',extension_m='',landing_error_m='',optical_error_m='')
        if ans['status']=='hit':
            point=np.array([float(ans[k]) for k in ('x_m','y_m','z_m')]);u=np.array([float(ans[k]) for k in ('dx','dy','dz')]);den=float(np.dot(u,e['normal']))
            if abs(den)<1e-12:row['plane_status']='parallel'
            else:
                length=float(np.dot(e['center']-point,e['normal'])/den);row['extension_m']=length
                if length<0:row['plane_status']='backward'
                else:
                    end=point+length*u
                    n0=1+model.N_and_dNdh(np.linalg.norm(point)-EARTH_RADIUS_M)[0];n1=1+model.N_and_dNdh(np.linalg.norm(end)-EARTH_RADIUS_M)[0]
                    row['plane_status']='hit'
                    if e['reached'] and np.isfinite(e['optical']):
                        row['landing_error_m']=float(np.linalg.norm(end-e['center']))
                        row['optical_error_m']=float(ans['optical_path_m'])+length*(n0+n1)/2-e['optical']
        out.append(row)
    return edge,out


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--driver',required=True,type=Path);p.add_argument('--profile',required=True,type=Path)
    p.add_argument('--workers',type=int,default=6);p.add_argument('--tag',default='20261223')
    p.add_argument('--bins',type=int,nargs='*',help='Restrict bins for a smoke test')
    a=p.parse_args(); groups={}
    names=('random_photons_numba_with_returns.npz','random_photons_exact.npz')
    for name in names:
        with np.load(ROOT/name) as archive:
            r={key:archive[key] for key in archive.files}
            hp=r['end_h_km'];xp=r['end_x_meridian_km'];obs=r['obs_h_km'];theta=r['zenith_deg']
            ids=np.flatnonzero((hp>=1.6)&(hp<=119.9)&(xp>=1)&(xp<=2000)&(theta>90))
            for i in ids:
                b=int(math.ceil(obs[i]*1000-3000))
                if a.bins is not None and b not in a.bins:continue
                direction=-np.array([r[f'end_dir_{k}'][i] for k in 'xyz']);direction/=np.linalg.norm(direction)
                normal=np.array([r[f'start_dir_{k}'][i] for k in 'xyz']);normal/=np.linalg.norm(normal)
                e=dict(record=name,id=int(i),zenith=float(theta[i]),height=float(hp[i]),obs=float(obs[i]),path=float(r['path_length_km'][i])*1000,optical=float(r['path_length_optical_km'][i])*1000,reached=bool(r['reached'][i]),geometry='source-above-observer' if hp[i]>=obs[i] else 'source-below-observer',launch=np.array([r[f'end_{k}_km'][i]*1000 for k in 'xyz']),direction=direction,center=np.array([r[f'start_{k}_km'][i]*1000 for k in 'xyz']),normal=normal)
                edge=3000+b-(1 if e['geometry']=='source-below-observer' else 0)
                groups.setdefault(edge,[]).append(e)
    tasks=[(edge,es,str(a.driver.resolve()),str(a.profile.resolve())) for edge,es in sorted(groups.items())]
    rows=[]
    with ProcessPoolExecutor(max_workers=a.workers) as ex:
        for b,result in ex.map(worker,tasks):rows.extend(result);print('completed sphere altitude',b,'rows',len(result),flush=True)
    if not rows:raise RuntimeError('no selected photons')
    for name,label in zip(names,('canonical','exact')):
        selected=[r for r in rows if r['record']==name]
        if not selected:continue
        path=ROOT/'results'/f'M7a_gt90_{label}_{a.tag}.csv'
        with path.open('w',newline='') as f:
            w=csv.DictWriter(f,fieldnames=list(selected[0]));w.writeheader();w.writerows(selected)
    summary=[]
    for name in names:
        for geom in ('all','source-above-observer','source-below-observer'):
            subset=[r for r in rows if r['record']==name and (geom=='all' or r['geometry']==geom)]
            if not subset:continue
            c8=collections.Counter(r['c8_status'] for r in subset);planes=collections.Counter(r['plane_status'] for r in subset)
            errors=np.array([abs(r['optical_error_m']) for r in subset if r['optical_error_m']!=''])
            summary.append(dict(record=name,geometry=geom,photons=len(subset),c8_hits=c8.pop('hit',0),c8_refusal_reasons=';'.join(f'{k}:{v}' for k,v in sorted(c8.items())),plane_hits=planes.get('hit',0),plane_refusal_reasons=';'.join(f'{k}:{v}' for k,v in sorted(planes.items()) if k not in ('hit','not-run')),scored=len(errors),optical_over_3cm=int(np.count_nonzero(errors>0.03)),max_optical_error_m=float(errors.max()) if len(errors) else ''))
    path=ROOT/'results'/f'M7a_gt90_summary_{a.tag}.csv'
    with path.open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(summary[0]));w.writeheader();w.writerows(summary)
    for row in summary:print(row,flush=True)
if __name__=='__main__':main()

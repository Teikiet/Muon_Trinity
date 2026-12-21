#!/usr/bin/env python3
"""C8 vs converged DOPRI5 for one record and one upper-edge height bin.

Output is incremental and resumable. A >3 cm answered result creates STOP in
work-dir; all bin jobs consult that marker. Aggregate only complete bins.
"""
import argparse,csv,json,os,subprocess,io,sys
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path
import numpy as np
from scipy.integrate import solve_ivp
ROOT=Path(__file__).resolve().parents[1];sys.path.insert(0,str(ROOT))
from tbr.atmosphere import EARTH_RADIUS_M
from tbr.model import make_model
R=EARTH_RADIUS_M

def init_worker(stop):
    global MODEL,STOP
    MODEL=make_model('primary');STOP=Path(stop)

def reference(task):
    if STOP.exists():return None
    i,launch,direction,center,normal,ground,top,c8,edge=task
    def rhs(_,y):
        pos=launch+y[:3];radius=np.linalg.norm(pos);n,dn=MODEL.N_and_dNdh(radius-R);u=y[3:6];grad=dn*pos/radius
        return np.r_[u,(grad-u*np.dot(u,grad))/(1+n),1+n]
    def plane(_,y):return np.dot(launch-center,normal)+np.dot(y[:3],normal)
    def ground_event(_,y):return np.linalg.norm(launch+y[:3])-R-ground
    def top_event(_,y):return np.linalg.norm(launch+y[:3])-R-top
    plane.terminal=ground_event.terminal=top_event.terminal=True
    ground_event.direction=-1;top_event.direction=1
    sol=solve_ivp(rhs,(0,3e6),np.r_[np.zeros(3),direction,0.],method='RK45',rtol=1e-12,atol=1e-11,max_step=1.,events=(plane,ground_event,top_event))
    res=dict(record_row=i,bin_altitude_m=edge,c8_status=c8['status'],reference_status='ref-fail',outcome='ref-fail',landing_error_m='',optical_error_m='',extension_m='')
    if not sol.success or len(sol.t_events[0])!=1:return res
    res['reference_status']='hit'
    if c8['status']!='hit':res['outcome']='refused';return res
    point=np.array([float(c8[k]) for k in ('x_m','y_m','z_m')]);u=np.array([float(c8[k]) for k in ('dx','dy','dz')]);den=np.dot(u,normal)
    if abs(den)<1e-12:res['c8_status']='route-plane-parallel';res['outcome']='refused';return res
    extension=float(np.dot(center-point,normal)/den);res['extension_m']=extension
    if extension<0:res['c8_status']='route-backward-plane';res['outcome']='refused';return res
    end=point+extension*u
    n0=1+MODEL.N_and_dNdh(np.linalg.norm(point)-R)[0];n1=1+MODEL.N_and_dNdh(np.linalg.norm(end)-R)[0]
    y=sol.y_events[0][0];landing=float(np.linalg.norm(end-(launch+y[:3])))
    error=float(c8['optical_path_m'])+extension*(n0+n1)/2-y[6]
    res.update(landing_error_m=landing,optical_error_m=error,outcome='fail' if abs(error)>0.03 else 'pass')
    return res

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--driver',type=Path,required=True);p.add_argument('--profile',type=Path,required=True)
    p.add_argument('--record',choices=('canonical','exact'),required=True);p.add_argument('--bin',type=int,required=True)
    p.add_argument('--work-dir',type=Path,required=True);p.add_argument('--workers',type=int,default=7)
    p.add_argument('--rows',type=int,nargs='*',help='Optional smoke-test record rows')
    a=p.parse_args();a.work_dir.mkdir(parents=True,exist_ok=True)
    if not 1<=a.bin<=100:raise ValueError('bin must be from 1 to 100')
    stop=a.work_dir/'STOP';out=a.work_dir/f'{a.record}_bin_{a.bin:03}.csv'
    if stop.exists():print('stopped by gate marker');return
    path=ROOT/('random_photons_numba_with_returns.npz' if a.record=='canonical' else 'random_photons_exact.npz')
    with np.load(path) as r:
        hp=r['end_h_km'];xp=r['end_x_meridian_km'];obs=r['obs_h_km']*1000
        keep=(hp>=1.6)&(hp<=119.9)&(xp>=1)&(xp<=2000)&(np.ceil(obs-3000).astype(int)==a.bin)
        ids=np.flatnonzero(keep)
        if a.rows is not None:ids=ids[np.isin(ids,a.rows)]
        prev=set()
        if out.exists():
            with out.open() as f:prev={int(v['record_row']) for v in csv.DictReader(f)}
        ids=np.array([i for i in ids if int(i) not in prev],dtype=int)
        launch=1000*np.column_stack([r[f'end_{k}_km'][ids] for k in 'xyz']);direction=-np.column_stack([r[f'end_dir_{k}'][ids] for k in 'xyz']);direction/=np.linalg.norm(direction,axis=1)[:,None]
        center=1000*np.column_stack([r[f'start_{k}_km'][ids] for k in 'xyz']);normal=np.column_stack([r[f'start_dir_{k}'][ids] for k in 'xyz']);normal/=np.linalg.norm(normal,axis=1)[:,None]
        theta=r['zenith_deg'][ids];ground=float(r['h_ground_km'])*1000;top=float(r['h_top_km'])*1000
    edge=3000+a.bin
    admitted=theta<=90; c8=[{'status':'route-sight-zenith'} for _ in ids]
    if admitted.any():
        query=''.join(' '.join(format(float(v),'.17g') for v in [*x,*u,1.,1.])+'\n' for x,u in zip(launch[admitted],direction[admitted]))
        cp=subprocess.run([str(a.driver.resolve()),str(a.profile.resolve()),str(edge)],input=query,text=True,capture_output=True,check=True)
        found=list(csv.DictReader(io.StringIO(cp.stdout)))
        if len(found)!=int(admitted.sum()):raise RuntimeError('C8 output count mismatch')
        for j,v in zip(np.flatnonzero(admitted),found):c8[j]=v
    tasks=[(int(i),x,u,c,n,ground,top,v,edge) for i,x,u,c,n,v in zip(ids,launch,direction,center,normal,c8)]
    fields=['record_row','bin_altitude_m','c8_status','reference_status','outcome','landing_error_m','optical_error_m','extension_m']
    needs_header=not out.exists() or out.stat().st_size==0
    with out.open('a',newline='') as f:
        w=csv.DictWriter(f,fieldnames=fields)
        if needs_header:w.writeheader();f.flush()
        with ProcessPoolExecutor(max_workers=a.workers,initializer=init_worker,initargs=(str(stop),)) as ex:
            futures=[ex.submit(reference,task) for task in tasks]
            for future in as_completed(futures):
                value=future.result()
                if value is None:break
                w.writerow(value);f.flush()
                if value['outcome']=='fail':
                    try:
                        fd=os.open(stop,os.O_WRONLY|os.O_CREAT|os.O_EXCL,0o644)
                        with os.fdopen(fd,'w') as sf:json.dump({'record':a.record,**value},sf)
                    except FileExistsError:pass
                    print('GATE A FAILURE',value,flush=True);break
    print('bin',a.record,a.bin,'selected',len(ids),'output',out,flush=True)
if __name__=='__main__':main()

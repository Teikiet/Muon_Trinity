"""Validate independent MP RK rays against cached quadrature, then save crossings."""
import csv
import sys
import time
from concurrent.futures import ProcessPoolExecutor,as_completed
from pathlib import Path
import mpmath as mp
ROOT=Path(__file__).resolve().parent.parent
sys.path.insert(0,str(ROOT))
from scripts.m4b2k_checks import write
from tbr.atmosphere import Extinction
from tbr.model import make_model
from tbr.mp_production_rk import trace
from tbr.paths import ABS_FILE


def run_ray(task):
    theta,records=task;mp.mp.dps=50
    ex=Extinction.from_file(ABS_FILE);model=make_model('production',ex,400.);hs=[float(r['h_asl_m']) for r in records]
    begin=time.time();attempts=[]
    for rt,scale in (('1e-14','0.1'),('1e-15','0.01'),('1e-16','0.001')):
        result=trace(model,theta,hs,digits=40,rtol=rt,scale_factor=scale)
        errors=[]
        for r in records:
            h=float(r['h_asl_m']);hit=result['crossings'][h]
            pos=mp.sqrt((hit['x']-mp.mpf(r['reference_x_m']))**2+(hit['z']-mp.mpf(r['reference_z_m']))**2)
            dt=abs(hit['Lopt']-mp.mpf(r['reference_Lopt_m']))/299792458*10**9
            tau=abs(hit['tau']-mp.mpf(r['reference_tau']))
            errors.append((pos,dt,tau))
        good=all(p<mp.mpf('.001') and t<mp.mpf('.01') and a<mp.mpf('1e-5') for p,t,a in errors)
        attempts.append((rt,scale,result,errors,good))
        if good:break
    rt,scale,result,errors,good=attempts[-1];rows=[]
    for r,(pos,dt,tau) in zip(records,errors):
        h=float(r['h_asl_m']);hit=result['crossings'][h]
        rows.append(dict(theta_deg=theta,h_asl_m=h,validated=good,rtol=rt,scale_factor=scale,
            mp_x_m=mp.nstr(hit['x'],30),mp_z_m=mp.nstr(hit['z'],30),mp_ux=mp.nstr(hit['ux'],25),mp_uz=mp.nstr(hit['uz'],25),
            mp_Lopt_m=mp.nstr(hit['Lopt'],30),mp_tau=mp.nstr(hit['tau'],25),
            quadrature_position_difference_m=mp.nstr(pos,18),quadrature_raw_time_difference_ns=mp.nstr(dt,18),
            quadrature_tau_difference=mp.nstr(tau,18),steps=result['steps'],rejected=result['rejected'],attempts=len(attempts)))
    return theta,rows,time.time()-begin


def main():
    with (ROOT/'results/M4b2q_references.csv').open() as f:refs=list(csv.DictReader(f))
    with (ROOT/'results/M4b2s_tau_reference.csv').open() as f:tau={(float(r['theta_deg']),float(r['h_asl_m'])):r['reference_tau'] for r in csv.DictReader(f)}
    groups={}
    for r in refs:
        theta=float(r['theta_deg']);h=float(r['h_asl_m']);r['reference_tau']=tau[theta,h];groups.setdefault(theta,[]).append(r)
    path=ROOT/'results/M4b2s_mp_rk.csv'
    if path.exists():
        with path.open() as f:out=list(csv.DictReader(f))
    else:out=[]
    done={float(r['theta_deg']) for r in out if str(r['validated'])=='True'}
    tasks=[(theta,group) for theta,group in sorted(groups.items()) if theta not in done]
    # The required 91-degree starting ray is scheduled first.
    tasks.sort(key=lambda item:(item[0]!=91.,item[0]))
    print('MP RK production rays remaining',len(tasks),'/',len(groups),flush=True)
    with ProcessPoolExecutor(max_workers=6) as pool:
        futures=[pool.submit(run_ray,task) for task in tasks]
        for k,f in enumerate(as_completed(futures),1):
            theta,rows,seconds=f.result();out=[r for r in out if float(r['theta_deg'])!=theta]+rows
            write('M4b2s_mp_rk.csv',out)
            print('MP RK ray',k,'/',len(tasks),'theta',theta,'validated',rows[0]['validated'],'seconds',round(seconds,1),'steps',rows[0]['steps'],flush=True)
    print('completed MP RK rays',len(groups),flush=True)

if __name__=='__main__':main()

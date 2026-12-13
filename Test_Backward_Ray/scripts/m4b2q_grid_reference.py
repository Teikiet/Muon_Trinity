"""Complete high-precision references for the 2p production grid, resuming safely."""
import csv
import sys
import time
from concurrent.futures import ProcessPoolExecutor,as_completed
from pathlib import Path
import mpmath as mp
ROOT=Path(__file__).resolve().parent.parent
sys.path.insert(0,str(ROOT))
from scripts.m4b2p_independent import references
from scripts.m4b2k_checks import write


def compute_group(task):
    theta,hs=task;mp.mp.dps=50;start=time.time()
    coarse=references(theta,hs,points=6,digits=40)
    for points in (8,12,16,24,32):
        fine=references(theta,hs,points=points,digits=50)
        if all(mp.sqrt((fine[h]['x']-coarse[h]['x'])**2+(fine[h]['z']-coarse[h]['z'])**2)<=mp.mpf('1e-6') and
               abs(fine[h]['Lopt']-coarse[h]['Lopt'])/299792458*10**9<=mp.mpf('.001') for h in hs):break
        coarse=fine
    else:raise RuntimeError(f'reference quadrature did not converge: {theta}')
    out=[]
    for h in hs:
        a,b=fine[h],coarse[h]
        out.append(dict(theta_deg=theta,h_asl_m=h,reference_x_m=mp.nstr(a['x'],30),
             reference_z_m=mp.nstr(a['z'],30),reference_Lopt_m=mp.nstr(a['Lopt'],30),
             reference_stability_m=mp.nstr(mp.sqrt((a['x']-b['x'])**2+(a['z']-b['z'])**2),15),
             reference_stability_ns=mp.nstr(abs(a['Lopt']-b['Lopt'])/299792458*10**9,15),
             reference_points=points,reference_source='2q'))
    return theta,out,time.time()-start


def main():
    with (ROOT/'results/M4b2p_grid.csv').open() as f:grid=list(csv.DictReader(f))
    valid=[r for r in grid if r['control_valid']=='True']
    with (ROOT/'results/M4b2p_independent.csv').open() as f:old=list(csv.DictReader(f))
    records={}
    for r in old:
        key=(float(r['theta_deg']),float(r['h_asl_m']))
        records[key]={k:r[k] for k in ('theta_deg','h_asl_m','reference_x_m','reference_z_m','reference_Lopt_m','reference_stability_m','reference_stability_ns','reference_points')}
        records[key]['reference_source']='2p'
    path=ROOT/'results/M4b2q_references.csv'
    if path.exists():
        with path.open() as f:
            for row in csv.DictReader(f):records[float(row['theta_deg']),float(row['h_asl_m'])]=row
    groups={}
    for r in valid:
        key=(float(r['theta_deg']),float(r['h_asl_m']))
        if key not in records:groups.setdefault(key[0],[]).append(key[1])
    tasks=sorted(groups.items());print('valid',len(valid),'reused',len(valid)-sum(map(len,groups.values())),'new angle sweeps',len(tasks),flush=True)
    if records:write('M4b2q_references.csv',list(records.values()))
    with ProcessPoolExecutor(max_workers=3) as pool:
        futures=[pool.submit(compute_group,task) for task in tasks]
        for k,f in enumerate(as_completed(futures),1):
            theta,rows,seconds=f.result()
            for row in rows:records[float(row['theta_deg']),float(row['h_asl_m'])]=row
            write('M4b2q_references.csv',list(records.values()))
            print('new reference angles',k,'/',len(tasks),'theta',theta,'heights',len(rows),'seconds',round(seconds,1),flush=True)
    if len(records)!=len(valid):raise RuntimeError(f'incomplete references {len(records)}/{len(valid)}')
    print('all references complete',len(records),flush=True)

if __name__=='__main__':main()

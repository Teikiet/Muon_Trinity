#!/usr/bin/env python3
"""Score the >90-degree C8 diagnostic against fresh converged DOPRI5 traces.

Processes one record and observation-height bin, independently of the failed
Gate A. The lookup CSV stores optical error relative to the record; adding the
record optical path reconstructs the C8-plus-straight-plane optical path.
All selected photons, including C8 refusals, receive a reference trace.
"""
import argparse,csv
from concurrent.futures import ProcessPoolExecutor,as_completed
from pathlib import Path
import sys
import numpy as np
ROOT=Path(__file__).resolve().parents[1];sys.path.insert(0,str(ROOT))
from scripts import m7a_gate_batch as gate


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--record',choices=('canonical','exact'),required=True)
    p.add_argument('--bin',type=int,required=True);p.add_argument('--work-dir',type=Path,required=True)
    p.add_argument('--workers',type=int,default=7)
    p.add_argument('--rows',type=int,nargs='*',help='Restrict record rows for a smoke test')
    a=p.parse_args()
    if not 1<=a.bin<=100:raise ValueError('bin outside 1..100')
    a.work_dir.mkdir(parents=True,exist_ok=True)
    lookup=ROOT/'results'/f'M7a_gt90_{a.record}_20261223.csv'
    with lookup.open() as f:rows=[r for r in csv.DictReader(f) if max(1,round(float(r['bin_altitude_m'])-3000))==a.bin]
    output=a.work_dir/f'{a.record}_bin_{a.bin:03}.csv';completed=set()
    if output.exists():
        with output.open() as f:completed={int(r['record_row']) for r in csv.DictReader(f)}
    rows=[r for r in rows if int(r['record_row']) not in completed and (a.rows is None or int(r['record_row']) in a.rows)]
    name='random_photons_numba_with_returns.npz' if a.record=='canonical' else 'random_photons_exact.npz'
    with np.load(ROOT/name) as z:r={k:z[k] for k in z.files}
    ids=np.array([int(row['record_row']) for row in rows],dtype=int)
    launch=1000*np.column_stack([r[f'end_{k}_km'][ids] for k in 'xyz'])
    direction=-np.column_stack([r[f'end_dir_{k}'][ids] for k in 'xyz']);direction/=np.linalg.norm(direction,axis=1)[:,None]
    center=1000*np.column_stack([r[f'start_{k}_km'][ids] for k in 'xyz'])
    normal=np.column_stack([r[f'start_dir_{k}'][ids] for k in 'xyz']);normal/=np.linalg.norm(normal,axis=1)[:,None]
    ground=float(r['h_ground_km'])*1000;top=float(r['h_top_km'])*1000
    tasks=[]
    for j,row in enumerate(rows):
        status=row['c8_status'];plane=row['plane_status']
        if status=='hit' and plane!='hit':status='route-plane-'+plane
        if status=='hit':
            predicted=float(r['path_length_optical_km'][ids[j]])*1000+float(row['optical_error_m'])
            fake=dict(status='hit',x_m=center[j,0],y_m=center[j,1],z_m=center[j,2],dx=normal[j,0],dy=normal[j,1],dz=normal[j,2],optical_path_m=predicted)
        else:fake={'status':status}
        tasks.append((int(ids[j]),launch[j],direction[j],center[j],normal[j],ground,top,fake,float(row['bin_altitude_m'])))
    fields=['record_row','bin_altitude_m','c8_status','reference_status','outcome','reference_vs_record_position_m','optical_error_m']
    needs_header=not output.exists() or output.stat().st_size==0
    with output.open('a',newline='') as f:
        w=csv.DictWriter(f,fieldnames=fields)
        if needs_header:w.writeheader();f.flush()
        with ProcessPoolExecutor(max_workers=a.workers,initializer=gate.init_worker,initargs=(str(a.work_dir/'UNUSED_STOP'),)) as ex:
            futures=[ex.submit(gate.reference,task) for task in tasks]
            for future in as_completed(futures):
                value=future.result()
                if value is None:raise RuntimeError('unexpected diagnostic stop marker')
                w.writerow(dict(record_row=value['record_row'],bin_altitude_m=value['bin_altitude_m'],c8_status=value['c8_status'],reference_status=value['reference_status'],outcome=value['outcome'],reference_vs_record_position_m=value['landing_error_m'],optical_error_m=value['optical_error_m']));f.flush()
    print(a.record,'bin',a.bin,'new rows',len(rows),'output',output,flush=True)
if __name__=='__main__':main()

#!/usr/bin/env python3
"""Measure a path-length graded M5 node schedule against the M5b gate metric.

Both records determine the schedule; this is in-sample qualification, not an
independent prediction. Relative node count estimates cost, not wall time.
"""
import csv
import sys
from pathlib import Path
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT))
from tbr import forward_inversion as fi

NODES=(64,128,256)
BATCH=2048

def load(name):
    with np.load(ROOT/name) as r:
        hp=r['end_h_km']; x=r['end_x_meridian_km']; ids=np.flatnonzero((hp>=1.6)&(hp<=119.9)&(x>=1)&(x<=2000))
        return {k:np.asarray(r[k][ids]) for k in ('obs_h_km','end_h_km','zenith_deg','path_length_km','path_length_optical_km','reached')} | {'ids':ids,'name':name}

def run(r,n):
    fi.QUAD_NODES=n
    fi._QUAD_X,fi._QUAD_W=np.polynomial.legendre.leggauss(n)
    size=len(r['ids']); errors=np.full(size,np.nan); valid=np.zeros(size,bool)
    for start in range(0,size,BATCH):
        sl=slice(start,min(start+BATCH,size))
        _,_,_,L,ok,_=fi.forward_state_leg(r['obs_h_km'][sl],r['end_h_km'][sl],r['zenith_deg'][sl])
        errors[sl]=np.abs(L-1000*r['path_length_optical_km'][sl]); valid[sl]=ok
    return errors,valid

def main():
    records=[load('random_photons_numba_with_returns.npz'),load('random_photons_exact.npz')]
    for r in records:
        r['error']={};r['valid']={}
        for n in NODES:
            r['error'][n],r['valid'][n]=run(r,n)
            print(r['name'],n,'valid',np.count_nonzero(r['valid'][n]),'max',np.nanmax(r['error'][n]),flush=True)
        r['reference_ok']=r['reached'] & np.isfinite(r['path_length_optical_km'])
        base=r['error'][256]; basegood=r['reference_ok'] & r['valid'][256] & np.isfinite(base)
        if not np.all(basegood):
            raise RuntimeError('baseline refused or reference unavailable; no graded schedule qualified')
        r['limit']=1.1*np.max(base[basegood])
    # Largest observed distance before any candidate violates either record's
    # baseline-relative bound or refuses. Equality goes to the higher node rule.
    breaks={}
    for n in (64,128):
        bad=[]
        for r in records:
            e=r['error'][n]
            mask=~r['reference_ok'] | ~r['valid'][n] | ~np.isfinite(e) | (e>0.03) | (e>r['limit'])
            bad.extend(r['path_length_km'][mask])
        breaks[n]=float(np.min(bad)) if bad else float('inf')
    b64=min(breaks[64],breaks[128]); b128=breaks[128]
    out=ROOT/'results/M7c_graded_gate_20261220.csv'
    with out.open('w',newline='') as f:
        fields=['record','rows','schedule','n64_below_km','n128_below_km','baseline_max_m','graded_limit_m','answered','fail','refused','ref_fail','worst_error_m','average_nodes','estimated_node_cost_ratio','gate']
        w=csv.DictWriter(f,fieldnames=fields);w.writeheader()
        for r in records:
            dist=r['path_length_km']; chosen=np.where(dist<b64,64,np.where(dist<b128,128,256))
            error=np.full(len(dist),np.nan); valid=np.zeros(len(dist),bool)
            for n in NODES:
                select=chosen==n;error[select]=r['error'][n][select];valid[select]=r['valid'][n][select]
            refok=r['reference_ok']; answered=refok & valid & np.isfinite(error)
            failed=answered & (error>0.03); refused=refok & ~answered; reffail=~refok
            worst=np.max(error[answered]) if np.any(answered) else float('nan')
            passed=not np.any(failed | refused | reffail) and worst<=r['limit']
            row=dict(record=r['name'],rows=len(dist),schedule='64/128/256',n64_below_km=b64,n128_below_km=b128,baseline_max_m=r['limit']/1.1,graded_limit_m=r['limit'],answered=int(answered.sum()),fail=int(failed.sum()),refused=int(refused.sum()),ref_fail=int(reffail.sum()),worst_error_m=worst,average_nodes=float(chosen.mean()),estimated_node_cost_ratio=float(chosen.mean()/256),gate='pass' if passed else 'fail')
            w.writerow(row);print(row,flush=True)
if __name__=='__main__':main()

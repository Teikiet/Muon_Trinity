#!/usr/bin/env python3
"""Compare the saved map's worst row with pre- and post-M5f implementations."""
import csv,subprocess,sys,types
from pathlib import Path
import numpy as np
ROOT=Path(__file__).resolve().parents[1];sys.path.insert(0,str(ROOT))
from tbr import forward_inversion as current
oldsource=subprocess.check_output(['git','show','36a2165^:Test_Backward_Ray/tbr/forward_inversion.py'],cwd=ROOT,text=True)
old=types.ModuleType('tbr.m7c_historical');old.__package__='tbr';exec(compile(oldsource,'historical-forward-inversion','exec'),old.__dict__)
with np.load('/scratch/general/vast/u1520754/tbr/M5b_table_vs_inversion_numawr.npz') as m, np.load(ROOT/'random_photons_numba_with_returns.npz') as r:
    k=int(np.flatnonzero(m['leg_nodes']==256)[0]);j=int(np.argmax(np.abs(m['leg_dL_m'][k])));i=int(m['idx'][j]);ref=float(m['L_exact_m'][j]);rows=[('saved_map',float(m['leg_dL_m'][k,j]))]
    for label,mod in [('historical_36a2165_parent',old),('current',current)]:
        mod._QUAD_X,mod._QUAD_W=np.polynomial.legendre.leggauss(256)
        z=np.array([i]); _,_,_,L,ok,_=mod.forward_state_leg(r['obs_h_km'][z],r['end_h_km'][z],r['zenith_deg'][z]);
        if not ok[0]:raise RuntimeError('refused')
        rows.append((label,float(L[0]-ref)))
out=ROOT/'results/M7c_saved_map_audit_20261220.csv'
with out.open('w',newline='') as f:
    w=csv.writer(f);w.writerow(['record_row','implementation','signed_optical_error_m']);w.writerows((i,*row) for row in rows)
print(i,rows)

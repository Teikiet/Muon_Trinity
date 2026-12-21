#!/usr/bin/env python3
"""Compare primary C1 atmosphere with the copied C8 log-linear atmosphere.

Samples both sides of every 10 m cell plus its centre and the model endpoints;
reports sampled maxima, not rigorous continuous bounds. For selected canonical
geometries, integrates identical forward rays to the same arrival plane using
SciPy RK45 (Dormand-Prince 5(4)).
"""
import argparse
import csv
import sys
from pathlib import Path
import numpy as np
from scipy.integrate import solve_ivp

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from tbr.atmosphere import AtmProfile, RefractiveIndexTable, EARTH_RADIUS_M
from tbr.model import make_model, spline_S_and_dS, spline_coefficients
from tbr.paths import ATM_FILE

R = EARTH_RADIUS_M

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--record', type=Path, default=ROOT/'random_photons_numba_with_returns.npz')
    parser.add_argument('--summary', type=Path, default=ROOT/'results/M7a_profile_sample_20261220.csv')
    parser.add_argument('--rays', type=Path, default=ROOT/'results/M7a_profile_rays_20261220.csv')
    parser.add_argument('--rtol', type=float, default=2e-12)
    parser.add_argument('--atol', type=float, default=2e-10)
    parser.add_argument('--max-step', type=float, default=1000.0)
    args = parser.parse_args()
    model = make_model('primary')
    profile = AtmProfile.from_file(ATM_FILE, spline_denominator=3.0)
    grid = RefractiveIndexTable(profile)
    h = np.unique(np.r_[np.arange(0, 119990, 10) + 1e-4,
                        np.arange(0, 119990, 10) + 5,
                        np.arange(0, 119990, 10) + 10 - 1e-4,
                        0., 119990., 120000.])
    alt, ln, coeff = spline_coefficients(ATM_FILE)
    smooth_ln, smooth_slope = spline_S_and_dS(alt, ln, coeff, h/1000)
    smooth_n = np.exp(smooth_ln)
    smooth_dn = smooth_n * smooth_slope
    smooth_n[h >= model.top] = 0
    smooth_dn[(h <= 0) | (h >= model.top)] = 0
    grid_n = np.array([grid.N_of(R + a) for a in h])
    grid_dn = np.array([grid.dNdz(R + a) for a in h])
    dn = np.abs(smooth_n-grid_n); ddn = np.abs(smooth_dn-grid_dn)
    with args.summary.open('w', newline='') as f:
        w=csv.writer(f); w.writerow(['metric','max_abs','height_m','sample_count'])
        for name,v in [('delta_n',dn),('delta_dn_dh_per_m',ddn)]:
            i=int(np.argmax(v)); w.writerow([name,format(v[i],'.17g'),format(h[i],'.17g'),len(h)])
    with np.load(args.record) as rec:
        theta = rec['zenith_deg']; hp=rec['end_h_km']; ho=rec['obs_h_km']
        candidates=np.flatnonzero((hp>ho+1) & (theta<89.9) & rec['reached'])
        ordered=candidates[np.argsort(theta[candidates])]
        ids=ordered[np.linspace(0,len(ordered)-1,6,dtype=int)]
        starts=1000*np.column_stack([rec[f'start_{c}_km'][ids] for c in 'xyz'])
        launches=1000*np.column_stack([rec[f'end_{c}_km'][ids] for c in 'xyz'])
        dirs=-np.column_stack([rec[f'end_dir_{c}'][ids] for c in 'xyz'])
        normals=np.column_stack([rec[f'start_dir_{c}'][ids] for c in 'xyz'])
        zen=theta[ids].copy()
    def trace(start, direction, center, normal, gridded):
        direction=direction/np.linalg.norm(direction); normal=normal/np.linalg.norm(normal)
        def fun(_, y):
            pos=start+y[:3]; radius=np.linalg.norm(pos); height=radius-R
            if gridded: n=1+grid.N_of(radius); deriv=grid.dNdz(radius)
            else:
                val,deriv=model.N_and_dNdh(height); n=1+val
            radial=pos/radius; u=y[3:6]; grad=deriv*radial
            return np.r_[u, (grad-u*np.dot(u,grad))/n, n]
        def plane(_,y): return np.dot(start-center,normal)+np.dot(y[:3],normal)
        plane.terminal=True
        result=solve_ivp(fun,(0,3e6),np.r_[np.zeros(3),direction,0.],method='RK45',
                         rtol=args.rtol,atol=args.atol,max_step=args.max_step,events=plane)
        if not result.success or len(result.t_events[0])!=1: return None
        y=result.y_events[0][0]
        return start+y[:3], y[6], result.nfev
    with args.rays.open('w',newline='') as f:
        w=csv.writer(f); w.writerow(['record_row','zenith_deg','smooth_status','grid_status','landing_difference_m','optical_path_difference_m','smooth_nfev','grid_nfev','smooth_x_m','smooth_y_m','smooth_z_m','grid_x_m','grid_y_m','grid_z_m'])
        for i, row in enumerate(ids):
            a=trace(launches[i],dirs[i],starts[i],normals[i],False)
            b=trace(launches[i],dirs[i],starts[i],normals[i],True)
            if a is None or b is None:
                w.writerow([row,zen[i], 'hit' if a else 'ref-fail','hit' if b else 'ref-fail','','','','']); continue
            w.writerow([row,zen[i],'hit','hit',np.linalg.norm(a[0]-b[0]),b[1]-a[1],a[2],b[2],*a[0],*b[0]])
            print('row',row,'landing_difference_m',np.linalg.norm(a[0]-b[0]),flush=True)
    print('wrote',args.summary,args.rays)
if __name__=='__main__': main()

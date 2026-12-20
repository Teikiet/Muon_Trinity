#!/usr/bin/env python3
"""Verify the M5b plotting-plane subset and its saved canonical map indices."""
import argparse
import csv
from pathlib import Path
import numpy as np
ROOT = Path(__file__).resolve().parents[1]

def selection(r):
    h,x = r['end_h_km'],r['end_x_meridian_km']
    return np.flatnonzero((h >= 1.6) & (h <= 119.9) & (x >= 1.) & (x <= 2000.))

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--map', type=Path, required=True)
    p.add_argument('--output',type=Path,default=ROOT/'results/M7_record_provenance_20261220.csv')
    args=p.parse_args()
    with np.load(ROOT/'random_photons_numba_with_returns.npz') as c, np.load(ROOT/'random_photons_exact.npz') as e, np.load(args.map) as m:
        ci,ei=selection(c),selection(e)
        leg256=m['leg_dL_m'][np.flatnonzero(m['leg_nodes'] == 256)[0]]
        vals=[('stored_256_max_abs_optical_m',np.max(np.abs(leg256))),
              ('stored_256_optical_failures_3cm',np.count_nonzero(np.abs(leg256)>0.03)),
              ('canonical_rows',len(c['end_h_km'])),('canonical_reached',np.count_nonzero(c['reached'])),
              ('exact_rows',len(e['end_h_km'])),('exact_reached',np.count_nonzero(e['reached'])),
              ('canonical_plane_rows',len(ci)),('exact_plane_rows',len(ei)),
              ('canonical_plane_base_rows',np.count_nonzero(ci<len(e['end_h_km']))),
              ('canonical_plane_added_rows',np.count_nonzero(ci>=len(e['end_h_km']))),
              ('map_rows',len(m['idx'])),('canonical_indices_match_map',int(np.array_equal(ci,m['idx']))),
              ('base_indices_match_exact',int(np.array_equal(ci[ci<len(e['end_h_km'])],ei))),
              ('canonical_distinct_obs_heights',len(np.unique(c['obs_h_km']))),
              ('exact_distinct_obs_heights',len(np.unique(e['obs_h_km'])))]
    with args.output.open('w',newline='') as f:
        w=csv.writer(f);w.writerow(['metric','value']);w.writerows(vals)
    print('\n'.join(f'{k}={v}' for k,v in vals))
if __name__=='__main__': main()

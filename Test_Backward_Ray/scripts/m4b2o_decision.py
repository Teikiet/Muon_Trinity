"""Cheap two-cell decision before building a correction table."""
import csv
import math
import sys
import time
from pathlib import Path
import mpmath as mp
import numpy as np
ROOT=Path(__file__).resolve().parent.parent
sys.path.insert(0,str(ROOT))
from scripts.gen_control import heights
from scripts.m4b2k_checks import table,comparison,write
from tbr.atmosphere import Extinction
from tbr.spherical_correction import SphericalCorrection
from tbr.paths import ABS_FILE


def main():
    mp.mp.dps=50
    ex=Extinction.from_file(ABS_FILE);t=table('production',ex);candidate=SphericalCorrection(t)
    with (ROOT/'results/M4b2l_production_reference.csv').open() as f:
        h91=next(r for r in csv.DictReader(f) if r['method']=='table')
    with (ROOT/'results/M4b2o_broad_reference.csv').open() as f:broad=next(csv.DictReader(f))
    references={(91.125,119900.):dict(x=h91['reference_x_m'],z=h91['reference_z_m'],Lopt=h91['reference_Lopt_m']),
                (79.630976314,80000.):dict(x=broad['x_m'],z=broad['z_m'],Lopt=broad['Lopt_m'])}
    rows=[]
    for theta,h in references:
        with np.load(f'/tmp/m4b2k/production_controls/{theta:.9f}.npz') as z:
            c=z['data'][heights().index(h)]
        ref=references[theta,h];original=t.lookup(theta,h);corrected=candidate.lookup(theta,h)
        for method,result in [('original_lookup',original),('correction_lookup',corrected),('production_RK_control',None)]:
            E=c[:3] if result is None else result['E'];L=c[6] if result is None else result['Lopt']
            dx=mp.mpf(float(E[0]))-mp.mpf(ref['x']);dz=mp.mpf(float(E[2]))-mp.mpf(ref['z']);dt=(mp.mpf(float(L))-mp.mpf(ref['Lopt']))/299792458*10**9
            refpos=mp.sqrt(dx*dx+dz*dz);official=comparison(result,c) if result is not None else None
            rows.append(dict(theta_deg=theta,h_asl_m=h,branch=original['piece'],method=method,
                fallback=corrected.get('correction_fallback',False) if method=='correction_lookup' else '',
                fallback_reason=corrected.get('fallback_reason','') if method=='correction_lookup' else '',
                node_indices=corrected.get('correction_nodes','') if method=='correction_lookup' else '',
                reference_dx_m=mp.nstr(dx,20),reference_dz_m=mp.nstr(dz,20),reference_position_m=mp.nstr(refpos,20),
                reference_signed_time_ns=mp.nstr(dt,20),reference_raw_time_ns=mp.nstr(abs(dt),20),
                official_position_m=official['position_m'] if official else '',official_raw_time_ns=official['raw_time_ns'] if official else '',
                official_tau_ratio=official['tau_ratio'] if official else '',official_direction_urad=official['direction_urad'] if official else '',
                official_pass=(official['position_m']<=.01 and official['raw_time_ns']<.1 and .99<=official['tau_ratio']<=1.01 and official['direction_urad']<1.) if official else '',
                reference_absolute_pass=refpos<=mp.mpf('.01') and abs(dt)<mp.mpf('.1')))
        print('cell',theta,h,'branch',original['piece'],'candidate',rows[-2],flush=True)
    write('M4b2o_decision.csv',rows)
    # Exact grid and stencil selected by both 2n candidate builds, no rebuilt values needed.
    theta=79.630976314;ct=math.cos(math.radians(theta));stencils=[]
    baseline_direct=t.u_nodes.copy()
    for n in (1000,2000,4000):
        t.n_p=n;t._build_nodes();ids=list(range(int(np.clip(np.searchsorted(t.u_nodes,ct)-1,0,n-4)),int(np.clip(np.searchsorted(t.u_nodes,ct)-1,0,n-4))+4))
        stencils.append(dict(nodes_per_piece=n,theta_deg=theta,actual_piece='direct',
            indices=' '.join(map(str,ids)),node_coordinates=' '.join(repr(float(t.u_nodes[k])) for k in ids),
            grazing_only_change_affects_original_direct_stencil=False,
            both_pieces_resolution_changed_from_1000=n!=1000,
            original_direct_grid_preserved=n==1000 and np.array_equal(t.u_nodes,baseline_direct)))
    write('M4b2o_stencils.csv',stencils)
    print('stencils',stencils,flush=True)
    if any(r['method']=='correction_lookup' and r['official_pass'] is False for r in rows):
        print('STOP: correction fails an official absolute gate',flush=True)
    else:
        print('Two cells pass; full validation is still required',flush=True)

if __name__=='__main__':main()

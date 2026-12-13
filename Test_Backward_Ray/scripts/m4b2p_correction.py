"""Inspect the exact straight-ray terms used in the saved 2o lookup."""
import math
import sys
from pathlib import Path
import numpy as np
ROOT=Path(__file__).resolve().parent.parent
sys.path.insert(0,str(ROOT))
from scripts.m4b2k_checks import table,write
from tbr.atmosphere import Extinction,EARTH_RADIUS_M
from tbr.backward_table import lagrange4
from tbr.exact_tracer import C_LIGHT
from tbr.paths import ABS_FILE
from tbr.spherical_correction import SphericalCorrection,straight_crossing


def main():
    ex=Extinction.from_file(ABS_FILE);t=table('production',ex);th=91.125;h=119900.;ct=math.cos(math.radians(th));xs=t.w_nodes;x=math.sqrt(ct-t.cos_limit)
    first=int(np.clip(np.searchsorted(xs,x)-1,0,len(xs)-4));ids=list(range(first,first+4));r=EARTH_RADIUS_M+h
    query=straight_crossing(t.r_obs,r,ct,'outward');nodes=[];rows=[]
    for k in ids:
        c=float(t.cos_limit+xs[k]*xs[k]);v=straight_crossing(t.r_obs,r,c,'outward');nodes.append(v)
        rows.append(dict(role='node',node_index=k,coordinate=float(xs[k]),straight_available=v is not None,correction_used=v is not None,
                         straight_phi=v[0] if v else '',straight_L_m=v[1] if v else ''))
    result=SphericalCorrection(t).lookup(th,h)
    rows.insert(0,dict(role='query',node_index='',coordinate=x,straight_available=query is not None,correction_used=not result['correction_fallback'],
                       straight_phi=query[0] if query else '',straight_L_m=query[1] if query else ''))
    write('M4b2p_straight_nodes.csv',rows)
    if result['correction_fallback'] or query is None or any(v is None for v in nodes):
        raise RuntimeError('2o did not execute correction at all required points')
    arr=np.asarray(nodes);qphi,qL=query;iphi=lagrange4(xs[ids],arr[:,0],x);iL=lagrange4(xs[ids],arr[:,1],x)
    dx=r*(math.cos(qphi)-math.cos(iphi));dz=r*(math.sin(qphi)-math.sin(iphi));dt=(qL-iL)/C_LIGHT*1e9
    baseline=t.lookup(th,h);actual=result['E']-baseline['E']
    record=dict(theta_deg=th,h_asl_m=h,branch='grazing',query_correction_used=True,
                node_indices=' '.join(map(str,ids)),all_node_straight_crossings=True,
                straight_query_phi=qphi,straight_interpolated_phi=iphi,
                straight_query_L_m=qL,straight_interpolated_L_m=iL,
                straight_minus_interp_dx_m=dx,straight_minus_interp_dz_m=dz,
                straight_minus_interp_dt_ns=dt,actual_correction_dx_m=actual[0],
                actual_correction_dz_m=actual[2],actual_correction_dt_ns=(result['Lopt']-baseline['Lopt'])/C_LIGHT*1e9)
    write('M4b2p_straight_difference.csv',[record]);print(record,flush=True)

if __name__=='__main__':main()

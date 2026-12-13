"""Decompose the 91-degree ray and test the two required split lookups."""
import csv
import math
import sys
from pathlib import Path
import mpmath as mp
import numpy as np
ROOT=Path(__file__).resolve().parent.parent
sys.path.insert(0,str(ROOT))
from scripts.gen_control import heights
from scripts.m4b2k_checks import comparison,write
from scripts.m4b2p_independent import references
from scripts.m4b2q_diagnose import node_reference
from tbr.atmosphere import Extinction,EARTH_RADIUS_M
from tbr.backward_table import BackwardTable,lagrange4
from tbr.grazing_split import GrazingSplit
from tbr.model import make_model
from tbr.paths import ABS_FILE


def main():
    mp.mp.dps=50;ex=Extinction.from_file(ABS_FILE);t=BackwardTable(make_model('production',ex,400.),ex,n_p=4,heights=heights())
    t.n_p=2000;t._build_nodes()
    with np.load(ROOT/'results/M4b2q_production_2000.npz') as z:t.direct=z['direct'];t.grazing=z['grazing']
    split=GrazingSplit(t);theta=91.;hs=[3500.,119900.]
    with (ROOT/'results/M4b2q_references.csv').open() as f:full={(float(r['theta_deg']),float(r['h_asl_m'])):r for r in csv.DictReader(f)}
    out8=references(89.,hs,points=8,digits=50);out6=references(89.,hs,points=6,digits=40)
    d8=references(91.,[2944.],points=16,digits=50)[2944.]
    d12=references(91.,[2944.],points=12,digits=50)[2944.]
    dphi=mp.atan2(d8['z'],d8['x']);dopt=d8['Lopt'];dip_reference_pos=mp.sqrt((d8['x']-d12['x'])**2+(d8['z']-d12['z'])**2)
    print('independent dip stability m',mp.nstr(dip_reference_pos,12),flush=True)
    x=math.sqrt(math.cos(math.radians(theta))-t.cos_limit);first=int(np.clip(np.searchsorted(t.w_nodes,x)-1,0,t.n_p-4));ids=list(range(first,first+4))
    builder=[]
    for k in ids:
        c=t.cos_limit+t.w_nodes[k]**2;p=t.q_obs*math.sqrt(max(0.,1.-c*c));rt=t.turning_radius(p);v=math.sqrt(max(0.,t.r_obs-rt))
        builder.append([2*q for q in t.integrate(rt,p,0.,v)])
    arr=np.asarray(builder);old_dip=[lagrange4(t.w_nodes[ids],arr[:,i],x) for i in range(4)]
    independent_node_dips=[]
    for k in ids:
        cos=float(t.cos_limit+t.w_nodes[k]**2)
        independent_node_dips.append(node_reference(t.model,ex,cos,2944.,16,50))
    arr_ref=np.asarray([[float(v) for v in row] for row in independent_node_dips])
    interp_ref_dip=[lagrange4(t.w_nodes[ids],arr_ref[:,i],x) for i in range(4)]
    new_dip=split._segment(theta)
    rows=[];segments=[];outrows=[]
    for h in hs:
        old=t.lookup(theta,h);new=split.lookup(theta,h);out=t.lookup(89.,h)
        ref=full[theta,h];refx=mp.mpf(ref['reference_x_m']);refz=mp.mpf(ref['reference_z_m']);refL=mp.mpf(ref['reference_Lopt_m'])
        refphi=mp.atan2(refz,refx);outphi=mp.atan2(out8[h]['z'],out8[h]['x']);outL=out8[h]['Lopt']
        with np.load('/tmp/m4b2k/production_controls/91.000000000.npz') as z:c=z['data'][heights().index(h)]
        for label,result in [('original',old),('split',new)]:
            dx=mp.mpf(float(result['E'][0]))-refx;dz=mp.mpf(float(result['E'][2]))-refz;dt=(mp.mpf(float(result['Lopt']))-refL)/299792458*10**9
            official=comparison(result,c)
            rows.append(dict(theta_deg=theta,h_asl_m=h,method=label,dx_m=mp.nstr(dx,18),dz_m=mp.nstr(dz,18),
              independent_position_m=mp.nstr(mp.sqrt(dx*dx+dz*dz),18),independent_raw_time_ns=mp.nstr(abs(dt),18),
              official_position_m=official['position_m'],official_raw_time_ns=official['raw_time_ns'],
              tau_ratio=official['tau_ratio'],direction_urad=official['direction_urad'],
              independent_pass=mp.sqrt(dx*dx+dz*dz)<=mp.mpf('.01') and abs(dt)<mp.mpf('.1'),
              official_pass=official['position_m']<=.01 and official['raw_time_ns']<.1 and .99<=official['tau_ratio']<=1.01 and official['direction_urad']<1.))
        for label,p0,L0 in [('original_dip',mp.mpf(old_dip[0]),mp.mpf(old_dip[2])),('reference_nodes_dip',mp.mpf(interp_ref_dip[0]),mp.mpf(interp_ref_dip[2])),('candidate_dip',mp.mpf(new_dip[0]),mp.mpf(new_dip[2]))]:
            segments.append(dict(theta_deg=theta,h_asl_m=h,segment=label,angle_error_nrad=mp.nstr((p0-dphi)*10**9,18),signed_time_error_ns=mp.nstr((L0-dopt)/299792458*10**9,18)))
        fname='M4b2q_case91_nodes.csv' if h==3500. else 'M4b2q_worst_nodes.csv'
        with (ROOT/'results'/fname).open() as stream:nodes=list(csv.DictReader(stream))
        refnode_phi=lagrange4(t.w_nodes[ids],np.array([float(r['reference_Phi']) for r in nodes]),x)
        refnode_opt=lagrange4(t.w_nodes[ids],np.array([float(r['reference_Lopt']) for r in nodes]),x)
        for label,p0,L0 in [('original_outward',mp.mpf(float(old['Phi']))-mp.mpf(old_dip[0]),mp.mpf(float(old['Lopt']))-mp.mpf(old_dip[2])),('reference_nodes_outward',mp.mpf(float(refnode_phi))-mp.mpf(interp_ref_dip[0]),mp.mpf(float(refnode_opt))-mp.mpf(interp_ref_dip[2])),('candidate_outward',mp.mpf(float(out['Phi'])),mp.mpf(float(out['Lopt'])))]:
            segments.append(dict(theta_deg=theta,h_asl_m=h,segment=label,angle_error_nrad=mp.nstr((p0-outphi)*10**9,18),signed_time_error_ns=mp.nstr((L0-outL)/299792458*10**9,18)))
        dx=mp.mpf(float(out['E'][0]))-out8[h]['x'];dz=mp.mpf(float(out['E'][2]))-out8[h]['z']
        outrows.append(dict(theta_deg=89.,h_asl_m=h,position_error_m=mp.nstr(mp.sqrt(dx*dx+dz*dz),18),
           signed_time_error_ns=mp.nstr((mp.mpf(float(out['Lopt']))-outL)/299792458*10**9,18),
           reference_stability_m=mp.nstr(mp.sqrt((out8[h]['x']-out6[h]['x'])**2+(out8[h]['z']-out6[h]['z'])**2),18),
           split_full_reference_consistency_nrad=mp.nstr((dphi+outphi-refphi)*10**9,18),
           split_full_reference_consistency_ns=mp.nstr((dopt+outL-refL)/299792458*10**9,18)))
    write('M4b2r_segments.csv',segments);write('M4b2r_decision.csv',rows);write('M4b2r_outward_validation.csv',outrows)
    print('segments',segments,flush=True);print('cells',rows,flush=True);print('outward',outrows,flush=True)
    print('PASS TWO' if all(r['independent_pass'] and r['official_pass'] for r in rows if r['method']=='split') else 'STOP: one of two cells fails',flush=True)

if __name__=='__main__':main()

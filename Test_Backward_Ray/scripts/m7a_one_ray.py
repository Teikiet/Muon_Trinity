#!/usr/bin/env python3
"""Diagnostic C8 versus DOPRI5 for one canonical ray at its own sphere.

A failure here triggers gate A; a pass is not full-record validation.
"""
import argparse
import csv
import io
import subprocess
import sys
from pathlib import Path
import numpy as np
from scipy.integrate import solve_ivp
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT))
from tbr.model import make_model
from tbr.atmosphere import EARTH_RADIUS_M

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--driver',type=Path,required=True)
    p.add_argument('--profile',type=Path,required=True)
    p.add_argument('--row',type=int,required=True)
    p.add_argument('--output',type=Path,required=True)
    p.add_argument('--record',type=Path,default=ROOT/'random_photons_numba_with_returns.npz')
    args=p.parse_args()
    with np.load(args.record) as r:
        i=args.row
        start=1000*np.array([r[f'end_{c}_km'][i] for c in 'xyz'])
        direction=-np.array([r[f'end_dir_{c}'][i] for c in 'xyz'])
        center=1000*np.array([r[f'start_{c}_km'][i] for c in 'xyz'])
        normal=np.array([r[f'start_dir_{c}'][i] for c in 'xyz'])
        obs=r['obs_h_km'][i]*1000
        theta=r['zenith_deg'][i]; path_km=r['path_length_km'][i]; height=r['end_h_km'][i]
    direction/=np.linalg.norm(direction); normal/=np.linalg.norm(normal)
    query=' '.join(format(float(v),'.17g') for v in [*start,*direction,1.,1.])+'\n'
    cp=subprocess.run([str(args.driver),str(args.profile),format(obs,'.17g')],input=query,text=True,capture_output=True,check=True)
    c8=next(csv.DictReader(io.StringIO(cp.stdout)))
    model=make_model('primary')
    def rhs(_,y):
        x=start+y[:3]; radius=np.linalg.norm(x); N,dn=model.N_and_dNdh(radius-EARTH_RADIUS_M)
        u=y[3:6]; grad=dn*x/radius
        return np.r_[u,(grad-u*np.dot(u,grad))/(1+N),1+N]
    def plane(_,y): return np.dot(start-center,normal)+np.dot(y[:3],normal)
    plane.terminal=True
    ref=solve_ivp(rhs,(0,3e6),np.r_[np.zeros(3),direction,0.],method='RK45',rtol=2e-12,atol=2e-10,max_step=500,events=plane)
    status='hit' if ref.success and len(ref.t_events[0])==1 else 'ref-fail'
    impact=optical=extension=continuation_impact=continuation_optical=float('nan')
    outcome='ref-fail' if status=='ref-fail' else 'refused'
    if c8['status']=='hit' and status=='hit':
        point=np.array([float(c8[k]) for k in ('x_m','y_m','z_m')]); u=np.array([float(c8[k]) for k in ('dx','dy','dz')]); den=np.dot(u,normal)
        if abs(den)<1e-12: outcome='continuation-refused'
        else:
            extension=np.dot(center-point,normal)/den
            endpoint=point+extension*u
            refpos=start+ref.y_events[0][0,:3]; refopt=ref.y_events[0][0,6]
            impact=np.linalg.norm(endpoint-refpos)
            # Trapezoid n along the short extension; no error bound is claimed.
            n0=1+model.N_and_dNdh(np.linalg.norm(point)-EARTH_RADIUS_M)[0]
            n1=1+model.N_and_dNdh(np.linalg.norm(endpoint)-EARTH_RADIUS_M)[0]
            optical=float(c8['optical_path_m'])+extension*(n0+n1)/2-refopt
            if extension > 0:
                def crhs(_, y):
                    pos=point+y[:3]; radius=np.linalg.norm(pos)
                    n,dn=model.N_and_dNdh(radius-EARTH_RADIUS_M)
                    grad=dn*pos/radius; direction=y[3:6]
                    return np.r_[direction,(grad-direction*np.dot(direction,grad))/(1+n),1+n]
                def cplane(_,y): return np.dot(point-center,normal)+np.dot(y[:3],normal)
                cplane.terminal=True
                c=solve_ivp(crhs,(0,extension*2+1),np.r_[np.zeros(3),u,0.],method='RK45',rtol=2e-13,atol=2e-11,max_step=0.1,events=cplane)
                if c.success and len(c.t_events[0])==1:
                    cy=c.y_events[0][0]
                    continuation_impact=np.linalg.norm(point+cy[:3]-endpoint)
                    continuation_optical=cy[6]-extension*(n0+n1)/2
            outcome='fail' if abs(optical)>0.03 else 'pass'
    fields=['record','row','observation_altitude_m','emission_altitude_km','sight_zenith_deg','record_path_km','c8_status','reference_status','outcome','plane_impact_error_m','optical_path_error_m','extension_m','continuation_impact_delta_m','continuation_optical_delta_m']
    with args.output.open('w',newline='') as f:
        w=csv.writer(f);w.writerow(fields);w.writerow([args.record.name,i,obs,height,theta,path_km,c8['status'],status,outcome,impact,optical,extension,continuation_impact,continuation_optical])
    print('C8',cp.stderr.strip(),'result',outcome,'impact',impact,'optical error',optical,'extension',extension)
if __name__=='__main__': main()

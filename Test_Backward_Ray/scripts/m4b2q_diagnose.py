"""Decompose a 2q lookup using high-precision values at its actual nodes."""
import argparse
import bisect
import csv
import math
import sys
from pathlib import Path
import mpmath as mp
import numpy as np
ROOT=Path(__file__).resolve().parent.parent
sys.path.insert(0,str(ROOT))
from scripts.gen_control import heights
from scripts.m4b2k_checks import write
from tbr.atmosphere import Extinction
from tbr.backward_table import BackwardTable
from tbr.model import make_model
from tbr.paths import ABS_FILE


def node_reference(model,ex,cos_theta,h_target,points=8,digits=50):
    with mp.workdps(digits):
        R=mp.mpf(6371000);obs=mp.mpf(2944);target=mp.mpf(h_target)
        alts=[mp.mpf(v) for v in model.alt];ys=[mp.mpf(v) for v in model.lnN];bs=[mp.mpf(v) for v in model.b]
        def n(h):
            if h<=0:return 1+mp.mpf(model.N0)
            if h>=alts[-1]:return mp.mpf(1)
            k=min(bisect.bisect_right(model.alt,float(h))-1,len(bs)-1)
            return 1+mp.exp(ys[k]+bs[k]*(h-alts[k]))
        def q(h):return (R+h)*n(h)
        c=mp.mpf(float(cos_theta));p=q(obs)*mp.sqrt(1-c*c);grazing=c<0
        turn=mp.mpf(0)
        if grazing:
            lo=mp.mpf(0);hi=obs
            if q(lo)>=p:raise ValueError('node blocked by ground')
            for _ in range(digits*4):
                mid=(lo+hi)/2
                if q(mid)<p:lo=mid
                else:hi=mid
            turn=(lo+hi)/2
        nodes,weights=mp.gauss_quadrature(points,'legendre')
        def integral(start,end):
            edges=sorted(set([start,end]+[x for x in alts if start<x<end]+
                       [mp.mpf(float(x)) for x in ex.heights_m if start<x<end]))
            sums=[mp.mpf(0)]*4
            for a,b in zip(edges[:-1],edges[1:]):
                va=mp.sqrt(a-turn) if grazing else a;vb=mp.sqrt(b-turn) if grazing else b
                mid=(va+vb)/2;half=(vb-va)/2;alpha=mp.mpf(ex.alpha(400.,float((a+b)/2)))
                for node,weight in zip(nodes,weights):
                    v=mid+half*node;h=turn+v*v if grazing else v;r=R+h;nn=n(h);qq=r*nn
                    den=mp.sqrt((qq-p)*(qq+p));factor=half*weight*(2*v if grazing else 1)/den
                    for k,value in enumerate((p/r,qq,nn*qq,alpha*qq)):sums[k]+=factor*value
            return sums
        result=integral(turn if grazing else obs,target)
        if grazing:
            inbound=integral(turn,obs);result=[a+b for a,b in zip(result,inbound)]
        return result


def main():
    parser=argparse.ArgumentParser();parser.add_argument('--theta',type=float,required=True);parser.add_argument('--height',type=float,required=True);parser.add_argument('--label',required=True);args=parser.parse_args()
    mp.mp.dps=50;theta=args.theta;h=args.height;ex=Extinction.from_file(ABS_FILE)
    t=BackwardTable(make_model('production',ex,400.),ex,n_p=4,heights=heights());t.n_p=2000;t._build_nodes()
    with np.load(ROOT/'results/M4b2q_production_2000.npz') as z:t.direct=z['direct'];t.grazing=z['grazing']
    j=int(np.flatnonzero(t.heights==h)[0]);old=t.lookup(theta,h);branch=old['piece'];xs=t.u_nodes if branch=='direct' else t.w_nodes;ys=t.direct if branch=='direct' else t.grazing
    c=math.cos(math.radians(theta));x=c if branch=='direct' else math.sqrt(c-t.cos_limit)
    first=int(np.clip(np.searchsorted(xs,x)-1,0,len(xs)-4));ids=list(range(first,first+4));rows=[];values=[]
    for k in ids:
        cc=float(xs[k]) if branch=='direct' else float(t.cos_limit+xs[k]*xs[k]);coarse=node_reference(t.model,ex,cc,h,6,40)
        for points in (8,12,16,24,32):
            fine=node_reference(t.model,ex,cc,h,points,50)
            dp=abs(fine[0]-coarse[0])*(6371000.+h);dt=abs(fine[2]-coarse[2])/299792458*10**9
            if dp<mp.mpf('1e-6') and dt<mp.mpf('.001'):break
            coarse=fine
        else:raise RuntimeError(f'node reference does not converge {k}')
        weight=math.prod((x-xs[m])/(xs[k]-xs[m]) for m in ids if m!=k)
        row=dict(label=args.label,theta_deg=theta,h_asl_m=h,branch=branch,node_index=k,node_cos=repr(cc),coordinate=repr(float(xs[k])),weight=repr(float(weight)),reference_points=points,stability_position_m=mp.nstr(dp,16),stability_time_ns=mp.nstr(dt,16))
        for q,a,b in zip(('Phi','L','Lopt','tau'),ys[k,j],fine):row['stored_'+q]=repr(float(a));row['reference_'+q]=mp.nstr(b,30)
        rows.append(row);values.append(fine)
        print(args.label,'node',k,'reference points',points,flush=True)
    write(f'M4b2q_{args.label}_nodes.csv',rows)
    with (ROOT/'results/M4b2q_references.csv').open() as f:
        rr=next(r for r in csv.DictReader(f) if float(r['theta_deg'])==theta and float(r['h_asl_m'])==h)
    refx=mp.mpf(rr['reference_x_m']);refz=mp.mpf(rr['reference_z_m']);refL=mp.mpf(rr['reference_Lopt_m'])
    for k,v in zip(ids,values):ys[k,j]=[float(z) for z in v]
    substituted=t.lookup(theta,h)
    p=t.q_obs*math.sin(math.radians(theta));direct,grazing=t.quadrature(p,6371000.+h);q=direct if branch=='direct' else grazing
    r=6371000.+h;directE=(r*math.cos(q[0]),r*math.sin(q[0]))
    records=[]
    for name,x0,z0,L in [('stored_lookup',old['E'][0],old['E'][2],old['Lopt']),('reference_nodes_lookup',substituted['E'][0],substituted['E'][2],substituted['Lopt']),('builder_direct_query',directE[0],directE[1],q[2]),('independent_reference',refx,refz,refL)]:
        dx=mp.mpf(x0)-refx;dz=mp.mpf(z0)-refz;dt=(mp.mpf(L)-refL)/299792458*10**9
        records.append(dict(label=args.label,theta_deg=theta,h_asl_m=h,branch=branch,node_indices=' '.join(map(str,ids)),method=name,dx_m=mp.nstr(dx,22),dz_m=mp.nstr(dz,22),position_error_m=mp.nstr(mp.sqrt(dx*dx+dz*dz),22),signed_time_ns=mp.nstr(dt,22),raw_time_ns=mp.nstr(abs(dt),22)))
    write(f'M4b2q_{args.label}_decomposition.csv',records);print(records,flush=True)

if __name__=='__main__':main()

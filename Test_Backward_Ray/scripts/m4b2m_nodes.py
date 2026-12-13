"""High-precision references for the four nodes used by one production lookup."""
import bisect
import csv
import math
import sys
import time
from pathlib import Path
import mpmath as mp
import numpy as np
ROOT=Path(__file__).resolve().parent.parent
sys.path.insert(0,str(ROOT))
from scripts.m4b2k_checks import table,write
from tbr.atmosphere import Extinction
from tbr.paths import ABS_FILE


def reference(model,ex,cos_theta,digits=50,n_gauss=8):
    with mp.workdps(digits):
        R=mp.mpf(6371000);H=mp.mpf(2944);target=mp.mpf(119900)
        alts=[mp.mpf(v) for v in model.alt];lns=[mp.mpf(v) for v in model.lnN];slopes=[mp.mpf(v) for v in model.b]
        def n(h):
            if h<=0:return 1+mp.mpf(model.N0)
            if h>=alts[-1]:return mp.mpf(1)
            k=min(bisect.bisect_right(model.alt,float(h))-1,len(slopes)-1)
            return 1+mp.exp(lns[k]+slopes[k]*(h-alts[k]))
        def q(h):return (R+h)*n(h)
        cos=mp.mpf(float(cos_theta));p=q(H)*mp.sqrt(1-cos*cos)
        lo=mp.mpf(0);hi=H
        for _ in range(digits*4):
            mid=(lo+hi)/2
            if q(mid)<p:lo=mid
            else:hi=mid
        ht=(lo+hi)/2
        nodes,weights=mp.gauss_quadrature(n_gauss,'legendre')
        def integral(end):
            edges=sorted(set([ht,end]+[x for x in alts if ht<x<end]+[mp.mpf(float(v)) for v in ex.heights_m if ht<v<end]))
            accum=[mp.mpf(0)]*4
            for aa,bb in zip(edges[:-1],edges[1:]):
                va=mp.sqrt(aa-ht);vb=mp.sqrt(bb-ht);mid=(va+vb)/2;half=(vb-va)/2
                alpha=mp.mpf(ex.alpha(400.,float((aa+bb)/2)))
                for x,w in zip(nodes,weights):
                    v=mid+half*x;h=ht+v*v;r=R+h;nn=n(h);qq=r*nn
                    den=mp.sqrt((qq-p)*(qq+p));factor=half*w*2*v/den
                    for i,val in enumerate((p/r,qq,nn*qq,alpha*qq)):accum[i]+=factor*val
            return accum
        a=integral(H);b=integral(target)
        return [x+y for x,y in zip(a,b)]


def main():
    mp.mp.dps=50
    ex=Extinction.from_file(ABS_FILE);t=table('production',ex);theta=91.125;h=119900.;j=int(np.flatnonzero(t.heights==h)[0])
    x=math.sqrt(math.cos(math.radians(theta))-t.cos_limit);xs=t.w_nodes
    start=int(np.clip(np.searchsorted(xs,x)-1,0,len(xs)-4));indexes=list(range(start,start+4))
    print('branch grazing, x',repr(x),'indices',indexes,flush=True)
    result=t.lookup(theta,h);values=[];rows=[]
    for k in indexes:
        cos=float(t.cos_limit+xs[k]*xs[k]);begin=time.time();ref=reference(t.model,ex,cos)
        weight=math.prod((x-xs[m])/(xs[k]-xs[m]) for m in indexes if m!=k)
        row=dict(node_index=k,w=repr(float(xs[k])),node_cos=repr(cos),node_theta_deg=repr(math.degrees(math.acos(cos))),weight=repr(float(weight)))
        for q,stored,precise in zip(('Phi','L','Lopt','tau'),t.grazing[k,j],ref):
            row['stored_'+q]=repr(float(stored));row['reference_'+q]=mp.nstr(precise,35)
        rows.append(row);values.append(ref)
        print('node',k,'weight',weight,'elapsed',round(time.time()-begin,2),flush=True)
    write('M4b2m_nodes.csv',rows)
    reference_rows=[]
    with (ROOT/'results/M4b2l_production_reference.csv').open() as f:
        for row in csv.DictReader(f):
            if row['method']=='table':reference_rows.append(row)
    saved=reference_rows[0]
    refE=[mp.mpf(saved['reference_x_m']),mp.mpf(0),mp.mpf(saved['reference_z_m'])]
    refL=mp.mpf(saved['reference_Lopt_m']);radius=mp.mpf(6371000)+h;c=mp.mpf(299792458)
    old=t.grazing.copy()
    for k,node in zip(indexes,values):t.grazing[k,j]=[float(v) for v in node]
    replaced=t.lookup(theta,h)
    t.grazing=old
    # Evaluate exactly the intended product weights in MP at the same float64 x and nodes.
    def mp_interp(column):
        xx=mp.mpf(float(x));ys=[mp.mpf(float(xs[k])) for k in indexes]
        return sum(values[k][column]*mp.fprod((xx-ys[m])/(ys[k]-ys[m]) for m in range(4) if m!=k) for k in range(4))
    independent=[mp_interp(i) for i in range(4)]
    idealE=[radius*mp.cos(independent[0]),mp.mpf(0),radius*mp.sin(independent[0])]
    records=[]
    for label,E,L in [('original_lookup',result['E'],result['Lopt']),('reference_nodes_lookup',replaced['E'],replaced['Lopt']),('independent_mp_formula',idealE,independent[2])]:
        dx=mp.mpf(E[0])-refE[0];dz=mp.mpf(E[2])-refE[2];dt=(mp.mpf(L)-refL)/c*10**9
        records.append(dict(method=label,theta_deg=theta,h_asl_m=h,branch='grazing',table='production',query_w=repr(x),node_indices=' '.join(map(str,indexes)),dx_m=mp.nstr(dx,22),dy_m='0',dz_m=mp.nstr(dz,22),position_error_m=mp.nstr(mp.sqrt(dx*dx+dz*dz),22),signed_time_error_ns=mp.nstr(dt,22),raw_time_error_ns=mp.nstr(abs(dt),22),phi=mp.nstr(independent[0] if label=='independent_mp_formula' else (result if label=='original_lookup' else replaced)['Phi'],25),Lopt_m=mp.nstr(L,25)))
    write('M4b2m_decomposition.csv',records)
    xx=mp.mpf(float(x))
    exact_x=mp.sqrt(mp.cos(mp.mpf('91.125')*mp.pi/180)-mp.mpf(t.cos_limit))
    ynodes=[mp.mpf(float(xs[k])) for k in indexes]
    def at_x(column,query):
        return sum(values[k][column]*mp.fprod((query-ynodes[m])/(ynodes[k]-ynodes[m])
                   for m in range(4) if m!=k) for k in range(4))
    p0,p1=at_x(0,xx),at_x(0,exact_x)
    dl=at_x(2,exact_x)-at_x(2,xx)
    dx=radius*(mp.cos(p1)-mp.cos(p0));dz=radius*(mp.sin(p1)-mp.sin(p0))
    mapping=dict(query_w_float=mp.nstr(xx,30),query_w_high_precision=mp.nstr(exact_x,30),
                 difference_w=mp.nstr(exact_x-xx,20),position_difference_m=mp.nstr(mp.sqrt(dx*dx+dz*dz),20),
                 time_difference_ns=mp.nstr(dl/c*10**9,20),dx_m=mp.nstr(dx,20),dz_m=mp.nstr(dz,20))
    write('M4b2m_mapping.csv',[mapping])
    print('decomposition',records,flush=True)

if __name__=='__main__':main()

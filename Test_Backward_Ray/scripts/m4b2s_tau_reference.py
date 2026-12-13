"""Independent production optical-depth quadrature on all valid grid rays."""
import bisect
import csv
import sys
import time
from concurrent.futures import ProcessPoolExecutor,as_completed
from pathlib import Path
import mpmath as mp
ROOT=Path(__file__).resolve().parent.parent
sys.path.insert(0,str(ROOT))
from scripts.m4b2k_checks import write
from tbr.atmosphere import Extinction
from tbr.model import make_model
from tbr.paths import ABS_FILE


def calc(task,points=6,digits=35):
    theta,hs=task
    with mp.workdps(digits):
        ex=Extinction.from_file(ABS_FILE);model=make_model('production',ex,400.)
        R=mp.mpf(6371000);obs=mp.mpf(2944);a=mp.mpf(float(theta))*mp.pi/180
        alts=[mp.mpf(v) for v in model.alt];ys=[mp.mpf(v) for v in model.lnN];bs=[mp.mpf(v) for v in model.b]
        def n(h):
            if h<=0:return 1+mp.mpf(model.N0)
            if h>=alts[-1]:return mp.mpf(1)
            k=min(bisect.bisect_right(model.alt,float(h))-1,len(bs)-1)
            return 1+mp.exp(ys[k]+bs[k]*(h-alts[k]))
        def q(h):return (R+h)*n(h)
        p=q(obs)*mp.sin(a);grazing=theta>90;turn=mp.mpf(0)
        if grazing:
            lo=mp.mpf(0);hi=obs
            for _ in range(digits*4):
                mid=(lo+hi)/2
                if q(mid)<p:lo=mid
                else:hi=mid
            turn=(lo+hi)/2
        nodes,weights=mp.gauss_quadrature(points,'legendre');requested={mp.mpf(h):h for h in hs};start=turn if grazing else obs
        edges=sorted(set([start,obs]+[v for v in alts if start<v<max(hs)]+
                         [mp.mpf(float(v)) for v in ex.heights_m if start<v<max(hs)]+list(requested)))
        total=mp.mpf(0);inbound=None;output={}
        for lo,hi in zip(edges[:-1],edges[1:]):
            a=mp.sqrt(lo-turn) if grazing else lo;b=mp.sqrt(hi-turn) if grazing else hi
            mid=(a+b)/2;half=(b-a)/2;alpha=mp.mpf(ex.alpha(400.,float((lo+hi)/2)))
            if alpha:
                for node,weight in zip(nodes,weights):
                    v=mid+half*node;h=turn+v*v if grazing else v;qq=q(h)
                    total+=half*weight*(2*v if grazing else 1)*alpha*qq/mp.sqrt((qq-p)*(qq+p))
            if grazing and hi==obs:inbound=total
            if hi in requested:output[requested[hi]]=total+(inbound if grazing else 0)
        return {h:mp.nstr(v,25) for h,v in output.items()}


def main():
    with (ROOT/'results/M4b2q_full_grid.csv').open() as f:grid=list(csv.DictReader(f))
    groups={}
    for r in grid:groups.setdefault(float(r['theta_deg']),[]).append(float(r['h_asl_m']))
    validation=[]
    for theta in (0.,89.9,91.,91.475):
        test=(theta,groups[theta]);a=calc(test,6,35);b=calc(test,16,50)
        worst=max(test[1],key=lambda h:abs(mp.mpf(a[h])-mp.mpf(b[h])))
        stability=abs(mp.mpf(a[worst])-mp.mpf(b[worst]))
        if stability>mp.mpf('1e-6'):raise RuntimeError(f'tau quadrature unstable {theta}: {stability}')
        validation.append(dict(theta_deg=theta,worst_h_asl_m=worst,absolute_tau_difference=mp.nstr(stability,18),coarse_points=6,fine_points=16))
    write('M4b2s_tau_validation.csv',validation)
    print('tau quadrature validation',validation,flush=True)
    rows=[]
    with ProcessPoolExecutor(max_workers=3) as pool:
        futures={pool.submit(calc,task):task[0] for task in sorted(groups.items())}
        for k,f in enumerate(as_completed(futures),1):
            theta=futures[f];values=f.result()
            rows.extend(dict(theta_deg=theta,h_asl_m=h,reference_tau=value) for h,value in values.items())
            write('M4b2s_tau_reference.csv',rows)
            if k%10==0:print('tau reference rays',k,'/',len(groups),flush=True)
    assert len(rows)==990

if __name__=='__main__':main()

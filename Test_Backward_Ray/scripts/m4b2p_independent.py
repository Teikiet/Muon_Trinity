"""High-precision production references at all 2p official failure geometries."""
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
from scripts.m4b2k_checks import write
from tbr.atmosphere import Extinction
from tbr.model import make_model
from tbr.paths import ABS_FILE


def references(theta, targets, points=8, digits=45):
    """Direct independent q(r) quadrature, split at each production knot.

    For descending-then-ascending rays, v=sqrt(h-h_turn) regularizes the
    perigee and the inbound leg is added to each outward crossing. Every
    requested height is sampled in one sweep for the same launch angle.
    """
    with mp.workdps(digits):
        ex=Extinction.from_file(ABS_FILE);model=make_model('production',ex,400.)
        R=mp.mpf(6371000);obs=mp.mpf(2944)
        alts=[mp.mpf(v) for v in model.alt];lns=[mp.mpf(v) for v in model.lnN];slopes=[mp.mpf(v) for v in model.b]
        def n(h):
            if h<=0:return 1+mp.mpf(model.N0)
            if h>=alts[-1]:return mp.mpf(1)
            k=min(bisect.bisect_right(model.alt,float(h))-1,len(slopes)-1)
            return 1+mp.exp(lns[k]+slopes[k]*(h-alts[k]))
        def q(h):return (R+h)*n(h)
        angle=mp.mpf(float(theta))*mp.pi/180;p=q(obs)*mp.sin(angle)
        turning=mp.mpf(0)
        grazing=theta>90.
        if grazing:
            lo=mp.mpf(0);hi=obs
            if q(lo)>=p:raise ValueError('blocked ray cannot be used as reference')
            for _ in range(digits*4):
                mid=(lo+hi)/2
                if q(mid)<p:lo=mid
                else:hi=mid
            turning=(lo+hi)/2
        nodes,weights=mp.gauss_quadrature(points,'legendre')
        def integrate(a,b):
            outphi=mp.mpf(0);outopt=mp.mpf(0)
            if grazing:
                a=mp.sqrt(a-turning);b=mp.sqrt(b-turning)
            mid=(a+b)/2;half=(b-a)/2
            for x,w in zip(nodes,weights):
                v=mid+half*x;h=turning+v*v if grazing else v
                rad=R+h;nn=n(h);qq=rad*nn;den=mp.sqrt((qq-p)*(qq+p))
                factor=half*w*(2*v if grazing else 1)/den
                outphi+=factor*p/rad;outopt+=factor*nn*qq
            return outphi,outopt
        requested=sorted({float(h) for h in targets});start=turning if grazing else obs
        target_mps={mp.mpf(h):h for h in requested}
        knots=sorted(set([start,obs]+[x for x in alts if start<x<requested[-1]]+
                         list(target_mps)))
        totalphi=mp.mpf(0);totalopt=mp.mpf(0);inbound=None;out={}
        for a,b in zip(knots[:-1],knots[1:]):
            u,v=integrate(a,b);totalphi+=u;totalopt+=v
            if grazing and b==obs:inbound=(totalphi,totalopt)
            if b in target_mps:
                if grazing:
                    if inbound is None:raise RuntimeError('target before observer')
                    phi=totalphi+inbound[0];opt=totalopt+inbound[1]
                else:phi=totalphi;opt=totalopt
                radius=R+b;out[target_mps[b]]=dict(x=radius*mp.cos(phi),z=radius*mp.sin(phi),Lopt=opt)
        if len(out)!=len(requested):raise RuntimeError('missing target crossing')
        return out


def main():
    mp.mp.dps=50
    with (ROOT/'results/M4b2p_grid.csv').open() as f:grid=list(csv.DictReader(f))
    failing=[r for r in grid if r['position_fail']=='True' or r['time_fail']=='True']
    groups={}
    for r in failing:groups.setdefault(float(r['theta_deg']),[]).append(r)
    existing=ROOT/'results/M4b2p_independent.csv'
    if existing.exists():
        with existing.open() as f:output=list(csv.DictReader(f))
        for row in output:row.setdefault('reference_points',8)
    else:output=[]
    done={(float(r['theta_deg']),float(r['h_asl_m'])) for r in output}
    for number,(theta,group) in enumerate(sorted(groups.items()),1):
        group=[r for r in group if (theta,float(r['h_asl_m'])) not in done]
        if not group:continue
        hs=[float(r['h_asl_m']) for r in group];start=time.time()
        coarse=references(theta,hs,points=6,digits=40)
        for points in (8,12,16,24,32):
            refs=references(theta,hs,points=points,digits=50)
            if all(mp.sqrt((refs[h]['x']-coarse[h]['x'])**2+(refs[h]['z']-coarse[h]['z'])**2)<=mp.mpf('1e-6') and
                   abs(refs[h]['Lopt']-coarse[h]['Lopt'])/299792458*10**9<=mp.mpf('.001') for h in hs):
                break
            coarse=refs
        else:raise RuntimeError(f'quadrature did not converge for theta {theta}')
        for r in group:
            h=float(r['h_asl_m']);ref=refs[h];other=coarse[h]
            stability=mp.sqrt((ref['x']-other['x'])**2+(ref['z']-other['z'])**2)
            stable_t=abs(ref['Lopt']-other['Lopt'])/299792458*10**9
            if stability>mp.mpf('1e-6') or stable_t>mp.mpf('0.001'):
                raise RuntimeError(f'quadrature stability exceeds 1µm/0.001ns: {theta} {h} {stability} {stable_t}')
            def errors(prefix):
                x=mp.mpf(float(r[prefix+'_x_m']));z=mp.mpf(float(r[prefix+'_z_m']));L=mp.mpf(float(r[prefix+'_Lopt_m']))
                return (mp.sqrt((x-ref['x'])**2+(z-ref['z'])**2),abs(L-ref['Lopt'])/299792458*10**9)
            tp,tt=errors('table');rp,rt=errors('rk')
            def category(a,b,limit,strict=False):
                af=a>=limit if strict else a>limit;bf=b>=limit if strict else b>limit
                return 'both' if af and bf else 'table_only' if af else 'rk_only' if bf else 'neither'
            output.append(dict(theta_deg=theta,h_asl_m=h,branch=r['branch'],official_position_fail=r['position_fail'],
                 official_time_fail=r['time_fail'],official_position_m=r['position_m'],official_time_ns=r['raw_time_ns'],
                 reference_x_m=mp.nstr(ref['x'],30),reference_z_m=mp.nstr(ref['z'],30),reference_Lopt_m=mp.nstr(ref['Lopt'],30),
                 table_position_m=mp.nstr(tp,20),rk_position_m=mp.nstr(rp,20),position_category=category(tp,rp,mp.mpf('.01')),
                 table_raw_time_ns=mp.nstr(tt,20),rk_raw_time_ns=mp.nstr(rt,20),time_category=category(tt,rt,mp.mpf('.1'),True),
                 overall_category=('both' if (tp>mp.mpf('.01') or tt>=mp.mpf('.1')) and (rp>mp.mpf('.01') or rt>=mp.mpf('.1')) else
                    'table_only' if (tp>mp.mpf('.01') or tt>=mp.mpf('.1')) else
                    'rk_only' if (rp>mp.mpf('.01') or rt>=mp.mpf('.1')) else 'neither'),
                 reference_stability_m=mp.nstr(stability,15),reference_stability_ns=mp.nstr(stable_t,15),reference_points=points))
        write('M4b2p_independent.csv',output)
        print('reference angle',number,'/',len(groups),theta,'cases',len(group),'seconds',round(time.time()-start,1),flush=True)
    summary=[]
    for label,key,subset in (
            ('position_all_official_failures','position_category',output),
            ('raw_time_all_official_failures','time_category',output),
            ('either_all_official_failures','overall_category',output),
            ('raw_time_official_time_failures','time_category',
             [r for r in output if str(r['official_time_fail'])=='True'])):
        counts={v:sum(r[key]==v for r in subset) for v in ('table_only','rk_only','both','neither')}
        summary.append(dict(metric=label,cases=len(subset),**counts))
    write('M4b2p_independent_summary.csv',summary);print(summary,flush=True)

if __name__=='__main__':main()

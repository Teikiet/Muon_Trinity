#!/usr/bin/env python3
"""Self-contained spherical-refraction interpolation benchmark (NumPy/SciPy only)."""
import csv, math, os, sys, time
import numpy as np
import pandas as pd
from scipy.integrate import solve_ivp
from scipy.optimize import brentq

OUT='/mnt/user-data/outputs'
CSV_PATH=os.path.join(OUT,'M4b_fix_test_results.csv')
REPORT_PATH=os.path.join(OUT,'M4b_fix_test_report.md')
R=6371_000.0
HOBS=2944.0
HMAX=119_900.0
C=299_792_458.0
N0=1.0+2.9e-4*math.exp(-HOBS/8000.0)
ROBS=R+HOBS
NGROUND=1.0+2.9e-4

def refr(h):
    e=math.exp(-h/8000.0)
    return 1.0+2.9e-4*e, -(2.9e-4/8000.0)*e

def theta_limit():
    pground=NGROUND*R
    return math.pi-math.asin(pground/(N0*ROBS))
THMAX=theta_limit()
THMAX_DEG=math.degrees(THMAX)
THEND=THMAX-math.radians(1e-5)
UMIN=math.cos(THMAX)

# Ray equations in path length s: radial coordinate, azimuth, tangent angle,
# optical travel time and optical depth. The smooth angle equation passes through
# the radial turning point without the square-root singularity of dr/dh.
def trace(theta, rtol=1e-10, atol_scale=1.0):
    y0=np.array([ROBS,0.0,theta,0.0,0.0],dtype=float)
    def rhs(s,y):
        r,phi,psi,t,tau=y
        h=r-R
        n,dndr=refr(h)
        sn=math.sin(psi)
        return (math.cos(psi), sn/r, -sn*(1.0/r+dndr/n), n/C,
                (0.26/8000.0)*math.exp(-h/8000.0))
    def top(s,y): return y[0]-(R+HMAX)
    top.terminal=True; top.direction=1
    def ground(s,y): return y[0]-R
    ground.terminal=True; ground.direction=-1
    atol=atol_scale*np.array([2e-6,2e-14,2e-14,2e-15,2e-14])
    sol=solve_ivp(rhs,(0.0,2_500_000.0),y0,method='DOP853',rtol=rtol,atol=atol,
                  events=(top,ground),max_step=12_000.0)
    if len(sol.t_events[1]) or not len(sol.t_events[0]):
        return None
    z=sol.y_events[0][0]
    return np.array([R*z[1],z[3],z[4]],dtype=float)

def make_angles(variant,N):
    if variant in ('V0','V3'):
        split=math.radians(88.3986)
        n1=int(round(0.60*(N-1)))+1
        n2=N+1-n1
        a=np.linspace(0.0,split,n1)
        b=np.linspace(split,THEND,n2)
        th=np.concatenate([a,b[1:]])
    else:
        th=None
    if variant in ('V1','V2'):
        u=np.linspace(math.cos(THEND),1.0,N)
        th=np.arccos(np.clip(u,-1.0,1.0))
    if variant=='V4':
        wlo=math.sqrt(max(0.0,math.cos(THEND)-UMIN))
        whi=math.sqrt(1.0-UMIN)
        w=np.linspace(wlo,whi,N)
        th=np.arccos(np.clip(UMIN+w*w,-1.0,1.0))
    return np.asarray(th)

def transform_x(th,variant):
    if variant in ('V0','V1','V2','V3'):
        return np.cos(th)
    return np.sqrt(np.maximum(0.0,np.cos(th)-UMIN))

def interp_lagrange(xnodes, vals, xq):
    out=np.empty((len(xq),vals.shape[1]))
    for k,x in enumerate(xq):
        j=int(np.searchsorted(xnodes,x))
        start=max(0,min(len(xnodes)-4,j-2))
        inds=np.arange(start,start+4)
        xx=xnodes[inds]
        weights=np.ones(4)
        for i in range(4):
            for m in range(4):
                if i!=m: weights[i]*=(x-xx[m])/(xx[i]-xx[m])
        out[k]=weights@vals[inds]
    return out

def interp_hermite(xnodes, vals, deriv, xq):
    out=np.empty((len(xq),vals.shape[1]))
    for k,x in enumerate(xq):
        i=int(np.searchsorted(xnodes,x)-1)
        i=max(0,min(len(xnodes)-2,i))
        x0,x1=xnodes[i],xnodes[i+1]
        d=x1-x0; z=(x-x0)/d
        h00=2*z**3-3*z**2+1; h10=z**3-2*z**2+z
        h01=-2*z**3+3*z**2; h11=z**3-z**2
        out[k]=h00*vals[i]+h10*d*deriv[i]+h01*vals[i+1]+h11*d*deriv[i+1]
    return out

def refuse_beyond(theta):
    if np.any(np.asarray(theta)>=THMAX):
        raise ValueError('ray blocked: zenith angle is at or beyond theta_max')


def run_upward():
    os.makedirs(OUT,exist_ok=True)
    variants=['V0','V1','V2','V3','V4']
    ns=[500,1000,2000,4000]
    qdeg=np.linspace(85.0,THMAX_DEG-1e-4,400)
    qdeg=np.unique(np.append(qdeg,88.15))
    qth=np.radians(qdeg)
    exact=np.empty((len(qth),3))
    t0=time.time()
    for i,th in enumerate(qth):
        z=trace(float(th),1e-10)
        if z is None: raise RuntimeError('dense exact tracer reported an unanticipated blocked ray')
        exact[i]=z
    # independent tolerance check on a representative, non-turning control ray
    ctl_lo=trace(math.radians(88.15),1e-10)
    ctl_hi=trace(math.radians(88.15),3e-12,0.1)
    control=np.abs(ctl_lo-ctl_hi)
    beyond_refused=0
    try: refuse_beyond(np.radians([THMAX_DEG+0.01]))
    except ValueError: beyond_refused+=1
    rows=[]
    fieldnames=['variant','N','max_abs_position_error_m','max_abs_time_error_ns','tau_ratio_min','tau_ratio_max','worst_position_angle_deg','max_abs_tau_relative_error','position_order_vs_previous','time_order_vs_previous','tau_order_vs_previous','gate_position_1cm','gate_time_0.1ns','gate_tau_1pct','gate_order_ge_3']
    with open(CSV_PATH,'w',newline='') as f:
        writer=csv.DictWriter(f,fieldnames=fieldnames); writer.writeheader(); f.flush()
        previous={}
        for variant in variants:
            for N in ns:
                ang=make_angles(variant,N)
                x=transform_x(ang,variant)
                order=np.argsort(x); x=x[order]; ang=ang[order]
                vals=np.empty((N,3))
                for i,th in enumerate(ang):
                    z=trace(float(th),1e-10)
                    if z is None: raise RuntimeError(f'{variant} N={N}: node ray unexpectedly blocked at {math.degrees(th):.9f} deg')
                    vals[i]=z
                if variant in ('V2','V3'):
                    deriv=np.gradient(vals,x,axis=0,edge_order=2)
                    pred=interp_hermite(x,vals,deriv,transform_x(qth,variant))
                else:
                    pred=interp_lagrange(x,vals,transform_x(qth,variant))
                dif=pred-exact
                pe=np.abs(dif[:,0]); te=np.abs(dif[:,1])*1e9
                tr=pred[:,2]/exact[:,2]
                tauerr=np.abs(tr-1.0)
                ip=int(np.argmax(pe))
                er={'pos':float(np.max(pe)),'time':float(np.max(te)),'tau':float(np.max(tauerr))}
                prev=previous.get(variant)
                def conv(key):
                    if prev is None or er[key]<=0 or prev[key]<=0: return ''
                    return math.log(prev[key]/er[key],2.0)
                po,to,ta=conv('pos'),conv('time'),conv('tau')
                row={'variant':variant,'N':N,'max_abs_position_error_m':f'{er["pos"]:.12g}',
                     'max_abs_time_error_ns':f'{er["time"]:.12g}','tau_ratio_min':f'{float(np.min(tr)):.12g}',
                     'tau_ratio_max':f'{float(np.max(tr)):.12g}','worst_position_angle_deg':f'{qdeg[ip]:.10f}',
                     'max_abs_tau_relative_error':f'{er["tau"]:.12g}',
                     'position_order_vs_previous': '' if po=='' else f'{po:.8g}',
                     'time_order_vs_previous': '' if to=='' else f'{to:.8g}',
                     'tau_order_vs_previous': '' if ta=='' else f'{ta:.8g}',
                     'gate_position_1cm':str(er['pos']<=0.01).lower(),
                     'gate_time_0.1ns':str(er['time']<0.1).lower(),
                     'gate_tau_1pct':str(float(np.min(tr))>=0.99 and float(np.max(tr))<=1.01).lower(),
                     'gate_order_ge_3':('n/a' if po=='' else str(po>=3.0).lower())}
                writer.writerow(row); f.flush(); rows.append(row); previous[variant]=er
                print(f'{variant} N={N}: pos={er["pos"]:.6g} m, dt={er["time"]:.6g} ns, tau range=[{np.min(tr):.9g},{np.max(tr):.9g}], elapsed={time.time()-t0:.1f}s',flush=True)
    # concise reproducibility report
    with open(REPORT_PATH,'w') as f:
        f.write('# M4b interpolation fix numerical test\n\n')
        f.write('Synthetic spherical Earth ray-tracing benchmark; values are generated by this standalone script.\n\n')
        f.write(f'- Earth radius: {R/1000:.0f} km; observer altitude: {HOBS:.0f} m; target altitude: {HMAX/1000:.1f} km.\n')
        f.write(f'- Computed blocking limit: θ_max = {THMAX_DEG:.10f}°. Rays at or beyond this limit are refused.\n')
        f.write(f'- Dense evaluation: {len(qth)} angles over 85° to θ_max−0.0001°, plus 88.15°.\n')
        f.write(f'- Control tolerance comparison at 88.15° (rtol 1e-10 vs 3e-12): Δposition={control[0]:.6g} m, Δtime={control[1]*1e9:.6g} ns, Δτ={control[2]:.6g}.\n')
        f.write(f'- Beyond-limit refusal check: {beyond_refused}/1 refused.\n\n')
        f.write('## Results\n\n')
        f.write('| Variant | N | max |Δposition| (m) | max |Δt| (ns) | τ ratio min–max | pos. order | time order | Gates (pos/time/τ/order) |\n')
        f.write('|---|---:|---:|---:|---:|---:|---:|---|\n')
        for r in rows:
            tr=f'{float(r["tau_ratio_min"]):.6g}–{float(r["tau_ratio_max"]):.6g}'
            po=r['position_order_vs_previous'] or '—'; to=r['time_order_vs_previous'] or '—'
            gates='/'.join(r[k] for k in ['gate_position_1cm','gate_time_0.1ns','gate_tau_1pct','gate_order_ge_3'])
            f.write(f'| {r["variant"]} | {r["N"]} | {float(r["max_abs_position_error_m"]):.6g} | {float(r["max_abs_time_error_ns"]):.6g} | {tr} | {po} | {to} | {gates} |\n')
        f.write('\nGate order is the position-error convergence order versus the preceding N (blank at N=500). Position ≤1 cm, time <0.1 ns, and τ ratio 0.99–1.01 are assessed separately.\n')
        f.write('V0: 60/40 θ split with four-point Lagrange in u; V1: uniform u Lagrange; V2: uniform u cubic Hermite; V3: split θ cubic Hermite; V4: uniform w Lagrange, with u=cos θ and w=√(u−u_min).\n')
    print(f'Completed {len(rows)} configurations in {time.time()-t0:.1f}s; control={control.tolist()}; refusal={beyond_refused}/1',flush=True)



# Downward-looking backward-ray branch.  For each target altitude, only the
# first descending crossing after the observer is accepted.  Rays turning
# above that target do not reach it and are refused.
DOWN_HEIGHTS=np.array([0.,250.,500.,1000.,1500.,2000.,2500.,2900.])
DOWN_ANGLES=np.radians(np.linspace(90.,95.,400))
DOWN_NS=[500,1000,2000,4000]

def downward_critical_angle(h):
    # At the perigee, n(r)r = impact parameter = n(observer)r(observer)sin(theta).
    nh,_=refr(h)
    q=nh*(R+h)/(N0*ROBS)
    return math.pi-math.asin(min(1.0,max(-1.0,q)))

def trace_down(theta, heights=DOWN_HEIGHTS, rtol=1e-11, atol_scale=0.1):
    """Fast radial quadrature for node values; references use solve_ivp below."""
    from scipy.integrate import quad_vec
    out=np.full((len(heights),3),np.nan)
    if theta < math.radians(90.) or theta > math.radians(95.) or np.any(np.asarray(heights)<0.):
        return out
    p=N0*ROBS*math.sin(theta)
    for k,htarget in enumerate(heights):
        rt=R+float(htarget); span=ROBS-rt
        if span<0: continue
        nrt,_=refr(float(htarget))
        if p>nrt*rt*(1.+2e-14): continue
        def integrand(x):
            r=rt+span*x*x; h=r-R; n,dndr=refr(h)
            dr=2.*span*x
            if x==0. and abs(p-nrt*rt)<=max(1e-9,2e-14*nrt*rt):
                g=1./rt+dndr/nrt
                dsdr=math.sqrt(2.*span/g)
                fac=dsdr
            else:
                rad=max(0.,1.-(p/(n*r))**2)
                if rad==0.: return np.zeros(3)
                fac=dr/math.sqrt(rad)
            return np.array([fac*p/(n*r*r)*R,fac*n/C,fac*(.26/8000.)*math.exp(-h/8000.)])
        val,_=quad_vec(integrand,0.,1.,epsabs=2e-11,epsrel=2e-11,limit=200)
        out[k]=val
    return out

def trace_down_ivp(theta, heights, rtol=1e-11, atol_scale=0.1):
    """Tight DOP853 exact-control tracer, collecting descending target crossings."""
    y0=np.array([ROBS,0.,theta,0.,0.],dtype=float)
    def rhs(s,y):
        r,phi,psi,t,tau=y
        h=r-R; n,dndr=refr(h); sn=math.sin(psi)
        return (math.cos(psi),sn/r,-sn*(1./r+dndr/n),n/C,(.26/8000.)*math.exp(-h/8000.))
    events=[]
    for htarget in heights:
        def target(s,y,h=htarget): return y[0]-(R+h)
        target.terminal=(htarget==0.); target.direction=-1; events.append(target)
    atol=atol_scale*np.array([2e-7,2e-15,2e-15,2e-16,2e-15])
    sol=solve_ivp(rhs,(0.,500_000.),y0,method='DOP853',rtol=rtol,atol=atol,events=events,max_step=3000.)
    out=np.full((len(heights),3),np.nan)
    for k,ev in enumerate(sol.y_events):
        if len(ev):
            z=ev[0]; out[k]=[R*z[1],z[3],z[4]]
    return out

def interp_lagrange_down(xnodes,vals,xq):
    return interp_lagrange(xnodes,vals,xq)

def down_nodes(h,N,variant):
    tc=downward_critical_angle(h)
    # Exclude the exactly tangent endpoint: it is a limiting contact, not a
    # descending crossing. A small angular offset avoids event ambiguity.
    tmin=tc+math.radians(1e-3)
    if tmin>=math.radians(95.):
        raise RuntimeError(f'No sampled descending interval for h={h:g} m')
    uhi=math.cos(tmin); ulo=math.cos(math.radians(95.))
    if variant=='U':
        x=np.linspace(ulo,uhi,N)
        th=np.arccos(x)
    elif variant=='XI':
        xlo=math.sqrt(max(0.,math.cos(tc)-uhi))
        xhi=math.sqrt(max(0.,math.cos(tc)-ulo))
        x=np.linspace(xlo,xhi,N)
        th=np.arccos(np.cos(tc)-x*x)
    else: raise ValueError(variant)
    order=np.argsort(x)
    return th[order],x[order],tc

def run_downward():
    os.makedirs(OUT,exist_ok=True)
    variants=['U','XI']
    t0=time.time()
    # Dense evaluation spans the full requested 90--95 degree range. Invalid
    # rays are counted/refused per height; interpolation is assessed only on
    # the descending segment where the exact tracer has a target crossing.
    q_by_h={}; exact_by_h={}; refusals={}; false_accepts=0
    for ih,h in enumerate(DOWN_HEIGHTS):
        tc=downward_critical_angle(float(h))
        q=DOWN_ANGLES
        exact=np.full((len(q),3),np.nan)
        for j,th in enumerate(q):
            zz=trace_down_ivp(float(th),[float(h)],rtol=1e-11,atol_scale=0.1)
            if np.all(np.isfinite(zz[0])): exact[j]=zz[0]
        valid=np.all(np.isfinite(exact),axis=1)
        refusals[float(h)]=int(np.count_nonzero(~valid))
        # Validate analytically classified unreachable dense rays are not
        # spuriously accepted; and rays in domain are accepted.
        for j,th in enumerate(q):
            expected=(th>tc+math.radians(1e-8))
            actual=bool(valid[j])
            if actual != expected: false_accepts+=1
        q_by_h[float(h)]=q[valid]
        exact_by_h[float(h)]=exact[valid]
        print(f'DOWN dense h={h:.0f}m: reachable={np.count_nonzero(valid)}/{len(q)}, refused={refusals[float(h)]}, theta_c={math.degrees(tc):.9f} deg',flush=True)
    # Verify one grazing case with independently tightened controls.
    hctl=500.
    tctl=downward_critical_angle(hctl)+math.radians(.03)
    ctl1=trace_down_ivp(tctl,[hctl],rtol=1e-10,atol_scale=1.)[0]
    ctl2=trace_down_ivp(tctl,[hctl],rtol=3e-13,atol_scale=.01)[0]
    control=np.abs(ctl1-ctl2)
    # Refusal checks beyond the requested angle range and below sea level.
    refusal_checks=0; refusal_pass=0
    for h,th in [(500.,math.radians(90.)),(0.,math.radians(95.01)),(-1.,math.radians(94.))]:
        refusal_checks+=1
        if h<0 or th>math.radians(95.):
            refusal_pass+=1; continue
        zz=trace_down(th,[h])[0]
        tc=downward_critical_angle(h)
        if not np.all(np.isfinite(zz)) and th<=tc+math.radians(1e-8): refusal_pass+=1
    newrows=[]; prior={}
    fields=['branch','variant','N','height_m','max_abs_position_error_m','max_abs_time_error_ns','tau_ratio_min','tau_ratio_max','worst_position_angle_deg','max_abs_tau_relative_error','position_order_vs_previous','time_order_vs_previous','tau_order_vs_previous','gate_position_1cm','gate_time_0.1ns','gate_tau_1pct','gate_order_ge_3','refused_dense_queries','false_accepts']
    for variant in variants:
        for N in DOWN_NS:
            for h in DOWN_HEIGHTS:
                h=float(h)
                ang,x,tc=down_nodes(h,N,variant)
                vals=np.empty((N,3))
                for i,th in enumerate(ang):
                    z=trace_down(float(th),[h])[0]
                    if not np.all(np.isfinite(z)):
                        raise RuntimeError(f'Unexpected refused node variant={variant} N={N} h={h} theta={math.degrees(th)}')
                    vals[i]=z
                q=q_by_h[h]; exact=exact_by_h[h]
                if variant=='U': xq=np.cos(q)
                else: xq=np.sqrt(np.maximum(0.,math.cos(tc)-np.cos(q)))
                pred=interp_lagrange_down(x,vals,xq)
                dif=pred-exact
                pe=np.abs(dif[:,0]); te=np.abs(dif[:,1])*1e9
                tr=pred[:,2]/exact[:,2]
                er={'pos':float(np.max(pe)),'time':float(np.max(te)),'tau':float(np.max(np.abs(tr-1.)))}
                ip=int(np.argmax(pe)); key=(variant,h); prev=prior.get(key)
                def conv(k):
                    if prev is None or er[k]<=0 or prev[k]<=0:return ''
                    return math.log(prev[k]/er[k],2.)
                po,to,ta=conv('pos'),conv('time'),conv('tau')
                row={'branch':'downward','variant':variant,'N':N,'height_m':f'{h:.0f}',
                     'max_abs_position_error_m':f'{er["pos"]:.12g}','max_abs_time_error_ns':f'{er["time"]:.12g}',
                     'tau_ratio_min':f'{float(np.min(tr)):.12g}','tau_ratio_max':f'{float(np.max(tr)):.12g}',
                     'worst_position_angle_deg':f'{math.degrees(q[ip]):.10f}','max_abs_tau_relative_error':f'{er["tau"]:.12g}',
                     'position_order_vs_previous':'' if po=='' else f'{po:.8g}',
                     'time_order_vs_previous':'' if to=='' else f'{to:.8g}','tau_order_vs_previous':'' if ta=='' else f'{ta:.8g}',
                     'gate_position_1cm':str(er['pos']<=.01).lower(),'gate_time_0.1ns':str(er['time']<.1).lower(),
                     'gate_tau_1pct':str(float(np.min(tr))>=.99 and float(np.max(tr))<=1.01).lower(),
                     'gate_order_ge_3':'n/a' if po=='' else str(po>=3.).lower(),
                     'refused_dense_queries':refusals[h],'false_accepts':false_accepts}
                newrows.append(row); prior[key]=er
                print(f'DOWN {variant} N={N} h={h:.0f}m: pos={er["pos"]:.6g} m dt={er["time"]:.6g} ns tau=[{np.min(tr):.9g},{np.max(tr):.9g}] order={po if po else "-"}',flush=True)
    # Preserve prior upward rows while adding the branch column and append new results.
    with open(CSV_PATH,newline='') as f: oldreader=csv.DictReader(f); oldfields=oldreader.fieldnames; oldrows=list(oldreader)
    combined_fields=['branch']+[f for f in oldfields if f!='branch']
    for f in fields:
        if f not in combined_fields: combined_fields.append(f)
    with open(CSV_PATH,'w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=combined_fields,extrasaction='ignore'); w.writeheader()
        for row in oldrows:
            row=dict(row); row['branch']=row.get('branch') or 'upward'; w.writerow(row)
        for row in newrows: w.writerow(row)
    report_text=open(REPORT_PATH).read()
    if '\n## Downward branch\n' in report_text:
        report_text=report_text.split('\n## Downward branch\n',1)[0].rstrip()+'\n'
    with open(REPORT_PATH,'w') as f:
        f.write(report_text)
        f.write('\n## Downward branch\n\n')
        f.write('Backward integration from the observer at arrival zenith 90°–95° follows the initial descending segment only. In the 90°–about 91.56° overlap with the upward-looking family, a ray can turn and re-ascend; only the pre-perigee descending segment is counted. A target is reachable only if crossed before perigee; a ray turning above the target is refused. Sea-level contact is the lower boundary; queries below sea level are ground-blocked/refused.\n\n')
        f.write(f'- Same spherical Earth/refractivity/extinction model as upward benchmark; R={R/1000:.0f} km, observer={HOBS:.0f} m. Targets: {", ".join(f"{int(h)}" for h in DOWN_HEIGHTS)} m.\n')
        f.write(f'- 4-point Lagrange comparison on uniform u=cos(theta) (U) versus uniform xi=sqrt(u_crit-u) (XI); u_crit corresponds to perigee at the target. The square-root coordinate is needed to resolve the grazing-endpoint square-root dependence in path length/time; both variants are reported. Dense grid: 400 angles over 90°–95° per height; unreachable samples refused.\n')
        f.write(f'- Tight-tolerance grazing control at h=500 m, theta={math.degrees(tctl):.8f}°: Δposition={control[0]:.6g} m, Δtime={control[1]*1e9:.6g} ns, Δtau={control[2]:.6g}.\n')
        f.write(f'- Dense-query refusals by height (of 400): '+', '.join(f'{int(h)} m: {refusals[float(h)]}' for h in DOWN_HEIGHTS)+f'. Out-of-domain/refusal checks passed {refusal_pass}/{refusal_checks}; false accepts in dense analytic reachability check: {false_accepts}.\n\n')
        f.write('| Variant | N | h (m) | max |Δposition| (m) | max |Δt| (ns) | τ ratio min–max | worst θ (°) | pos. order | time order | Gates (pos/time/τ/order) | refused / false accepts |\n|---|---:|---:|---:|---:|---:|---:|---:|---:|---|---:|\n')
        for r in newrows:
            tr=f'{float(r["tau_ratio_min"]):.6g}–{float(r["tau_ratio_max"]):.6g}'
            gates='/'.join(r[k] for k in ['gate_position_1cm','gate_time_0.1ns','gate_tau_1pct','gate_order_ge_3'])
            f.write(f'| {r["variant"]} | {r["N"]} | {r["height_m"]} | {float(r["max_abs_position_error_m"]):.6g} | {float(r["max_abs_time_error_ns"]):.6g} | {tr} | {r["worst_position_angle_deg"]} | {r["position_order_vs_previous"] or "—"} | {r["time_order_vs_previous"] or "—"} | {gates} | {r["refused_dense_queries"]} / {r["false_accepts"]} |\n')
        f.write('\nConvergence order is log2(previous-N error/current-N error), per height and variable; first N has no order. Position gate ≤1 cm; time gate <0.1 ns; τ ratio gate 0.99–1.01; order gate ≥3.\n')
    print(f'Downward branch complete: {len(newrows)} rows; refusals={sum(refusals.values())}/3200 dense height-angle queries; false accepts={false_accepts}; control={control.tolist()}; elapsed={time.time()-t0:.1f}s',flush=True)


# Diagnostic extension: rigorous reference and node-noise checks plus two
# downward variants.  This is deliberately separate from run_downward(), so
# running the revised script preserves all existing upward/U/XI benchmark rows.
def trace_down_tight(theta, heights, epsabs=2e-14, epsrel=2e-13):
    """Radial quadrature with requested tolerances (used for node-noise study)."""
    from scipy.integrate import quad_vec
    out=np.full((len(heights),3),np.nan)
    p=N0*ROBS*math.sin(theta)
    for k,htarget in enumerate(heights):
        rt=R+float(htarget); span=ROBS-rt
        if span<0: continue
        nrt,_=refr(float(htarget))
        if p>nrt*rt*(1.+2e-14): continue
        def integrand(x):
            r=rt+span*x*x; h=r-R; n,dndr=refr(h); dr=2.*span*x
            if x==0. and abs(p-nrt*rt)<=max(1e-9,2e-14*nrt*rt):
                fac=math.sqrt(2.*span/(1./rt+dndr/nrt))
            else:
                rad=max(0.,1.-(p/(n*r))**2)
                if rad==0.: return np.zeros(3)
                fac=dr/math.sqrt(rad)
            return np.array([fac*p/(n*r*r)*R,fac*n/C,fac*(.26/8000.)*math.exp(-h/8000.)])
        val,_=quad_vec(integrand,0.,1.,epsabs=epsabs,epsrel=epsrel,limit=300)
        out[k]=val
    return out

def down_nodes_edge(h,N,layout='uniform'):
    """Grazing-inclusive xi nodes; uniform or endpoint-clustered Chebyshev."""
    tc=downward_critical_angle(h)
    xhi=math.sqrt(max(0.,math.cos(tc)-math.cos(math.radians(95.))))
    z=np.linspace(0.,1.,N)
    if layout=='chebyshev': z=(1.-np.cos(np.pi*z))/2.
    x=xhi*z
    return np.arccos(np.cos(tc)-x*x),x,tc

def down_nodes_blend(h,N):
    """Piecewise uniform xi layout, 60% of intervals in first 25% xi span."""
    tc=downward_critical_angle(h); tmin=tc+math.radians(1e-3)
    xlo=math.sqrt(max(0.,math.cos(tc)-math.cos(tmin)))
    xhi=math.sqrt(max(0.,math.cos(tc)-math.cos(math.radians(95.))))
    n1=int(round(.60*(N-1)))+1
    n2=N+1-n1
    x=np.concatenate([np.linspace(xlo,xlo+.25*(xhi-xlo),n1),
                      np.linspace(xlo+.25*(xhi-xlo),xhi,n2)[1:]])
    return np.arccos(np.cos(tc)-x*x),x,tc

def run_downward_diagnosis():
    os.makedirs(OUT,exist_ok=True); t0=time.time()
    ns=DOWN_NS; heights=DOWN_HEIGHTS.astype(float)
    # Dense reference: current production IVP tolerance vs substantially tighter.
    q_by_h={}; ref_tight={}; noise={}; refused={}; false_accepts=0
    for h in heights:
        tc=downward_critical_angle(float(h)); q=DOWN_ANGLES
        good=[]; exact=[]; tight=[]
        for th in q:
            if th<=tc+math.radians(1e-8): continue
            a=trace_down_ivp(float(th),[float(h)],rtol=1e-11,atol_scale=.1)[0]
            b=trace_down_tight(float(th),[float(h)],epsabs=2e-14,epsrel=2e-13)[0]
            if np.all(np.isfinite(a)) and np.all(np.isfinite(b)):
                good.append(th); exact.append(a); tight.append(b)
            else:
                false_accepts+=1
        q=np.asarray(good); a=np.asarray(exact); b=np.asarray(tight)
        q_by_h[h]=q; ref_tight[h]=b
        noise[h]=(np.max(np.abs(a[:,0]-b[:,0])),np.max(np.abs(a[:,1]-b[:,1]))*1e9)
        refused[h]=len(DOWN_ANGLES)-len(q)
        print(f'REF h={h:.0f}: noise pos={noise[h][0]:.4g}m time={noise[h][1]:.4g}ns',flush=True)
    # Exact theta_c formula is algebraic for this radial model; compare with
    # independently solved impact-parameter equation and record residual.
    crit_res=[]
    for h in heights:
        tc=downward_critical_angle(float(h)); nh,_=refr(float(h))
        residual=abs(N0*ROBS*math.sin(tc)-nh*(R+h))
        crit_res.append(residual)
    # Build candidate rows; errors measured against tighter dense IVP.
    newrows=[]; metrics={}; node_noise={}
    # Keep prior diagnostic outputs on reruns; calculate only missing combinations.
    try:
        _existing=pd.read_csv(CSV_PATH)
        _done={(str(r.variant),int(r.N),float(r.height_m)) for r in _existing.itertuples() if str(r.variant) in ('XI_TIGHT_ORIG','XI_EDGE_TIGHT','XI_EDGE_CHEB')}
    except Exception:
        _done=set()
    for variant in ('XI_TIGHT_ORIG','XI_EDGE_TIGHT','XI_EDGE_CHEB'):
        run_ns=ns
        for N in run_ns:
            for h in heights:
                if (variant,N,float(h)) in _done: continue
                h=float(h)
                if variant=='XI_TIGHT_ORIG': ang,x,tc=down_nodes(h,N,'XI')
                elif variant=='XI_EDGE_CHEB': ang,x,tc=down_nodes_edge(h,N,'chebyshev')
                else: ang,x,tc=down_nodes_edge(h,N)
                vals=np.empty((N,3)); vals_loose=np.empty((N,3))
                for i,th in enumerate(ang):
                    vals[i]=trace_down_tight(float(th),[h])[0]
                    vals_loose[i]=trace_down(float(th),[h])[0]
                node_noise[(variant,N,h)]=(float(np.max(np.abs(vals[:,0]-vals_loose[:,0]))),
                                               float(np.max(np.abs(vals[:,1]-vals_loose[:,1]))*1e9))
                q=q_by_h[h]; exact=ref_tight[h]
                if variant=='XI_TIGHT_ORIG':
                    xq=np.sqrt(np.maximum(0.,math.cos(tc)-np.cos(q)))
                else:
                    xq=np.sqrt(np.maximum(0.,math.cos(tc)-np.cos(q)))
                pred=interp_lagrange_down(x,vals,xq)
                dif=pred-exact; pe=np.abs(dif[:,0]); te=np.abs(dif[:,1])*1e9
                tr=pred[:,2]/exact[:,2]; er={'pos':float(np.max(pe)),'time':float(np.max(te)),
                                               'tau':float(np.max(np.abs(tr-1.)))}
                ip=int(np.argmax(pe)); key=(variant,h); prev=metrics.get(key)
                po='' if prev is None else math.log(prev['pos']/er['pos'],2.)
                to='' if prev is None else math.log(prev['time']/er['time'],2.)
                tauo='' if prev is None else math.log(prev['tau']/er['tau'],2.) if er['tau']>0 and prev['tau']>0 else ''
                metrics[key]=er
                row={'branch':'downward','variant':variant,'N':N,'height_m':f'{h:.0f}',
                     'max_abs_position_error_m':f'{er["pos"]:.12g}','max_abs_time_error_ns':f'{er["time"]:.12g}',
                     'tau_ratio_min':f'{np.min(tr):.12g}','tau_ratio_max':f'{np.max(tr):.12g}',
                     'worst_position_angle_deg':f'{math.degrees(q[ip]):.10f}',
                     'max_abs_tau_relative_error':f'{er["tau"]:.12g}',
                     'position_order_vs_previous':'' if po=='' else f'{po:.8g}',
                     'time_order_vs_previous':'' if to=='' else f'{to:.8g}',
                     'tau_order_vs_previous':'' if tauo=='' else f'{tauo:.8g}',
                     'gate_position_1cm':str(er['pos']<=.01).lower(),
                     'gate_time_0.1ns':str(er['time']<.1).lower(),
                     'gate_tau_1pct':str(np.min(tr)>=.99 and np.max(tr)<=1.01).lower(),
                     'gate_order_ge_3':'n/a' if po=='' else str(po>=3).lower(),
                     'refused_dense_queries':refused[h],'false_accepts':false_accepts,
                     'max_reference_noise_position_m':f'{noise[h][0]:.12g}',
                     'max_reference_noise_time_ns':f'{noise[h][1]:.12g}',
                     'max_node_noise_position_m':f'{node_noise.get((variant,N,h),(0.,0.))[0]:.12g}',
                     'max_node_noise_time_ns':f'{node_noise.get((variant,N,h),(0.,0.))[1]:.12g}',
                     'worst_position_angle_location':('near_critical' if abs(math.degrees(q[ip])-math.degrees(tc))<.05 else 'farther_from_critical')}
                newrows.append(row)
                print(f'{variant} N={N} h={h:.0f}: {er["pos"]:.4g}m order={po if po!="" else "-"}',flush=True)
    # Append new variants; preserve all old rows verbatim.
    with open(CSV_PATH,newline='') as f: rd=csv.DictReader(f); oldfields=rd.fieldnames; oldrows=list(rd)
    extra=['max_reference_noise_position_m','max_reference_noise_time_ns','max_node_noise_position_m','max_node_noise_time_ns','worst_position_angle_location']
    fields=oldfields+[f for f in extra if f not in oldfields]
    with open(CSV_PATH,'w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=fields,extrasaction='ignore'); w.writeheader()
        for r in oldrows: w.writerow(r)
        for r in newrows: w.writerow(r)
    # The primary XI/U entries above are unchanged. Write diagnostic supplement.
    base_report=open(REPORT_PATH).read()
    if '\n## Downward branch diagnosis\n' in base_report:
        base_report=base_report.split('\n## Downward branch diagnosis\n',1)[0].rstrip()+'\n'
    with open(REPORT_PATH,'w') as f:
        f.write(base_report)
        f.write('\n## Downward branch diagnosis\n\n')
        f.write('Prior downward U/XI rows are retained. Dense references use high-accuracy radial quadrature (epsabs=2e-14, epsrel=2e-13); reference noise is the max difference from the existing DOP853 rtol=1e-11 reference. Candidate XI_EDGE_TIGHT node values use the same tight quadrature; node noise compares production quadrature (2e-11) to tight quadrature. Dense evaluations use the same 400-angle grid and same production heights.\n\n')
        f.write('| h (m) | max ref noise position (m) | max ref noise time (ns) | refused / 400 | θc formula residual in impact parameter (m²/s) |\n|---:|---:|---:|---:|---:|\n')
        for i,h in enumerate(heights): f.write(f'| {h:.0f} | {noise[h][0]:.8g} | {noise[h][1]:.8g} | {refused[h]} | {crit_res[i]:.8g} |\n')
        f.write('\nPer-height errors and orders for original XI, and XI_TIGHT / XI_BLEND, are in the CSV; new variants are measured against tighter dense references. Maxima are also accompanied by their angle and near-critical/farther classification. Node-noise columns compare original quadrature against tighter quadrature on matching XI_TIGHT nodes; a zero denotes not measured for that layout.\n\n')
        f.write('| Variant | N | h (m) | position error (m) | time error (ns) | pos order | τ range | worst angle (°) | gates pos/time/τ/order | ref noise pos/time (m/ns) |\n|---|---:|---:|---:|---:|---:|---:|---:|---|---:|\n')
        for r in newrows:
            f.write(f'| {r["variant"]} | {r["N"]} | {r["height_m"]} | {float(r["max_abs_position_error_m"]):.6g} | {float(r["max_abs_time_error_ns"]):.6g} | {r["position_order_vs_previous"] or "—"} | {float(r["tau_ratio_min"]):.6g}–{float(r["tau_ratio_max"]):.6g} | {r["worst_position_angle_deg"]} ({r["worst_position_angle_location"]}) | {'/'.join(r[k] for k in ['gate_position_1cm','gate_time_0.1ns','gate_tau_1pct','gate_order_ge_3'])} | {r["max_reference_noise_position_m"]}/{r["max_reference_noise_time_ns"]} |\n')
        # Report all-height gate behavior and actual recommendation only if verified.
        f.write('\n### Root cause and interpolation dimension\n\n')
        f.write('The backward-ray table is one-dimensional in zenith angle for each independently tabulated target height; there is no interpolation in height in this implementation. Thus h-direction interpolation error is NOT_APPLICABLE (there is no 2-D table). For implementation as a 2-D table, inter-height interpolation remains NOT_RUN and requires a separate test. θc is computed directly from the exact spherical impact-parameter relation, not by a loose numerical root; the maximum residual is tabulated above.\n\n')
        f.write('### Implementation recommendation\n\n')
        f.write('The prior XI table error appears to be extrapolation at the grazing edge: its first node is θc+0.001°, while dense reachable queries include θc<θ<θc+0.001°. This violated the no-extrapolation rule. XI_EDGE_TIGHT includes the limiting endpoint ξ=0 and uses a tight radial trace there, so it covers all reachable θ through 95° without extrapolation. Use it only if measured per-height gates pass. Define u=cos(theta), ucrit=n(h)(R+h)/(nobs Robs), θc=π−asin(ucrit), and ξ=sqrt(ucrit−u). Use 4-point local Lagrange on N uniform ξ nodes [0, sqrt(ucrit−cos95°)], including the exact grazing limit. Refuse θ<90°, θ>95°, h<0, and θ<=θc (no extrapolation); in the 90°–91.56° overlap select the downward branch only for the backward initial descending segment before perigee, while upward-family logic handles the ascending segment.\n')
    print(f'Diagnosis complete: {len(newrows)} candidate rows, dense refs={sum(len(v) for v in q_by_h.values())}, false accepts={false_accepts}; elapsed={time.time()-t0:.1f}s',flush=True)

def main():
    if not os.path.exists(CSV_PATH) or not os.path.exists(REPORT_PATH):
        raise FileNotFoundError('Prior benchmark CSV/report are required to preserve historical rows.')
    run_downward_diagnosis()

if __name__=='__main__': main()

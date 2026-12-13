"""Independent multiprecision adaptive DP5 tracer for production rays.

State and height-crossing landings use mpmath; the 10 m production model is
sampled directly, without using radial quadrature or lookup-table values.
"""
import bisect
import mpmath as mp


def trace(model, theta_deg, heights, *, digits=40, rtol='1e-13', scale_factor='1'):
    with mp.workdps(digits):
        R=mp.mpf(6371000);obs=mp.mpf(2944);theta=mp.mpf(float(theta_deg))*mp.pi/180
        alts=[mp.mpf(a) for a in model.alt];ys=[mp.mpf(a) for a in model.lnN];bs=[mp.mpf(a) for a in model.b]
        alphas=[mp.mpf(a) for a in model._alpha];abs_h=model._hs
        def nderiv(h):
            if h<=0:return 1+mp.mpf(model.N0),mp.mpf(0)
            if h>=alts[-1]:return mp.mpf(1),mp.mpf(0)
            i=min(bisect.bisect_right(model.alt,float(h))-1,len(bs)-1)
            n=mp.exp(ys[i]+bs[i]*(h-alts[i]));return 1+n,bs[i]*n
        def rhs(y):
            x,z,ux,uz,_,_=y;r=mp.sqrt(x*x+z*z);h=r-R;n,dn=nderiv(h)
            projection=(ux*x+uz*z)*dn/r
            if h>=abs_h[-1]:alpha=mp.mpf(0)
            else:alpha=alphas[max(0,min(bisect.bisect_right(abs_h,float(h))-1,len(alphas)-1))]
            return [ux,uz,(dn*x/r-projection*ux)/n,(dn*z/r-projection*uz)/n,n,alpha]
        def f(a,b=1):return mp.mpf(a)/b
        A=[[],[f(1,5)],[f(3,40),f(9,40)],[f(44,45),-f(56,15),f(32,9)],
           [f(19372,6561),-f(25360,2187),f(64448,6561),-f(212,729)],
           [f(9017,3168),-f(355,33),f(46732,5247),f(49,176),-f(5103,18656)],
           [f(35,384),0,f(500,1113),f(125,192),-f(2187,6784),f(11,84)]]
        B5=[f(35,384),0,f(500,1113),f(125,192),-f(2187,6784),f(11,84),0]
        B4=[f(5179,57600),0,f(7571,16695),f(393,640),-f(92097,339200),f(187,2100),f(1,40)]
        def step(y,ds):
            stages=[]
            for k in range(7):
                state=[y[i]+ds*sum(A[k][j]*stages[j][i] for j in range(k)) for i in range(6)]
                stages.append(rhs(state))
            high=[y[i]+ds*sum(B5[j]*stages[j][i] for j in range(7)) for i in range(6)]
            low=[y[i]+ds*sum(B4[j]*stages[j][i] for j in range(7)) for i in range(6)]
            return high,low
        def radius(y):return mp.sqrt(y[0]*y[0]+y[1]*y[1])
        y=[R+obs,mp.mpf(0),mp.cos(theta),mp.sin(theta),mp.mpf(0),mp.mpf(0)]
        p=(R+obs)*nderiv(obs)[0]*mp.sin(theta)
        if theta>mp.pi/2 and p<=R*nderiv(mp.mpf(0))[0]:return dict(status='ground',crossings={},steps=0,rejected=0)
        targets=sorted(float(h) for h in heights);pending=set(targets);crossings={};ds=mp.mpf(50);path=mp.mpf(0);accepted=0;rejected=0
        rt=mp.mpf(rtol);absolute=[mp.mpf(scale_factor)*mp.mpf(x) for x in ('1e-7','1e-7','1e-14','1e-14','1e-7','1e-9')]
        while pending and accepted<500000 and path<mp.mpf(4e6):
            ds=min(ds,mp.mpf(5000));high,low=step(y,ds)
            # Error scales use position increments rather than the Earth's radius.
            scales=[absolute[i]+rt*max(abs(high[i]-y[i]),mp.mpf(1)) for i in range(6)]
            error=max(abs(high[i]-low[i])/scales[i] for i in range(6))
            if error>1:
                ds*=max(mp.mpf('.1'),mp.mpf('.9')*error**(-f(1,5)));rejected+=1;continue
            accepted+=1;r0=radius(y);r1=radius(high)
            for h in sorted(pending):
                target=R+mp.mpf(h)
                if r0<=target<=r1:
                    lo=mp.mpf(0);hi=ds
                    for _ in range(80):
                        mid=(lo+hi)/2;at,_=step(y,mid)
                        if radius(at)<target:lo=mid
                        else:hi=mid
                        if hi-lo<mp.mpf('1e-16'):break
                    hit,_=step(y,(lo+hi)/2)
                    crossings[h]=dict(x=hit[0],z=hit[1],ux=hit[2],uz=hit[3],Lopt=hit[4],tau=hit[5])
                    pending.remove(h)
            y=high;path+=ds
            ds*=2 if error==0 else min(mp.mpf(2),max(mp.mpf('.2'),mp.mpf('.9')*error**(-f(1,5))))
        if pending:raise RuntimeError(f'production MP RK did not reach {sorted(pending)}; theta={theta_deg}, steps={accepted}')
        return dict(status='ok',crossings=crossings,steps=accepted,rejected=rejected)

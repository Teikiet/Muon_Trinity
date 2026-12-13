"""Independent multiprecision adaptive Dormand-Prince control for M4b-2i.

This diagnostic tracer covers downward pre-perigee paths whose endpoints lie
within the 2--3 km atmosphere/extinction slab. It selects its own steps and
locates height crossings using multiprecision bisection and RK re-landing.
"""
import bisect
import mpmath as mp


def _ratio(a,b=1):
    return mp.mpf(a)/b


def trace(model, extinction, theta_deg, h_target, *, rtol='1e-19', digits=50):
    if not (2000. < float(h_target) < 2944.):
        raise ValueError('diagnostic tracer currently covers targets in the 2--3 km slab')
    with mp.workdps(digits):
        R=mp.mpf(6371000);hobs=mp.mpf(2944);target=R+mp.mpf(h_target)
        ys=[mp.mpf(x) for x in model.lnN];cs=[mp.mpf(x) for x in model.c]
        knots=[mp.mpf(x) for x in model.alt_km]
        alpha=mp.mpf(extinction.alpha(400.,(float(h_target)+2944.)/2))
        def n_and_derivative(h):
            x=h/1000;k=min(max(bisect.bisect_right(model.alt_km,float(x))-1,0),len(knots)-2)
            w=knots[k+1]-knots[k];a=(knots[k+1]-x)/w;b=(x-knots[k])/w
            S=a*ys[k]+b*ys[k+1]+((a**3-a)*cs[k]+(b**3-b)*cs[k+1])*w*w/3
            dS=((ys[k+1]-ys[k])/w+w/3*(-(3*a*a-1)*cs[k]+(3*b*b-1)*cs[k+1]))/1000
            N=mp.exp(S);return 1+N,N*dS
        def rhs(y):
            x,z,ux,uz,_,_=y;r=mp.sqrt(x*x+z*z);n,dn=n_and_derivative(r-R)
            dot=(ux*x+uz*z)*dn/r
            return [ux,uz,(dn*x/r-dot*ux)/n,(dn*z/r-dot*uz)/n,n,alpha]
        # Dormand-Prince 5(4), with embedded error control in multiprecision.
        A=[[],[_ratio(1,5)],[_ratio(3,40),_ratio(9,40)],
           [_ratio(44,45),-_ratio(56,15),_ratio(32,9)],
           [_ratio(19372,6561),-_ratio(25360,2187),_ratio(64448,6561),-_ratio(212,729)],
           [_ratio(9017,3168),-_ratio(355,33),_ratio(46732,5247),_ratio(49,176),-_ratio(5103,18656)],
           [_ratio(35,384),0,_ratio(500,1113),_ratio(125,192),-_ratio(2187,6784),_ratio(11,84)]]
        B5=[_ratio(35,384),0,_ratio(500,1113),_ratio(125,192),-_ratio(2187,6784),_ratio(11,84),0]
        B4=[_ratio(5179,57600),0,_ratio(7571,16695),_ratio(393,640),-_ratio(92097,339200),_ratio(187,2100),_ratio(1,40)]
        def step(y,h):
            ks=[]
            for stage in range(7):
                z=[y[i]+h*sum(A[stage][j]*ks[j][i] for j in range(stage)) for i in range(6)]
                ks.append(rhs(z))
            fifth=[y[i]+h*sum(B5[j]*ks[j][i] for j in range(7)) for i in range(6)]
            fourth=[y[i]+h*sum(B4[j]*ks[j][i] for j in range(7)) for i in range(6)]
            return fifth,fourth
        angle=mp.mpf(float(theta_deg))*mp.pi/180
        y=[R+hobs,mp.mpf(0),mp.cos(angle),mp.sin(angle),mp.mpf(0),mp.mpf(0)]
        h=mp.mpf(10);path=mp.mpf(0);rt=mp.mpf(rtol);accepted=0;rejected=0
        while accepted<200000 and path<mp.mpf(3e6):
            ynew,ylow=step(y,h)
            scale=[mp.mpf('1e-25')+rt*max(abs(y[i]),abs(ynew[i])) for i in range(6)]
            error=max(abs(ynew[i]-ylow[i])/scale[i] for i in range(6))
            if error>1:
                h*=max(mp.mpf('0.1'),mp.mpf('0.9')*error**(-mp.mpf(1)/5));rejected+=1;continue
            accepted+=1
            if mp.sqrt(ynew[0]**2+ynew[1]**2)<=target:
                lo=mp.mpf(0);hi=h
                for _ in range(120):
                    mid=(lo+hi)/2;land,_=step(y,mid)
                    if mp.sqrt(land[0]**2+land[1]**2)>target:lo=mid
                    else:hi=mid
                    if hi-lo<mp.mpf('1e-25'):break
                ds=(lo+hi)/2;hit,_=step(y,ds)
                return dict(x=hit[0],z=hit[1],Lopt=hit[4],tau=hit[5],path=path+ds,
                            steps=accepted,rejected=rejected,
                            crossing_radial_residual=mp.sqrt(hit[0]**2+hit[1]**2)-target,
                            rtol=rtol,digits=digits)
            y=ynew;path+=h
            h*=2 if error==0 else min(mp.mpf(2),max(mp.mpf('0.2'),mp.mpf('0.9')*error**(-mp.mpf(1)/5)))
        raise RuntimeError(f'multiprecision RK did not reach h={h_target}, theta={theta_deg}')

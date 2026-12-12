"""High-precision primary-model radial reference used only for diagnosis."""
import math
from pathlib import Path
import sys
import mpmath as mp
import numpy as np
ROOT=Path(__file__).resolve().parent.parent
sys.path.insert(0,str(ROOT))
from tbr.atmosphere import Extinction,EARTH_RADIUS_M
from tbr.model import make_model
from tbr.paths import ABS_FILE

mp.mp.dps=60
extinction=Extinction.from_file(ABS_FILE)
model=make_model('primary',extinction,400.)
R=mp.mpf(EARTH_RADIUS_M);H=mp.mpf(2944)
ys=[mp.mpf(x) for x in model.lnN];cs=[mp.mpf(x) for x in model.c];knots=[mp.mpf(x) for x in model.alt_km]
def N(h):
    if h<=0:return mp.exp(ys[0])
    x=h/1000;k=min(max(int(np.searchsorted(model.alt_km,float(x),side='right'))-1,0),len(knots)-2)
    w=knots[k+1]-knots[k];a=(knots[k+1]-x)/w;b=(x-knots[k])/w
    return mp.exp(a*ys[k]+b*ys[k+1]+((a**3-a)*cs[k]+(b**3-b)*cs[k+1])*w*w/3)
def q(h):return (R+h)*(1+N(h))
qo=q(H);qg=q(mp.mpf(0))

def solve(h,theta=None,cosine=None,p_override=None):
    p=(mp.mpf(p_override) if p_override is not None else
       qo*(mp.sin(mp.mpf(theta)*mp.pi/180) if cosine is None else mp.sqrt(1-cosine*cosine)))
    if p<=qg:ht=p/(1+N(0))-R
    else:
        lo=mp.mpf(0);hi=mp.mpf(h)
        if q(hi)<p:raise ValueError(f'unreachable reference h={h}, theta={theta}')
        for _ in range(245):
            mid=(lo+hi)/2
            if q(mid)<p:lo=mid
            else:hi=mid
        ht=(lo+hi)/2
    va=mp.sqrt(max(mp.mpf(0),mp.mpf(h)-ht));vb=mp.sqrt(H-ht)
    bounds=[va,vb]
    for hh in sorted(set([float(v)*1000 for v in model.alt_km]+list(extinction.heights_m))):
        if h<hh<2944:bounds.append(mp.sqrt(mp.mpf(hh)-ht))
    bounds=sorted(set(bounds));phi=mp.mpf(0);Lopt=mp.mpf(0);tau=mp.mpf(0)
    def parts(v):
        hh=ht+v*v;radius=R+hh;nn=1+N(hh);qq=radius*nn;g=mp.sqrt((qq-p)*(qq+p))
        return 2*p*v/(radius*g),2*nn*qq*v/g,2*qq*v/g
    for a,b in zip(bounds[:-1],bounds[1:]):
        alpha=mp.mpf(extinction.alpha(400.,float(ht+(a*a+b*b)/2)))
        phi+=mp.quad(lambda v:parts(v)[0],[a,b]);Lopt+=mp.quad(lambda v:parts(v)[1],[a,b]);tau+=alpha*mp.quad(lambda v:parts(v)[2],[a,b])
    radius=R+mp.mpf(h)
    return dict(phi=phi,Lopt=Lopt,tau=tau,x=radius*mp.cos(phi),z=radius*mp.sin(phi),p=p,turning_h=ht)

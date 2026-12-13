"""Independent high-precision production reference for the broad-angle case."""
import bisect
import sys
from pathlib import Path
import mpmath as mp
ROOT=Path(__file__).resolve().parent.parent
sys.path.insert(0,str(ROOT))
from scripts.m4b2k_checks import write
from tbr.atmosphere import Extinction
from tbr.model import make_model
from tbr.paths import ABS_FILE


def solve(digits,points):
    with mp.workdps(digits):
        ex=Extinction.from_file(ABS_FILE);model=make_model('production',ex,400.)
        R=mp.mpf(6371000);obs=mp.mpf(2944);target=mp.mpf(80000);theta=mp.mpf(float(79.630976314))*mp.pi/180
        alts=[mp.mpf(v) for v in model.alt];lns=[mp.mpf(v) for v in model.lnN];slopes=[mp.mpf(v) for v in model.b]
        def n(h):
            k=bisect.bisect_right(model.alt,float(h))-1
            return 1+mp.exp(lns[k]+slopes[k]*(h-alts[k]))
        p=(R+obs)*n(obs)*mp.sin(theta);nodes,weights=mp.gauss_quadrature(points,'legendre')
        edges=[obs]+[v for v in alts if obs<v<target]+[target]
        phi=mp.mpf(0);L=mp.mpf(0);Lopt=mp.mpf(0)
        for a,b in zip(edges[:-1],edges[1:]):
            mid=(a+b)/2;half=(b-a)/2
            for x,w in zip(nodes,weights):
                h=mid+half*x;r=R+h;nn=n(h);q=r*nn;den=mp.sqrt((q-p)*(q+p));f=half*w/den
                phi+=f*p/r;L+=f*q;Lopt+=f*nn*q
        return dict(x=(R+target)*mp.cos(phi),z=(R+target)*mp.sin(phi),L=L,Lopt=Lopt,phi=phi)


def main():
    a=solve(40,6);b=solve(50,8);mp.mp.dps=50
    delta=mp.sqrt((a['x']-b['x'])**2+(a['z']-b['z'])**2)
    row=dict(theta_deg=79.630976314,h_asl_m=80000,branch='upward_direct',digits=50,points=8,
             x_m=mp.nstr(b['x'],35),z_m=mp.nstr(b['z'],35),L_m=mp.nstr(b['L'],35),
             Lopt_m=mp.nstr(b['Lopt'],35),phi=mp.nstr(b['phi'],35),
             six_vs_eight_position_m=mp.nstr(delta,20),
             six_vs_eight_time_ns=mp.nstr(abs(a['Lopt']-b['Lopt'])/299792458*10**9,20))
    write('M4b2o_broad_reference.csv',[row]);print(row,flush=True)

if __name__=='__main__':main()

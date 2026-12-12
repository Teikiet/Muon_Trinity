"""Dump the old worst sea-level node, including nonphysical diagnostic v<ground."""
import csv
import math
import sys
from pathlib import Path
import numpy as np
ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))
from tbr.atmosphere import Extinction, EARTH_RADIUS_M
from tbr.backward_table import DownwardTable
from tbr.exact_tracer import C_LIGHT
from tbr.model import make_model
from tbr.paths import ABS_FILE

ex = Extinction.from_file(ABS_FILE)
model = make_model('primary', ex, 400.)
t = DownwardTable(model, ex, n_p=8, heights=[0.], quadrature_mode="legacy")
n, index = 2000, 45
cc = t.cos_critical[0]
xmax = math.sqrt(cc-math.cos(math.radians(95.)))
xi = xmax*(1-math.cos(math.pi*index/(n-1)))/2
ct = cc-xi*xi
p = t.q_obs*math.sqrt(1-ct*ct)
rt = t.turning_radius(p)
vg = math.sqrt(max(0., t.r_ground-rt))
vo = math.sqrt(t.r_obs-rt)
# Include nonphysical v < vg solely to inspect the formal continuation. The
# physical integration interval is [vg, vo].
points = set(np.linspace(0,vo,1001))
points.update(vg + x for x in np.geomspace(1e-7,vo-vg,500))
points.update([0., vg, 1.-1e-7, 1., 1.+1e-7, vo])
for h in list(np.asarray(model.alt_km)*1000)+list(ex.heights_m):
    r=EARTH_RADIUS_M+float(h)
    if rt < r < t.r_obs:
        v=math.sqrt(r-rt)
        points.update([max(0.,v-1e-7),v,v+1e-7])
rows=[]
for v in sorted(x for x in points if 0 <= x <= vo):
    r=rt+v*v
    qr=t.q(r); gap=(qr-p)*(qr+p)
    b=t.B(v,rt,p)
    if b>0:
        dl=2*qr/math.sqrt(b);dphi=2*p/(r*math.sqrt(b))
        dt=t.n_of(r)*dl/C_LIGHT*1e9;dtau=t.alpha(r)*dl
    else:
        dl=dphi=dt=dtau=float('nan')
    rows.append(dict(v=v,h_asl_m=r-EARTH_RADIUS_M,physical=int(r>=t.r_ground),
                     radial_gap_m2=gap,B_code=b,ground_v=vg,turning_h_m=rt-EARTH_RADIUS_M,
                     xi=xi,dL_dv=dl,dPhi_dv=dphi,dt_ns_dv=dt,dtau_dv=dtau,
                     qp=t.qp(r)))
out=ROOT/'results/M4b2d_sea_integrand.csv'
with out.open('w',newline='') as f:
    w=csv.DictWriter(f,rows[0].keys(),lineterminator='\n');w.writeheader();w.writerows(rows)
with out.open() as f: assert len(list(csv.DictReader(f)))==len(rows)
print('theta_deg',math.degrees(math.acos(ct)),'xi',xi,'turning_h',rt-EARTH_RADIUS_M,
      'ground_v',vg,'observer_v',vo,'qprime_formal',t.qp(rt),
      'qprime_above_ground',t.qp(t.r_ground+0.001),'rows',len(rows))
for v in (vg, max(vg,1.-1e-7),max(vg,1.),max(vg,1.+1e-7)):
 print('v',v,'h',rt+v*v-EARTH_RADIUS_M,'B_code',t.B(v,rt,p),
       'B_factored',(t.q(rt+v*v)-p)*(t.q(rt+v*v)+p)/(v*v) if v else float('nan'))

"""Check unchanged descending, ground-contact and refusal behavior."""
import math
import sys
from pathlib import Path
import numpy as np
ROOT=Path(__file__).resolve().parent.parent
sys.path.insert(0,str(ROOT))
from scripts.gen_control import heights
from scripts.m4b2_downward import HEIGHTS
from scripts.m4b2k_checks import write
from tbr.atmosphere import Extinction
from tbr.backward_table import BackwardTable,DownwardTable
from tbr.grazing_split import GrazingSplit
from tbr.model import make_model
from tbr.paths import ABS_FILE


def main():
    ex=Extinction.from_file(ABS_FILE);m=make_model('primary',ex,400.)
    up=BackwardTable(m,ex,n_p=4,heights=heights());up.n_p=1000;up._build_nodes()
    with np.load('/tmp/m4b2k/primary.npz') as z:up.direct=z['direct'];up.grazing=z['grazing']
    down=DownwardTable(m,ex,n_p=4,heights=HEIGHTS)
    with np.load('/tmp/m4b2k/downward.npz') as z:down.n_p=1000;down.values=z['values'];down.xi_nodes=z['xi_nodes'];down.cos_critical=z['cos_critical']
    up.downward=down;adapter=GrazingSplit(up);rows=[]
    for theta,h,label in ((95.,0.,'reachable ground crossing before formal below-ground perigee'),
                          (95.,375.,'reachable below-observer midpoint'),
                          (91.5,125.,'below-observer unreachable'),
                          (95.,-1.,'source below ground'),
                          (92.,3500.,'upward ground-blocked')):
        a=up.lookup(theta,h);b=adapter.lookup(theta,h);same=a['valid']==b['valid'] and a['status']==b['status']
        if a['valid']:
            same=same and all(np.array_equal(np.asarray(a[k]).view(np.uint64),np.asarray(b[k]).view(np.uint64)) for k in ('Phi','L','Lopt','tau','E','u_backward'))
        p=up.q_obs*math.sin(math.radians(theta));rt=up.turning_radius(p)-6371000.
        rows.append(dict(theta_deg=theta,h_asl_m=h,case=label,formal_perigee_m=rt,
                         original_valid=a['valid'],original_status=a['status'],split_valid=b['valid'],split_status=b['status'],bit_identical=same))
    write('M4b2s_branch_checks.csv',rows);print(rows,flush=True)
    assert all(r['bit_identical'] for r in rows)

if __name__=='__main__':main()

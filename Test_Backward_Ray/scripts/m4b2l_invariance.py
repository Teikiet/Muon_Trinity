"""Compare 2k exact-height lookups with unchanged cached tables."""
import subprocess
import sys
from pathlib import Path
import numpy as np
ROOT=Path(__file__).resolve().parent.parent
sys.path.insert(0,str(ROOT))
from scripts.gen_control import heights,theta_nodes
from scripts.m4b2_downward import HEIGHTS,ANGLES
from scripts.m4b2k_checks import write
from tbr.atmosphere import Extinction
from tbr.backward_table import BackwardTable,DownwardTable
from tbr.model import make_model
from tbr.paths import ABS_FILE


def main():
    source=subprocess.check_output(['git','show','TBR-M4b-2k:Test_Backward_Ray/tbr/backward_table.py'],cwd=ROOT,text=True)
    ns={'__name__':'tbr._m4b2k_reference','__package__':'tbr'};exec(compile(source,'<2k>','exec'),ns)
    ex=Extinction.from_file(ABS_FILE);model=make_model('primary',ex,400.)
    up=[]
    for cls in (ns['BackwardTable'],BackwardTable):
        obj=cls(model,ex,n_p=4,heights=heights());obj.n_p=1000;obj._build_nodes()
        with np.load('/tmp/m4b2k/primary.npz') as z:obj.direct=z['direct'];obj.grazing=z['grazing']
        up.append(obj)
    down=[]
    for cls in (ns['DownwardTable'],DownwardTable):
        obj=cls(model,ex,n_p=4,heights=HEIGHTS)
        with np.load('/tmp/m4b2k/downward.npz') as z:obj.n_p=1000;obj.values=z['values'];obj.xi_nodes=z['xi_nodes'];obj.cos_critical=z['cos_critical']
        down.append(obj)
    rows=[]
    for branch,pair,thetas,hs in [('upward',up,theta_nodes(),heights()),('downward',down,ANGLES,HEIGHTS)]:
        count=0;mismatch=0
        for theta in thetas:
            for h in hs:
                a,b=(x.lookup(theta,h) for x in pair);count+=1
                if a['valid']!=b['valid'] or a['status']!=b['status']:
                    mismatch+=1;continue
                if a['valid']:
                    for key in ('Phi','L','Lopt','tau','E','u_backward'):
                        if not np.array_equal(np.asarray(a[key]).view(np.uint64),np.asarray(b[key]).view(np.uint64)):
                            mismatch+=1;break
        rows.append(dict(branch=branch,cases=count,bitwise_lookup_mismatches=mismatch))
    write('M4b2l_exact_invariance.csv',rows);print(rows)

if __name__=='__main__':main()

"""Score the exact M4b-2k midpoint cases against independent RK controls."""
import csv
import sys
from pathlib import Path
import numpy as np
ROOT=Path(__file__).resolve().parent.parent
sys.path.insert(0,str(ROOT))
from scripts.m4b2k_checks import table,comparison,write
from scripts.m4b2_downward import HEIGHTS
from tbr.atmosphere import Extinction
from tbr.backward_table import DownwardTable
from tbr.exact_tracer import ExactTracer
from tbr.model import make_model
from tbr.paths import ABS_FILE


def main():
    ex=Extinction.from_file(ABS_FILE);model=make_model('primary',ex,400.)
    up=table('primary',ex);down=DownwardTable(model,ex,n_p=4,heights=HEIGHTS)
    with np.load('/tmp/m4b2k/downward.npz') as z:
        down.n_p=1000;down.values=z['values'];down.xi_nodes=z['xi_nodes'];down.cos_critical=z['cos_critical']
    tracer=ExactTracer(model,atol_tau=1e-9,rtol=1e-14,atol_pos=1e-7,atol_dir=1e-16)
    with (ROOT/'results/M4b2k_height.csv').open() as f:cases=list(csv.DictReader(f))
    rows=[]
    for r in cases:
        h=float(r['query_height_m']);theta=float(r['theta_deg']);branch=r['branch'];obj=up if branch=='upward' else down
        trace=tracer.trace_backward(theta,0.,h_targets=[h],tol_radius_m=1e-8)
        hit=trace.crossing(h)
        if hit is not None and branch=='downward' and np.dot(hit.x,hit.u)>=0:hit=None
        c=np.array([*hit.x,*hit.u,hit.L_opt,hit.tau]) if hit else np.full(8,np.nan)
        result=obj.lookup(theta,h);score=comparison(result,c)
        rows.append(dict(branch=branch,theta_deg=theta,h_asl_m=h,lower_height_m=r['lower_height_m'],
                         upper_height_m=r['upper_height_m'],height_method=result.get('height_method',''),
                         tracer_status=trace.status,**score))
        print(branch,theta,h,result['status'],score['position_m'],score['raw_time_ns'],score['tau_ratio'],flush=True)
    write('M4b2l_height.csv',rows)
    valid=[r for r in rows if r['position_m']!='']
    print('reachability',sum(r['control_valid']==r['table_valid'] for r in rows),'/',len(rows))
    print('passing',sum(r['position_m']<=.01 for r in valid),sum(r['raw_time_ns']<.1 for r in valid),sum(.99<=r['tau_ratio']<=1.01 for r in valid),'/',len(valid))
    for metric in ('position_m','raw_time_ns'):print('worst',metric,max(valid,key=lambda x:x[metric]))
    print('worst tau',max(valid,key=lambda x:abs(x['tau_ratio']-1)))

if __name__=='__main__':main()

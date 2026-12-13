"""Score every original production cell using the regenerated 2n table."""
import csv
import sys
from pathlib import Path
import numpy as np
ROOT=Path(__file__).resolve().parent.parent
sys.path.insert(0,str(ROOT))
from scripts.gen_control import heights
from scripts.m4b2k_checks import comparison,write
from tbr.atmosphere import Extinction
from tbr.backward_table import BackwardTable
from tbr.model import make_model
from tbr.paths import ABS_FILE


def main():
    hs=heights();ex=Extinction.from_file(ABS_FILE)
    t=BackwardTable(make_model('production',ex,400.),ex,n_p=4,heights=hs)
    t.n_p=2000;t._build_nodes()
    with np.load('/tmp/m4b2k/production_2000.npz') as z:t.direct=z['direct'];t.grazing=z['grazing']
    with (ROOT/'results/M4b2k_production.csv').open() as f:baseline=list(csv.DictReader(f))
    with (ROOT/'results/M4b2n_cells_2000.csv').open() as f:known=list(csv.DictReader(f))
    rows=[];controls={}
    for r in baseline:
        theta=float(r['theta_deg']);h=float(r['h_asl_m'])
        if theta not in controls:
            with np.load(f'/tmp/m4b2k/production_controls/{theta:.9f}.npz') as z:controls[theta]=z['data']
        c=controls[theta][hs.index(h)];result=t.lookup(theta,h);score=comparison(result,c)
        valid=score['position_m']!=''
        rows.append(dict(theta_deg=theta,h_asl_m=h,branch=result.get('piece',''),**score,
          position_fail=valid and score['position_m']>.01,time_fail=valid and score['raw_time_ns']>=.1,
          tau_fail=valid and not .99<=score['tau_ratio']<=1.01,
          direction_fail=valid and score['direction_urad']>=1.,
          table_x_m=result['E'][0] if result['valid'] else '',table_z_m=result['E'][2] if result['valid'] else '',
          table_Lopt_m=result['Lopt'] if result['valid'] else '',rk_x_m=c[0] if np.isfinite(c[0]) else '',
          rk_z_m=c[2] if np.isfinite(c[0]) else '',rk_Lopt_m=c[6] if np.isfinite(c[0]) else ''))
    for r in known:
        x=next(v for v in rows if v['theta_deg']==float(r['theta_deg']) and v['h_asl_m']==float(r['h_asl_m']))
        for key in ('position_m','raw_time_ns','tau_ratio','direction_urad'):
            if float(x[key])!=float(r[key]):raise RuntimeError(f'2n reproduction mismatch {key}: {x[key]} {r[key]}')
    write('M4b2p_grid.csv',rows)
    valid=[r for r in rows if r['position_m']!='']
    result=dict(total=len(rows),valid=len(valid),position_fail=sum(r['position_fail'] for r in rows),
                time_fail=sum(r['time_fail'] for r in rows),union_fail=sum(r['position_fail'] or r['time_fail'] for r in rows),
                tau_fail=sum(r['tau_fail'] for r in rows),direction_fail=sum(r['direction_fail'] for r in rows),
                false_accepts=sum(r['false_accept'] for r in rows),wrong_refusals=sum(r['wrong_refusal'] for r in rows),
                tau_min=min(r['tau_ratio'] for r in valid),tau_max=max(r['tau_ratio'] for r in valid),
                max_direction_urad=max(r['direction_urad'] for r in valid),
                worst_position_m=max(r['position_m'] for r in valid),worst_time_ns=max(r['raw_time_ns'] for r in valid),
                reproduced_2n_cells=len(known))
    write('M4b2p_grid_summary.csv',[result]);print(result,flush=True)

if __name__=='__main__':main()

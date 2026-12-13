"""Complete split production sweep and time original versus split lookups."""
import csv
import math
import sys
import time
from pathlib import Path
import mpmath as mp
import numpy as np
ROOT=Path(__file__).resolve().parent.parent
sys.path.insert(0,str(ROOT))
from scripts.gen_control import heights
from scripts.m4b2k_checks import comparison,write
from tbr.atmosphere import Extinction,EARTH_RADIUS_M
from tbr.backward_table import BackwardTable
from tbr.grazing_split import GrazingSplit
from tbr.model import make_model
from tbr.paths import ABS_FILE


def main():
    mp.mp.dps=50;hs=heights();ex=Extinction.from_file(ABS_FILE)
    t=BackwardTable(make_model('production',ex,400.),ex,n_p=4,heights=hs);t.n_p=2000;t._build_nodes()
    with np.load(ROOT/'results/M4b2q_production_2000.npz') as z:t.direct=z['direct'];t.grazing=z['grazing']
    candidate=GrazingSplit(t)
    with (ROOT/'results/M4b2p_grid.csv').open() as f:grid=list(csv.DictReader(f))
    with (ROOT/'results/M4b2q_references.csv').open() as f:refs={(float(r['theta_deg']),float(r['h_asl_m'])):r for r in csv.DictReader(f)}
    controls={};seen=set();rows=[]
    for r in grid:
        theta=float(r['theta_deg']);h=float(r['h_asl_m'])
        if theta not in controls:
            with np.load(f'/tmp/m4b2k/production_controls/{theta:.9f}.npz') as z:controls[theta]=z['data']
        c=controls[theta][hs.index(h)];key=theta
        start=time.perf_counter_ns();old=t.lookup(theta,h);old_us=(time.perf_counter_ns()-start)/1000.
        fresh=key not in seen and theta>90. and old['valid'];seen.add(key)
        start=time.perf_counter_ns();new=candidate.lookup(theta,h);new_us=(time.perf_counter_ns()-start)/1000.
        score=comparison(new,c);direct_identical=''
        if theta<=90. and old['valid']:
            direct_identical=all(np.array_equal(np.asarray(old[k]).view(np.uint64),np.asarray(new[k]).view(np.uint64)) for k in ('Phi','L','Lopt','tau','E','u_backward'))
        valid=bool(new['valid'] and np.isfinite(c[0]));rec=dict(theta_deg=theta,h_asl_m=h,branch=old.get('piece','refused'),
            old_valid=old['valid'],**score,original_us=old_us,split_us=new_us,new_zenith=fresh,
            direct_bit_identical=direct_identical,split_used=new.get('split_used',False),
            independent_position_m='',independent_raw_time_ns='',independent_direction_urad='',
            independent_position_fail='',independent_time_fail='',independent_direction_fail='',
            official_position_fail='',official_time_fail='',official_tau_fail='',official_direction_fail='')
        if valid:
            ref=refs[theta,h];rx=mp.mpf(ref['reference_x_m']);rz=mp.mpf(ref['reference_z_m']);rl=mp.mpf(ref['reference_Lopt_m'])
            dx=mp.mpf(float(new['E'][0]))-rx;dz=mp.mpf(float(new['E'][2]))-rz;pos=mp.sqrt(dx*dx+dz*dz);dt=abs(mp.mpf(float(new['Lopt']))-rl)/299792458*10**9
            radius=EARTH_RADIUS_M+h;rh=np.array([float(rx)/radius,0.,float(rz)/radius]);tan=np.array([0.,0.,1.]);tv=tan-np.dot(tan,rh)*rh;tv/=np.linalg.norm(tv)
            p=t.q_obs*math.sin(math.radians(theta));s=min(1.,p/t.q(radius));u=math.sqrt(max(0.,1.-s*s))*rh+s*tv
            direction=math.atan2(np.linalg.norm(np.cross(u,new['u_backward'])),np.dot(u,new['u_backward']))*1e6
            rec.update(independent_position_m=mp.nstr(pos,18),independent_raw_time_ns=mp.nstr(dt,18),independent_direction_urad=direction,
                independent_position_fail=pos>mp.mpf('.01'),independent_time_fail=dt>=mp.mpf('.1'),independent_direction_fail=direction>=1.,
                official_position_fail=score['position_m']>.01,official_time_fail=score['raw_time_ns']>=.1,
                official_tau_fail=not .99<=score['tau_ratio']<=1.01,official_direction_fail=score['direction_urad']>=1.)
        rows.append(rec)
    write('M4b2s_sweep.csv',rows)
    for branch in ('grazing','direct','refused'):
        sub=[r for r in rows if r['branch']==branch];valid=[r for r in sub if r['position_m']!='']
        print(branch,'cells',len(sub),'valid',len(valid),'official fails',[(k,sum(r[k] is True for r in valid)) for k in ('official_position_fail','official_time_fail','official_tau_fail','official_direction_fail')],
              'independent fails',[(k,sum(r[k] is True for r in valid)) for k in ('independent_position_fail','independent_time_fail','independent_direction_fail')],
              'false/refused',sum(r['false_accept'] for r in sub),sum(r['wrong_refusal'] for r in sub),flush=True)
    print('direct bitwise unchanged',all(r['direct_bit_identical'] is True for r in rows if r['branch']=='direct'),flush=True)

if __name__=='__main__':main()

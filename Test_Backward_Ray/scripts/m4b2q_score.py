"""Score the full original production grid against retained independent references."""
import csv
import sys
from pathlib import Path
import mpmath as mp
ROOT=Path(__file__).resolve().parent.parent
sys.path.insert(0,str(ROOT))
from scripts.m4b2k_checks import write


def main():
    mp.mp.dps=50
    with (ROOT/'results/M4b2p_grid.csv').open() as f:grid=list(csv.DictReader(f))
    with (ROOT/'results/M4b2q_references.csv').open() as f:refrows=list(csv.DictReader(f))
    refs={(float(r['theta_deg']),float(r['h_asl_m'])):r for r in refrows}
    valid=[r for r in grid if r['control_valid']=='True']
    if len(valid)!=990 or len(refs)!=990:raise RuntimeError(f'incomplete grid {len(valid)} references {len(refs)}')
    output=[]
    for r in valid:
        theta=float(r['theta_deg']);h=float(r['h_asl_m']);ref=refs[theta,h]
        def errors(prefix):
            x=mp.mpf(float(r[prefix+'_x_m']));z=mp.mpf(float(r[prefix+'_z_m']));L=mp.mpf(float(r[prefix+'_Lopt_m']))
            dx=x-mp.mpf(ref['reference_x_m']);dz=z-mp.mpf(ref['reference_z_m']);dt=(L-mp.mpf(ref['reference_Lopt_m']))/299792458*10**9
            return mp.sqrt(dx*dx+dz*dz),abs(dt)
        tp,tt=errors('table');rp,rt=errors('rk')
        output.append(dict(theta_deg=theta,h_asl_m=h,branch=r['branch'],official_position_m=r['position_m'],official_time_ns=r['raw_time_ns'],
                           official_position_fail=r['position_fail'],official_time_fail=r['time_fail'],
                           table_reference_position_m=mp.nstr(tp,18),table_reference_time_ns=mp.nstr(tt,18),
                           rk_reference_position_m=mp.nstr(rp,18),rk_reference_time_ns=mp.nstr(rt,18),
                           table_position_fail=tp>mp.mpf('.01'),table_time_fail=tt>=mp.mpf('.1'),
                           rk_position_fail=rp>mp.mpf('.01'),rk_time_fail=rt>=mp.mpf('.1'),
                           reference_stability_m=ref['reference_stability_m'],reference_stability_ns=ref['reference_stability_ns'],reference_source=ref['reference_source']))
    write('M4b2q_full_grid.csv',output)
    groups=[]
    for branch,h in sorted({(r['branch'],r['h_asl_m']) for r in output}):
        rows=[r for r in output if r['branch']==branch and r['h_asl_m']==h]
        groups.append(dict(branch=branch,h_asl_m=h,cells=len(rows),
              official_position_fail=sum(r['official_position_fail']=='True' for r in rows),
              official_time_fail=sum(r['official_time_fail']=='True' for r in rows),
              table_reference_position_fail=sum(r['table_position_fail'] for r in rows),
              table_reference_time_fail=sum(r['table_time_fail'] for r in rows),
              rk_reference_position_fail=sum(r['rk_position_fail'] for r in rows),
              rk_reference_time_fail=sum(r['rk_time_fail'] for r in rows)))
    write('M4b2q_by_branch_height.csv',groups)
    for key in ('table_reference_position_m','table_reference_time_ns','rk_reference_position_m','rk_reference_time_ns'):
        worst=max(output,key=lambda r:float(r[key]));print('worst',key,worst[key],worst['theta_deg'],worst['h_asl_m'],worst['branch'],flush=True)
    for branch in ('direct','grazing'):
        rows=[r for r in output if r['branch']==branch]
        print('branch',branch,'cells',len(rows),'table pos/time',sum(r['table_position_fail'] for r in rows),sum(r['table_time_fail'] for r in rows),'rk pos/time',sum(r['rk_position_fail'] for r in rows),sum(r['rk_time_fail'] for r in rows),flush=True)

if __name__=='__main__':main()

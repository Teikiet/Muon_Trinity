"""Evaluate independent M4 checks with the original lookup and cached controls."""
import csv
import math
import sys
from pathlib import Path
import numpy as np

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))
from scripts.gen_control import heights, theta_nodes
from scripts.m4b2_downward import ANGLES, HEIGHTS
from tbr.atmosphere import Extinction
from tbr.backward_table import BackwardTable, DownwardTable
from tbr.exact_tracer import C_LIGHT
from tbr.model import make_model
from tbr.paths import ABS_FILE

CACHE = Path('/tmp/m4b2k')


def write(name, rows):
    p = ROOT / 'results' / name
    if not rows:
        raise ValueError(f'no rows for {name}')
    with p.open('w', newline='') as f:
        w = csv.DictWriter(f, fieldnames=rows[0].keys(), lineterminator='\n')
        w.writeheader(); w.writerows(rows)
    with p.open(newline='') as f:
        check = list(csv.DictReader(f))
    if len(check) != len(rows) or any(None in row for row in check):
        raise ValueError(f'failed CSV reread: {p}')


def table(kind, ex):
    obj = BackwardTable(make_model(kind, ex, 400.), ex, n_p=4, heights=heights())
    obj.n_p = 1000; obj._build_nodes()
    with np.load(CACHE / f'{kind}.npz') as z:
        obj.direct, obj.grazing = z['direct'], z['grazing']
    return obj


def comparison(result, control):
    valid = bool(np.isfinite(control[0])); table_valid = bool(result['valid'])
    row = dict(control_valid=valid, table_valid=table_valid, table_status=result['status'],
               wrong_refusal=valid and not table_valid, false_accept=table_valid and not valid,
               position_m='', raw_time_ns='', tau_ratio='', direction_urad='')
    if valid and table_valid:
        u = result['u_backward']; v = control[3:6]
        row.update(position_m=float(np.linalg.norm(result['E']-control[:3])),
                   raw_time_ns=float(abs(result['Lopt']-control[6])/C_LIGHT*1e9),
                   tau_ratio=float(result['tau']/control[7]),
                   direction_urad=float(math.atan2(np.linalg.norm(np.cross(u,v)), np.dot(u,v))*1e6))
    return row


def height_test(up, down):
    rows = []
    for branch, obj, hs, theta in [('upward', up, heights(), 85.),
                                   ('downward', down, HEIGHTS, 91.5)]:
        for a,b in zip(hs[:-1],hs[1:]):
            h = (a+b)/2
            try:
                got = obj.lookup(theta,h)
                status = 'accepted' if got['valid'] else got['status']
                error = ''
            except ValueError as exc:
                status, error = 'unsupported', str(exc)
            rows.append(dict(branch=branch,lower_height_m=a,upper_height_m=b,
                             query_height_m=h,theta_deg=theta,status=status,detail=error))
    write('M4b2k_height.csv',rows)


def main():
    ex = Extinction.from_file(ABS_FILE)
    primary, production = table('primary', ex), table('production', ex)
    down = DownwardTable(make_model('primary', ex, 400.), ex, n_p=4, heights=HEIGHTS)
    with np.load(CACHE/'downward.npz') as z:
        down.n_p=1000; down.values=z['values']; down.xi_nodes=z['xi_nodes']; down.cos_critical=z['cos_critical']
    with np.load(CACHE/'tagged.npz') as z:
        identity = dict(reference='TBR-M4b-2c',nodes_per_piece=1000,heights=len(heights()),
                        direct_bit_identical=np.array_equal(primary.direct.view(np.uint64),z['direct'].view(np.uint64)),
                        grazing_bit_identical=np.array_equal(primary.grazing.view(np.uint64),z['grazing'].view(np.uint64)),
                        direct_max_abs_diff=float(np.nanmax(abs(primary.direct-z['direct']))),
                        grazing_max_abs_diff=float(np.nanmax(abs(primary.grazing-z['grazing']))))
    write('M4b2k_identity.csv',[identity]); print('identity',identity,flush=True)
    height_test(primary,down)
    azimuth=[]; directions=[]
    for phi in (90.,180.,270.):
        for theta in [x for x in theta_nodes() if x>=85.]:
            with np.load(CACHE/f'controls/{phi:g}_{theta:.9f}.npz') as z: controls=z['data']
            for h,c in zip(heights(),controls):
                score=comparison(primary.lookup(theta,h,phi),c)
                row=dict(phi_deg=phi,theta_deg=theta,h_asl_m=h,**score)
                azimuth.append(row)
                if score['direction_urad']!='':directions.append(dict(branch='upward',model='primary',**row))
    write('M4b2k_upward_phi.csv',azimuth)
    with np.load(CACHE/'down_controls.npz') as z: controls=z['data']
    for i,theta in enumerate(ANGLES):
        for j,h in enumerate(HEIGHTS):
            score=comparison(down.lookup(theta,h),controls[i,j])
            if score['direction_urad']!='':directions.append(dict(branch='downward',model='primary',phi_deg=0.,theta_deg=theta,h_asl_m=h,**score))
    # Reuse the established tight phi=0 control grid, including broad angles.
    with (ROOT/'results/M4b2_cont_cells_1000.csv').open(newline='') as f:
        original=list(csv.DictReader(f))
    for r in original:
        if r['d_theta_urad']:
            directions.append(dict(branch='upward',model='primary',phi_deg=0.,
                theta_deg=float(r['theta_deg']),h_asl_m=float(r['h_asl_m']),
                control_valid=True,table_valid=True,table_status=r['table_status'],
                wrong_refusal=False,false_accept=False,position_m=float(r['d_rho_m']),
                raw_time_ns=float(r['dt_ns']),tau_ratio=float(r['tau_ratio_max']),
                direction_urad=float(r['d_theta_urad'])))
    write('M4b2k_direction.csv',directions)
    prod=[]
    for theta in sorted(set(theta_nodes()+[90.5,91.])):
        with np.load(CACHE/f'production_controls/{theta:.9f}.npz') as z: controls=z['data']
        for h,c in zip(heights(),controls):
            same=comparison(production.lookup(theta,h),c)
            cross=comparison(primary.lookup(theta,h),c)
            prod.append(dict(theta_deg=theta,h_asl_m=h,**same,
                             primary_vs_production_position_m=cross['position_m'],
                             primary_vs_production_raw_time_ns=cross['raw_time_ns']))
    write('M4b2k_production.csv',prod)
    for r in prod:
        if r['direction_urad'] != '':
            directions.append(dict(branch='upward',model='production',phi_deg=0.,
                **{k:r[k] for k in ('theta_deg','h_asl_m','control_valid','table_valid',
                                     'table_status','wrong_refusal','false_accept','position_m',
                                     'raw_time_ns','tau_ratio','direction_urad')}))
    write('M4b2k_direction.csv',directions)
    with (ROOT/'results/M3b_fixed_endpoint.csv').open() as f:
        old = [r for r in csv.DictReader(line for line in f if not line.startswith('#'))
               if r['variant'] == 'production']
    bycase = {(r['theta_deg'],r['h_asl_m']):r for r in prod}
    fixed=[]
    for r in old:
        x=bycase[float(r['theta_deg']),float(r['h_asl_m'])]
        fixed.append(dict(theta_deg=r['theta_deg'],h_asl_m=r['h_asl_m'],
                          original_table_vs_production_position_m=x['primary_vs_production_position_m'],
                          original_table_vs_production_raw_time_ns=x['primary_vs_production_raw_time_ns'],
                          m3b_same_angle_position_m=r['d_rho_m'],m3b_same_angle_raw_time_ns=r['dt_raw_ns'],
                          m3b_fixed_fermat_time_ps=r['dt_fermat_ps'],m3b_fixed_integral_time_ps=r['dt_dnint_ps'],
                          m3b_fixed_arrival_direction_urad=r['dtheta_arrival_urad']))
    write('M4b2k_m3b.csv',fixed)
    for name,rows in [('phi',azimuth),('direction',directions),('production',prod)]:
        valid=[r for r in rows if r['position_m']!='']
        print(name,'valid',len(valid),'refusals',sum(r['wrong_refusal'] for r in rows),
              'false',sum(r['false_accept'] for r in rows),flush=True)
        for key in ('position_m','raw_time_ns','direction_urad'):
            print('worst',name,key,max(valid,key=lambda r:r[key]),flush=True)
        print('tau',name,min(r['tau_ratio'] for r in valid),max(r['tau_ratio'] for r in valid),flush=True)


if __name__ == '__main__': main()

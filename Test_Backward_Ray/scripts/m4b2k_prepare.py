"""Rebuild temporary M4b-2k tables and independent controls, skipping existing files."""
import subprocess
import sys
from pathlib import Path
import numpy as np

ROOT=Path(__file__).resolve().parent.parent
sys.path.insert(0,str(ROOT))
from scripts.gen_control import heights, theta_nodes
from scripts.m4b2_downward import HEIGHTS, ANGLES
from tbr.atmosphere import Extinction
from tbr.backward_table import BackwardTable, DownwardTable
from tbr.exact_tracer import ExactTracer
from tbr.model import make_model
from tbr.paths import ABS_FILE

CACHE=Path('/tmp/m4b2k')


def trace_array(tracer, theta, phi, targets, radius_tolerance):
    ray=tracer.trace_backward(theta,phi,h_targets=targets,tol_radius_m=radius_tolerance)
    rows=[]
    for h in targets:
        hit=ray.crossing(h)
        if hit is not None and (h>=2944. or np.dot(hit.x,hit.u)<0):
            rows.append([*hit.x,*hit.u,hit.L_opt,hit.tau])
        else:
            rows.append([float('nan')]*8)
    return np.asarray(rows),ray.status


def main():
    CACHE.mkdir(parents=True,exist_ok=True)
    ex=Extinction.from_file(ABS_FILE)
    for kind in ('primary','production'):
        path=CACHE/f'{kind}.npz'
        if not path.exists():
            obj=BackwardTable(make_model(kind,ex,400.),ex,n_p=1000,heights=heights())
            np.savez_compressed(path,direct=obj.direct,grazing=obj.grazing)
    path=CACHE/'tagged.npz'
    if not path.exists():
        source=subprocess.check_output(['git','show','TBR-M4b-2c:Test_Backward_Ray/tbr/backward_table.py'],cwd=ROOT,text=True)
        ns={'__name__':'tbr._m4b2c_reference','__package__':'tbr'}
        exec(compile(source,'<TBR-M4b-2c>','exec'),ns)
        obj=ns['BackwardTable'](make_model('primary',ex,400.),ex,n_p=1000,heights=heights())
        np.savez_compressed(path,direct=obj.direct,grazing=obj.grazing)
    path=CACHE/'downward.npz'
    if not path.exists():
        obj=DownwardTable(make_model('primary',ex,400.),ex,n_p=1000,heights=HEIGHTS)
        np.savez_compressed(path,values=obj.values,xi_nodes=obj.xi_nodes,cos_critical=obj.cos_critical)
    for kind,phis,thetas,dirname in (
            ('primary',(90.,180.,270.),[t for t in theta_nodes() if t>=85.],'controls'),
            ('production',(0.,),sorted(set(theta_nodes()+[90.5,91.])),'production_controls')):
        directory=CACHE/dirname;directory.mkdir(exist_ok=True)
        tr=ExactTracer(make_model(kind,ex,400.),atol_tau=1e-6)
        for phi in phis:
            for theta in thetas:
                name=f'{phi:g}_{theta:.9f}.npz' if kind=='primary' else f'{theta:.9f}.npz'
                path=directory/name
                if not path.exists():
                    values,status=trace_array(tr,theta,phi,heights(),1e-5)
                    np.savez_compressed(path,data=values,status=status)
    path=CACHE/'down_controls.npz'
    if not path.exists():
        tr=ExactTracer(make_model('primary',ex,400.),atol_pos=1e-7,atol_dir=1e-16,atol_tau=1e-9,rtol=1e-14)
        data=np.array([trace_array(tr,theta,0.,HEIGHTS,1e-8)[0] for theta in ANGLES])
        np.savez_compressed(path,data=data)


if __name__=='__main__':main()

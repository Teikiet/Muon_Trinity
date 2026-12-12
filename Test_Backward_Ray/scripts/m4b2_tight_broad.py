"""Regenerate phi=0 broad-angle controls with the grazing-control tolerances.

Each angle is cached independently under /tmp and is skipped on rerun. The
comparison uses phi=0 throughout; the existing full-azimuth grazing controls
are retained unchanged.
"""
import sys
from pathlib import Path
import numpy as np
ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))
from scripts.gen_control import heights, theta_nodes
from tbr.atmosphere import Extinction
from tbr.exact_tracer import ExactTracer
from tbr.model import make_model
from tbr.paths import ABS_FILE

CACHE = Path('/tmp/tbr_m4b2_tight_broad/primary')

def main():
    CACHE.mkdir(parents=True, exist_ok=True)
    ex = Extinction.from_file(ABS_FILE)
    tracer = ExactTracer(make_model('primary', ex, 400.), atol_tau=1e-6)
    for idx, theta in enumerate(theta_nodes()):
        if theta >= 85.0:
            continue
        dest = CACHE / f'theta_{idx:03d}.npz'
        if dest.exists():
            continue
        trace = tracer.trace_backward(theta, 0., h_targets=heights(), tol_radius_m=1e-5)
        values = {k: [] for k in ('theta', 'phi', 'h', 'ex', 'ey', 'ez',
                                   'ux', 'uy', 'uz', 'L', 'Lopt', 'tau', 'status')}
        for h in heights():
            hit = trace.crossing(h)
            if hit is None:
                raise RuntimeError(f'missing broad control at {theta}, {h}: {trace.status}')
            row = (theta, 0., h, *hit.x, *hit.u, hit.L, hit.L_opt, hit.tau, 'valid')
            for key, value in zip(values, row):
                values[key].append(value)
        np.savez_compressed(dest, **{k: np.asarray(v) for k, v in values.items()})
        with np.load(dest, allow_pickle=False) as check:
            if len(check['theta']) != len(heights()):
                raise RuntimeError(f'incomplete cache: {dest}')
        print(f'{idx}: {theta:.6f} degrees', flush=True)

if __name__ == '__main__':
    main()

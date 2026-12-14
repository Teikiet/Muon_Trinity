"""M4c floor-aware 500/1000/2000 split-grazing convergence rerun.

The protocol is pre-registered in Plan.md.  500 and 1000 arrays are rebuilt;
the retained, checksummed 2000 array is loaded unchanged.
"""
import bisect
import csv
import math
import sys
from pathlib import Path

import mpmath as mp
import numpy as np

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))
from scripts.gen_control import heights
from scripts.m4b2k_checks import write
from tbr.atmosphere import EARTH_RADIUS_M, Extinction
from tbr.backward_table import BackwardTable
from tbr.exact_tracer import C_LIGHT
from tbr.grazing_split import GrazingSplit
from tbr.model import make_model
from tbr.paths import ABS_FILE


def precise_dip(model, extinction, theta_deg, points=32, digits=64):
    """Fixed high-precision counterpart to the candidate's accepted dip."""
    with mp.workdps(digits):
        R = mp.mpf(EARTH_RADIUS_M); obs = mp.mpf('2944')
        c = mp.cos(mp.mpf(str(theta_deg)) * mp.pi / 180)
        alts = [mp.mpf(v) for v in model.alt]; ys = [mp.mpf(v) for v in model.lnN]; bs = [mp.mpf(v) for v in model.b]
        def n(h):
            if h <= 0: return 1 + mp.mpf(model.N0)
            k = min(bisect.bisect_right(model.alt, float(h)) - 1, len(bs) - 1)
            return 1 + mp.exp(ys[k] + bs[k] * (h - alts[k]))
        def q(h): return (R + h) * n(h)
        p = q(obs) * mp.sqrt(1 - c*c); lo = mp.mpf('0'); hi = obs
        if p <= q(lo): raise ValueError('grazing ray intersects ground')
        for _ in range(digits * 4):
            mid = (lo + hi) / 2
            if q(mid) < p: lo = mid
            else: hi = mid
        turn = (lo + hi) / 2
        edges = sorted(set([turn, obs] + [v for v in alts if turn < v < obs] +
                           [mp.mpf(float(v)) for v in extinction.heights_m if turn < v < obs]))
        nodes, weights = mp.gauss_quadrature(points, 'legendre'); total = [mp.mpf(0)] * 4
        for a, b in zip(edges[:-1], edges[1:]):
            va = mp.sqrt(a-turn); vb = mp.sqrt(b-turn); mid = (va+vb)/2; half = (vb-va)/2
            alpha = mp.mpf(extinction.alpha(400., float((a+b)/2)))
            for node, weight in zip(nodes, weights):
                v = mid + half*node; h = turn + v*v; r = R+h; nn = n(h); qq = r*nn
                factor = half*weight * 2*v / mp.sqrt((qq-p)*(qq+p))
                for i, value in enumerate((p/r, qq, nn*qq, alpha*qq)): total[i] += 2*factor*value
        return tuple(float(v) for v in total)


def classify(old, new, floor):
    if old <= 5*floor or new <= 5*floor: return 'floor-limited', ''
    order = math.log2(old/new)
    return ('converged' if order >= 3 else 'not converged'), order


def main():
    hs = heights(); ex = Extinction.from_file(ABS_FILE); model = make_model('production', ex, 400.)
    with (ROOT / 'results/M4b2s_sweep.csv').open() as f:
        grid = [r for r in csv.DictReader(f) if r['branch'] == 'grazing']
    with (ROOT / 'results/M4b2q_references.csv').open() as f:
        refs = {(float(r['theta_deg']), float(r['h_asl_m'])): r for r in csv.DictReader(f)}
    with (ROOT / 'results/M4b2s_measured_floor.csv').open() as f:
        ref_floor = {float(r['h_asl_m']): float(r['measured_lower_bound_floor_m']) for r in csv.DictReader(f)}
    zeniths = sorted({float(r['theta_deg']) for r in grid})
    high = {theta: precise_dip(model, ex, theta) for theta in zeniths}
    variation = {h: 0. for h in hs}
    # Compare endpoint positions from production candidate and fixed high precision dip.
    probe = BackwardTable(model, ex, n_p=4, heights=hs); probe.n_p = 2000; probe._build_nodes()
    with np.load(ROOT / 'results/M4b2q_production_2000.npz') as z: probe.direct, probe.grazing = z['direct'], z['grazing']
    for theta in zeniths:
        high_split = GrazingSplit(probe, segment=lambda value, d=high[theta]: d)
        baseline_split = GrazingSplit(probe)
        for h in hs:
            a = high_split.lookup(theta, h)
            b = baseline_split.lookup(theta, h)
            variation[h] = max(variation[h], float(np.linalg.norm(a['E'] - b['E'])))
    floors = []
    for h in hs:
        floors.append(dict(h_asl_m=h, reference_floor_m=ref_floor[h], candidate_precision_variation_m=variation[h],
                           combined_floor_m=max(ref_floor[h], variation[h])))
    write('M4c_convergence_floors.csv', floors)
    errors = {}; cells = []
    for n in (500, 1000, 2000):
        table = BackwardTable(model, ex, n_p=4, heights=hs); table.n_p = n; table._build_nodes()
        if n == 2000:
            with np.load(ROOT / 'results/M4b2q_production_2000.npz') as z: table.direct, table.grazing = z['direct'], z['grazing']
        else:
            table._build_values()
        split = GrazingSplit(table)
        for row in grid:
            theta = float(row['theta_deg']); h = float(row['h_asl_m']); out = split.lookup(theta, h); ref = refs[theta, h]
            err = float(math.hypot(float(out['E'][0]) - float(ref['reference_x_m']), float(out['E'][2]) - float(ref['reference_z_m'])))
            errors[n, theta, h] = err
            cells.append(dict(nodes_per_piece=n, theta_deg=theta, h_asl_m=h, position_error_m=err))
        print('scored nodes', n, 'cells', len(grid), flush=True)
    write('M4c_convergence_cells.csv', cells)
    floor_by_h = {float(r['h_asl_m']): float(r['combined_floor_m']) for r in floors}; orders = []
    for old_n, new_n in ((500,1000),(1000,2000)):
        for row in grid:
            theta = float(row['theta_deg']); h = float(row['h_asl_m']); old = errors[old_n,theta,h]; new = errors[new_n,theta,h]
            label, order = classify(old, new, floor_by_h[h])
            orders.append(dict(from_nodes=old_n, to_nodes=new_n, theta_deg=theta, h_asl_m=h,
                previous_error_m=old, error_m=new, combined_floor_m=floor_by_h[h], classification=label, observed_order=order))
    write('M4c_convergence_orders.csv', orders)
    for pair in ((500,1000),(1000,2000)):
        rows = [r for r in orders if (r['from_nodes'],r['to_nodes']) == pair]
        print(pair, {label: sum(r['classification']==label for r in rows) for label in ('converged','not converged','floor-limited')}, flush=True)


if __name__ == '__main__': main()

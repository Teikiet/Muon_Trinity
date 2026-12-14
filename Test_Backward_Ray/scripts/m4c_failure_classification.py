"""Classify each M4b-2s official-RK position failure against validated MP RK.

Replays the original float64 ExactTracer at the settings used by the production
controls, rather than relying on a missing /tmp control cache.
"""
import csv
import math
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))
from scripts.m4b2k_checks import write
from tbr.atmosphere import Extinction
from tbr.exact_tracer import ExactTracer, C_LIGHT
from tbr.model import make_model
from tbr.paths import ABS_FILE


def main():
    with (ROOT / 'results/M4b2s_sweep.csv').open() as f:
        failures = [r for r in csv.DictReader(f) if r['official_position_fail'] == 'True']
    with (ROOT / 'results/M4b2s_mp_rk.csv').open() as f:
        mp = {(float(r['theta_deg']), float(r['h_asl_m'])): r for r in csv.DictReader(f)
              if r['validated'] == 'True'}
    with (ROOT / 'results/M4b2s_corrected_rk_scores.csv').open() as f:
        candidate = {(float(r['theta_deg']), float(r['h_asl_m'])): r for r in csv.DictReader(f)
                     if r['status'] == 'validated'}
    by_theta = {}
    for row in failures:
        by_theta.setdefault(float(row['theta_deg']), []).append(row)
    ex = Extinction.from_file(ABS_FILE)
    tracer = ExactTracer(make_model('production', ex, 400.), atol_tau=1e-3)
    rows = []
    for theta, group in sorted(by_theta.items()):
        targets = sorted({float(r['h_asl_m']) for r in group})
        ray = tracer.trace_backward(theta, 0., h_targets=targets, tol_radius_m=1e-4)
        for source in group:
            h = float(source['h_asl_m']); hit = ray.crossing(h); ref = mp[theta, h]
            rk_pos = float(np.hypot(hit.x[0] - float(ref['mp_x_m']), hit.x[2] - float(ref['mp_z_m'])))
            rk_time = abs(hit.L_opt - float(ref['mp_Lopt_m'])) / C_LIGHT * 1e9
            cand = candidate[theta, h]
            cand_pos = float(cand['position_m'])
            classification = ('original_integrator_error' if rk_pos > .01 and cand_pos <= .01
                              else 'unresolved')
            rows.append(dict(theta_deg=theta, h_asl_m=h, direction=source['branch'],
                candidate_vs_original_rk_position_m=source['position_m'],
                original_rk_vs_validated_mp_position_m=rk_pos,
                original_rk_vs_validated_mp_raw_time_ns=rk_time,
                candidate_vs_validated_mp_position_m=cand_pos,
                candidate_vs_validated_mp_raw_time_ns=cand['raw_time_ns'],
                classification=classification,
                evidence='float64 ExactTracer replay at atol_tau=1e-3, tol_radius_m=1e-4; validated MP RK reference'))
    if len(rows) != 20:
        raise RuntimeError(f'expected 20 failures, got {len(rows)}')
    write('M4c_original_rk_failure_classification.csv', rows)
    print('classified', len(rows), {k: sum(r['classification'] == k for r in rows)
          for k in sorted({r['classification'] for r in rows})})


if __name__ == '__main__':
    main()

"""Replay recorded detector-frame photon directions as a cache-key proxy.

The rotations are explicitly synthetic; these are not observer-launch angles.
"""
import argparse
import csv
import functools
import math
import re
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
DEFAULT = ROOT.parent / 'muon_sim_chain_tree_visual/Muon_pid13_E1e4_R1/logs/s1_zen0.0_az270.0_h20000_x0.0_z0.0_ix0.0_iy0.0.log'


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--log', type=Path, default=DEFAULT)
    args = parser.parse_args()
    pattern = re.compile(r'photonDirT\s+([-+\d.eE]+)\s+([-+\d.eE]+)\s+([-+\d.eE]+)')
    vectors = [tuple(map(float, m.groups())) for line in args.log.read_text().splitlines()
               if (m := pattern.search(line))]
    if not vectors: raise ValueError('no detector-frame directions found')
    rows = []
    for name, rotation in [('vertical_proxy', 0.), ('grazing_proxy', 91.)]:
        angle = math.radians(rotation)
        @functools.lru_cache(maxsize=512)
        def dip(theta): return theta
        keys = []
        for x, y, z in vectors:
            # Reverse the recorded photon vector, then rotate its vertical axis.
            norm = math.sqrt(x*x+y*y+z*z)
            cosine = max(-1., min(1., (-z*math.cos(angle) + x*math.sin(angle))/norm))
            theta = math.degrees(math.acos(cosine))
            if theta > 90.:
                keys.append(theta); dip(theta)
        info = dip.cache_info(); cold = info.misses; cached = info.hits
        rows.append(dict(scenario=name, recorded_directions=len(vectors), eligible_proxy_lookups=len(keys),
            distinct_exact_float_keys=len(set(keys)), cold=cold, cached=cached,
            median_lookup_seconds=cold*0.2768+cached*0.0003708,
            sum_p95_call_seconds=cold*1.188+cached*0.0003864,
            caveat='rotated detector-frame proxy; no ground or height selection; not a shower prediction'))
    out = ROOT / 'results/M4d_cache_proxy.csv'
    with out.open('w', newline='') as f:
        writer = csv.DictWriter(f, fieldnames=rows[0], lineterminator='\n'); writer.writeheader(); writer.writerows(rows)
    with out.open(newline='') as f: assert len(list(csv.DictReader(f))) == len(rows)
    for row in rows: print(row)


if __name__ == '__main__': main()

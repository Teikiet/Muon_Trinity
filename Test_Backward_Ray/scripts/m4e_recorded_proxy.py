"""M4e CSV emission-direction cache proxy; not observer-arrival replay."""
import csv
import math
import struct
from collections import OrderedDict
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
INPUT = ROOT / 'm4d_curvature_33322978/cherenkov_hits.csv'
R = 6371000. + 2944.


def angles(row):
    x, y = float(row['x_m']), float(row['y_m'])
    theta, az = math.radians(88.), math.radians(270.)
    z = (math.sin(theta)*math.cos(az), math.sin(theta)*math.sin(az), -math.cos(theta))
    bx = (-math.sin(az), math.cos(az), 0.)
    by = (z[1]*bx[2]-z[2]*bx[1], z[2]*bx[0]-z[0]*bx[2], z[0]*bx[1]-z[1]*bx[0])
    pos = (x*bx[0]+y*by[0], x*bx[1]+y*by[1], R+x*bx[2]+y*by[2])
    direction = tuple(-float(row['dir_ground_'+axis]) for axis in 'xyz')
    norm = math.sqrt(sum(v*v for v in direction)*sum(v*v for v in pos))
    observer = math.acos(max(-1., min(1., sum(a*b for a,b in zip(direction,pos))/norm)))
    cx, cy = float(row['dir_x']), float(row['dir_y'])
    formula = math.acos(math.sqrt(max(0., 1.-cx*cx-cy*cy)))
    return observer, formula


def main():
    with INPUT.open(newline='') as f: rows = list(csv.DictReader(f))
    data = [angles(row) for row in rows]
    if len(data) != 6229: raise ValueError(f'expected 6229 recorded hits, got {len(data)}')
    for i, (theta, formula) in enumerate(data[:3], 1):
        print('check', i, 'ground-proxy-deg', math.degrees(theta), 'projection-formula-deg', math.degrees(formula))
    out = []
    for label, width in [('float32_rad', None), ('bin_1e-7_rad',1e-7), ('bin_1e-6_rad',1e-6), ('bin_1e-5_rad',1e-5), ('bin_1e-4_rad',1e-4)]:
        cache = OrderedDict(); seen = set(); hits = 0; misses = 0
        for theta, _ in data:
            key = struct.pack('f', theta) if width is None else math.floor(theta/width+0.5)
            seen.add(key)
            if key in cache: hits += 1; cache.move_to_end(key)
            else:
                misses += 1; cache[key] = None
                if len(cache)>512: cache.popitem(last=False)
        out.append(dict(mode=label, recorded_hits=len(data), distinct_keys=len(seen), cold=misses, cached=hits,
                        median_sum_s=misses*.2768+hits*.0003708, p95_sum_s=misses*1.188+hits*.0003864,
                        proxy='emission direction; not observer arrival or attempted calls'))
    path = ROOT/'results/M4e_recorded_emission_proxy.csv'
    with path.open('w', newline='') as f:
        w=csv.DictWriter(f,fieldnames=out[0],lineterminator='\n'); w.writeheader(); w.writerows(out)
    with path.open(newline='') as f: assert len(list(csv.DictReader(f))) == 5
    for row in out: print(row)


if __name__ == '__main__': main()

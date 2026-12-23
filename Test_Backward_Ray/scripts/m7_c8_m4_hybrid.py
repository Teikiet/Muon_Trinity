"""Replay the historical hybrid scan's identical detector-plane views with C8."""
import argparse
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
import sys

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from scripts import telescope_hybrid_scan as original
from scripts.m7_c8_m4_replay import load_library
from tbr.atmosphere import Extinction, dispersion_factors
from tbr.paths import ABS_FILE


def init_worker(library, profile, ext, cache):
    global LIB, TABLE, CACHE
    LIB = load_library(library)
    alt, ln = np.ascontiguousarray(np.loadtxt(profile).T)
    TABLE = LIB.map_build(alt, ln, len(alt), original.OBS)
    if not TABLE:
        raise RuntimeError("invalid C8 table")
    CACHE = cache
    original._init(ext, cache)


def view(job):
    iz, theta, wavelength, offset, heights, archived = job
    plane = original.TelescopePlane.from_corsika(original.OBS, original.RADIUS, theta, 270.)
    target = plane.center_m + offset * plane.basis[1]
    reverse = -plane.normal
    profile = original._profile(original._ext, wavelength)
    trace = original.cartesian._cartesian_trace(target, reverse, wavelength, True, 0., original.TOP,
                                                dense_output=True)
    hits, _ = original._radial_paths(trace, target, heights, profile)
    if not hits:
        if len(archived):
            raise RuntimeError("historical view had crossings")
        return []
    h, lengths, tau = np.asarray(hits).T
    states = trace.sol(lengths).T
    launch, directions = target+states[:, :3], -states[:, 3:6]
    if not np.array_equal(np.searchsorted(heights, h), archived):
        raise RuntimeError(f"historical row mismatch at view {iz}, {wavelength}, {offset}")
    fp, fg = dispersion_factors(wavelength)
    out = []
    for height, x, direction, length, optical, depth in zip(h, launch, directions, lengths, states[:, 7], tau):
        direction = direction/np.linalg.norm(direction)
        q = np.r_[x, direction, plane.center_m, plane.normal, fp, fg]
        sphere = np.full(8, np.nan)
        status = LIB.map_c8_sphere(TABLE, q, sphere)
        prediction = np.full(8, np.nan)
        hit = False
        continuation = 0
        if status == 0:
            pt, u = sphere[:3], sphere[3:6]
            denom = np.dot(u, plane.normal)
            if abs(denom) < 1e-10:
                continuation = 20
            else:
                step = np.dot(plane.center_m-pt, plane.normal)/denom
                sign = 1 if step >= 0 else -1
                if abs(step) < 1e-6:
                    prediction = np.r_[pt+step*u, u, step, step]
                else:
                    sol = original.cartesian._cartesian_trace(pt, sign*u, wavelength, True,
                                                              0., original.TOP, center=plane.center_m,
                                                              normal=plane.normal)
                    prediction = original.cartesian._plane_state(sol, pt)
                    prediction[3:8] *= sign
                prediction[6:8] += sphere[6:8]
                if np.isfinite(prediction).all() and prediction[6] > 0:
                    hit = bool(plane.aperture_radius(prediction[:3]) <= original.RADIUS)
                else:
                    continuation = 21
                    prediction[:] = np.nan
        truth = np.r_[target, plane.normal, length, optical, depth]
        errors = original._errors(np.r_[prediction, np.nan], truth)

        # Time the compiled lookup + common straight plane projection only for
        # historical cached M4 lookups at heights actually stored in its table.
        times = np.full(2, np.nan)
        if status == continuation == 0:
            cached = CACHE[wavelength][0 if height >= original.OBS else 1]
            js = np.flatnonzero(np.abs(cached.heights-height)<1e-6)
            if js.size:
                state, result = original._cached_sphere(x, direction, plane, wavelength)
                if state == "ok":
                    angle = result[3]["theta_deg"]
                    j = js[0]
                    if height < original.OBS:
                        nodes, values, limit, branch = cached.xi_nodes[j], cached.values[j], cached.cos_critical[j], 2
                    elif angle > 90:
                        nodes, values, limit, branch = cached.w_nodes, cached.grazing[:, j], cached.cos_limit, 1
                    else:
                        nodes, values, limit, branch = cached.u_nodes, cached.direct[:, j], 0., 0
                    prediction_timed = np.empty(12)
                    m4 = LIB.map_m4(TABLE, q, nodes, np.ascontiguousarray(values), len(nodes),
                                    np.array([angle, limit, cached.r_obs, height, branch]),
                                    prediction_timed, times[1:2], 96)
                    if m4 == 0:
                        np.testing.assert_allclose(prediction_timed[10], result[3]["L"], atol=2e-8, rtol=0)
                        LIB.map_c8(TABLE, q, prediction_timed, times[:1], 96)
        out.append((status, continuation, hit, errors, times))
    return out


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--library", required=True, type=Path)
    p.add_argument("--profile", required=True, type=Path)
    p.add_argument("--historical", required=True, type=Path)
    p.add_argument("--output", required=True, type=Path)
    p.add_argument("--workers", type=int, default=2)
    p.add_argument("--smoke", action="store_true")
    a = p.parse_args()
    with np.load(a.historical) as archive:
        d = {k: archive[k] for k in archive.files}
    groups = {}
    for i, key in enumerate(zip(d["theta_index"], d["wavelength_nm"], d["offset_m"])):
        groups.setdefault(key, []).append(i)
    jobs = []
    all_indices = []
    for (i, lam, offset), indices in groups.items():
        if a.smoke and i not in (0, 50, 95, 120, 150):
            continue
        jobs.append((i, d["theta_deg"][i], lam, offset, d["height_m"], d["height_index"][indices]))
        all_indices.extend(indices)
    ext = Extinction.from_file(ABS_FILE)
    cache = original._build_tables(ext, original.WAVELENGTHS, int(d["nodes"]))
    results = []
    with ProcessPoolExecutor(max_workers=a.workers, initializer=init_worker,
                             initargs=(a.library.resolve(), a.profile, ext, cache)) as pool:
        for i, batch in enumerate(pool.map(view, jobs, chunksize=2), 1):
            results.extend(batch)
            if i % 100 == 0 or i == len(jobs):
                print(f"{i}/{len(jobs)} views; {len(results)} rows", flush=True)
    if len(all_indices) != len(results):
        raise RuntimeError("hybrid archive coverage differs")
    status, continuation, hit, errors, times = (np.asarray(v) for v in zip(*results))
    np.savez_compressed(a.output, idx=all_indices, c8_status=status, plane_status=continuation,
                        c8_hit=hit, c8_error=errors, runtime_ns=times)
    print(f"wrote {a.output}", flush=True)


if __name__ == "__main__":
    main()

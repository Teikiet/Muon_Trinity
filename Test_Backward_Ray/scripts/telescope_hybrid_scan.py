"""Detector-plane scan of cached M4 and the M5 fallback, with extinction."""

import argparse
from concurrent.futures import ProcessPoolExecutor
from dataclasses import replace
import multiprocessing
from pathlib import Path
import sys
from time import process_time_ns

import numpy as np
from scipy.optimize import brentq

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from scripts import m5e_plane_replay as cartesian
from scripts.m4_telescope_replay import _sphere_state
from tbr.atmosphere import Extinction, dispersion_factors
from tbr.backward_table import BackwardTable, DownwardTable
from tbr.backward_table_numba import build_values_numba, build_values_numba_downward
from tbr.exact_tracer import C_LIGHT
from tbr.geometry import EARTH_RADIUS_M as R, TelescopePlane
from tbr.model import make_model
from tbr.paths import ABS_FILE
from tbr.plane_inversion import forward_to_plane

OBS = 2944.0
RADIUS = 15.0
TOP = 120_000.0
WAVELENGTHS = (400.0, 550.0, 700.0)
OFFSETS = (0.0, 14.99, -15.01)
LOWER = np.array([0., 250., 500., 1000., 1500., 2000., 2500., 2900.])
UPPER = np.loadtxt(ROOT / "config" / "heights.txt")
LIMITS = np.array([0.01, 0.01, 0.1, 0.01])
METRICS = ("impact_m", "direction_deg", "path_m", "time_ns", "absorption_pp", "tau_relative")


def grid(smoke):
    if smoke:
        return (np.array([0., 45., 88., 89.95, 90., 90.05, 91., 92., 95., 100.]),
                np.array([50., 1000., 2900., 2940., 3000., 3500., 4500., 10_000., 50_000., 119_900.]))
    angles = np.unique(np.round(np.r_[np.arange(101.0), np.arange(85.0, 96.01, 0.1),
                                        89.95, 90.05], 3))
    heights = np.unique(np.r_[LOWER[1:], UPPER, [25., 125., 375., 750., 1250., 1750.,
        2250., 2700., 2850., 2925., 2940., 2948., 2960., 3000., 3100., 3250., 4000., 6000.,
        8500., 12500., 17500., 25000., 40000., 65000., 100000.]])
    return angles, heights


def _profile(ext, lam):
    low, high, f = ext._lambda_weights(lam)
    alpha = np.maximum(0.0, ext.alpha_slab[low] + f * (ext.alpha_slab[high] - ext.alpha_slab[low]))
    return ext.heights_m, alpha


def _radial_paths(sol, origin, requested, profile):
    """Find each altitude crossing and integrate constant alpha over exact RK path slabs."""
    heights, alpha = profile
    end = sol.t[-1]
    if end <= 0:
        return [], 0.0

    def h(s):
        return np.linalg.norm(origin + sol.sol(s)[:3]) - R

    def radial_speed(s):
        y = sol.sol(s)
        return np.dot(origin + y[:3], y[3:6])

    arcs = [0.0, end]
    if radial_speed(0.0) < 0.0 < radial_speed(end):
        arcs.insert(1, brentq(radial_speed, 0.0, end, xtol=1e-7))
    locations = [0.0, end]
    hits = []
    targets = np.unique(np.r_[requested, heights])
    for lo, hi in zip(arcs[:-1], arcs[1:]):
        h0, h1 = h(lo), h(hi)
        for height in targets[(targets >= min(h0, h1)) & (targets <= max(h0, h1))]:
            s = brentq(lambda length: h(length) - height, lo, hi, xtol=1e-7, rtol=1e-13)
            locations.append(s)
            if height in requested and s > 1e-4:
                hits.append((float(height), s))
    stops = np.unique(locations)
    midpoints = 0.5 * (stops[1:] + stops[:-1])
    mid_h = np.linalg.norm(origin[:, None] + sol.sol(midpoints)[:3], axis=0) - R
    slab = np.searchsorted(heights, mid_h, side="right") - 1
    coeff = np.where(slab < alpha.size, alpha[slab.clip(0, alpha.size - 1)], 0.0)
    tau = np.r_[0.0, np.cumsum(coeff * np.diff(stops))]
    return [(height, s, tau[np.searchsorted(stops, s)]) for height, s in sorted(set(hits))], tau[-1]


def _build_tables(ext, wavelengths, nodes):
    # The padded slab preserves the zero-alpha policy above the MODTRAN top in the M4 builder.
    padded = replace(ext, heights_m=np.r_[ext.heights_m, TOP + 1.0],
                     tau=np.column_stack((ext.tau, ext.tau[:, -1])),
                     alpha_slab=np.pad(ext.alpha_slab, ((0, 0), (0, 1))))
    result = {}
    for lam in wavelengths:
        model = make_model("primary", wavelength_nm=lam, dispersion=True)
        upper = BackwardTable(model, padded, wavelength_nm=lam, n_p=nodes,
                              heights=UPPER, observer_asl_m=OBS, build_values=False)
        upper.direct, upper.grazing = build_values_numba(upper)
        lower = DownwardTable(model, padded, wavelength_nm=lam, n_p=nodes,
                              heights=LOWER, observer_asl_m=OBS, theta_max_deg=150.0,
                              quadrature_mode="legacy", build_values=False)
        lower.values = build_values_numba_downward(lower)
        result[lam] = upper, lower
    return result


def _init(ext, cached):
    global _ext, _cached
    _ext, _cached = ext, cached
    cartesian._init_worker()


def _cached_sphere(launch, direction, plane, lam):
    upper, lower = _cached[lam]
    r_obs = R + OBS
    h = np.linalg.norm(launch) - R
    rad = np.dot(launch, direction)
    p = upper.model.n_of(h) * np.linalg.norm(np.cross(launch, direction))
    sin_at_obs = p / upper.q_obs
    if sin_at_obs > 1 or (h >= OBS and rad >= 0):
        return "sphere unreachable", None
    theta = np.rad2deg(np.arcsin(sin_at_obs))
    if h >= OBS:
        table = upper
        candidates = [(theta, -1)]
        if p > upper.q_ground and theta < 90:
            candidates.append((180 - theta, 1))
    elif rad < 0:
        return "below-observer returning", None
    else:
        table = lower
        candidates = [(180 - theta, 1)]
    nearest = table.heights[np.argmin(np.abs(table.heights - h))]
    if abs(nearest - h) <= 1e-6:
        h = nearest
    choices = []
    lookup = 0
    for angle, radial_sign in candidates:
        start = process_time_ns()
        row = table.lookup(angle, h)
        lookup += process_time_ns() - start
        if row["valid"] and np.isfinite([row[k] for k in ("Phi", "L", "Lopt", "tau")]).all():
            x, d = _sphere_state(launch, direction, r_obs, row["Phi"], sin_at_obs, radial_sign)
            v = np.dot(d, plane.normal)
            if abs(v) > 1e-10:
                stretch = np.dot(plane.center_m - x, plane.normal) / v
                choices.append((abs(stretch), stretch, x, d, row))
    if not choices:
        return "table refusal", None
    _, stretch, x, d, row = min(choices, key=lambda choice: choice[0])
    return "ok", (stretch, x, d, row, lookup / 1000.0)


def _m4_plane(launch, direction, plane, lam, profile):
    t0 = process_time_ns()
    try:
        status, state = _cached_sphere(launch, direction, plane, lam)
    except (ArithmeticError, ValueError, RuntimeError):
        return "table numerical failure", None, np.nan, np.nan
    if state is None:
        return status, None, np.nan, np.nan
    stretch, x, d, row, lookup_us = state
    fp, fg = dispersion_factors(lam)
    group = row["L"] + fg / fp * (row["Lopt"] - row["L"])
    sign = 1 if stretch >= 0 else -1
    # Below a micrometre the residual can be projected at constant local phase,
    # matching the numerical tangency policy of the sphere-to-plane adapter.
    if abs(stretch) < 1e-6:
        ray = np.r_[x + stretch * d, d, stretch, stretch, 0.0]
    else:
        result = cartesian._cartesian_trace(x, sign * d, lam, True, 0.0, TOP,
                                           center=plane.center_m, normal=plane.normal,
                                           dense_output=True)
        ray = cartesian._plane_state(result, x)
        if not np.isfinite(ray).all():
            return "continuation refusal", None, lookup_us, np.nan
        _, depth = _radial_paths(result, x, np.array([]), profile)
        ray[3:8] *= sign
        ray = np.r_[ray, sign * depth]
    ray[6:9] += [row["L"], group, row["tau"]]
    if ray[6] <= 0 or ray[8] < 0:
        return "continuation refusal", None, lookup_us, np.nan
    return "ok", ray, lookup_us, (process_time_ns() - t0) / 1000.0


def _errors(pred, reference):
    if pred is None:
        return np.full(len(METRICS), np.nan)
    direction = np.rad2deg(np.arctan2(np.linalg.norm(np.cross(pred[3:6], reference[3:6])),
                                     np.dot(pred[3:6], reference[3:6])))
    return np.array([np.linalg.norm(pred[:3] - reference[:3]), direction,
                     abs(pred[6] - reference[6]), abs(pred[7] - reference[7]) * 1e9 / C_LIGHT,
                     100 * abs(np.expm1(-pred[8]) - np.expm1(-reference[8])),
                     abs(pred[8] - reference[8]) / max(reference[8], np.finfo(float).tiny)])


def _run_view(job):
    iz, theta, lam, offset, heights = job
    plane = TelescopePlane.from_corsika(OBS, RADIUS, theta, 270.0)
    target = plane.center_m + offset * plane.basis[1]
    reverse = -plane.normal
    profile = _profile(_ext, lam)
    trace = cartesian._cartesian_trace(target, reverse, lam, True, 0.0, TOP, dense_output=True)
    hits, _ = _radial_paths(trace, target, heights, profile)
    if not hits:
        return []
    h, lengths, tau = np.asarray(hits).T
    states = trace.sol(lengths).T
    launch = target + states[:, :3]
    directions = -states[:, 3:6]
    reference = np.column_stack((np.broadcast_to(target, launch.shape),
                                 np.broadcast_to(-reverse, launch.shape), lengths, states[:, 7], tau))
    opts = dict(top_asl_m=TOP, wavelength_nm=lam, dispersion=True, extinction=_ext)
    m5 = forward_to_plane(launch, directions, plane.center_m, plane.normal, **opts)
    m5_rows = np.column_stack((m5.position_m, m5.direction, m5.s_m, m5.group_path_m, m5.tau))
    rows = []
    # The first pass warms both paths. Timing repeats exclude all table construction.
    for i, (height, x, direction, truth) in enumerate(zip(h, launch, directions, reference)):
        state, m4, _, _ = _m4_plane(x, direction, plane, lam, profile)
        if m4 is not None:
            repetitions = [_m4_plane(x, direction, plane, lam, profile)[2:] for _ in range(2)]
            lookup_us, m4_us = np.median(repetitions, axis=0)
        else:
            lookup_us = m4_us = np.nan
        prediction = m5_rows[i] if m5.crossed[i] else None
        m5_us = np.nan
        if prediction is not None:
            runs = []
            for _ in range(2):
                start = process_time_ns()
                forward_to_plane(x[None], direction[None], plane.center_m, plane.normal, **opts)
                runs.append((process_time_ns() - start) / 1000.0)
            m5_us = np.median(runs)
        truth_hit = plane.aperture_radius(truth[:3]) <= RADIUS
        m4_hit = m4 is not None and plane.aperture_radius(m4[:3]) <= RADIUS
        m5_hit = prediction is not None and plane.aperture_radius(prediction[:3]) <= RADIUS
        rows.append((iz, np.searchsorted(heights, height), lam, offset, state, m5.status[i],
                     truth_hit, m4_hit, m5_hit, _errors(m4, truth), _errors(prediction, truth),
                     lookup_us, m4_us, m5_us))
    return rows


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workers", type=int, required=True)
    parser.add_argument("--nodes", type=int, default=500)
    parser.add_argument("--smoke", action="store_true")
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    if args.workers < 1 or args.nodes < 4:
        parser.error("Expected positive workers and at least four angular nodes")
    angles, heights = grid(args.smoke)
    wave = (550.0,) if args.smoke else WAVELENGTHS
    ext = Extinction.from_file(ABS_FILE)
    print(f"Building {len(wave)} wavelength-specific M4 tables, {args.nodes} angular nodes", flush=True)
    cached = _build_tables(ext, wave, args.nodes)
    jobs = [(i, theta, lam, offset, heights) for i, theta in enumerate(angles)
            for lam in wave for offset in OFFSETS]
    rows = []
    with ProcessPoolExecutor(max_workers=args.workers, mp_context=multiprocessing.get_context("spawn"),
                             initializer=_init, initargs=(ext, cached)) as pool:
        for i, batch in enumerate(pool.map(_run_view, jobs, chunksize=1), start=1):
            rows.extend(batch)
            if i % 60 == 0 or i == len(jobs):
                print(f"{i}/{len(jobs)} views; {len(rows)} reachable rays", flush=True)
    names = ("theta_index", "height_index", "wavelength_nm", "offset_m", "m4_status", "m5_status",
             "reference_hit", "m4_hit", "m5_hit", "m4_error", "m5_error", "lookup_us",
             "m4_plane_us", "m5_plane_us")
    arrays = {name: np.asarray(values) for name, values in zip(names, zip(*rows))}
    args.output.parent.mkdir(parents=True, exist_ok=True)
    np.savez_compressed(args.output, **arrays, theta_deg=angles, height_m=heights,
                        metrics=METRICS, limits=LIMITS, nodes=args.nodes)
    print(f"Wrote {args.output}", flush=True)


if __name__ == "__main__":
    main()

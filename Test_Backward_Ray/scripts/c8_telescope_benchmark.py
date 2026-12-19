"""Generate paired random photons in a fixed CORSIKA 8 telescope plane."""

import argparse
from concurrent.futures import ProcessPoolExecutor
import csv
from pathlib import Path
import sys

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from scripts.m5e_plane_replay import _cartesian_trace, _init_worker, _plane_state
from tbr.geometry import EARTH_RADIUS_M, TelescopePlane
from tbr.plane_inversion import forward_to_plane

GROUP_TOL_M = 0.03
CASES = ("inside", "edge_inside", "edge_outside", "outside", "away")


def _sample_targets(plane, count, seed, cone_deg, min_km, max_km, min_nm, max_nm):
    rng = np.random.default_rng(seed)
    case = np.resize(CASES, count)
    rng.shuffle(case)
    # Radial fractions are measured in the physical telescope plane.
    u = rng.random(count)
    radius_fraction = np.select(
        [case == "edge_inside", case == "edge_outside", case == "outside"],
        [1.0 - 0.0002 - 0.0018 * u, 1.0 + 0.0002 + 0.0018 * u,
         np.sqrt(1.1**2 + (4.0**2 - 1.1**2) * u)],
        default=0.95 * np.sqrt(u))
    angle = rng.uniform(0.0, 2.0 * np.pi, count)
    radius = plane.radius_m * radius_fraction
    axes = plane.basis[:2]
    target = plane.center_m + np.column_stack((radius * np.cos(angle),
                                                radius * np.sin(angle))) @ axes
    angle = rng.uniform(0.0, 2.0 * np.pi, count)
    slope = np.tan(np.deg2rad(cone_deg)) * np.sqrt(rng.random(count))
    reverse = -plane.normal + np.column_stack((slope * np.cos(angle),
                                               slope * np.sin(angle))) @ axes
    reverse /= np.linalg.norm(reverse, axis=1)[:, None]
    distance = 1000.0 * np.exp(rng.uniform(np.log(min_km), np.log(max_km), count))
    wavelength = rng.uniform(min_nm, max_nm, count)
    return case, target, reverse, distance, wavelength


def _random_photon(query):
    target, reverse, distance, wavelength, away, plane, ground, top, dispersion = query
    back = _cartesian_trace(target, reverse, wavelength, dispersion, ground, top,
                            distance=distance, dense_output=True)
    boundary_limited = back.status == 1
    # A boundary-limited draw retains a launch inside the atmosphere.
    traveled = back.t[-1] * 0.95 if boundary_limited else distance
    state = back.sol(traveled)
    launch = target + state[:3]
    direction = state[3:6] if away else -state[3:6]
    ref = _cartesian_trace(launch, direction, wavelength, dispersion, ground, top,
                           center=plane.center_m, normal=plane.normal)
    return launch, direction, _plane_state(ref, launch), traveled, boundary_limited


def run(args):
    plane = TelescopePlane.from_corsika(
        args.observation_level, args.telescope_radius, args.telescope_zenith,
        args.telescope_azimuth, x_m=args.telescope_x, y_m=args.telescope_y,
        z_m=args.telescope_z, shower_zenith_deg=args.zenith, shower_azimuth_deg=args.azimuth)
    if args.recenter_track is not None:
        plane = plane.recentered_on(args.recenter_track[:3], args.recenter_track[3:])
    case, target, reverse, distance, wavelength = _sample_targets(
        plane, args.photons, args.seed, args.cone_deg, args.min_km, args.max_km,
        args.min_wavelength_nm, args.max_wavelength_nm)
    target_h = np.linalg.norm(target, axis=1) - EARTH_RADIUS_M
    if np.any((target_h <= args.ground_asl_m) | (target_h >= args.top_asl_m)):
        raise ValueError("Sampled plane points leave the tracing domain. Check the plane and radius.")

    dispersion = not args.disable_dispersion
    print(f"Fixed C8 plane at {plane.center_m.tolist()} m, normal {plane.normal.tolist()}, "
          f"radius {plane.radius_m:g} m, {args.photons} photons, seed {args.seed}", flush=True)
    queries = ((p, u, s, lam, name == "away", plane, args.ground_asl_m, args.top_asl_m,
                dispersion) for name, p, u, s, lam in zip(case, target, reverse, distance, wavelength))
    with ProcessPoolExecutor(max_workers=args.workers, initializer=_init_worker) as pool:
        rows = list(pool.map(_random_photon, queries, chunksize=12))
    launch, direction, reference, traveled, boundary_limited = (
        np.asarray(values) for values in zip(*rows))
    print("Reference photon record complete. Evaluating M5 on the same photons.", flush=True)

    prediction = np.empty_like(reference)
    status = np.empty(args.photons, dtype="U9")
    for start in range(0, args.photons, 128):
        chunk = slice(start, start + 128)
        ray = forward_to_plane(launch[chunk], direction[chunk], plane.center_m, plane.normal,
                               wavelength_nm=wavelength[chunk], dispersion=dispersion,
                               ground_asl_m=args.ground_asl_m, top_asl_m=args.top_asl_m)
        status[chunk] = ray.status
        prediction[chunk] = np.column_stack(
            (ray.position_m, ray.direction, ray.s_m, ray.group_path_m))

    reference_crosses = np.isfinite(reference[:, 6])
    m5_crosses = status == "hit"
    paired = reference_crosses & m5_crosses
    reference_radius = plane.aperture_radius(reference[:, :3])
    m5_radius = plane.aperture_radius(prediction[:, :3])
    reference_hit = reference_crosses & (reference_radius <= plane.radius_m)
    m5_hit = m5_crosses & (m5_radius <= plane.radius_m)
    target_hit = (case == "inside") | (case == "edge_inside")
    precheck, upgoing_cut = plane.curved_precheck(launch, direction)
    straight, straight_path = plane.straight_crossing(launch, direction)
    straight_hit = np.isfinite(straight_path) & (plane.aperture_radius(straight) <= plane.radius_m)
    impact_error = np.linalg.norm(prediction[:, :3] - reference[:, :3], axis=1)
    group_error = np.abs(prediction[:, 7] - reference[:, 7])
    reciprocal_error = np.linalg.norm(reference[:, :3] - target, axis=1)

    summary = []
    for label, mask in [("all", np.ones(args.photons, dtype=bool)),
                        *[(name, case == name) for name in CASES]]:
        together = mask & paired
        summary.append(dict(
            sample=label, rays=int(mask.sum()), boundary_limited=int(np.sum(mask & boundary_limited)),
            reference_crossings=int(np.sum(mask & reference_crosses)),
            reference_hits=int(np.sum(mask & reference_hit)),
            design_disagreements=int(np.sum(mask & ((reference_hit != target_hit)
                                    | (reference_crosses != (case != "away"))))),
            ambiguous=int(np.sum(mask & (status == "ambiguous"))),
            crossing_disagreements=int(np.sum(mask & (m5_crosses != reference_crosses))),
            aperture_disagreements=int(np.sum(mask & (m5_hit != reference_hit))),
            group_over_3cm=int(np.sum(together & (group_error > GROUP_TOL_M))),
            max_impact_error_m=float(impact_error[together].max(initial=0.0)),
            max_group_error_m=float(group_error[together].max(initial=0.0)),
            max_reference_reciprocity_m=float(reciprocal_error[together].max(initial=0.0)),
            straight_aperture_disagreements=int(np.sum(mask & (straight_hit != reference_hit))),
            c8_precheck_false_rejections=int(np.sum(mask & reference_hit & ~precheck)),
            c8_upgoing_false_rejections=int(np.sum(mask & reference_hit & precheck & upgoing_cut)),
        ))
        print(summary[-1], flush=True)

    args.output.parent.mkdir(parents=True, exist_ok=True)
    np.savez_compressed(
        args.output, case=case, seed=args.seed, launch_m=launch, launch_direction=direction,
        wavelength_nm=wavelength, dispersion=dispersion, sample_target_m=target,
        launch_distance_m=traveled, boundary_limited=boundary_limited,
        plane_center_m=plane.center_m, plane_basis=plane.basis, radius_m=plane.radius_m,
        ground_asl_m=args.ground_asl_m, top_asl_m=args.top_asl_m,
        reference=reference, prediction=prediction, m5_status=status,
        reference_hit=reference_hit, m5_hit=m5_hit, straight_hit=straight_hit,
        c8_precheck=precheck, c8_upgoing_cut=upgoing_cut,
    )
    args.summary.parent.mkdir(parents=True, exist_ok=True)
    with args.summary.open("w", newline="") as out:
        writer = csv.DictWriter(out, fieldnames=list(summary[0]))
        writer.writeheader()
        writer.writerows(summary)
    count = summary[0]
    if any(count[key] for key in ("design_disagreements", "ambiguous", "crossing_disagreements",
                                   "aperture_disagreements", "group_over_3cm")):
        raise SystemExit("Geometry benchmark found discrepancies. See the saved per-photon results.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--observation-level", type=float, default=2944.0)
    parser.add_argument("--telescope-x", type=float, default=0.0)
    parser.add_argument("--telescope-y", type=float, default=0.0)
    parser.add_argument("--telescope-z", type=float, default=0.0,
                        help="Metres relative to the observation level")
    parser.add_argument("--telescope-radius", type=float, default=15.0)
    parser.add_argument("--telescope-zenith", type=float, default=-1.0)
    parser.add_argument("--telescope-azimuth", type=float, default=-1.0)
    parser.add_argument("--zenith", type=float, default=88.0, help="Shower zenith fallback in degrees")
    parser.add_argument("--azimuth", type=float, default=270.0, help="Shower azimuth fallback in degrees")
    parser.add_argument("--recenter-track", type=float, nargs=6,
                        help="Earth-centered track position in metres followed by direction")
    parser.add_argument("--ground-asl-m", type=float, default=0.0)
    parser.add_argument("--top-asl-m", type=float, default=100_000.0)
    parser.add_argument("--cone-deg", type=float, default=8.0)
    parser.add_argument("--min-km", type=float, default=1.0)
    parser.add_argument("--max-km", type=float, default=350.0)
    parser.add_argument("--min-wavelength-nm", type=float, default=300.0)
    parser.add_argument("--max-wavelength-nm", type=float, default=900.0)
    parser.add_argument("--disable-dispersion", action="store_true")
    parser.add_argument("--photons", type=int, default=5000)
    parser.add_argument("--seed", type=int, default=517)
    parser.add_argument("--workers", type=int, required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--summary", type=Path, required=True)
    args = parser.parse_args()
    if args.workers < 1 or args.photons < len(CASES) or args.seed < 0:
        parser.error("Expected positive workers, at least five photons and a nonnegative seed")
    if not (0 <= args.ground_asl_m < args.top_asl_m <= 120_000
            and 0 < args.min_km <= args.max_km < 3000
            and 0 <= args.cone_deg < 90
            and 0 < args.min_wavelength_nm <= args.max_wavelength_nm < np.inf):
        parser.error("Invalid distance, altitude, wavelength or cone range")
    run(args)

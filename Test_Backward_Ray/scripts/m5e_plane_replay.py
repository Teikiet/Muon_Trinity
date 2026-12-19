"""Compare M5 regularized rays against a Cartesian telescope-plane reference."""

import argparse
from concurrent.futures import ProcessPoolExecutor
import csv
from pathlib import Path
import sys

import numpy as np
from scipy.integrate import solve_ivp

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from tbr.atmosphere import EARTH_RADIUS_M, dispersion_factors
from tbr.exact_tracer import ExactTracer
from tbr.model import make_model
from tbr.plane_inversion import forward_to_plane

RADIUS_M = 15.0
GROUP_TOL_M = 0.03
BATCH_SIZE = 128


def _init_worker():
    global _model
    _model = make_model("primary")


def _reference(query):
    launch, direction, center, normal, wavelength, dispersion, ground = query
    result = _cartesian_trace(launch, direction, wavelength, dispersion, ground, _model.top,
                              center=center, normal=normal)
    return _plane_state(result, launch)


def _cartesian_trace(launch, direction, wavelength, dispersion, ground, top, *,
                     center=None, normal=None, distance=3e6, dense_output=False):
    """Integrate the shared Cartesian reference to a boundary or path length."""
    _model.f_phase, _model.f_group = dispersion_factors(wavelength, dispersion)
    tracer = ExactTracer(_model)
    direction = direction / np.linalg.norm(direction)

    def rhs(_, y):
        world_state = np.r_[launch + y[:3], y[3:]]
        deriv = np.empty(8)
        tracer._rhs(world_state, deriv)
        return deriv

    def ground_event(_, y):
        return np.linalg.norm(launch + y[:3]) - EARTH_RADIUS_M - ground

    def top_event(_, y):
        return np.linalg.norm(launch + y[:3]) - EARTH_RADIUS_M - top

    ground_event.terminal = top_event.terminal = True
    ground_event.direction, top_event.direction = -1, 1
    events = (ground_event, top_event)
    if center is not None:
        normal = normal / np.linalg.norm(normal)
        plane_distance = np.dot(launch - center, normal)

        def plane(_, y):
            return plane_distance + np.dot(y[:3], normal)

        plane.terminal = True
        events = (plane, *events)
    result = solve_ivp(rhs, (0.0, distance), np.r_[np.zeros(3), direction, 0.0, 0.0],
                       method="DOP853", rtol=2e-12, atol=2e-10, max_step=3000.0,
                       events=events, dense_output=dense_output)
    if not result.success:
        raise RuntimeError(result.message)
    return result


def _plane_state(result, launch):
    """Extract world position, direction, distance and group path at the plane."""
    if not result.t_events[0].size:
        return np.full(8, np.nan)
    y = result.y_events[0][0]
    return np.r_[launch + y[:3], y[3:6], result.t_events[0][0], y[7]]


def _control_photons(path, n, shift_m):
    with np.load(path) as record:
        ho, hp, theta = (record[key] for key in ("obs_h_km", "end_h_km", "zenith_deg"))
        branch = np.where(hp < ho, 3, np.where(theta > 90.0, 2, 1))
        rng = np.random.default_rng(517)
        rows = np.sort(np.concatenate([
            rng.choice(ids, min(n, ids.size), replace=False)
            for b in (1, 2, 3) if (ids := np.flatnonzero(branch == b)).size
        ]))
        start = 1000.0 * np.column_stack([record[f"start_{axis}_km"][rows] for axis in "xyz"])
        launch = 1000.0 * np.column_stack([record[f"end_{axis}_km"][rows] for axis in "xyz"])
        direction = -np.column_stack([record[f"end_dir_{axis}"][rows] for axis in "xyz"])
        normal = np.column_stack([record[f"start_dir_{axis}"][rows] for axis in "xyz"])
    # Move the plane forward or backward along the arrival direction and tilt it.
    # The original sphere endpoint is retained for the comparison.
    axis = np.eye(3)[np.argmin(np.abs(normal), axis=1)]
    tangent = np.cross(normal, axis)
    tangent /= np.linalg.norm(tangent, axis=1)[:, None]
    shift = shift_m * np.where(np.arange(rows.size) % 4 < 2, 1, -1)
    aim = start - shift[:, None] * normal
    if shift_m:
        tilt = np.deg2rad(25.0)
        normal, tangent = (np.cos(tilt) * normal + np.sin(tilt) * tangent,
                           np.cos(tilt) * tangent - np.sin(tilt) * normal)
    aperture_r = RADIUS_M + np.where(np.arange(rows.size) % 2, 0.01, -0.01)
    center = aim + aperture_r[:, None] * tangent
    return rows, launch, direction, center, normal, np.full(rows.size, 400.0), aim, start


def _shower_photons(path, limit):
    dump = np.loadtxt(path, ndmin=2)
    if dump.shape[1] != 19 or not dump.size:
        raise ValueError("Expected the 19-column CHER_DUMP_RAYS diagnostic")
    rows = np.arange(len(dump))
    if limit is not None and len(dump) > limit:
        rows = np.linspace(0, len(dump) - 1, limit, dtype=int)
        dump = dump[rows]
    center, normal = dump[:, 13:16], dump[:, 16:19]
    normal = normal / np.linalg.norm(normal, axis=1)[:, None]
    basis_x = np.column_stack((-normal[:, 1], normal[:, 0], np.zeros(len(dump))))
    basis_x /= np.linalg.norm(basis_x, axis=1)[:, None]
    basis_y = np.cross(normal, basis_x)
    recorded = (center + dump[:, 0, None] * basis_x + dump[:, 1, None] * basis_y
                + dump[:, 2, None] * normal)
    return rows, dump[:, 3:6], dump[:, 6:9], center, normal, dump[:, 9], recorded


def _max_or_nan(values):
    return float(values.max()) if values.size else float("nan")


def _aperture_radius(position, center, normal):
    offset = position - center
    normal_offset = np.einsum("ij,ij->i", offset, normal)
    return np.linalg.norm(offset - normal_offset[:, None] * normal, axis=1)


def run(args):
    is_shower = args.capture is not None
    if is_shower:
        rows, launch, direction, center, normal, wavelength, recorded = _shower_photons(
            args.capture, args.limit)
    else:
        rows, launch, direction, center, normal, wavelength, recorded, shell = _control_photons(
            args.record, args.per_branch, args.shift_m)
    print(f"{rows.size} {'captured shower' if is_shower else 'controlled'} rays", flush=True)

    status = np.empty(rows.size, dtype="U9")
    prediction = np.empty((rows.size, 8))
    for i in range(0, rows.size, BATCH_SIZE):
        chunk = slice(i, i + BATCH_SIZE)
        crossing = forward_to_plane(
            launch[chunk], direction[chunk], center[chunk], normal[chunk],
            wavelength_nm=wavelength[chunk], dispersion=is_shower)
        status[chunk] = crossing.status
        prediction[chunk] = np.column_stack(
            (crossing.position_m, crossing.direction, crossing.s_m, crossing.group_path_m))
    print("M5e candidates complete, tracing the identical emissions with Cartesian RK", flush=True)
    queries = zip(launch, direction, center, normal, wavelength, [is_shower] * rows.size,
                  np.zeros(rows.size))
    with ProcessPoolExecutor(max_workers=args.workers, initializer=_init_worker) as pool:
        reference = np.asarray(list(pool.map(_reference, queries, chunksize=12)))

    found, reference_found = status == "hit", np.isfinite(reference[:, 6])
    valid = found & reference_found
    difference = prediction - reference
    impact_err = np.linalg.norm(difference[:, :3], axis=1)
    direction_err = np.linalg.norm(difference[:, 3:6], axis=1)
    group_err = np.abs(difference[:, 7])
    plane_residual = np.abs(np.einsum("ij,ij->i", prediction[:, :3] - center, normal))
    predicted_radius = _aperture_radius(prediction[:, :3], center, normal)
    reference_radius = _aperture_radius(reference[:, :3], center, normal)
    recorded_radius = _aperture_radius(recorded, center, normal)
    aperture_diff = (predicted_radius <= RADIUS_M) != (reference_radius <= RADIUS_M)
    recorded_diff = (reference_radius <= RADIUS_M) != (recorded_radius <= RADIUS_M)
    den = np.einsum("ij,ij->i", direction, normal)
    straight_distance = np.einsum("ij,ij->i", center - launch, normal) / den
    straight_impact = launch + straight_distance[:, None] * direction
    straight_err = np.linalg.norm(straight_impact - reference[:, :3], axis=1)
    straight_hit = ((straight_distance >= 0)
                    & (_aperture_radius(straight_impact, center, normal) <= RADIUS_M))
    branch = np.where(
        np.einsum("ij,ij->i", launch, direction) >= 0, "outward",
        np.where(np.einsum("ij,ij->i", reference[:, :3], reference[:, 3:6]) > 0,
                 "returning", "inward"))
    all_rows = np.ones(rows.size, dtype=bool)
    summary = []
    for label, sample in [("all", all_rows), *[(b, branch == b) for b in
                                              ("inward", "returning", "outward")]]:
        if not sample.any():
            continue
        paired = sample & valid
        metrics = dict(
            sample=label, rays=int(sample.sum()), paired_crossings=int(paired.sum()),
            ambiguous=int(np.sum(sample & (status == "ambiguous"))),
            crossing_disagreements=int(np.sum(sample & (found != reference_found))),
            aperture_disagreements=int(np.sum(paired & aperture_diff)),
            reference_inside=int(np.sum(paired & (reference_radius <= RADIUS_M))),
            recorded_vs_reference_aperture_disagreements=int(np.sum(paired & recorded_diff)),
            group_over_3cm=int(np.sum(paired & (group_err > GROUP_TOL_M))),
            max_impact_error_m=_max_or_nan(impact_err[paired]),
            max_group_error_m=_max_or_nan(group_err[paired]),
            max_direction_error_urad=1e6 * _max_or_nan(direction_err[paired]),
            max_plane_residual_m=_max_or_nan(plane_residual[paired]),
            max_reference_vs_recorded_m=_max_or_nan(
                np.linalg.norm(reference[paired, :3] - recorded[paired], axis=1)),
            max_straight_impact_error_m=_max_or_nan(straight_err[paired]),
            straight_aperture_disagreements=int(np.sum(
                paired & (straight_hit != (reference_radius <= RADIUS_M)))),
        )
        if not is_shower:
            metrics["max_plane_vs_sphere_m"] = _max_or_nan(
                np.linalg.norm(reference[paired, :3] - shell[paired], axis=1))
            if args.shift_m:
                # With an out-of-plane sphere point the projected aperture is
                # a tempting shortcut. Score its miss/hit on the same disk.
                shell_hit = _aperture_radius(shell, center, normal) <= RADIUS_M
                metrics["projected_sphere_aperture_disagreements"] = int(np.sum(
                    paired & (shell_hit != (reference_radius <= RADIUS_M))))
        summary.append(metrics)
        print(metrics, flush=True)

    args.output.parent.mkdir(parents=True, exist_ok=True)
    np.savez_compressed(args.output, row=rows, launch_m=launch, launch_direction=direction,
                        plane_center_m=center, plane_normal=normal, wavelength_nm=wavelength,
                        recorded_position_m=recorded, prediction=prediction, reference=reference,
                        status=status, branch=branch, impact_error_m=impact_err,
                        aperture_disagreement=aperture_diff, group_error_m=group_err)
    args.summary.parent.mkdir(parents=True, exist_ok=True)
    with args.summary.open("w", newline="") as out:
        writer = csv.DictWriter(out, fieldnames=list(summary[0]))
        writer.writeheader()
        writer.writerows(summary)
    if not valid.all() or np.any(aperture_diff & valid) or np.any(group_err > GROUP_TOL_M):
        raise SystemExit("M5e replay found discrepancies. See the saved per-ray and summary results.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--capture", type=Path)
    parser.add_argument("--record", type=Path, default=ROOT / "random_photons_numba_with_returns.npz")
    parser.add_argument("--per-branch", type=int, default=256)
    parser.add_argument("--shift-m", type=float, default=0.0,
                        help="Move control planes by ± this distance and tilt them 25 degrees")
    parser.add_argument("--limit", type=int, help="Replay evenly spaced captured rows")
    parser.add_argument("--workers", type=int, required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--summary", type=Path, required=True)
    args = parser.parse_args()
    if args.workers < 1 or args.per_branch < 1 or (args.limit is not None and args.limit < 1):
        parser.error("Worker and sample counts must be positive")
    run(args)

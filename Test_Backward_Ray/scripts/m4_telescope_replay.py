"""Replay the M4 observer-sphere lookup on the frozen C8 telescope photons."""

import argparse
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
import csv
from pathlib import Path
import sys

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from scripts import m5e_plane_replay as cartesian
from tbr.atmosphere import EARTH_RADIUS_M, dispersion_factors
from tbr.backward_table import BackwardTable, DownwardTable
from tbr.backward_table_numba import build_values_numba, build_values_numba_downward
from tbr.geometry import TelescopePlane
from tbr.model import make_model
from tbr.plane_inversion import _normal_change_bound

GROUP_TOL_M = 0.03


def _init_worker():
    global _model
    _model = make_model("primary")
    cartesian._init_worker()


def _sphere_state(launch, direction, r_obs, phi, sin_at_obs, radial_sign):
    """Rotate the launch frame by the M4 table's forward central angle."""
    radial = launch / np.linalg.norm(launch)
    transverse = direction - np.dot(direction, radial) * radial
    norm = np.linalg.norm(transverse)
    if norm:
        transverse /= norm
    else:
        transverse = np.cross(radial, np.eye(3)[np.argmin(np.abs(radial))])
        transverse /= np.linalg.norm(transverse)
    s, c = np.sin(phi), np.cos(phi)
    at_obs = c * radial + s * transverse
    tangent = -s * radial + c * transverse
    cos_at_obs = np.sqrt(max(0.0, 1.0 - sin_at_obs**2))
    return r_obs * at_obs, radial_sign * cos_at_obs * at_obs + sin_at_obs * tangent


def _signed_continuation(point, direction, plane, wavelength, dispersion, ground, top):
    distance = np.dot(plane.center_m - point, plane.normal)
    velocity = np.dot(direction, plane.normal)
    if abs(velocity) < 1e-10:
        return None
    sign = 1 if distance / velocity >= 0.0 else -1
    reference = cartesian._cartesian_trace(
        point, sign * direction, wavelength, dispersion, ground, top,
        center=plane.center_m, normal=plane.normal)
    crossing = cartesian._plane_state(reference, point)
    if not np.isfinite(crossing).all():
        return None
    crossing[3:8] *= sign
    return crossing


def _photon(task):
    launch, direction, lam, plane, height_obs, ground, top, dispersion, n_p, bound = task
    direction = direction / np.linalg.norm(direction)
    signed_start = np.dot(launch - plane.center_m, plane.normal)
    normal_velocity = np.dot(direction, plane.normal)
    empty = np.full(8, np.nan)
    if abs(normal_velocity) <= bound:
        return "ambiguous", "", empty, np.nan
    if signed_start == 0.0:
        return "crossing", "", np.r_[launch, direction, 0.0, 0.0], 0.0
    if signed_start * normal_velocity > 0.0:
        return "no_crossing", "", empty, np.nan

    r = np.linalg.norm(launch)
    h = r - EARTH_RADIUS_M
    radial_mu = np.dot(launch, direction) / r
    phase, group = dispersion_factors(lam, dispersion)
    _model.f_phase, _model.f_group = phase, group
    r_obs = EARTH_RADIUS_M + height_obs
    p = _model.n_of(h) * np.linalg.norm(np.cross(launch, direction))
    sin_at_obs = p / (r_obs * _model.n_of(height_obs))
    if sin_at_obs > 1.0 or (h > height_obs and radial_mu >= 0.0):
        return "no_sphere", "", empty, np.nan

    theta = np.rad2deg(np.arcsin(sin_at_obs))
    if h < height_obs:
        if radial_mu < 0.0:
            return "below_return", "", empty, np.nan
        theta = 180.0 - theta
        table = DownwardTable(
            _model, wavelength_nm=lam, n_p=n_p, heights=[h], observer_asl_m=height_obs,
            ground_asl_m=ground, theta_max_deg=min(180.0, max(150.0, theta + 0.1)),
            quadrature_mode="legacy",
            build_values=False)
        table.values = build_values_numba_downward(table)
        candidates = ((theta, 1),)
    else:
        table = BackwardTable(
            _model, wavelength_nm=lam, n_p=n_p, heights=[h], observer_asl_m=height_obs,
            ground_asl_m=ground, h_top_m=top, build_values=False)
        table.direct, table.grazing = build_values_numba(table)
        candidates = [(theta, -1)]
        if p > table.q_ground and theta < 90.0:
            candidates.append((180.0 - theta, 1))

    choices = []
    for angle, radial_sign in candidates:
        row = table.lookup(angle, h)
        if not row["valid"] or not np.isfinite([row["Phi"], row["L"], row["Lopt"]]).all():
            continue
        point, arrival = _sphere_state(
            launch, direction, r_obs, row["Phi"], sin_at_obs, radial_sign)
        vel = np.dot(arrival, plane.normal)
        if abs(vel) > 1e-10:
            stretch = abs(np.dot(plane.center_m - point, plane.normal) / vel)
            choices.append((stretch, point, arrival, row))
    if not choices:
        return "table_refusal", "", empty, np.nan

    # Select the nearer predicted sphere crossing using only M4 outputs.
    _, point, arrival, row = min(choices, key=lambda choice: choice[0])
    crossing = _signed_continuation(point, arrival, plane, lam, dispersion, ground, top)
    if crossing is None:
        return "continuation_refusal", row["piece"], empty, np.nan
    signed_path = crossing[6]
    crossing[6] += row["L"]
    crossing[7] += row["L"] + (group / phase) * (row["Lopt"] - row["L"])
    if crossing[6] <= 0.0:
        return "continuation_refusal", row["piece"], empty, np.nan
    return "crossing", row["piece"], crossing, signed_path


def _zenith(position, propagation):
    """Zenith of the reversed ray relative to the local outward radial."""
    norm = np.linalg.norm(position, axis=1) * np.linalg.norm(propagation, axis=1)
    cosine = -np.einsum("ij,ij->i", position, propagation) / norm
    return np.rad2deg(np.arccos(cosine.clip(-1.0, 1.0)))


def _score(name, cases, data, status, prediction, continuation, plane):
    reference = data["reference"]
    ref_crosses = np.isfinite(reference[:, 6])
    crosses = status == "crossing"
    known = crosses | (status == "no_crossing")
    hit = crosses & (plane.aperture_radius(prediction[:, :3]) <= plane.radius_m)
    ref_hit = data["reference_hit"]
    errors = np.abs(prediction[:, 7] - reference[:, 7])
    impact = np.linalg.norm(prediction[:, :3] - reference[:, :3], axis=1)
    m5_impact = np.linalg.norm(data["prediction"][:, :3] - reference[:, :3], axis=1)
    m5_group = np.abs(data["prediction"][:, 7] - reference[:, 7])
    rows = []
    for case in ("all", *np.unique(cases)):
        keep = np.ones(status.size, dtype=bool) if case == "all" else cases == case
        both = keep & crosses & ref_crosses
        rows.append(dict(
            record=name, sample=case, photons=int(keep.sum()),
            reference_crossings=int(np.sum(keep & ref_crosses)),
            reference_hits=int(np.sum(keep & ref_hit)),
            paired_crossings=int(both.sum()),
            unserved=int(np.sum(keep & ~known)),
            unserved_reference_hits=int(np.sum(keep & ~known & ref_hit)),
            crossing_disagreements=int(np.sum(keep & known & (crosses != ref_crosses))),
            aperture_disagreements=int(np.sum(keep & known & (hit != ref_hit))),
            m4_false_hits=int(np.sum(keep & hit & ~ref_hit)),
            m4_false_misses=int(np.sum(keep & known & ~hit & ref_hit)),
            m4_group_over_3cm=int(np.sum(both & (errors > GROUP_TOL_M))),
            m4_max_impact_error_m=float(np.max(impact[both], initial=0.0)),
            m4_max_group_error_m=float(np.max(errors[both], initial=0.0)),
            m4_max_continuation_m=float(np.max(np.abs(continuation[both]), initial=0.0)),
            m5_aperture_disagreements=int(np.sum(keep & (data["m5_hit"] != ref_hit))),
            m5_group_over_3cm=int(np.sum(keep & ref_crosses & (m5_group > GROUP_TOL_M))),
            m5_max_impact_error_m=float(np.max(m5_impact[keep & ref_crosses], initial=0.0)),
        ))
    return rows, hit, impact, errors


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("records", type=Path, nargs="+")
    parser.add_argument("--workers", type=int, required=True)
    parser.add_argument("--nodes", type=int, default=500)
    parser.add_argument("--observation-level", type=float, default=2944.0)
    parser.add_argument("--limit", type=int)
    parser.add_argument("--output", type=Path, required=True, help="Directory for detailed NPZs")
    parser.add_argument("--summary", type=Path, required=True)
    args = parser.parse_args()
    if args.workers < 1 or args.nodes < 4 or (args.limit is not None and args.limit < 1):
        parser.error("Expected positive workers and sample limit, and at least four nodes")
    args.output.mkdir(parents=True, exist_ok=True)
    summaries = []
    with ProcessPoolExecutor(max_workers=args.workers, initializer=_init_worker) as pool:
        for record in args.records:
            with np.load(record) as source:
                data = {key: source[key] for key in source.files}
            n = len(data["case"])
            ids = (np.arange(n) if args.limit is None or args.limit >= n
                   else np.linspace(0, n - 1, args.limit, dtype=int))
            for key in ("case", "launch_m", "launch_direction", "wavelength_nm",
                        "prediction", "reference", "reference_hit", "m5_hit"):
                data[key] = data[key][ids]
            plane = TelescopePlane(data["plane_center_m"], data["plane_basis"],
                                   float(data["radius_m"]))
            ground, top = float(data["ground_asl_m"]), float(data["top_asl_m"])
            dispersion = bool(data["dispersion"])
            bound = _normal_change_bound(ground, max(
                dispersion_factors(lam, dispersion)[0] for lam in data["wavelength_nm"]))
            print(f"{record.name}: {len(ids)} rays, {args.nodes} nodes per piece", flush=True)
            jobs = ((x, u, lam, plane, args.observation_level, ground, top, dispersion,
                     args.nodes, bound) for x, u, lam in zip(data["launch_m"],
                         data["launch_direction"], data["wavelength_nm"]))
            status, piece, prediction, continuation = (
                np.asarray(values) for values in zip(*pool.map(_photon, jobs, chunksize=12)))
            ref = data["reference"]
            ref_crosses = np.isfinite(ref[:, 6])
            h = np.linalg.norm(data["launch_m"], axis=1) - EARTH_RADIUS_M
            emit_zenith = _zenith(data["launch_m"], data["launch_direction"])
            arrival_zenith = _zenith(ref[:, :3], ref[:, 3:6])
            arrival_range = (f"{arrival_zenith[ref_crosses].min():.4f}–"
                             f"{arrival_zenith[ref_crosses].max():.4f} deg"
                             if ref_crosses.any() else "unavailable")
            print(f"Height {h.min():.3f}–{h.max():.3f} m; reverse emission zenith "
                  f"{emit_zenith.min():.4f}–{emit_zenith.max():.4f} deg; "
                  f"plane arrival zenith {arrival_range}", flush=True)
            print(f"M4 outcomes {dict(Counter(status))}, pieces {dict(Counter(piece))}", flush=True)
            rows, m4_hit, impact, group_error = _score(
                record.stem, data["case"], data, status, prediction, continuation, plane)
            for row in rows:
                print(row, flush=True)
            summaries.extend(rows)
            np.savez_compressed(
                args.output / f"{record.stem}_M4.npz", input_record=str(record), record_row=ids,
                case=data["case"], status=status, table_piece=piece, prediction=prediction,
                continuation_m=continuation, m4_hit=m4_hit, observation_level_m=args.observation_level,
                emission_h_m=h, reverse_emission_zenith_deg=emit_zenith,
                arrival_zenith_deg=arrival_zenith, impact_error_m=impact, group_error_m=group_error)
    args.summary.parent.mkdir(parents=True, exist_ok=True)
    with args.summary.open("w", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=list(summaries[0]))
        writer.writeheader()
        writer.writerows(summaries)


if __name__ == "__main__":
    main()

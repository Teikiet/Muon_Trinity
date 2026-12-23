#!/usr/bin/env python3
"""Regenerate the detector-plane ray sample in small, row-ID keyed tasks.

Each task rebuilds the backward DOP853 trace of a subset of the original
1,818 detector-plane views, extracts the same emission crossings and stores the
launch state plus the converged backward reference (target position, arrival
direction, path, group optical path, optical depth, aperture outcome, recorded
branch) for every row.  Row IDs are indices into the original
Telescope_hybrid_scan.npz arrays.
"""
import argparse
from concurrent.futures import ProcessPoolExecutor
import multiprocessing
from pathlib import Path
import sys
import time

import numpy as np
from scipy.optimize import brentq

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from scripts import m5e_plane_replay as cartesian
from scripts import telescope_hybrid_scan as scan
from tbr.atmosphere import Extinction
from tbr.geometry import TelescopePlane
from tbr.paths import ABS_FILE


def _init(ext, heights, archive, theta_deg):
    global EXT, HEIGHTS, ARCHIVE, THETA_DEG
    EXT, HEIGHTS, ARCHIVE, THETA_DEG = ext, heights, archive, theta_deg
    cartesian._init_worker()


def _view(key):
    """Regenerate one (theta_index, wavelength_nm, offset_m) view."""
    theta_index, wavelength, offset = key
    rows = ARCHIVE[key]
    plane = TelescopePlane.from_corsika(scan.OBS, scan.RADIUS,
                                        float(THETA_DEG[theta_index]), 270.0)
    target = plane.center_m + offset * plane.basis[1]
    reverse = -plane.normal
    profile = scan._profile(EXT, wavelength)
    trace = cartesian._cartesian_trace(target, reverse, wavelength, True, 0.0,
                                       scan.TOP, dense_output=True)
    hits, _ = scan._radial_paths(trace, target, HEIGHTS, profile)
    if not hits:
        if len(rows["row_id"]):
            raise RuntimeError(f"historical view {key} had crossings")
        return None
    h, lengths, tau = np.asarray(hits).T
    states = trace.sol(lengths).T
    if not np.array_equal(np.searchsorted(HEIGHTS, h), rows["height_index"]):
        raise RuntimeError(f"historical row mismatch at view {key}")
    launch = target + states[:, :3]
    direction = -states[:, 3:6]
    direction /= np.linalg.norm(direction, axis=1)[:, None]

    # Recorded branch from the backward construction: the backward ray has a
    # perigee only for views at/above 90 deg; a crossing before the perigee is
    # the forward rising-from-below family, one after it is the returning family.
    end = trace.t[-1]

    def radial_speed(s):
        y = trace.sol(s)
        return float(np.dot(target + y[:3], y[3:6]))

    has_turn = radial_speed(0.0) < 0.0 < radial_speed(end)
    turn_s = brentq(radial_speed, 0.0, end, xtol=1e-7) if has_turn else None
    branch = []
    for height, s in zip(h, lengths):
        post_turn = has_turn and s > turn_s
        if height >= scan.OBS:
            branch.append("returning" if post_turn else "direct")
        else:
            branch.append("below-returning" if post_turn else "down")
    r_hat_target = target / np.linalg.norm(target)
    sight = np.degrees(np.arccos(np.clip(-float(np.dot(plane.normal, r_hat_target)),
                                         -1.0, 1.0)))
    radius = float(plane.aperture_radius(target))
    n = len(h)
    return dict(
        row_id=rows["row_id"],
        launch=launch,
        direction=direction,
        height_m=h,
        view_theta_deg=np.full(n, float(THETA_DEG[theta_index])),
        wavelength_nm=np.full(n, float(wavelength)),
        offset_m=np.full(n, float(offset)),
        plane_center=np.broadcast_to(plane.center_m, (n, 3)).copy(),
        plane_normal=np.broadcast_to(plane.normal, (n, 3)).copy(),
        plane_x=np.broadcast_to(plane.basis[0], (n, 3)).copy(),
        plane_y=np.broadcast_to(plane.basis[1], (n, 3)).copy(),
        radius_m=np.full(n, float(scan.RADIUS)),
        target=np.broadcast_to(target, (n, 3)).copy(),
        reference_direction=np.broadcast_to(plane.normal, (n, 3)).copy(),
        reference_length_m=lengths,
        reference_optical_m=states[:, 7],
        reference_tau=tau,
        reference_sight_zenith_deg=np.full(n, float(sight)),
        reference_aperture_radius_m=np.full(n, radius),
        reference_hit=np.full(n, radius <= scan.RADIUS),
        branch=np.asarray(branch),
        theta_index=np.full(n, int(theta_index)),
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--archive", type=Path, required=True)
    parser.add_argument("--output-dir", type=Path, required=True)
    parser.add_argument("--task-index", type=int, default=0)
    parser.add_argument("--task-count", type=int, default=1)
    parser.add_argument("--workers", type=int, default=1)
    parser.add_argument("--limit-views", type=int)
    args = parser.parse_args()
    if not 0 <= args.task_index < args.task_count:
        parser.error("task-index must be in [0, task-count)")
    args.output_dir.mkdir(parents=True, exist_ok=True)

    with np.load(args.archive) as archive:
        d = {k: archive[k] for k in archive.files}
    heights = np.asarray(d["height_m"], float)
    theta_deg = np.asarray(d["theta_deg"], float)

    # Group archive rows by view in first-occurrence order.
    groups = {}
    for i, key in enumerate(zip(d["theta_index"].tolist(), d["wavelength_nm"].tolist(),
                                d["offset_m"].tolist())):
        groups.setdefault(key, []).append(i)
    views = list(groups)
    archive = {key: dict(row_id=np.asarray(idx, int),
                         height_index=np.asarray(d["height_index"][idx], int))
               for key, idx in groups.items()}
    selected = views[args.task_index::args.task_count]
    if args.limit_views is not None:
        selected = selected[:args.limit_views]
    ext = Extinction.from_file(ABS_FILE)
    print(f"task {args.task_index}/{args.task_count}: {len(selected)} of {len(views)} views",
          flush=True)
    start = time.time()
    parts = []
    if args.workers > 1:
        ctx = multiprocessing.get_context("spawn")
        with ProcessPoolExecutor(max_workers=args.workers, mp_context=ctx,
                                 initializer=_init,
                                 initargs=(ext, heights, archive, theta_deg)) as pool:
            for i, part in enumerate(pool.map(_view, selected, chunksize=1), 1):
                if part is not None:
                    parts.append(part)
                if i % 10 == 0 or i == len(selected):
                    print(f"  {i}/{len(selected)} views, {time.time()-start:.1f} s", flush=True)
    else:
        _init(ext, heights, archive, theta_deg)
        for i, key in enumerate(selected, 1):
            part = _view(key)
            if part is not None:
                parts.append(part)
            if i % 10 == 0 or i == len(selected):
                print(f"  {i}/{len(selected)} views, {time.time()-start:.1f} s", flush=True)
    if not parts:
        print("no rays in task", flush=True)
        return
    names = list(parts[0])
    merged = {k: np.concatenate([p[k] for p in parts]) for k in names}
    order = np.argsort(merged["row_id"], kind="stable")
    for k in names:
        merged[k] = merged[k][order]
    out = args.output_dir / f"rays_task_{args.task_index:03d}.npz"
    np.savez_compressed(out, **merged)
    print(f"wrote {out} with {len(merged['row_id'])} rays", flush=True)


if __name__ == "__main__":
    main()

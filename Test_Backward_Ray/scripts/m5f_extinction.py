"""Compare M5f group optical path and extinction with independent references."""

from __future__ import annotations

import argparse
import csv
from pathlib import Path
import sys

import numpy as np
from numba import njit, prange

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from tbr import forward_inversion as fi
from tbr.atmosphere import EARTH_RADIUS_M, Extinction
from tbr.backward_table_numba import _integrate, _q, _turning_radius
from tbr.exact_tracer import ExactTracer, observer_position
from tbr.model import make_model
from tbr.paths import ABS_FILE

R = EARTH_RADIUS_M
GROUND_M = fi.H_GROUND_KM * 1000.0
WAVELENGTH_NM = 400.0
TAU_TOL = 0.01
GROUP_TOL_M = 0.03
BATCH_SIZE = 768


@njit(parallel=True)
def reference_legs(ho_m, hp_m, theta_deg, alt, ln_n, coeff, top_m, N0, fp, fg,
                   wavelengths, heights, alpha, slab_r, gx, gw):
    """Independent sqrt(r-r_turn) rule, also split at spline knots."""
    # Per row: impact, turn altitude, and (s, L_group, tau) on each leg.
    result = np.zeros((ho_m.size, 8))
    for i in prange(ho_m.size):
        r_obs, r_src = R + ho_m[i], R + hp_m[i]
        p = _q(r_obs, alt, ln_n, coeff, top_m, N0, fp) * np.sin(np.deg2rad(theta_deg[i]))
        r_turn = _turning_radius(p, R, R + top_m, alt, ln_n, coeff, top_m, N0, fp)
        result[i, 0], result[i, 1] = p, r_turn - R
        v_obs = np.sqrt(max(0.0, r_obs - r_turn))
        v_src = np.sqrt(max(0.0, r_src - r_turn))
        turned = theta_deg[i] > 90.0 and r_src > r_obs
        if turned and r_turn < R + GROUND_M:
            result[i, 2:] = np.nan
            continue
        v_a = 0.0 if turned else min(v_obs, v_src)
        out = np.empty(4)
        _integrate(r_turn, p, v_a, max(v_obs, v_src), R, R + top_m, alt, ln_n, coeff,
                   top_m, N0, fp, WAVELENGTH_NM, wavelengths, heights, alpha,
                   alpha.shape[1], slab_r, gx, gw, out)
        result[i, 2] = out[1]
        result[i, 3] = out[1] + (fg / fp) * (out[2] - out[1])
        result[i, 4] = out[3]
        if turned:
            _integrate(r_turn, p, 0.0, v_obs, R, R + top_m, alt, ln_n, coeff,
                       top_m, N0, fp, WAVELENGTH_NM, wavelengths, heights, alpha,
                       alpha.shape[1], slab_r, gx, gw, out)
            result[i, 5] = out[1]
            result[i, 6] = out[1] + (fg / fp) * (out[2] - out[1])
            result[i, 7] = out[3]
    return result


def exact_checks(model, ho, hp, theta, branch, reference, tau_err, group_err):
    """Cross-check the radial reference with Cartesian RK on each ray class."""
    tracer = ExactTracer(model, atol_tau=1e-8)
    checks = []
    rng = np.random.default_rng(517)
    for code in (1, 2, 3):
        ids = np.flatnonzero(branch == code)
        if not ids.size:
            continue
        worst = [ids[np.argmax(tau_err[ids])], ids[np.argmax(group_err[ids])]]
        picks = np.unique(np.r_[worst, rng.choice(ids, min(12, ids.size), replace=False)])
        for i in picks:
            zenith = np.deg2rad(theta[i])
            ray = tracer.trace(observer_position(ho[i] * 1000.0),
                               [np.cos(zenith), np.sin(zenith), 0.0],
                               h_targets=(hp[i] * 1000.0,), tol_radius_m=1e-6,
                               ground_asl_m=0.0)
            if not ray.crossings:
                raise RuntimeError(f"ExactTracer missed reference row {i}: {ray.status}")
            s, group, tau = reference[i]
            checks.append((i, abs(ray.s - s), abs(ray.L_opt - group),
                           abs(ray.tau - tau) / tau))
    return np.asarray(checks)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--record", type=Path, default=ROOT / "random_photons_numba_with_returns.npz")
    parser.add_argument("--output", type=Path, required=True, help="Per-photon NPZ path")
    parser.add_argument("--summary", type=Path, default=ROOT / "results" / "M5f_extinction.csv")
    parser.add_argument("--sample", type=int, help="Smoke test with this many photons per branch")
    args = parser.parse_args()
    if args.sample is not None and args.sample <= 0:
        parser.error("--sample must be positive")
    with np.load(args.record) as record:
        ho, hp, theta = (record[key] for key in ("obs_h_km", "end_h_km", "zenith_deg"))
        reached = record["reached"]
        x_meridian = record["end_x_meridian_km"]
        s_record = 1000.0 * record["path_length_km"]
        phase_record = 1000.0 * record["path_length_optical_km"]
        if (not reached.all() or bool(record["use_extinction"])
                or float(record["wavelength_nm"]) != WAVELENGTH_NM):
            raise ValueError("Expected a complete 400 nm extinction-off geometry record.")
    in_m5b_plane = (hp >= 1.6) & (hp <= 119.9) & (x_meridian >= 1.0) & (x_meridian <= 2000.0)
    expected = np.where(hp < ho, 3, np.where(theta > 90.0, 2, 1))
    if args.sample:
        rng = np.random.default_rng(517)
        rows = np.sort(np.concatenate([
            rng.choice(ids, min(args.sample, ids.size), replace=False)
            for code in (1, 2, 3) if (ids := np.flatnonzero(expected == code)).size
        ]))
    else:
        rows = np.arange(ho.size)
    ho, hp, theta, expected, in_m5b_plane, s_record, phase_record = (
        values[rows] for values in (ho, hp, theta, expected, in_m5b_plane, s_record, phase_record)
    )

    ext = Extinction.from_file(ABS_FILE)
    model = make_model("primary", ext, WAVELENGTH_NM, dispersion=True)
    assert model.f_phase == 1.0 and model.f_group != model.f_phase
    # The reference kernel clamps at the final slab, so append a transparent
    # slab to match the tracer's above-table policy.
    heights = np.r_[ext.heights_m, model.top]
    alpha = np.pad(ext.alpha_slab, ((0, 0), (0, 1)))
    alt, ln_n, coeff = (np.asarray(values) for values in (model.alt_km, model.lnN, model.c))
    edges = R + np.union1d(heights, alt * 1000.0)
    gx, gw = np.polynomial.legendre.leggauss(64)
    reference_args = (ho * 1000.0, hp * 1000.0, theta, alt, ln_n, coeff,
                      model.top, model.N0, model.f_phase, model.f_group,
                      ext.wavelengths_nm, heights, alpha, edges)
    print(f"Integrating reference for {rows.size} rays at {WAVELENGTH_NM:g} nm", flush=True)
    legs = reference_legs(*reference_args, gx, gw)
    reference = legs[:, 2:5] + legs[:, 5:8]

    state = np.empty((rows.size, 3))
    branch = np.empty(rows.size, dtype=np.int8)
    ok = np.empty(rows.size, dtype=bool)
    print("Evaluating 256-node M5f lookup", flush=True)
    for i in range(0, rows.size, BATCH_SIZE):
        chunk = slice(i, i + BATCH_SIZE)
        _, _, s, group, ok[chunk], branch[chunk], tau = fi.forward_state_extinction(
            ho[chunk], hp[chunk], theta[chunk], ext, wavelength_nm=WAVELENGTH_NM)
        state[chunk] = np.column_stack((s, group, tau))

    bad = (~ok | (branch != expected) | ~np.isfinite(state).all(axis=1)
           | ~np.isfinite(reference).all(axis=1) | (reference[:, 2] <= 0.0))
    with np.errstate(invalid="ignore", divide="ignore"):
        tau_err = np.where(bad, np.inf, np.abs(state[:, 2] / reference[:, 2] - 1.0))
    group_err = np.where(bad, np.inf, np.abs(state[:, 1] - reference[:, 1]))
    summary = []
    for name, keep in (
        ("all", np.ones(rows.size, dtype=bool)), ("M5b_plane", in_m5b_plane),
        ("direct", expected == 1), ("returning", expected == 2), ("downward", expected == 3),
    ):
        if not keep.any():
            continue
        selected = np.flatnonzero(keep)
        worst_tau = selected[np.argmax(tau_err[keep])]
        worst_group = selected[np.argmax(group_err[keep])]
        summary.append(dict(
            sample=name, photons=int(keep.sum()), invalid=int(np.sum(bad & keep)),
            tau_fail=int(np.sum(keep & (tau_err > TAU_TOL))),
            tau_max_relative=tau_err[worst_tau], tau_worst_record_row=rows[worst_tau],
            group_fail=int(np.sum(keep & (group_err > GROUP_TOL_M))),
            group_max_m=group_err[worst_group], group_worst_record_row=rows[worst_group],
        ))
        print(summary[-1], flush=True)

    returned = np.flatnonzero((expected == 2) & ~bad)
    sum_residual = np.full((rows.size, 3), np.nan)
    for i in range(0, returned.size, BATCH_SIZE):
        ids = returned[i:i + BATCH_SIZE]
        h_turn = legs[ids, 1] / 1000.0
        tangent = np.full(ids.size, 90.0)
        pieces = []
        for h_end in (ho[ids], hp[ids]):
            _, _, s, group, reach, _, tau = fi.forward_state_extinction(
                h_turn, h_end, tangent, ext, wavelength_nm=WAVELENGTH_NM)
            if not reach.all():
                raise RuntimeError("A reference perigee leg was refused")
            pieces.append(np.column_stack((s, group, tau)))
        sum_residual[ids] = state[ids] - (pieces[0] + pieces[1])
    split_failed = False
    if returned.size:
        split_error = np.abs(sum_residual[returned])
        split_tau_relative = split_error[:, 2] / reference[returned, 2]
        split_failed = bool(np.any((split_error[:, 1] > GROUP_TOL_M)
                                   | (split_tau_relative > TAU_TOL)))
        print(f"Independent perigee split, {returned.size} rays; "
              f"max |s, group, tau| residual = {split_error.max(axis=0)}, "
              f"max relative tau residual = {split_tau_relative.max():.9g}")
    print(f"Max group minus phase path (m): {np.max(np.abs(reference[:, 1] - phase_record)):.9g}")
    print(f"Max reference geometry difference vs M5b record (m): "
          f"{np.max(np.abs(reference[:, 0] - s_record)):.9g}")

    checks = exact_checks(model, ho, hp, theta, np.where(bad, 0, branch),
                          reference, tau_err, group_err)
    print(f"Cartesian RK cross-check ({len(checks)} rays), max |s, group, relative tau| "
          f"= {checks[:, 1:].max(axis=0)}")
    checks[:, 0] = rows[checks[:, 0].astype(int)]
    args.output.parent.mkdir(parents=True, exist_ok=True)
    np.savez_compressed(args.output, record_row=rows, obs_h_km=ho, emission_h_km=hp,
                        theta_deg=theta, in_m5b_plane=in_m5b_plane, branch=branch, ok=ok,
                        prediction=state, reference=reference, reference_legs=legs,
                        tau_relative_error=tau_err, group_error_m=group_err,
                        perigee_sum_residual=sum_residual, cartesian_checks=checks,
                        use_extinction=True, optical_index="group", wavelength_nm=WAVELENGTH_NM)
    args.summary.parent.mkdir(parents=True, exist_ok=True)
    with args.summary.open("w", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=list(summary[0]))
        writer.writeheader()
        writer.writerows(summary)
    if bad.any() or (tau_err > TAU_TOL).any() or (group_err > GROUP_TOL_M).any() or split_failed:
        raise SystemExit("M5f lookup failed at least one per-photon gate")


if __name__ == "__main__":
    main()

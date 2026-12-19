"""First forward crossing of a transverse telescope plane by a spherical ray."""

from dataclasses import dataclass

import numpy as np

from . import forward_inversion as fi
from .atmosphere import dispersion_factors


@dataclass
class PlaneCrossing:
    position_m: np.ndarray
    direction: np.ndarray
    s_m: np.ndarray
    group_path_m: np.ndarray
    status: np.ndarray
    tau: np.ndarray | None = None

    @property
    def crossed(self):
        return self.status == "hit"


def _normal_change_bound(ground_m, f_phase):
    """Bound the change in a ray direction before it leaves the atmosphere.

    On each spline interval, bound S and |S'| by the triangle inequality.
    Then |du_hat/ds| <= |dn/dr| and u' >= 1 - r_max |dn/dr|. On each
    monotone leg ds/dr <= sqrt(u_max / (u - p)); integrate that bound
    using the minimum u' and at most two full altitude traversals.
    """
    width = np.diff(fi._ALT_KM)
    c0, c1 = np.abs(fi._SPLC[:-1]), np.abs(fi._SPLC[1:])
    log_max = np.maximum(fi._LNN[:-1], fi._LNN[1:]) + width**2 * np.maximum(c0, c1) / 3
    slope_max = (np.abs(np.diff(fi._LNN)) / width + 2 * width * (c0 + c1) / 3) / 1000
    n_max = 1 + f_phase * np.exp(log_max).max()
    grad = f_phase * np.max(np.exp(log_max) * slope_max)
    top_m = 1000 * fi._H_TOP_KM
    r_max = fi.R_E + top_m
    upr_min = 1 - r_max * grad
    if upr_min <= 0:
        raise ValueError("The phase profile does not certify monotone n(r) r")
    path_max = 4 * np.sqrt(n_max * r_max * (top_m - ground_m) / upr_min)
    return grad * path_max


def forward_to_plane(emission_m, direction, plane_center_m, plane_normal, *,
                     ground_asl_m=0.0, top_asl_m=None, wavelength_nm=400.0, dispersion=False,
                     extinction=None):
    """Trace arrays of emission states to their own planes using the M5 leg.

    Inputs are Earth-centered Cartesian vectors of shape (n, 3). The plane
    center and normal may be broadcast across the batch. Each ray stops at
    the plane, the ground, or the top of the primary atmosphere. A direction
    too close to parallel for the crossing to be certified is reported as
    "ambiguous". Callers can trace these rays with a general plane integrator.
    """
    x = np.asarray(emission_m, dtype=float)
    d = np.asarray(direction, dtype=float)
    center = np.broadcast_to(plane_center_m, x.shape)
    normal = np.broadcast_to(plane_normal, x.shape)
    if x.ndim != 2 or x.shape[1] != 3 or d.shape != x.shape:
        raise ValueError("Expected emission and direction arrays of shape (n, 3)")
    if not all(np.isfinite(v).all() for v in (x, d, center, normal)):
        raise ValueError("Plane and launch vectors must be finite")
    d_norm = np.linalg.norm(d, axis=1)
    normal_norm = np.linalg.norm(normal, axis=1)
    if np.any(d_norm == 0) or np.any(normal_norm == 0):
        raise ValueError("Ray direction and plane normal must be nonzero")
    model_top_m = 1000 * fi._H_TOP_KM
    top_m = model_top_m if top_asl_m is None else top_asl_m
    if not 0 <= ground_asl_m < top_m <= model_top_m:
        raise ValueError("Expected a tracing domain within the atmosphere model")
    d = d / d_norm[:, None]
    normal = normal / normal_norm[:, None]
    r0 = np.linalg.norm(x, axis=1)
    h0 = (r0 - fi.R_E) / 1000.0
    ground_km = ground_asl_m / 1000.0
    top_km = top_m / 1000.0
    if np.any((h0 < ground_km) | (h0 >= top_km)):
        raise ValueError("Emission must lie inside the modeled atmosphere")

    if extinction is not None and np.ndim(wavelength_nm) != 0:
        raise ValueError("Extinction-enabled batches require one wavelength")
    profile = None if extinction is None else fi._extinction_profile(extinction, wavelength_nm)
    wavelengths = np.broadcast_to(wavelength_nm, h0.shape)
    fp, fg = np.asarray([dispersion_factors(lam, dispersion) for lam in wavelengths],
                        dtype=float).reshape(-1, 2).T
    u0, _ = fi._u_and_uprime(h0, fp)
    N0, _ = fi._N_and_dNdh(h0)
    radial = x / r0[:, None]
    mu0 = np.einsum("ij,ij->i", d, radial).clip(-1.0, 1.0)
    transverse = d - mu0[:, None] * radial
    sin0 = np.linalg.norm(transverse, axis=1).clip(0.0, 1.0)
    tangent = transverse / np.where(sin0 > 0, sin0, 1.0)[:, None]
    impact = u0 * sin0
    margin0 = u0 * mu0**2 / (1 + sin0)
    down = mu0 < 0
    N_ground, _ = fi._N_and_dNdh(ground_km)
    drop = fi._u_rise(ground_km, (h0 - ground_km) * 1000, N_ground, fp)
    turns = down & (margin0 < drop)

    floor = np.full(h0.shape, ground_km)
    ids_turn = np.flatnonzero(turns)
    if ids_turn.size:
        lo = floor[ids_turn].copy()
        hi = h0[ids_turn].copy()
        h_launch = hi.copy()
        for _ in range(44):
            mid = 0.5 * (lo + hi)
            N_mid, _ = fi._N_and_dNdh(mid)
            above_turn = (fi._u_rise(mid, (h_launch - mid) * 1000, N_mid, fp[ids_turn])
                          < margin0[ids_turn])
            hi = np.where(above_turn, mid, hi)
            lo = np.where(above_turn, lo, mid)
        floor[ids_turn] = 0.5 * (lo + hi)

    quad = fi._group_quadrature()
    N_floor, _ = fi._N_and_dNdh(floor)
    into_turn = np.zeros((3, x.shape[0]))
    into_turn_tau = np.zeros(x.shape[0])
    if ids_turn.size:
        h = floor[ids_turn]
        _, upr = fi._u_and_uprime(h, fp[ids_turn])
        N, _ = fi._N_and_dNdh(h)
        into_turn[:, ids_turn] = fi._leg_quadrature(
            h, (h0[ids_turn] - h) * 1000, impact[ids_turn], np.zeros(ids_turn.size),
            upr, N, True, quad=quad, f_phase=fp[ids_turn], f_group=fg[ids_turn])
        if profile is not None:
            into_turn_tau[ids_turn] = fi._leg_optical_depth(
                h, (h0[ids_turn] - h) * 1000, impact[ids_turn], np.zeros(ids_turn.size),
                N, fp[ids_turn], profile)

    def state(w, ids, lengths=False):
        phase, group_factor = fp[ids], fg[ids]
        h = floor[ids] + w**2 / 1000.0
        around = turns[ids] & (w >= 0)
        inward = down[ids] & ~around
        low = np.where(around, floor[ids], np.minimum(h, h0[ids]))
        high = np.where(around, h, np.maximum(h, h0[ids]))
        rise = (high - low) * 1000
        _, upr = fi._u_and_uprime(low, phase)
        N, _ = fi._N_and_dNdh(low)
        margin = np.where(around, 0.0, margin0[ids] -
                          np.where(inward, fi._u_rise(low, rise, N, phase), 0.0))
        before_turn = inward & turns[ids]
        if np.any(before_turn):
            j = ids[before_turn]
            # Anchor at perigee on either side of the turn. Near w=0 the
            # remaining margin cannot be recovered by subtracting two long
            # changes in n*r from the emission.
            margin[before_turn] = fi._u_rise(
                floor[j], w[before_turn]**2, N_floor[j], phase[before_turn])
        integrated = fi._leg_quadrature(low, rise, impact[ids], margin, upr, N, lengths,
                                        quad=quad, f_phase=phase, f_group=group_factor)
        phi = (integrated[0] if lengths else integrated) + into_turn[0, ids] * around
        sin_phi, cos_phi = np.sin(phi), np.cos(phi)
        r = fi.R_E + 1000 * h
        rad_offset = 1000 * (h - h0[ids]) - 2 * r * np.sin(0.5 * phi)**2
        offset = rad_offset[:, None] * radial[ids] + (r * sin_phi)[:, None] * tangent[ids]
        if not lengths:
            return offset

        s = integrated[1] + into_turn[1, ids] * around
        group = integrated[2] + into_turn[2, ids] * around
        delta = np.where(inward, margin, margin + fi._u_rise(low, rise, N, phase)).clip(0)
        u = impact[ids] + delta
        cos_psi = np.sqrt(delta * (2 * impact[ids] + delta)) / u
        cos_psi = np.where(inward, -cos_psi, cos_psi)
        sin_psi = impact[ids] / u
        towards_r = cos_psi * cos_phi - sin_psi * sin_phi
        towards_t = cos_psi * sin_phi + sin_psi * cos_phi
        ray_direction = towards_r[:, None] * radial[ids] + towards_t[:, None] * tangent[ids]
        depth = None
        if profile is not None:
            depth = fi._leg_optical_depth(low, rise, impact[ids], margin, N, phase, profile)
            depth += into_turn_tau[ids] * around
        return offset, ray_direction, s, group, depth

    start = np.sqrt(np.maximum((h0 - floor) * 1000, 0.0))
    start = np.where(down, -start, start)
    stop = np.where(down & ~turns, 0.0, np.sqrt((top_km - floor) * 1000))
    signed_start = np.einsum("ij,ij->i", x - center, normal)
    normal_velocity = np.einsum("ij,ij->i", d, normal)
    transverse_ray = np.abs(normal_velocity) > _normal_change_bound(
        ground_asl_m, fp.max(initial=1.0))
    status = np.where(transverse_ray, "miss", "ambiguous")
    position = np.full_like(x, np.nan)
    direction_out = np.full_like(d, np.nan)
    length = np.full(h0.shape, np.nan)
    group_path = np.full(h0.shape, np.nan)
    tau = None if profile is None else np.full(h0.shape, np.nan)

    at_plane = transverse_ray & (signed_start == 0)
    status[at_plane] = "hit"
    position[at_plane], direction_out[at_plane] = x[at_plane], d[at_plane]
    length[at_plane] = group_path[at_plane] = 0.0
    if tau is not None:
        tau[at_plane] = 0.0

    toward = transverse_ray & (signed_start * normal_velocity < 0)
    ids = np.flatnonzero(toward)
    if ids.size:
        def signed_distance(w, indices):
            return signed_start[indices] + np.einsum(
                "ij,ij->i", state(w, indices), normal[indices])

        sign = np.sign(signed_start[ids])
        bracketed = sign * signed_distance(stop[ids], ids) <= 0
        ids, sign = ids[bracketed], sign[bracketed]
        if ids.size:
            left, right = start[ids].copy(), stop[ids].copy()
            for _ in range(38):
                mid = 0.5 * (left + right)
                before = sign * signed_distance(mid, ids) > 0
                left = np.where(before, mid, left)
                right = np.where(before, right, mid)
            offset, direction_out[ids], length[ids], group_path[ids], depth = state(
                0.5 * (left + right), ids, lengths=True)
            position[ids] = x[ids] + offset
            status[ids] = "hit"
            if tau is not None:
                tau[ids] = depth

    return PlaneCrossing(position, direction_out, length, group_path, status, tau)

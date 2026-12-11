"""Frame conventions, transcribed from the C++ so the two are interchangeable.

Source anchors: `applications/muon_cherenkov_3d.cpp` (commit recorded in
../README.md).

  * A POSITION at zenith angle theta and azimuth phi is
        P = r * (sin t cos p, sin t sin p, cos t)                     :1887-1890
    with `cos` POSITIVE: the observer sits above the Earth's centre.
  * The TELEPHONE/observation BASIS is                          :1891-1896
        Z = (sin T cos A, sin T sin A, -cos T)      (pointing direction, down)
        X = (-sin A,        cos A,        0)        (in the local horizontal)
        Y = Z x X
    Note the sign: Z is the *negated* radial direction, because it points from
    the telescope along the line of sight.  Mixing the two up rotates every
    landing point by 180 deg in the meridian plane, so it is asserted in tests.

All angles in radians here; the CLI uses degrees.
"""

from __future__ import annotations

import numpy as np

EARTH_RADIUS_M = 6_371_000.0  # corsika::constants::EarthRadius::Mean
assert EARTH_RADIUS_M == 6371000.0

__all__ = [
    "EARTH_RADIUS_M",
    "absolute_z",
    "height_asl",
    "unit_radial",
    "telescope_basis",
    "position_from_zenith",
    "direction_from_zenith",
    "meridian_unit_vectors",
    "central_azimuth",
    "ground_frame",
]


def absolute_z(height_asl_m):
    """Absolute (Earth-centred) z [m] of a height above sea level [m]."""
    return np.asarray(height_asl_m, dtype=float) + EARTH_RADIUS_M


def height_asl(absolute_z_m):
    """Inverse of absolute_z."""
    return np.asarray(absolute_z_m, dtype=float) - EARTH_RADIUS_M


def unit_radial(zenith_rad, azimuth_rad):
    """Outward radial unit vector at a sky position (cos is POSITIVE)."""
    t, p = float(zenith_rad), float(azimuth_rad)
    return np.array([np.sin(t) * np.cos(p), np.sin(t) * np.sin(p), np.cos(t)])


def telescope_basis(tel_zenith_rad, tel_azimuth_rad):
    """(X, Y, Z) of the observation plane, exactly as the C++ builds it.

    Z is the pointing direction and the plane normal; X lies in the local
    horizontal plane; Y = Z x X completes a right-handed set.
    """
    t, a = float(tel_zenith_rad), float(tel_azimuth_rad)
    z = np.array([np.sin(t) * np.cos(a), np.sin(t) * np.sin(a), -np.cos(t)])
    x = np.array([-np.sin(a), np.cos(a), 0.0])
    y = np.cross(z, x)
    return x, y, z


def position_from_zenith(radius_m, zenith_rad, azimuth_rad):
    """Cartesian position at radius `radius_m` in that sky direction."""
    return float(radius_m) * unit_radial(zenith_rad, azimuth_rad)


def direction_from_zenith(zenith_rad, azimuth_rad):
    """Unit propagation direction for a ray arriving from that sky direction.

    The Cherenkov wording is 'the photon arrives from theta,phi', so the
    *direction of propagation at the observer* is the INWARD radial vector.
    """
    return -unit_radial(zenith_rad, azimuth_rad)


def meridian_unit_vectors(position):
    """(r_hat, theta_hat, phi_hat) at a Cartesian point.

    theta_hat points towards increasing zenith angle (i.e. 'downstream' in the
    meridian plane, towards the equator of this local frame).
    """
    p = np.asarray(position, dtype=float)
    r = np.linalg.norm(p)
    if r <= 0.0:
        raise ValueError("position must be non-zero")
    r_hat = p / r
    e_phi = np.array([-r_hat[1], r_hat[0], 0.0])
    n = np.linalg.norm(e_phi)
    if n < 1e-15:  # at a pole the azimuth is degenerate; pick x
        e_phi = np.array([1.0, 0.0, 0.0])
        n = 1.0
    e_phi /= n
    e_theta = np.cross(e_phi, r_hat)
    return r_hat, e_theta, e_phi


def central_azimuth(p_from, p_to):
    """Signed angle at the Earth's centre from p_from to p_to, about +z [rad].

    This is the 'phi' the backward table accumulates; it is antisymmetric and
    independent of the choice of a local frame.
    """
    a = np.asarray(p_from, dtype=float)
    b = np.asarray(p_to, dtype=float)
    na, nb = np.linalg.norm(a), np.linalg.norm(b)
    if na <= 0.0 or nb <= 0.0:
        raise ValueError("positions must be non-zero")
    ax, ay = a[0], a[1]
    bx, by = b[0], b[1]
    cross = ax * by - ay * bx
    dot = ax * bx + ay * by
    return float(np.arctan2(cross, dot))


def ground_frame(observer_zenith_rad, observer_azimuth_rad):
    """Local orthonormal frame at the observer, as (r_hat, e_theta, e_phi)."""
    pos = position_from_zenith(EARTH_RADIUS_M, observer_zenith_rad, observer_azimuth_rad)
    return meridian_unit_vectors(pos)

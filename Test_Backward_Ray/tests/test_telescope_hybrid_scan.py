"""Check optical depth and the sampled hybrid routing criteria."""

import numpy as np
import pytest

from scripts import m5e_plane_replay as cartesian
from scripts.telescope_hybrid_scan import _profile, _radial_paths, grid
from scripts.telescope_hybrid_maps import aggregate
from tbr.geometry import EARTH_RADIUS_M, TelescopePlane
from tbr.plane_inversion import forward_to_plane


def test_vertical_extinction_to_plane_matches_slab_column(extinction):
    launch = np.array([0.0, 0.0, EARTH_RADIUS_M + 6000])
    center = np.array([0.0, 0.0, EARTH_RADIUS_M + 2944])
    direction = np.array([0.0, 0.0, -1.0])
    cartesian._init_worker()
    path = cartesian._cartesian_trace(launch, direction, 550., True, 0., 120000.,
                                      center=center, normal=direction, dense_output=True)
    _, tau = _radial_paths(path, launch, np.array([]), _profile(extinction, 550.))
    prediction = forward_to_plane(launch[None], direction[None], center, direction,
                                  wavelength_nm=550., dispersion=True, extinction=extinction)
    assert prediction.crossed[0]
    # Integrate the independent column between the plane and emission levels.
    edges = np.r_[2944., extinction.heights_m[(extinction.heights_m > 2944)
                                               & (extinction.heights_m < 6000)], 6000.]
    expected = sum((b - a) * extinction.alpha(550., 0.5 * (a + b))
                   for a, b in zip(edges[:-1], edges[1:]))
    assert tau == pytest.approx(expected, abs=1e-10)
    assert prediction.tau[0] == pytest.approx(expected, abs=1e-10)


def test_grid_includes_endpoints_and_dense_horizon():
    angles, heights = grid(False)
    assert angles[0] == 0 and angles[-1] == 100
    assert np.all(np.diff(angles[(angles >= 85) & (angles <= 96)]) <= 0.10000000001)
    assert heights[0] == 25 and heights[-1] == 119900


def test_exact_horizon_fallback_handles_long_ray_at_lower_rim(extinction):
    plane = TelescopePlane.from_corsika(2944, 15, 90, 270)
    target = plane.center_m - 15.01 * plane.basis[1]
    cartesian._init_worker()
    backward = cartesian._cartesian_trace(target, -plane.normal, 550., True, 0., 120000.,
                                         dense_output=True)
    hits, _ = _radial_paths(backward, target, np.array([119900.]), _profile(extinction, 550.))
    [(height, distance, depth)] = hits
    state = backward.sol(distance)
    result = forward_to_plane(
        (target + state[:3])[None], (-state[3:6])[None], plane.center_m, plane.normal,
        wavelength_nm=550., dispersion=True, extinction=extinction)
    assert result.crossed[0]
    assert np.linalg.norm(result.position_m[0] - target) <= 0.01
    assert abs(result.group_path_m[0] - state[7]) <= 0.1 * 0.299792458
    assert result.tau[0] == pytest.approx(depth, rel=0.01)


def test_hybrid_requires_every_accuracy_sample_and_paired_speed():
    m4 = np.zeros((6, 6))
    m4[2, 0] = 0.011  # A single off-axis sample exceeds the 1 cm gate.
    data = dict(
        height_m=np.array([2000.]), theta_deg=np.arange(4.),
        height_index=np.zeros(6, int), theta_index=np.array([0, 0, 1, 1, 2, 3]),
        m4_status=np.array(["ok", "ok", "ok", "ok", "refused", "ok"]),
        m5_status=np.full(6, "hit"), reference_hit=np.ones(6, bool),
        m4_hit=np.ones(6, bool), m5_hit=np.ones(6, bool),
        m4_error=m4, m5_error=np.zeros((6, 6)),
        offset_m=np.array([0., 14.99, 0., 14.99, 0., 0.]),
        lookup_us=np.array([100., 100., 100., 100., np.nan, 100.]),
        m4_plane_us=np.array([120., 120., 120., 120., np.nan, 300.]),
        m5_plane_us=np.array([240., 240., 240., 240., 240., 240.]),
        limits=np.array([0.01, 0.01, 0.1, 0.01]),
    )
    _, _, _, _, route = aggregate(data)
    np.testing.assert_array_equal(route, [[4, 2, 1, 3]])

"""Cover plane crossing and refusal independently of the replay data."""

import numpy as np
import pytest

from tbr.atmosphere import EARTH_RADIUS_M
from tbr.geometry import TelescopePlane
from tbr.plane_inversion import forward_to_plane
from scripts.m5e_plane_replay import _shower_photons


def test_radial_ray_hits_plane_ahead_and_uses_group_index():
    x = np.array([[EARTH_RADIUS_M + 6000, 0.0, 0.0]] * 2)
    center = np.array([[EARTH_RADIUS_M + 3000, 0.0, 0.0]] * 2)
    directions = np.array([[-1.0, 0.0, 0.0], [1.0, 0.0, 0.0]])
    normal = [1.0, 0.0, 0.0]
    result = forward_to_plane(x, directions, center, normal,
                              wavelength_nm=[400.0, 550.0], dispersion=True)
    assert result.status.tolist() == ["hit", "miss"]
    assert result.position_m[0] == pytest.approx(center[0], abs=1e-7)
    assert result.direction[0] == pytest.approx(directions[0], abs=1e-12)
    assert result.s_m[0] == pytest.approx(3000, abs=1e-7)
    assert 3000 < result.group_path_m[0] < 3001
    assert np.isnan(result.s_m[1])


def test_parallel_ray_is_flagged_for_reference():
    result = forward_to_plane(
        [[EARTH_RADIUS_M + 6000, 0.0, 0.0]], [[-1.0, 0.0, 0.0]],
        [EARTH_RADIUS_M + 3000, 1.0, 0.0], [0.0, 1.0, 0.0])
    assert result.status.tolist() == ["ambiguous"]
    assert np.isnan(result.position_m).all()


def test_corsika_plane_near_turning_point_keeps_finite_paths():
    # Seed 517, rows 165 and 3383 in the 5,000-photon C8 geometry record.
    plane = TelescopePlane.from_corsika(2944, 15, 88, 270)
    launch = [[1028.6389053142323, 15697.917659851804, 6373909.368229808],
              [247.64926916021042, 3807.417735297627, 6373996.314994263]]
    direction = [[-0.06711939784097509, -0.9977448959978092, 0.00033006633538554],
                 [-0.06929322589726258, -0.9975944240384641, -0.00195293935287039]]
    crossing = forward_to_plane(
        launch, direction, plane.center_m, plane.normal, top_asl_m=100_000,
        wavelength_nm=[847.0480053849708, 800.6565327403756], dispersion=True)
    np.testing.assert_array_equal(crossing.crossed, [True, True])
    np.testing.assert_allclose(
        crossing.position_m, [[-27.30201379732307, 1.1190059213095083, 6373911.955863012],
                              [-16.92361534755977, -1.56115579793505, 6373988.705652844]],
        rtol=0, atol=1e-5)
    np.testing.assert_allclose(crossing.group_path_m, [15735.552936338376, 3818.955401232966],
                               rtol=0, atol=1e-5)


def test_capture_preserves_plane_and_recorder_coordinates(tmp_path):
    path = tmp_path / "capture.txt"
    center = [10.0, 20.0, EARTH_RADIUS_M + 3000]
    # The weight precedes the center in the installed diagnostic. With this
    # plane normal, telescope X and Y point along world +X and +Z.
    np.savetxt(path, [[2, 3, 0, 100, 200, 300, 0, -1, 0, 550, 9000, 55000, 125,
                       *center, 0, -1, 0]])
    rows, launch, direction, plane, normal, wavelength, impact = _shower_photons(path, None)
    np.testing.assert_array_equal(rows, [0])
    np.testing.assert_array_equal(launch, [[100, 200, 300]])
    np.testing.assert_array_equal(direction, [[0, -1, 0]])
    np.testing.assert_array_equal(plane, [center])
    np.testing.assert_array_equal(normal, [[0, -1, 0]])
    np.testing.assert_array_equal(wavelength, [550])
    np.testing.assert_array_equal(impact, [np.asarray(center) + [2, 0, 3]])

"""Check the coordinate rotation and signed sphere-to-plane continuation."""

import numpy as np
import pytest

from scripts.m4_telescope_replay import _init_worker, _signed_continuation, _sphere_state
from tbr.geometry import EARTH_RADIUS_M, TelescopePlane


def test_m4_central_angle_rotates_around_earth():
    launch = np.array([0.0, 0.0, EARTH_RADIUS_M + 8000])
    direction = np.array([0.0, 1.0, 0.0])
    phi = 0.02
    r_obs = EARTH_RADIUS_M + 2944
    point, arrival = _sphere_state(launch, direction, r_obs, phi, 0.9, -1)
    np.testing.assert_allclose(point, r_obs * np.array([0, np.sin(phi), np.cos(phi)]))
    assert np.linalg.norm(arrival) == pytest.approx(1.0)
    assert np.dot(arrival, point / r_obs) == pytest.approx(-np.sqrt(1 - 0.9**2))


@pytest.mark.parametrize("offset, sign", [(100.0, -1), (-100.0, 1)])
def test_m4_continuation_is_signed_on_either_side_of_sphere(offset, sign):
    _init_worker()
    point = np.array([0.0, 0.0, EARTH_RADIUS_M + 2944])
    direction = np.array([0.0, 0.0, -1.0])
    plane = TelescopePlane.from_corsika(2944, 15, 0, 0, z_m=offset)
    state = _signed_continuation(point, direction, plane, 400.0, True, 0.0, 100_000.0)
    np.testing.assert_allclose(state[:3], plane.center_m, rtol=0, atol=1e-7)
    np.testing.assert_allclose(state[3:6], direction, rtol=0, atol=1e-12)
    assert state[6] == pytest.approx(sign * 100.0, abs=1e-7)
    assert sign * state[7] > 100.0

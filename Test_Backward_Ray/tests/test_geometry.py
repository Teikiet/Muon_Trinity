"""M1: frame conventions, pinned to the C++ formulas (anchors in tbr/geometry.py)."""
import numpy as np
import pytest

from tbr import geometry as g


def test_telescope_basis_is_orthonormal_and_right_handed():
    for t in (0.0, 0.3, 1.0, 1.5):
        for a in (0.0, 1.0, 4.7):
            x, y, z = g.telescope_basis(t, a)
            m = np.column_stack([x, y, z])
            assert np.allclose(m.T @ m, np.eye(3), atol=1e-15)
            assert np.linalg.det(m) == pytest.approx(1.0, abs=1e-15)


def test_telescope_basis_matches_the_cpp_formulas():
    t, a = 0.7, 2.1
    x, y, z = g.telescope_basis(t, a)
    assert np.allclose(z, [np.sin(t) * np.cos(a), np.sin(t) * np.sin(a), -np.cos(t)])
    assert np.allclose(x, [-np.sin(a), np.cos(a), 0.0])
    assert np.allclose(y, np.cross(z, x))


def test_position_points_up_but_the_pointing_vector_points_down():
    """The C++ builds positions with +cos and the telescope Z with -cos (:1892)."""
    assert np.allclose(g.unit_radial(0.0, 0.0), [0.0, 0.0, 1.0])
    assert np.allclose(g.unit_radial(0.0, 1.234), [0.0, 0.0, 1.0])
    _, _, z = g.telescope_basis(0.0, 0.0)
    assert np.allclose(z, [0.0, 0.0, -1.0])
    # zenith 90 deg: the point is in the horizontal plane, the pointing is too
    p = g.unit_radial(np.pi / 2, 0.4)
    assert p[2] == pytest.approx(0.0, abs=1e-15)
    assert g.telescope_basis(np.pi / 2, 0.4)[2][2] == pytest.approx(0.0, abs=1e-15)


def test_meridian_frame_is_orthonormal_and_right_handed():
    pos = g.position_from_zenith(g.EARTH_RADIUS_M, 0.6, 1.1)
    r_hat, e_theta, e_phi = g.meridian_unit_vectors(pos)
    assert np.linalg.norm(r_hat) == pytest.approx(1.0, abs=1e-15)
    assert np.allclose(pos / np.linalg.norm(pos), r_hat)
    m = np.column_stack([r_hat, e_theta, e_phi])
    assert np.allclose(m.T @ m, np.eye(3), atol=1e-14)
    assert np.allclose(np.cross(r_hat, e_theta), e_phi, atol=1e-14)
    assert np.allclose(e_phi[2], 0.0, atol=1e-15)  # e_phi stays horizontal


def test_meridian_frame_survives_the_pole():
    pos = np.array([0.0, 0.0, g.EARTH_RADIUS_M])
    r_hat, e_theta, e_phi = g.meridian_unit_vectors(pos)
    m = np.column_stack([r_hat, e_theta, e_phi])
    assert np.allclose(m.T @ m, np.eye(3), atol=1e-14)


def test_central_azimuth_recovers_the_azimuth():
    """p must not sit on the z axis (where the azimuth is degenerate): use the
    equatorial +x point, then the azimuth of any other point is its phi."""
    for phi in (0.0, 0.5, 3.0, -1.2):
        p = g.position_from_zenith(g.EARTH_RADIUS_M, np.pi / 2, 0.0)   # +x
        q = g.position_from_zenith(g.EARTH_RADIUS_M, np.pi / 2, phi)
        assert g.central_azimuth(p, q) == pytest.approx(phi, abs=1e-15)
        q2 = g.position_from_zenith(g.EARTH_RADIUS_M, 0.4, phi)        # off-equator
        assert g.central_azimuth(p, q2) == pytest.approx(phi, abs=1e-15)
    # the zenith direction itself is the degenerate one
    assert g.central_azimuth(np.array([0.0, 0.0, g.EARTH_RADIUS_M]),
                             g.position_from_zenith(g.EARTH_RADIUS_M, 1.0, 2.0)) == 0.0


def test_central_azimuth_is_antisymmetric():
    p = g.position_from_zenith(g.EARTH_RADIUS_M, 0.3, 0.2)
    q = g.position_from_zenith(g.EARTH_RADIUS_M, 0.9, 1.7)
    assert g.central_azimuth(p, q) == pytest.approx(-g.central_azimuth(q, p), abs=1e-15)


def test_geometry_is_invariant_under_a_common_azimuth_rotation():
    """The spherically symmetric check, in its cheapest form: a common rotation
    of both endpoints must not change the angle between them."""
    for dphi in (0.0, 0.7, 2.0):
        a = g.unit_radial(0.9, 0.3)
        b = g.unit_radial(0.4, 1.1)
        a2 = g.unit_radial(0.9, 0.3 + dphi)
        b2 = g.unit_radial(0.4, 1.1 + dphi)
        assert np.dot(a, b) == pytest.approx(np.dot(a2, b2), rel=1e-14)
        assert g.central_azimuth(a, b) == pytest.approx(
            g.central_azimuth(a2, b2), abs=1e-14)


def test_bad_inputs_raise():
    with pytest.raises(ValueError):
        g.meridian_unit_vectors(np.zeros(3))
    with pytest.raises(ValueError):
        g.central_azimuth(np.zeros(3), np.array([1.0, 0.0, 0.0]))

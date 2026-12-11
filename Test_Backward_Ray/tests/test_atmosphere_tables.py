"""M1 unit tests, part 2: the refractive-index table calculus and extinction."""
import numpy as np
import pytest

from tbr.atmosphere import EARTH_RADIUS_M, Extinction


def test_ri_table_geometry_matches_the_cpp_log(ri_table):
    assert ri_table.size == 12000
    assert ri_table.z_min == EARTH_RADIUS_M
    assert ri_table.z_max == pytest.approx(6490990.0, abs=1e-6)
    assert ri_table.dz == pytest.approx(10.0, rel=1e-12)


def test_column_integral_starts_at_zero_and_is_monotone(ri_table):
    assert ri_table.A_of(ri_table.z_min) == 0.0
    z = np.linspace(ri_table.z_min, ri_table.z_max, 500)
    A = np.array([ri_table.A_of(zi) for zi in z])
    assert np.all(np.diff(A) > 0.0)
    assert 1.0 < A[-1] < 10.0  # ~2.4 m of integrated refractivity over 120 km


def test_A_derivative_equals_N(ri_table):
    """A'(z) == N(z): the table's own consistency condition, checked by FD."""
    z = np.linspace(ri_table.z_min + 5e4, ri_table.z_max - 5e4, 200)
    dz = 0.5
    fd = np.array([(ri_table.A_of(zi + dz) - ri_table.A_of(zi - dz)) / (2 * dz)
                   for zi in z])
    Nz = np.array([ri_table.N_of(zi) for zi in z])
    rel = np.abs(fd - Nz) / np.maximum(Nz, 1e-300)
    assert rel.max() < 1e-6


def test_dNdz_matches_finite_difference(ri_table):
    """Sample at cell CENTRES so the central difference stays inside one
    piecewise-exponential cell, where dNdz = b_i*N is exact."""
    dz = ri_table.dz
    idx = np.arange(100, 11900, 137)
    z = ri_table.z_min + (idx + 0.5) * dz
    h = 0.25 * dz
    fd = np.array([(ri_table.N_of(zi + h) - ri_table.N_of(zi - h)) / (2 * h)
                   for zi in z])
    an = np.array([ri_table.dNdz(zi) for zi in z])
    assert (np.abs(fd - an) / np.abs(an)).max() < 1e-6
    # strictly negative below the flat top; in the floored/flat region above
    # ~100 km b picks up the ~1e-16 wiggle and can flip sign
    live = idx < 10000
    assert np.all(an[live] < 0.0)
    assert np.abs(an[~live]).max() < 1e-6 * np.abs(an[live]).max()


def test_ri_table_and_runtime_lookup_are_the_same_function(atm, ri_table):
    """exp(lerp(ln N)) and N_i*exp(b_i*(z-z_i)) must agree cell by cell.

    Absolute tolerance: in the tail (N ~ 1e-10) the log-ratio in b_i suffers
    catastrophic cancellation, so a RELATIVE tolerance is meaningless there;
    the absolute difference stays below 1e-18 everywhere.
    """
    z = np.linspace(ri_table.z_min + 1.0, ri_table.z_max - 1.0, 3000)
    a = np.array([ri_table.N_of(zi) for zi in z])
    b = atm.n_minus_1_at(z - EARTH_RADIUS_M)
    # The two differ only by the grid definition: the runtime lookup uses the
    # ACCUMULATED node positions, the table an idealised uniform dz.  The C++
    # has exactly the same discrepancy (2e-11 m of drift over 12000 cells).
    assert np.abs(a - b).max() < 1e-15
    assert (np.abs(a - b) / np.maximum(a, 1e-6)).max() < 1e-9


# ---------------------------------------------------------------- extinction
def test_extinction_table_shape_and_orientation(extinction):
    assert extinction.wavelengths_nm.size == 105
    assert extinction.heights_m.size == 51
    assert extinction.wavelengths_nm[0] == 180.0
    assert extinction.heights_m[0] == 0.0
    assert extinction.heights_m[-1] == 50000.0
    # bottom-up: tau == 0 at the ground and grows with height
    assert np.allclose(extinction.tau[:, 0], 0.0)
    assert np.all(np.diff(extinction.tau, axis=1) >= 0.0)


def test_extinction_alpha_is_non_negative_and_consistent(extinction):
    for lam, h in ((300.0, 3000.0), (400.0, 3000.0), (550.0, 20000.0), (700.0, 50000.0)):
        assert extinction.alpha(lam, h) >= 0.0
    dtau = extinction.tau_vertical(400.0, 1000.0, 2000.0)
    assert dtau > 0.0
    assert extinction.alpha(400.0, 1500.0) == pytest.approx(dtau / 1000.0, rel=1e-6)


def test_extinction_vertical_column_is_physical(extinction):
    """Rayleigh-like ordering: shorter wavelength is extinguished more."""
    t300 = extinction.tau_vertical(300.0, 0.0, 50000.0)
    t400 = extinction.tau_vertical(400.0, 0.0, 50000.0)
    t700 = extinction.tau_vertical(700.0, 0.0, 50000.0)
    assert t300 > t400 > t700 > 0.0
    assert 0.05 < t400 < 0.5  # vertical tau to 50 km at 400 nm is O(0.1)


def test_extinction_reader_rejects_a_bad_shape(tmp_path):
    bad = tmp_path / "bad.dat"
    bad.write_text("2 3\n400 500\n0 100 200\n1 2 3\n")
    with pytest.raises(ValueError):
        Extinction.from_file(bad)

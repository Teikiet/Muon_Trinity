"""M1 unit tests, part 1: the n(h) chain (grid, values, clamp, extrapolation)."""
import math

import numpy as np
import pytest
from scipy.interpolate import CubicSpline

from tbr.atmosphere import (
    EARTH_RADIUS_M,
    FINE_STEP_KM,
    N_FLOOR,
    dispersion_factors,
)


def test_fine_grid_is_12000_nodes_ending_at_119p99(atm):
    """The C++ accumulating loop overshoots 120 km, so the top node is 119.99 km.

    Not cosmetic: the top of the grid decides where the exponential
    extrapolation starts.  The app logs "12000 nodes, z=[6371000, 6490990] m".
    """
    assert atm.fine_alt_km.size == 12000
    assert atm.fine_alt_km[0] == 0.0
    assert atm.top_km == pytest.approx(119.99, abs=1e-9)
    assert np.all(np.diff(atm.fine_alt_km) > 0.0)
    assert float(atm.fine_alt_km[1] - atm.fine_alt_km[0]) == pytest.approx(FINE_STEP_KM)


def test_n_at_file_nodes_reproduces_the_file(atm):
    """The 46 nodes above the 1e-10 floor must be reproduced to ~1e-11 relative.

    The four nodes at 116-120 km are BELOW the floor and therefore cannot be
    reproduced by construction: the chain stores ln(1e-10) for them, so the
    lookup returns 1e-10 rather than the file's 1e-11..5.7e-12.  That is the
    documented contract, not an error.
    """
    above = atm.n_minus_1 > N_FLOOR
    got = atm.n_minus_1_at(atm.alt_km[above] * 1000.0)
    rel = np.abs(got - atm.n_minus_1[above]) / atm.n_minus_1[above]
    assert rel.max() < 1e-11, f"worst node rel err {rel.max():.3e}"

    floored = ~above
    assert floored.sum() == 4, atm.alt_km[floored]
    assert np.all(atm.alt_km[floored] == np.array([105.0, 110.0, 115.0, 120.0]))
    # inside the grid the chain returns the floor; 120 km is ABOVE the grid top
    # (which is at 119.99 km), so it takes the extrapolation branch and is 0
    in_grid = atm.alt_km[floored][:3] * 1000.0
    assert np.all(atm.n_minus_1_at(in_grid) == pytest.approx(N_FLOOR, rel=1e-12))
    assert atm.n_minus_1_at(120_000.0)[0] == 0.0


def test_endpoints_match_the_production_log(atm):
    """The app logs "n-1 range: 2.823200e-04 - 5.673400e-12" - note the last one
    is 5.6734e-12, not e-11: it is already below the 1e-10 floor."""
    assert atm.alt_km.size == 50
    assert atm.alt_km[0] == 0.0 and atm.alt_km[-1] == 120.0
    assert atm.n_minus_1[0] == pytest.approx(2.8232e-4, rel=2e-5)
    assert atm.n_minus_1[-1] == pytest.approx(5.6734e-12, rel=2e-5)
    assert atm.n_minus_1[-1] < N_FLOOR


def test_recurrence_is_correct_when_evaluated_with_h2_over_3(atm):
    """Independent check of the hand-written recurrence.

    The coefficients the C++ solves for are the Burden-Faires quadratic
    coefficients, so the mathematically correct evaluation of THIS recurrence
    uses h^2/3; against scipy's natural spline it then agrees to ~1e-14.
    """
    cs = CubicSpline(atm.alt_km, atm.ln_n_minus_1, bc_type="natural")
    from tbr.atmosphere import spline_eval
    probe = np.linspace(0.0, atm.top_km, 4001)
    got = spline_eval(atm.alt_km, atm.ln_n_minus_1, atm.spline_c, probe,
                      denominator=3.0)
    assert np.abs(got - cs(probe)).max() < 1e-13


def test_cpp_as_written_halves_the_cubic_term(atm):
    """The C++ defect, pinned: it evaluates the same coefficients with h^2/6.

    Measured against scipy's natural spline the deviation reaches ~0.036 in
    ln(N), i.e. 3.7 % in n-1 (worst near 102 km).  If this test ever fails it
    means the C++ was fixed - then the default denominator must change too.
    """
    cs = CubicSpline(atm.alt_km, atm.ln_n_minus_1, bc_type="natural")
    from tbr.atmosphere import spline_eval
    probe = np.linspace(0.0, atm.top_km, 20001)
    got = np.interp(probe, atm.fine_alt_km, atm.fine_ln_n)  # h^2/6, as in the C++
    d = np.abs(got - cs(probe))
    assert 0.03 < d.max() < 0.05, f"max |d ln N| = {d.max():.4f}"
    fine3 = spline_eval(atm.alt_km, atm.ln_n_minus_1, atm.spline_c, probe,
                        denominator=3.0)
    assert d.max() > 100.0 * np.abs(fine3 - cs(probe)).max()


def test_monotone_decreasing_in_the_unclamped_region(atm):
    """Strictly decreasing up to the last unclamped node (100 km).  Above that
    the profile is numerically flat (the file has four nodes at/below the
    1e-10 floor: 105, 110, 115, 120 km), so the natural spline ends with zero
    curvature and wiggles by ~1e-16 in ln N.  That sign flip is what makes the
    C++'s extrapolation scale height negative, see test_above_the_table_top.
    """
    keep = atm.fine_alt_km <= 100.0
    assert np.all(np.diff(atm.fine_n[keep]) < 0.0)
    flat = atm.fine_alt_km > 100.0
    d = np.diff(atm.fine_ln_n[flat])
    assert np.abs(d).max() < 1e-3        # the wiggle is utterly negligible ...
    assert ((d > 0.0).any() and (d < 0.0).any())   # ... but it changes sign


def test_clamped_below_the_table(atm):
    assert atm.n_minus_1_at(-500.0) == pytest.approx(atm.n_minus_1[0], rel=1e-15)
    assert atm.n_minus_1_at(0.0) == pytest.approx(atm.n_minus_1[0], rel=1e-15)


def test_above_the_table_top(atm, ri_table):
    """The top of the file (120 km) is already at/below the C++'s 1e-10 floor.

    Two consequences, both measured rather than assumed (see Result.md, M1):
      * the guarded RefractiveIndexTable returns EXACTLY 0 above its top;
      * the runtime lookup (refrIndexFunc) has no sign guard on its extrapolation
        scale height, and the last spline interval of this profile is very
        slightly non-monotonic, so it stays at ~1e-10 instead of 0.
    The disagreement is |dn| ~ 1e-10, i.e. < 0.1 mm of optical path over 100 km.
    """
    top_km = atm.top_km
    # runtime lookup: stays at the floor, it does NOT decay to 0
    n_above = atm.n_minus_1_at(np.array([top_km * 1e3 + d for d in (1e2, 1e3, 1e4)]))
    assert np.all(n_above > 0.0)
    assert np.all(n_above < 2.0 * N_FLOOR)
    # within 1 km of the top the deviation from the floor is < 1 %
    assert atm.n_minus_1_at(top_km * 1e3 + 1e3)[0] == pytest.approx(
        N_FLOOR, rel=2e-2)

    # the table: guarded, so exactly vacuum above its top
    z_top = ri_table.z_max
    assert ri_table.N_of(z_top + 1.0) == 0.0
    assert ri_table.N_of(z_top + 1.0e5) == 0.0
    assert ri_table.A_of(z_top + 1.0e5) == pytest.approx(ri_table.A_of(z_top), rel=1e-15)

    # and the two must NOT be compared above the top - that is the documented
    # (physically irrelevant) divergence, so assert the max size of it
    worst = abs(atm.n_minus_1_at(z_top + 1e3 - EARTH_RADIUS_M)[0] - 0.0)
    assert worst < 1e-9


def _write_profile(path, alts_km, n_values):
    with open(path, "w") as fh:
        fh.write("# synthetic atmosphere for the extrapolation test\n")
        for alt, n1 in zip(alts_km, n_values):
            fh.write(f"{alt:.3f} 0.0 0.0 {n1:.8e}\n")
    return path


def test_extrapolation_is_exponential_with_a_single_scale_height(tmp_path):
    """A profile whose top is FAR above the 1e-10 floor: here the extrapolation
    is a genuine exponential and both implementations must agree on it."""
    from tbr.atmosphere import AtmProfile, RefractiveIndexTable
    f = _write_profile(tmp_path / "synthetic.dat",
                       [0.0, 1.0, 2.0, 3.0], [3e-4, 2e-4, 1e-4, 5e-5])
    p = AtmProfile.from_file(f)
    depths = np.array([0.25, 0.5, 1.0, 2.0]) * 1000.0          # metres above the top
    top_val = p.n_minus_1_at(p.top_km * 1000.0)[0]
    ns = np.array([p.n_minus_1_at(p.top_km * 1000.0 + d)[0] for d in depths])
    assert np.all(ns > 0.0) and np.all(np.diff(ns) < 0.0)
    H = -np.diff(depths) / np.diff(np.log(ns))                  # scale height [m]
    assert H.max() - H.min() < 1e-9 * H.mean(), H                # ONE scale height
    assert 5.0e2 < H.mean() < 3.0e3, H
    # the profile's natural scale: 1 km interval with ln(2) drop => 1.44 km.
    assert H.mean() == pytest.approx(1000.0 / math.log(2.0), rel=0.5)
    for d in depths:
        want = top_val * math.exp(-d / H.mean())
        assert ns[list(depths).index(d)] == pytest.approx(want, rel=1e-12)
    # the table must reproduce the same exponential exactly
    t = RefractiveIndexTable(p)
    assert t.H_ext == pytest.approx(H.mean(), rel=1e-9)
    for d in depths:
        assert t.N_of(t.z_max + d) == pytest.approx(
            top_val * math.exp(-d / H.mean()), rel=1e-9)


def test_extrapolation_hits_the_floor(tmp_path):
    """A steep tail drives ln(N) below ln(1e-10): both must then return 0.

    The floor depth is measured from the profile's own local scale height (the
    spline's slope near the top is not the node-to-node secant, so it is not
    assumed)."""
    from tbr.atmosphere import AtmProfile, LN_FLOOR, RefractiveIndexTable
    f = _write_profile(tmp_path / "steep.dat",
                       [0.0, 1.0, 2.0], [3e-4, 1e-4, 1e-9])
    p = AtmProfile.from_file(f)
    top_m = p.top_km * 1000.0
    n0 = p.n_minus_1_at(top_m)[0]
    n1 = p.n_minus_1_at(top_m + 10.0)[0]
    H = -10.0 / math.log(n1 / n0)
    depth_floor = H * (math.log(n0) - LN_FLOOR)
    assert 0.0 < depth_floor < 1.0e4
    assert p.n_minus_1_at(top_m + 5.0 * depth_floor)[0] == 0.0
    assert p.n_minus_1_at(top_m + 0.1 * depth_floor)[0] > 0.0
    t = RefractiveIndexTable(p)
    assert t.N_of(t.z_max + 5.0 * depth_floor) == 0.0
    # A saturates (stops growing) once N is floored
    assert t.A_of(t.z_max + 5.0 * depth_floor) == t.A_of(t.z_max + 50.0 * depth_floor)



def test_dispersion_factors_are_the_fitted_form():
    """f_phase(400 nm) == 1 by construction, but f_group(400) == 1.0825 - the C++'s
    parametrisation does NOT normalise the group factor to 1 at the reference
    wavelength.  With dispersion disabled both are exactly 1."""
    f_ph, f_gr = dispersion_factors(400.0, True)
    assert f_ph == 1.0
    assert f_gr == pytest.approx(1.0825, rel=1e-15)
    p = (400.0 / 300.0) ** 2.5
    f_ph, f_gr = dispersion_factors(300.0, True)
    assert f_ph == pytest.approx(0.967 + 0.033 * p, rel=1e-15)
    assert f_gr == pytest.approx(0.967 + 0.1155 * p, rel=1e-15)
    assert f_gr > f_ph  # the group index is the steeper one, as in the C++
    assert dispersion_factors(300.0, False) == (1.0, 1.0)


def test_refractive_index_returns_phase_and_group(atm):
    n_ph, n_gr = atm.refractive_index(0.0, 400.0, dispersion=False)
    assert n_ph == n_gr == pytest.approx(1.0 + 2.8232e-4, rel=1e-12)
    n_ph, n_gr = atm.refractive_index(0.0, 300.0, dispersion=True)
    assert n_gr > n_ph > 1.0

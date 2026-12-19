"""Group timing and extinction on a ray with an analytic vertical column."""

import numpy as np
import pytest
from scipy.integrate import quad

from tbr.exact_tracer import ExactTracer, observer_position
from tbr.forward_inversion import forward_state_extinction
from tbr.model import make_model


@pytest.mark.parametrize("wavelength", [400.0, 552.5])
def test_vertical_group_path_and_extinction(extinction, wavelength):
    lo, hi = 3050.0, 61_000.0
    model = make_model("primary", extinction, wavelength, dispersion=True)
    reference_refractivity, _ = quad(lambda h: model.N_and_dNdh(h)[0], lo, hi,
                                     points=[1000.0 * knot for knot in model.alt_km
                                             if lo < 1000.0 * knot < hi])
    group_expected = hi - lo + model.f_group * reference_refractivity
    tau_expected = extinction.tau_vertical(wavelength, lo, extinction.heights_m[-1])
    _, _, s, group, ok, branch, tau = forward_state_extinction(
        np.array([lo / 1000.0]), np.array([hi / 1000.0]), np.array([0.0]),
        extinction, wavelength_nm=wavelength)

    assert ok[0] and branch[0] == 1
    assert s[0] == pytest.approx(hi - lo, abs=1e-7)
    assert group[0] == pytest.approx(group_expected, abs=2e-5)
    assert tau[0] == pytest.approx(tau_expected, abs=1e-12)
    ray = ExactTracer(model).trace(observer_position(lo), [1.0, 0.0, 0.0],
                                   h_targets=(hi,), tol_radius_m=1e-6)
    assert ray.L_opt == pytest.approx(group_expected, abs=2e-5)

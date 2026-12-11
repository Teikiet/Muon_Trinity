"""The two atmosphere models this bench compares, and the switch between them.

Why there are two
-----------------
`Result.md` M1, finding 1: the C++ atmosphere spline solves for the
Burden-Faires quadratic coefficients but evaluates them with the
Numerical-Recipes `h^2/6` factor, which halves the cubic term - up to
**0.036 in ln N** (3.7 % in n-1), and up to 1.245e-7 absolute at 10.6 km.
`Result.md` M2: on top of that, the resampled 0.01 km grid makes dN/dh
**piecewise constant inside each 10 m cell**, and the resulting kink - not the
integrator - sets the grazing-angle residual (it scales as L^2 and is *not*
tolerance controlled: 1e-12 -> 1e-14 only halves it).

M2b therefore promotes a **smooth model** to be the primary reference:

    primary     N(h) = exp(S(h))
                S    = natural cubic spline of ln(n-1) over the 50 FILE nodes,
                       with the cubic term evaluated correctly (denominator 3,
                       i.e. the true natural cubic - verified against scipy's
                       CubicSpline to 7e-15 and against the C++ table)
                dN/dh = N(h) * S'(h), S' analytic from the same coefficients
                => C1 in N, NO 10 m grid at all, domain exactly 0..120 km.

    production  `AtmFast`: the C++ as built - the same coefficients evaluated
                with `h^2/6` on the 0.01 km grid, then a linear-in-ln lookup
                whose slope is constant inside each 10 m cell.  Kept only as
                the *secondary* model, to measure how far the current C++ is
                from the primary reference.

Both expose the `AtmFast` surface (`N_and_dNdh`, `n_of`, `dndh_of`, `alpha`,
`f_phase`, `f_group`, `top`), so `ExactTracer` takes either unchanged, and the
model variant can be stamped into every output file via `model_label()`.

C1 proof of the derivative
--------------------------
At an interior node the one-sided limits of the expression used in
`AtmosphereModel.S_and_dS` differ by < 3e-17 (machine precision) - asserted by
`tests/test_model.py::test_dndh_is_continuous_across_the_cells`, which also
walks the 12000 ten-metre faces of the *production* grid: the kink the M2
finding blamed is simply absent from the primary model.
"""

from __future__ import annotations

import bisect
import math

import numpy as np

from .atmosphere import (
    N_FLOOR,
    AtmProfile,
    natural_cubic_spline_second_derivatives,
    read_atmprof,
)

PRIMARY = "primary"
PRODUCTION = "production"
MODELS = (PRIMARY, PRODUCTION)

#: The corrected spline evaluation: with the Burden-Faires coefficients this is
#: the true natural cubic (see `atmosphere.spline_eval`).
SPLINE_DENOMINATOR = 3.0
#: What the C++ does today - the NR factor that halves the cubic term.
PRODUCTION_DENOMINATOR = 6.0

MODEL_LABEL = {
    PRIMARY: "primary [spline denom=3.0, analytic dN/dh, 50 file nodes]",
    PRODUCTION: ("production [spline denom=6.0 = C++ as built, "
                 "stepped per-10 m-cell dN/dh]"),
}

__all__ = [
    "AtmosphereModel",
    "MODELS",
    "MODEL_LABEL",
    "PRIMARY",
    "PRODUCTION",
    "SPLINE_DENOMINATOR",
    "PRODUCTION_DENOMINATOR",
    "make_model",
    "model_label",
    "spline_S_and_dS",
    "spline_coefficients",
]


def spline_coefficients(atm_file):
    """(alt_km, ln(n-1), c) of the file's own nodes - what `ref/spline50.txt` holds.

    `c` are the second-derivative/2 coefficients the C++ tridiagonal solve
    produces (`atmosphere.natural_cubic_spline_second_derivatives`); they do not
    depend on the evaluation denominator, which is why one dump serves both
    variants.
    """
    alt, n1 = read_atmprof(atm_file)
    ln_n = np.log(np.maximum(n1, N_FLOOR))
    c = natural_cubic_spline_second_derivatives(alt, ln_n)
    return alt, ln_n, c


def spline_S_and_dS(alt_km, ln_n, c, h_km, denominator=SPLINE_DENOMINATOR):
    """Vectorised S and dS/dh [1/m] of the spline the C++ solves for.

    For the vectorised evaluator only (tests, dumps); the tracer hot loop uses
    the scalar method on `AtmosphereModel`, which computes the same numbers
    without numpy overhead.

    With `denominator=3` and the Burden-Faires `c`, S is the true natural cubic
    spline and dS is its exact derivative; `denominator=6` is the C++ as built.
    """
    x = np.asarray(alt_km, float)
    y = np.asarray(ln_n, float)
    cc = np.asarray(c, float)
    xq = np.atleast_1d(np.asarray(h_km, float))
    i2 = np.clip(np.searchsorted(x, xq, side="right"), 1, x.size - 1)
    i1 = i2 - 1
    hw = x[i2] - x[i1]
    A = (x[i2] - xq) / hw
    B = (xq - x[i1]) / hw
    S = (A * y[i1] + B * y[i2]
         + ((A ** 3 - A) * cc[i1] + (B ** 3 - B) * cc[i2]) * (hw * hw) / denominator)
    dS_km = ((y[i2] - y[i1]) / hw
             + hw / denominator * (-(3.0 * A * A - 1.0) * cc[i1]
                                   + (3.0 * B * B - 1.0) * cc[i2]))
    if np.ndim(h_km) == 0:
        return float(S[0]), float(dS_km[0]) / 1000.0
    return S, dS_km / 1000.0


class AtmosphereModel:
    """The primary model: the spline itself, C1, with an analytic slope.

    Domain exactly `[0, 120] km` (the file's nodes) - there is no 10 m grid.
    Below 0 km and above the top node the same policy as `AtmFast` applies
    (`n-1 = N(0)` below, `n-1 = 0` above; Plan.md "Above-grid policy").

    The extinction and dispersion parts are **delegated to an `AtmFast`**, so the
    two variants agree on `alpha` by construction and cannot drift apart.
    """

    kind = PRIMARY
    label = MODEL_LABEL[PRIMARY]

    def __init__(self, atm, extinction=None, wavelength_nm=400.0, dispersion=False):
        from .exact_tracer import AtmFast      # one-way: exact_tracer never imports model
        self._shared = AtmFast(atm, extinction, wavelength_nm, dispersion)
        self.f_phase = self._shared.f_phase
        self.f_group = self._shared.f_group
        self.wavelength_nm = self._shared.wavelength_nm
        self.source = str(getattr(atm, "path", ""))
        # the 50 file nodes, as plain floats for the hot loop
        self.alt_km = [float(v) for v in atm.alt_km]
        self.lnN = [float(v) for v in atm.ln_n_minus_1]
        self.c = [float(v) for v in atm.spline_c]
        self.top = self.alt_km[-1] * 1000.0
        self.N0 = math.exp(self.lnN[0])
        self.n_nodes = len(self.alt_km)

    # ---- the model ------------------------------------------------------------
    def S_dS_d2S(self, h_asl_m):
        """(S, dS/dh [1/m], d²S/dh² [1/m²]) at height above sea level, no policy.

        S   = A y1 + B y2 + ((A^3-A) c1 + (B^3-B) c2) h^2/3
        S'  = (y2-y1)/h + h/3 * (-(3A^2-1) c1 + (3B^2-1) c2)
        S'' = 2 (A c1 + B c2)                      (per km^2, so /1e6 per m^2)
        """
        x = h_asl_m * 1.0e-3
        i2 = bisect.bisect_right(self.alt_km, x)
        if i2 < 1:
            i2 = 1
        elif i2 > self.n_nodes - 1:
            i2 = self.n_nodes - 1
        i1 = i2 - 1
        x1 = self.alt_km[i1]
        x2 = self.alt_km[i2]
        hw = x2 - x1
        A = (x2 - x) / hw
        B = (x - x1) / hw
        y1 = self.lnN[i1]
        y2 = self.lnN[i2]
        c1 = self.c[i1]
        c2 = self.c[i2]
        S = (A * y1 + B * y2
             + ((A * A * A - A) * c1 + (B * B * B - B) * c2)
             * (hw * hw) / SPLINE_DENOMINATOR)
        dS_km = ((y2 - y1) / hw
                 + hw / SPLINE_DENOMINATOR * (-(3.0 * A * A - 1.0) * c1
                                              + (3.0 * B * B - 1.0) * c2))
        d2S_km2 = 2.0 * (A * c1 + B * c2)
        return S, dS_km * 1.0e-3, d2S_km2 * 1.0e-6

    def S_and_dS(self, h_asl_m):
        """(S, dS/dh [1/m]) at height above sea level, no policy."""
        S, dS, _ = self.S_dS_d2S(h_asl_m)
        return S, dS

    def N_and_derivs(self, h_asl_m):
        """(N, dN/dh, d²N/dh²) with the above-grid policy.

        N = e^S  =>  N' = N S',  N'' = N (S'' + S'^2).
        """
        if h_asl_m <= 0.0:
            return self.N0, 0.0, 0.0
        if h_asl_m >= self.top:
            return 0.0, 0.0, 0.0
        S, dS, d2S = self.S_dS_d2S(h_asl_m)
        N = math.exp(S)
        return N, N * dS, N * (d2S + dS * dS)

    def N_and_dNdh(self, h_asl_m):
        """(N, dN/dh) at height above sea level, with the above-grid policy."""
        N, dN, _ = self.N_and_derivs(h_asl_m)
        return N, dN

    # ---- the AtmFast surface ---------------------------------------------------
    def n_of(self, h_asl_m):
        return 1.0 + self.N_and_dNdh(h_asl_m)[0] * self.f_phase

    def dndh_of(self, h_asl_m):
        return self.N_and_dNdh(h_asl_m)[1] * self.f_phase

    def alpha(self, h_asl_m):
        """Extinction [1/m] - the same object `AtmFast` would use."""
        return self._shared.alpha(h_asl_m)

    def __repr__(self):
        return (f"AtmosphereModel({self.n_nodes} nodes, 0..{self.top:.0f} m, "
                f"denom={SPLINE_DENOMINATOR})")


def model_label(model):
    """The variant string every output file carries (Result.md M2b)."""
    return MODEL_LABEL[getattr(model, "kind", PRODUCTION)]


def make_model(kind=PRIMARY, extinction=None, wavelength_nm=400.0, dispersion=False,
               atm_file=None):
    """Build one of the two models from an atmosphere file.

    `kind="primary"` (the default) is the corrected spline with the analytic
    slope; `kind="production"` is the C++ as built.  The profile is built here,
    with the right denominator per kind, so a caller cannot accidentally end up
    with "denominator 3.0 + stepped slope".
    """
    from .exact_tracer import AtmFast      # one-way dependency, see the module docstring
    from .paths import ATM_FILE

    path = ATM_FILE if atm_file is None else atm_file
    if kind == PRODUCTION:
        model = AtmFast(AtmProfile.from_file(path, spline_denominator=PRODUCTION_DENOMINATOR),
                        extinction, wavelength_nm, dispersion)
    elif kind == PRIMARY:
        # The profile's own fine grid is not used by the primary model and the
        # 50-node coefficients do not depend on the denominator, but building it
        # with 6.0 keeps "one profile, two models" literally true.
        model = AtmosphereModel(
            AtmProfile.from_file(path, spline_denominator=PRODUCTION_DENOMINATOR),
            extinction, wavelength_nm, dispersion)
    else:
        raise ValueError(f"unknown model kind {kind!r}; expected one of {MODELS}")
    model.kind = kind
    model.label = MODEL_LABEL[kind]
    return model


# ==== END ====

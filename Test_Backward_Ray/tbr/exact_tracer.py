"""Exact ray tracer: the control for the backward table.

Formulation
-----------
The ray equation `d/ds (n û) = ∇n` is integrated in **Cartesian** form, with the
geometric path s as the independent variable:

    dx/ds = û                      dû/ds = (∇n − (û·∇n) û) / n
    dL_opt/ds = n_group   (t = L_opt/c)  dτ/ds = α(h, λ)   (GEOMETRIC ds)
    L = s − s0                     (free, because s is the independent variable)

Why Cartesian and not `(r, Φ)`: the `(r, Φ)` form carries a `1/sqrt(r−r_t)`
singularity at the perigee, which is why the C++ needs the regularised
`v = sqrt(r−r_t)` variables (`TangentPropagator.hpp`, and the same substitution
the *table* will use at M4).  In `s` there is no singularity — the ray is smooth
through the turning point — so the tracer needs no special case and the θ > 90°
control rays are exact by construction rather than by a fix-up.  The step limiter
still shrinks near the ground (where `dn/dh` is largest) and near the perigee,
but only for accuracy, not for existence.

Conserved quantity (unit-test invariant)
----------------------------------------
For a spherically symmetric `n`, `p = |x × (n û)| = n r sin ψ` is constant.  It is
evaluated every step and its worst relative drift is reported per ray (test
requires < 1e-9).  `p` also gives the turning radius: `r_t` solves `n(r_t) r_t = p`,
a monotone root find.

Above-grid policy (Plan.md): above the 0.01 km grid top use `n-1 = 0`,
`dN/dh = 0`, `α = 0`.  Size of the choice: ≤ 1e-8 m of optical path ≈ 30 fs;
the top production height (119.9 km) stays below the grid top anyway.

The atmosphere model
--------------------
`atm` is an `AtmProfile` - wrapped here in `AtmFast`, i.e. the **production**
variant, the C++ as built - or **any object with the same surface**
(`N_and_dNdh`, `n_of`, `dndh_of`, `alpha`, `f_phase`, `top`), such as
`tbr.model.AtmosphereModel`, the **primary** smooth model (corrected spline +
analytic `dN/dh`).  The tracer itself is model-agnostic; which model it was given
is reported by `tbr.model.model_label(tracer.atm)` and is stamped into every
output file of M3.

Adaptive stepping: RK4 with **step doubling** (one full vs two half steps,
11 RHS evaluations per accepted step); the local error estimate is
`|y_half2 − y_full| / 15` and the accepted state is the Richardson-extrapolated
5th-order value.  Crossing a target radius follows the recipe `Dopri5.hpp`
prescribes: locate inside the step, then **re-land** on the target radius by
shrinking that one step until the radius matches, and read the state from an
actual RK4 step rather than from an interpolant.
"""

from __future__ import annotations

import bisect
import math
from dataclasses import dataclass, field

import numpy as np

from .atmosphere import EARTH_RADIUS_M, dispersion_factors

C_LIGHT = 299_792_458.0  # m/s, exact
GROUND_ASL_M = 0.0  # ground altitude used by every part of the bench

__all__ = ["AtmFast", "Crossing", "RayResult", "ExactTracer", "C_LIGHT", "is_model"]

#: What a model must expose for `ExactTracer` to use it directly (see
#: `tbr/model.py` for the two implementations).
MODEL_ATTRS = ("N_and_dNdh", "n_of", "dndh_of", "alpha", "f_phase", "top")


def is_model(obj):
    """True if `obj` already is an atmosphere model rather than an `AtmProfile`."""
    return all(hasattr(obj, name) for name in MODEL_ATTRS)


class AtmFast:
    """Scalar, allocation-free view of the atmosphere for the tracer hot loop.

    Same numbers as `AtmProfile` (validated at M1) but without numpy call
    overhead, with the above-grid policy applied.
    """

    def __init__(self, atm, extinction=None, wavelength_nm=400.0, dispersion=False):
        self.alt = [float(v) * 1000.0 for v in atm.fine_alt_km]
        self.lnN = [float(v) for v in atm.fine_ln_n]
        self.top = self.alt[-1]
        self.dh = self.alt[1] - self.alt[0]
        self.b = [(self.lnN[i + 1] - self.lnN[i]) / self.dh
                  for i in range(len(self.lnN) - 1)]
        self.N0 = math.exp(self.lnN[0])
        self.f_phase, self.f_group = dispersion_factors(wavelength_nm, dispersion)
        self.wavelength_nm = float(wavelength_nm)
        self._alpha = None
        self._hs = None
        if extinction is not None:
            lo, hi, t = extinction._lambda_weights(self.wavelength_nm)
            a = extinction.alpha_slab[lo, :] + t * (extinction.alpha_slab[hi, :]
                                                   - extinction.alpha_slab[lo, :])
            self._alpha = [float(v) for v in a]
            self._hs = [float(v) for v in extinction.heights_m]

    def N_and_dNdh(self, h_asl_m):
        """(N, dN/dh) at height above sea level, with the above-grid policy."""
        if h_asl_m <= 0.0:
            return self.N0, 0.0
        if h_asl_m >= self.top:
            return 0.0, 0.0
        i = bisect.bisect_right(self.alt, h_asl_m) - 1
        b = self.b[i]
        N = math.exp(self.lnN[i] + b * (h_asl_m - self.alt[i]))
        return N, b * N

    def N_and_derivs(self, h_asl_m):
        """(N, dN/dh, d²N/dh²) - the C++'s per-cell exponential, N'' = b² N.

        The log slope is constant inside a cell (this is the production model's
        defining property), so within a cell the second derivative is exact; the
        jumps at the 10 m faces are the kink M2b measured.
        """
        if h_asl_m <= 0.0:
            return self.N0, 0.0, 0.0
        if h_asl_m >= self.top:
            return 0.0, 0.0, 0.0
        i = bisect.bisect_right(self.alt, h_asl_m) - 1
        b = self.b[i]
        N = math.exp(self.lnN[i] + b * (h_asl_m - self.alt[i]))
        return N, b * N, b * b * N

    def n_of(self, h_asl_m):
        return 1.0 + self.N_and_dNdh(h_asl_m)[0] * self.f_phase

    def dndh_of(self, h_asl_m):
        return self.N_and_dNdh(h_asl_m)[1] * self.f_phase

    def alpha(self, h_asl_m):
        """α(h) [1/m] for the working wavelength; 0 above the table top."""
        if self._alpha is None or h_asl_m >= self._hs[-1]:
            return 0.0
        if h_asl_m <= self._hs[0]:
            return self._alpha[0]
        i = bisect.bisect_right(self._hs, h_asl_m) - 1
        return self._alpha[min(i, len(self._alpha) - 1)]


def p_invariant(atm, x, u):
    """p = |x × (n û)| — the Bouguer invariant, in metres."""
    r = math.sqrt(x[0] * x[0] + x[1] * x[1] + x[2] * x[2])
    n = atm.n_of(r - EARTH_RADIUS_M)
    a = (x[1] * n * u[2] - x[2] * n * u[1])
    b = (x[2] * n * u[0] - x[0] * n * u[2])
    c = (x[0] * n * u[1] - x[1] * n * u[0])
    return math.sqrt(a * a + b * b + c * c)


def turning_radius(atm, p, r_lo=None, r_hi=None):
    """r_t solving n(r)·r = p (monotone in r), by bisection."""
    lo = EARTH_RADIUS_M + GROUND_ASL_M if r_lo is None else r_lo
    hi = EARTH_RADIUS_M + atm.top if r_hi is None else r_hi
    if lo >= hi:
        return lo

    def q(r):
        return (1.0 + atm.N_and_dNdh(r - EARTH_RADIUS_M)[0] * atm.f_phase) * r

    if q(lo) >= p:
        return lo
    if q(hi) - p < 0.0:
        return hi
    for _ in range(80):
        mid = 0.5 * (lo + hi)
        if q(mid) - p < 0.0:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


@dataclass
class Crossing:
    """The ray state where it crosses a production height (ascending)."""

    h_asl_m: float
    s: float
    L: float
    L_opt: float
    tau: float
    x: np.ndarray
    u: np.ndarray
    n: float
    r: float


@dataclass
class RayResult:
    """Everything the comparison needs about one traced ray."""

    status: str                      # ok | ground | max_path | max_steps
    s: float
    L: float
    L_opt: float
    tau: float
    x: np.ndarray
    u: np.ndarray
    n: float
    r: float
    p: float
    p_drift: float                   # worst RELATIVE drift of p (p > 0 rays only)
    r_t: float
    steps: int = 0
    rejected: int = 0
    evals: int = 0
    crossings: list = field(default_factory=list)
    p_drift_abs: float = 0.0         # worst ABSOLUTE drift of p [m]; the metric for
                                     # a radial ray, where p == 0 and relative
                                     # drift is undefined

    @property
    def t_ns(self):
        return self.L_opt / C_LIGHT * 1e9

    def crossing(self, h_asl_m, tol=1e-3):
        for c in self.crossings:
            if abs(c.h_asl_m - h_asl_m) <= tol:
                return c
        return None

    def crossing_nearest(self, h_asl_m, point, tol=1e-3):
        """The crossing of that height whose position is closest to `point`.

        Needed for the reciprocity check: a ray that passed a perigee crosses the
        observer's radius twice (once on the way down, once at the observer), and
        the first crossing is the wrong one.
        """
        best = None
        for c in self.crossings:
            if abs(c.h_asl_m - h_asl_m) > tol:
                continue
            d = float(np.linalg.norm(c.x - point))
            if best is None or d < best[0]:
                best = (d, c)
        return None if best is None else best[1]


OBSERVER_ASL_M = 2944.0


def observer_position(h_obs_m=OBSERVER_ASL_M):
    """The observer sits on the +x axis (equatorial), so every ray lies in the
    x–z meridian plane when phi = 0 and the local frame is unambiguous."""
    return np.array([EARTH_RADIUS_M + h_obs_m, 0.0, 0.0])


def arrival_direction(theta_deg, phi_deg):
    """Photon propagation direction at the observer for an arrival zenith angle.

    Local frame at the observer: r_hat = +x (up), north = +z, east = +y, which is
    orthonormal and right handed.  theta < 90 goes into the sky, theta > 90 arrives
    from below the horizon, phi rotates within the local horizontal plane."""
    th = math.radians(theta_deg)
    ph = math.radians(phi_deg)
    r_hat = np.array([1.0, 0.0, 0.0])
    north = np.array([0.0, 0.0, 1.0])
    east = np.array([0.0, 1.0, 0.0])
    return -(math.cos(th) * r_hat + math.sin(th) * (math.cos(ph) * north
                                                    + math.sin(ph) * east))


class ExactTracer:
    """Adaptive RK4 on the ray equation, with L, L_opt and tau in the stages."""

    N = 8  # x(3), u(3), tau, L_opt   (L is the independent variable s itself)

    def __init__(self, atm, extinction=None, wavelength_nm=400.0, dispersion=False,
                 atol_pos=1e-4, atol_dir=1e-13, atol_tau=1e-3, rtol=1e-11,
                 h_max=20000.0, h_min=1e-3, safety=0.9, scale_frac=0.25):
        self.atm = (atm if is_model(atm)
                    else AtmFast(atm, extinction, wavelength_nm, dispersion))
        self.f_group = getattr(self.atm, "f_group", self.atm.f_phase)
        # atol_tau is deliberately loose (1e-3 in tau, i.e. ~0.4 % of a 0.26
        # optical depth): alpha is PIECEWISE CONSTANT per 1 km slab, so the RK4
        # local error estimator for tau is O(h) and pessimistic by orders of
        # magnitude; letting it set the step size costs a factor ~5 in steps for
        # accuracy that is not needed (the tau target is 0.99-1.01).  The
        # ACCURACY of tau is checked directly against the table's own column
        # rather than through the estimator - see tests/test_exact_tracer.py.
        self.atol = [atol_pos] * 3 + [atol_dir] * 3 + [atol_tau, atol_pos]
        self.rtol = [rtol] * self.N
        self.h_max = h_max
        self.h_min = h_min
        self.safety = safety
        self.scale_frac = scale_frac
        self.evals = 0
        self.steps = 0
        self.rejected = 0

    # ---- the right-hand side --------------------------------------------------
    def _rhs(self, y, dydt):
        atm = self.atm
        x0, y0, z0, u0, u1, u2 = y[0], y[1], y[2], y[3], y[4], y[5]
        r = math.sqrt(x0 * x0 + y0 * y0 + z0 * z0)
        h = r - EARTH_RADIUS_M
        inv_r = 1.0 / r
        N, dNdh = atm.N_and_dNdh(h)
        n = 1.0 + N * atm.f_phase
        dn = dNdh * atm.f_phase
        gx = dn * x0 * inv_r
        gy = dn * y0 * inv_r
        gz = dn * z0 * inv_r
        un = u0 * gx + u1 * gy + u2 * gz
        dydt[0] = u0
        dydt[1] = u1
        dydt[2] = u2
        dydt[3] = (gx - un * u0) / n
        dydt[4] = (gy - un * u1) / n
        dydt[5] = (gz - un * u2) / n
        dydt[6] = atm.alpha(h)          # geometric ds, matching the C++ chord route
        dydt[7] = 1.0 + N * self.f_group  # group optical path for timing
        self.evals += 1

    def _rk4(self, y, h):
        """One fixed-step RK4; returns the new state (a fresh list)."""
        k = [0.0] * self.N
        self._rhs(y, k)
        half = 0.5 * h
        y2 = [y[i] + half * k[i] for i in range(self.N)]
        k2 = [0.0] * self.N
        self._rhs(y2, k2)
        y3 = [y[i] + half * k2[i] for i in range(self.N)]
        k3 = [0.0] * self.N
        self._rhs(y3, k3)
        y4 = [y[i] + h * k3[i] for i in range(self.N)]
        k4 = [0.0] * self.N
        self._rhs(y4, k4)
        sixth = h / 6.0
        return [y[i] + sixth * (k[i] + 2.0 * k2[i] + 2.0 * k3[i] + k4[i])
                for i in range(self.N)]

    def _try_step(self, y, h):
        """Step doubling: returns (y_new, err_estimate, h_used). 11 rhs evals."""
        yf = self._rk4(y, h)
        yh = self._rk4(y, 0.5 * h)
        yh = self._rk4(yh, 0.5 * h)
        err = 0.0
        for i in range(self.N):
            scale = self.atol[i] + self.rtol[i] * abs(yh[i])
            err = max(err, abs(yh[i] - yf[i]) / 15.0 / scale)
        for i in range(self.N):                      # Richardson -> 5th order
            yh[i] += (yh[i] - yf[i]) / 15.0
        return yh, err

    def _grow(self, err):
        """Step-growth factor; err == 0 (an exactly reproduced step) means 'grow'."""
        if err <= 0.0:
            return 2.0
        return min(2.0, self.safety * err ** -0.2)

    def _limit(self, r):
        """Geometric step limiter: the local refractive scale height and the
        height above the ground.  No perigee special case is needed in s (see the
        module docstring); this only keeps the error control from starting out
        oversized near the dense air."""
        N, dNdh = self.atm.N_and_dNdh(r - EARTH_RADIUS_M)
        h_scale = (abs(N / dNdh) if dNdh != 0.0 and N > 0.0 else 1.0e7)
        return max(self.h_min, min(self.h_max, self.scale_frac * h_scale,
                                   0.5 * (r - EARTH_RADIUS_M - GROUND_ASL_M) + 1.0))


    @staticmethod
    def _r(y):
        return math.sqrt(y[0] * y[0] + y[1] * y[1] + y[2] * y[2])

    def trace(self, x0, u0, h_targets=(), max_path_m=3.0e6, max_steps=200000,
              ground_asl_m=GROUND_ASL_M, tol_radius_m=1.0e-4, record_all=False):
        """Integrate from x0 along u0.  Records the FIRST crossing of each target
        height in either direction (see the module docstring: for the backward
        control rays every target lies above the start, so the first crossing is
        the ascending one)."""
        atm = self.atm
        self.evals = 0
        self.steps = 0
        self.rejected = 0
        x0 = np.asarray(x0, float)
        u0 = np.asarray(u0, float)
        u0 = u0 / math.sqrt(float(u0 @ u0))
        y = [float(x0[0]), float(x0[1]), float(x0[2]),
             float(u0[0]), float(u0[1]), float(u0[2]), 0.0, 0.0]
        s = 0.0
        p0 = p_invariant(atm, x0, u0)
        r_t = turning_radius(atm, p0)
        p_drift = 0.0
        p_drift_abs = 0.0
        targets = sorted({float(v) for v in h_targets})
        r_tgt = [EARTH_RADIUS_M + v for v in targets]
        done = [False] * len(targets)
        crossings = []
        status = "max_steps"
        h = max(self.h_min, min(1.0, self._limit(self._r(y))))

        while self.steps < max_steps and s < max_path_m:
            r_pre = self._r(y)
            h = min(h, self._limit(r_pre))
            y_pre = y
            y_new, err = self._try_step(y_pre, h)
            if err > 1.0:
                self.rejected += 1
                h *= max(0.1, self.safety * err ** -0.2)
                continue
            self.steps += 1
            r_new = self._r(y_new)

            for k, rt in enumerate(r_tgt):                     # crossings
                if done[k]:
                    continue
                if (r_pre - rt) * (r_new - rt) <= 0.0:
                    # direction-agnostic bisection: keep a bracket whose ends
                    # straddle the target radius and shrink it
                    a, b = 0.0, h
                    ga = r_pre - rt
                    for _ in range(80):
                        mid = 0.5 * (a + b)
                        gm = self._r(self._rk4(y_pre, mid)) - rt
                        if (gm > 0.0) == (ga > 0.0):
                            a, ga = mid, gm
                        else:
                            b = mid
                        if b - a <= tol_radius_m:
                            break
                    hc = 0.5 * (a + b)
                    yc = self._rk4(y_pre, hc)
                    rc = self._r(yc)
                    crossings.append(Crossing(
                        h_asl_m=rt - EARTH_RADIUS_M, s=s + hc, L=s + hc,
                        L_opt=yc[7], tau=yc[6],
                        x=np.array(yc[0:3]), u=np.array(yc[3:6]),
                        n=1.0 + atm.N_and_dNdh(rc - EARTH_RADIUS_M)[0] * atm.f_phase,
                        r=rc))
                    if not record_all:
                        done[k] = True

            y = y_new
            s += h
            p_now = p_invariant(atm, y[0:3], y[3:6])
            p_drift_abs = max(p_drift_abs, abs(p_now - p0))
            if p0 > 0.0:
                p_drift = max(p_drift, abs(p_now - p0) / p0)
            h *= self._grow(err)

            if r_new <= EARTH_RADIUS_M + ground_asl_m:
                status = "ground"
                break
            if all(done) and targets:
                status = "ok"
                break
        else:
            status = "max_steps" if self.steps >= max_steps else "max_path"
        if not targets and status == "max_steps":
            status = "max_path" if s >= max_path_m else "ok"

        # Report the state at the HIGHEST crossing, not at the end of the last step:
        # the last step can overshoot the top target by kilometres up here (the error
        # control legitimately allows 20 km steps where the air is thin), and that
        # would pollute L, L_opt and tau with path that is not part of the ray.
        if crossings:
            top = max(crossings, key=lambda c: c.h_asl_m)
            y = [float(top.x[0]), float(top.x[1]), float(top.x[2]),
                 float(top.u[0]), float(top.u[1]), float(top.u[2]),
                 float(top.tau), float(top.L_opt)]
            s = top.s

        return RayResult(
            status=status, s=s, L=s, L_opt=y[7], tau=y[6],
            x=np.array(y[0:3]), u=np.array(y[3:6]),
            n=1.0 + atm.N_and_dNdh(self._r(y) - EARTH_RADIUS_M)[0] * atm.f_phase,
            r=self._r(y), p=p0, p_drift=p_drift, r_t=r_t,
            p_drift_abs=p_drift_abs,
            steps=self.steps, rejected=self.rejected, evals=self.evals,
            crossings=crossings)

    # ---- convenience ---------------------------------------------------------
    def trace_backward(self, theta_deg, phi_deg, h_targets=(), **kw):
        """Backward from the observer along −arrival_direction(theta, phi)."""
        return self.trace(observer_position(), -arrival_direction(theta_deg, phi_deg),
                          h_targets=h_targets, **kw)

    def reciprocity(self, theta_deg, phi_deg, h_prod_m, **kw):
        """Backward to h_prod, then forward from E with the reversed direction.

        Returns (d_rho_m, d_t_ps) or None if the backward ray never reaches
        h_prod.  d_rho is the distance from the forward ray's crossing of the
        observer's radius to the observer; d_t is the optical-path difference
        between the two traversals of the same geometric path.
        """
        back = self.trace_backward(theta_deg, phi_deg, h_targets=[h_prod_m], **kw)
        c = back.crossing(h_prod_m)
        if c is None:
            return None
        # The forward trace must be allowed to cross the observer's radius twice
        # (a perigee ray does: once far away on the way down, then at the
        # observer), so record every crossing and take the one nearest the
        # observer; bound the path generously but finitely.
        fwd = self.trace(c.x, -c.u, h_targets=[OBSERVER_ASL_M],
                         max_path_m=1.2 * back.L + 1000.0, record_all=True, **kw)
        c2 = fwd.crossing_nearest(OBSERVER_ASL_M, observer_position())
        if c2 is None:
            return None
        d_rho = float(np.linalg.norm(c2.x - observer_position()))
        d_t = abs(c2.L_opt - c.L_opt) / C_LIGHT * 1e12
        return d_rho, d_t


# ==== END ====




"""tbr/backward_table.py - the backward ray table (M4).

What this is
------------
A *table*, not a tracer.  For a spherically symmetric atmosphere every backward
ray is a plane curve with the Bouguer invariant `p = n(r) r sin(psi)`, and the
four quantities the control set needs are quadratures in the radial variable:

    dPhi/dr = p / (r sqrt(n^2 r^2 - p^2))        (the angle swept)
    dL/dr   = n r / sqrt(n^2 r^2 - p^2)          (geometric path)
    dL_opt/dr = n^2 r / sqrt(...)                (optical path; t = L_opt / c)
    dtau/dr = alpha n r / sqrt(...)              (optical depth)

`sqrt(n^2 r^2 - p^2)` vanishes at the perigee `r_t` (where `q = n r = p`) - the
1/sqrt(r - r_t) singularity.  The regularisation is the C++'s own
(`TangentPropagator.hpp`, transcribed here, never linked):

    q(r) = n(r) r,   v = sqrt(r - r_t),   B(v) = (q(r_t + v^2)^2 - p^2) / v^2
    B(0) = 2 p q'(r_t)   (series for v^2 < 1 m, direct form above)
    dPhi/dv = 2 p / [(r_t + v^2) sqrt(B)]        ds/dv = 2 q / sqrt(B)

One table, no branch flag
-------------------------
`p = q(r_obs) sin(theta)` is valid for every theta, and with `Psi(v) = INT_0^v`
the ray from the observer to a height h is

    Q_direct  = Psi_Q(v_h) - Psi_Q(v_obs)   (theta < 90: a direct climb)
    Q_grazing = Psi_Q(v_h) + Psi_Q(v_obs)   (theta > 90: down to the perigee and up)

so the same p-nodes and the same quadrature serve every angle; `sigma =
sign(cos theta)` only chooses which of the two stored combinations to read.  A
*formal* perigee below the ground - what a theta < 88.4 deg ray has, the model
being clamped to n = n(0) below 0 km - needs no special code at all.

Validity is analytic and separate: a theta < 90 ray ascends and is always valid;
a theta > 90 ray is valid iff its perigee is above the ground, `q(r_ground) < p`.
With q_ground/q_obs = 0.999609 that puts the refracted horizon at 91.602 deg (the
geometric value is 91.74 deg; the tracer agrees with 91.602).

Structure
---------
`n_p` p-nodes times `n_h` heights; the node count the convergence study reports is
`n_p * n_h` (500 / 1000 / 2000 / 4000 = 50 / 100 / 200 / 400 nodes at the ten
production heights).  Every stored value is an exact quadrature from the OBSERVER
to the height - never a difference of two *interpolated* large numbers, which is
what a naive "store Psi and subtract" table gets wrong near the horizon
(measured: a 43 % tau error at 87.8 deg / 3.5 km).

The p-nodes are placed ADAPTIVELY: start from a coarse grid, measure the
interpolation error at each interval's midpoint against the exact quadrature, and
bisect the worst interval until the node budget is spent.  A uniform grid cannot
do this job: Phi(theta) is peaked near grazing (a sqrt-type cusp at the horizon),
and uniform-in-cos(theta) is coarse exactly where it hurts (measured: 0.4 m at
30 deg and 27 km at 85 deg with 50 nodes).

STATUS (M4a, honest): the QUADRATURE is right and verified - at the table's own
nodes it reproduces a direct composite-Gauss evaluation to ~1e-9 relative, the
validity rule agrees with the tracer on every control cell (0 refusals, 0 false
accepts), and the vertical ray is exact to 3e-5 m.  What is NOT finished is the
interpolation across p for the GRAZING combination (sigma = +1, theta > 90): the
stored L, L_opt and tau are correct there (|dt| <= 0.18 ns, tau ratio 1.0000),
but Phi comes out with the wrong magnitude/sign for the h = 119.9 km cells
(measured: a 175 deg direction error, i.e. |drho| ~ 3e6 m, at every theta > 90
with h = 119.9 km, while the same cells at lower h are fine).  The L/Lopt/tau
correctness in the same cells says the bug is in the Phi path of the grazing
lookup (a stencil/range error in the xi coordinate), not in the physics.  Until
that is fixed the table must NOT be used as an M4 deliverable.
"""
from __future__ import annotations

import math

import numpy as np

from .atmosphere import EARTH_RADIUS_M
from .exact_tracer import C_LIGHT, GROUND_ASL_M, OBSERVER_ASL_M
from .model import model_label

__all__ = ["BackwardTable", "gauss_legendre", "lagrange4"]

_GAUSS = {}
QUANTITIES = ("Phi", "L", "Lopt", "tau")


def gauss_legendre(n):
    """Nodes and weights of the n-point Gauss-Legendre rule on [-1, 1]."""
    if n not in _GAUSS:
        _GAUSS[n] = np.polynomial.legendre.leggauss(n)
    return _GAUSS[n]


def lagrange4(xs, ys, x):
    """4-point Lagrange interpolation of ys(xs) at the scalar x."""
    n = len(xs)
    if n < 4:
        return float(np.interp(x, xs, ys))
    i = int(np.clip(np.searchsorted(xs, x) - 1, 0, n - 4))
    out = 0.0
    for k in range(4):
        w = 1.0
        for m in range(4):
            if m != k:
                w *= (x - xs[i + m]) / (xs[i + k] - xs[i + m])
        out += w * ys[i + k]
    return float(out)


class BackwardTable:
    """The backward table for one atmosphere model."""

    def __init__(self, model, extinction=None, wavelength_nm=400.0, n_p=100,
                 heights=None, h_top_m=119_900.0, n_gauss=8,
                 adaptive=False, observer_asl_m=OBSERVER_ASL_M,
                 ground_asl_m=GROUND_ASL_M):
        self.model = model
        self.label = model_label(model)
        self.extinction = extinction
        self.wavelength_nm = float(wavelength_nm)
        self.f_phase = float(getattr(model, "f_phase", 1.0))
        self.n_p = int(n_p)
        self.n_gauss = int(n_gauss)
        self.adaptive = bool(adaptive)
        self.r_obs = EARTH_RADIUS_M + float(observer_asl_m)
        self.r_ground = EARTH_RADIUS_M + float(ground_asl_m)
        self.h_top_m = float(h_top_m)
        self.r_top = EARTH_RADIUS_M + self.h_top_m
        if heights is None:
            raise ValueError("heights is required (the production heights)")
        self.heights = np.asarray(heights, float)
        self.n_h = int(self.heights.size)
        self.q_obs = self.q(self.r_obs)
        self.q_ground = self.q(self.r_ground)
        self.build_time_s = float("nan")
        self._build_nodes()
        self._build_values()

    # ---- the model ----------------------------------------------------------
    def N_derivs(self, r):
        """(N, dN/dr, d2N/dr2) at radius r - the model's own analytic forms."""
        return self.model.N_and_derivs(r - EARTH_RADIUS_M)

    def n_of(self, r):
        return 1.0 + self.f_phase * self.N_derivs(r)[0]

    def q(self, r):
        """q(r) = n(r) r, monotone increasing."""
        return self.n_of(r) * r

    def qp(self, r):
        N, d1, _ = self.N_derivs(r)
        return 1.0 + self.f_phase * (N + r * d1)

    def qpp(self, r):
        N, d1, d2 = self.N_derivs(r)
        return self.f_phase * (2.0 * d1 + r * d2)

    def alpha(self, r):
        """Extinction [1/m] at radius r; 0 without a table or above its top."""
        if self.extinction is None:
            return 0.0
        return self.extinction.alpha(self.wavelength_nm, r - EARTH_RADIUS_M)

    # ---- geometry -----------------------------------------------------------
    def turning_radius(self, p):
        """r_t solving q(r_t) = p.

        Below the ground q is linear (the model is clamped there), so the formal
        perigee is analytic; above it, bisection on the monotone q.
        """
        if p <= self.q(self.r_ground):
            return p / self.n_of(self.r_ground)
        lo, hi = self.r_ground, self.r_top
        for _ in range(200):
            mid = 0.5 * (lo + hi)
            if self.q(mid) < p:
                lo = mid
            else:
                hi = mid
            if hi - lo <= 1.0e-11 * hi:
                break
        return 0.5 * (lo + hi)

    def status(self, theta_deg):
        """'valid' if the ray reaches the heights, else 'ground-blocked'.

        A theta < 90 ray ascends from the observer and can never meet the ground
        (sigma = -1); a theta > 90 ray dips to its perigee first and is blocked
        unless q(r_ground) < p, i.e. r_t > r_ground.  That is what puts the
        refracted horizon at 91.602 deg.
        """
        th = math.radians(float(theta_deg))
        p = self.q_obs * math.sin(th)
        return "valid" if (math.cos(th) > 0.0 or p > self.q_ground) \
            else "ground-blocked"


    # ---- the regularised integrand ------------------------------------------
    def B(self, v, r_t, p):
        """B(v) = (q(r_t+v^2)^2 - p^2)/v^2, series near the turning point."""
        v2 = v * v
        if v2 < 1.0 and (r_t + v2) >= self.r_ground:
            qp = self.qp(r_t)
            qpp = self.qpp(r_t)
            return 2.0 * p * qp + (qp * qp + p * qpp) * v2
        qr = self.q(r_t + v2)
        return (qr * qr - p * p) / v2

    def _panel(self, v_a, v_b, r_t, p):
        """Gauss-Legendre over [v_a, v_b] -> (Phi, L, L_opt, tau) increments."""
        x, w = gauss_legendre(self.n_gauss)
        v = 0.5 * (v_b - v_a) * x + 0.5 * (v_a + v_b)
        jac = 0.5 * (v_b - v_a)
        r = r_t + v * v
        sq = np.sqrt([self.B(vv, r_t, p) for vv in v])
        q = np.array([self.q(rr) for rr in r])
        n = np.array([self.n_of(rr) for rr in r])
        a = np.array([self.alpha(rr) for rr in r])
        parts = (2.0 * p / (r * sq), 2.0 * q / sq, 2.0 * n * q / sq,
                 2.0 * a * q / sq)
        return tuple(float(jac * np.sum(w * d)) for d in parts)

    def _slab_v(self, v_lo, v_hi, r_t):
        """v of every extinction slab boundary inside (v_lo, v_hi)."""
        if self.extinction is None:
            return []
        out = []
        for h in self.extinction.heights_m:
            r = EARTH_RADIUS_M + float(h)
            if r_t < r < self.r_top:
                v = math.sqrt(r - r_t)
                if v_lo < v < v_hi:
                    out.append(v)
        return sorted(out)

    def integrate(self, r_t, p, v_a, v_b):
        """INT from v_a to v_b of the four integrands, split at the tau slabs."""
        if not (v_b > v_a):
            return (0.0, 0.0, 0.0, 0.0)
        edges = [v_a] + self._slab_v(v_a, v_b, r_t) + [v_b]
        acc = [0.0, 0.0, 0.0, 0.0]
        for a, b in zip(edges[:-1], edges[1:]):
            if b > a:
                inc = self._panel(a, b, r_t, p)
                for m in range(4):
                    acc[m] += inc[m]
        return tuple(acc)

    def quadrature(self, p, r_target):
        """(direct, grazing) four-quantity values from the observer to r_target.

        direct  = INT_{v_obs}^{v_h}, integrated over the physical range so that no
                  two large numbers are ever subtracted.
        grazing = INT_0^{v_h} + INT_0^{v_obs}, defined only when the perigee is
                  above the ground (r_t > r_ground); NaN otherwise, because a
                  theta > 90 ray with a sub-ground perigee does not exist.
        """
        r_t = self.turning_radius(p)
        v_obs = math.sqrt(max(self.r_obs - r_t, 0.0))
        v_h = math.sqrt(max(r_target - r_t, 0.0))
        direct = self.integrate(r_t, p, v_obs, v_h)
        if r_t > self.r_ground:
            leg_h = self.integrate(r_t, p, 0.0, v_h)
            leg_o = self.integrate(r_t, p, 0.0, v_obs)
            grazing = tuple(leg_h[m] + leg_o[m] for m in range(4))
        else:
            grazing = (float("nan"),) * 4
        return direct, grazing

    def _node_values(self, theta_native_deg):
        """{theta: (direct (n_h,4), grazing (n_h,4))} at the given nodes."""
        out = {}
        for th in theta_native_deg:
            p = self.q_obs * math.sin(math.radians(th))
            d = np.zeros((self.n_h, 4))
            g = np.zeros((self.n_h, 4))
            for j, h in enumerate(self.heights):
                dd, gg = self.quadrature(p, EARTH_RADIUS_M + h)
                d[j, :] = dd
                g[j, :] = gg
            out[float(th)] = (d, g)
        return out

    def _xi_of(self, theta_deg, r_h, sigma):
        """The path-extent coordinate of a (theta, h) cell."""
        p = self.q_obs * math.sin(math.radians(theta_deg))
        r_t = self.turning_radius(p)
        v_obs = math.sqrt(max(self.r_obs - r_t, 0.0))
        v_h = math.sqrt(max(r_h - r_t, 0.0))
        return v_h + sigma * v_obs

    def _gate_error(self, thetas, cache, theta_m):
        """Gate-normalised interpolation error at a candidate midpoint.

        The worst over the ten heights of max(|drho| / 1 cm, |dt| / 0.1 ns), using
        the same cubic-in-xi interpolation the lookup uses, for both the direct
        and (where it exists) the grazing combination.
        """
        p = self.q_obs * math.sin(math.radians(theta_m))
        r_t = self.turning_radius(p)
        worst = 0.0
        for sigma in (-1.0, 1.0):
            if sigma > 0.0 and r_t <= self.r_ground:
                continue
            xs = np.array([self._xi_of(th, EARTH_RADIUS_M + 0.0, sigma)
                           for th in thetas])
            for j, h in enumerate(self.heights):
                r_h = EARTH_RADIUS_M + h
                xi_nodes = np.array([self._xi_of(th, r_h, sigma) for th in thetas])
                order = np.argsort(xi_nodes)
                xs_o, xi_s = np.array(thetas)[order], xi_nodes[order]
                xi = self._xi_of(theta_m, r_h, sigma)
                exact = cache[theta_m][1 if sigma > 0 else 0][j]
                for m, gate in ((0, 0.01), (2, 0.1e-9 * C_LIGHT)):
                    if sigma > 0.0 and not np.isfinite(exact[m]):
                        continue
                    ys = np.array([cache[th][1 if sigma > 0 else 0][j][m]
                                   for th in thetas])[order]
                    if not np.all(np.isfinite(ys)):
                        continue
                    interp = lagrange4(xs_o, ys, xi)
                    err = abs(interp - exact[m])
                    if m == 0:
                        err *= r_h / 0.01                 # |drho| in units of 1 cm
                    else:
                        err /= 0.1e-9 * C_LIGHT          # |dt| in units of 0.1 ns
                    worst = max(worst, err)
        return worst

    def _build_nodes(self):
        """p-node placement in the native theta (0..90 deg) variable.

        Default: a graded explicit grid - 60 % of the nodes uniform over
        [0, theta_h] and 40 % over [theta_h, 90], where theta_h = 88.398 deg is
        the native angle of the refracted horizon.  That is where the physics
        changes fastest (the perigee sweeps the last 3 km of atmosphere in those
        1.6 deg).  `adaptive=True` instead bisects the interval with the largest
        measured gate-normalised interpolation error; it is available but not the
        default (it can collapse onto a degenerate sliver when the error metric
        is dominated by a single near-horizon cell).
        """
        import time
        t0 = time.time()
        theta_h = math.degrees(math.asin(self.q_ground / self.q_obs))
        if self.adaptive:
            thetas = [0.0, 10.0, 20.0, 30.0, 40.0, 50.0, 60.0, 70.0, 78.0, 84.0,
                      theta_h, 89.0, 90.0]
            thetas = sorted({min(90.0, max(0.0, t)) for t in thetas})
            cache = self._node_values(thetas)
            while len(thetas) < self.n_p:
                best, best_err = None, -1.0
                for a, b in zip(thetas[:-1], thetas[1:]):
                    if b - a < 1.0e-3:
                        continue
                    mid = 0.5 * (a + b)
                    if mid in cache:
                        continue
                    cache[mid] = self._node_values([mid])[mid]
                    err = self._gate_error(thetas, cache, mid)
                    if err > best_err:
                        best, best_err = mid, err
                if best is None:
                    break
                thetas = sorted(thetas + [best])
            self.node_cache = cache
        else:
            n2 = max(4, int(round(0.4 * self.n_p)))
            n1 = max(4, self.n_p - n2 + 1)
            th1 = list(np.linspace(0.0, theta_h, n1))
            th2 = list(np.linspace(theta_h, 90.0, n2 + 1))[1:]
            thetas = sorted(set(th1 + th2))
        self.n_p = len(thetas)
        self.theta_native_deg = np.array(thetas, float)
        self.p_nodes = self.q_obs * np.sin(np.radians(self.theta_native_deg))
        self.r_t_nodes = np.array([self.turning_radius(p) for p in self.p_nodes])
        self.build_time_s = time.time() - t0

    def _build_values(self):
        import time
        t0 = time.time()
        self.direct = np.zeros((self.n_p, self.n_h, 4))
        self.grazing = np.zeros((self.n_p, self.n_h, 4))
        for i, th in enumerate(self.theta_native_deg):
            key = float(th)
            if key in getattr(self, "node_cache", {}):
                d, g = self.node_cache[key]
            else:
                d, g = self._node_values([key])[key]
            self.direct[i] = d
            self.grazing[i] = g
        self.build_time_s += time.time() - t0
        return self

    @property
    def memory_bytes(self):
        return int(sum(a.nbytes for a in
                       (self.direct, self.grazing, self.p_nodes,
                        self.r_t_nodes, self.theta_native_deg)))


    # ---- lookup -------------------------------------------------------------
    def lookup(self, theta_deg, h_asl_m, phi_deg=0.0):
        """The table's answer for one (theta, phi, h).

        h must be one of the stored production heights (the gate is evaluated
        there); interpolation in h is an M5 extension.  `u_backward` is the
        propagation direction of the *backward* ray at E, the same convention the
        control set stores, so the direction residual is a plain angle between two
        unit vectors.
        """
        th = math.radians(float(theta_deg))
        p = self.q_obs * math.sin(th)
        sigma = 1.0 if math.cos(th) < 0.0 else -1.0
        r_h = EARTH_RADIUS_M + float(h_asl_m)
        j = int(np.argmin(np.abs(self.heights - float(h_asl_m))))
        if abs(self.heights[j] - float(h_asl_m)) > 1e-6:
            raise ValueError(f"h={h_asl_m} is not one of the stored heights "
                             f"{list(self.heights)}")
        valid = (sigma < 0.0 or p > self.q_ground) and (r_h <= self.r_top)
        r_t = self.turning_radius(p)
        out = {"theta_deg": float(theta_deg), "phi_deg": float(phi_deg),
               "h_asl_m": float(h_asl_m), "p": p, "r_t": r_t,
               "r_t_asl_m": r_t - EARTH_RADIUS_M, "sigma": sigma,
               "status": "valid" if valid else "ground-blocked",
               "valid": bool(valid)}
        if not valid:
            return out
        arr = self.grazing if sigma > 0.0 else self.direct
        xi_nodes = np.array([self._xi_of(t, r_h, sigma)
                             for t in self.theta_native_deg])
        xi = self._xi_of(theta_deg, r_h, sigma)
        keep = (self.r_t_nodes > self.r_ground) if sigma > 0.0 \
            else np.ones(self.n_p, bool)
        order = np.argsort(xi_nodes[keep])
        xs = xi_nodes[keep][order]
        ys = arr[keep][order, j, :]
        vals = {name: lagrange4(xs, ys[:, m], xi)
                for m, name in enumerate(QUANTITIES)}
        phi = math.radians(float(phi_deg))
        rhat = np.array([1.0, 0.0, 0.0])
        t_hat = np.array([0.0, math.sin(phi), math.cos(phi)])
        Phi = vals["Phi"]
        E = r_h * (math.cos(Phi) * rhat + math.sin(Phi) * t_hat)
        rhat_E = E / r_h
        t_E = t_hat - float(t_hat @ rhat_E) * rhat_E
        t_E = t_E / float(np.linalg.norm(t_E))
        sinpsi = min(1.0, p / self.q(r_h))
        cospsi = math.sqrt(max(0.0, 1.0 - sinpsi * sinpsi))
        u_back = cospsi * rhat_E + sinpsi * t_E       # ascending at every h
        out.update(vals)
        out.update(E=E, rho=r_h, x=E[0], y=E[1], z=E[2],
                   u_backward=u_back, u_photon=-u_back,
                   t_ns=vals["Lopt"] / C_LIGHT * 1e9)
        return out

    def direction_at_E(self, theta_deg, h_asl_m):
        """The backward-ray unit direction at E, without building the position."""
        return self.lookup(theta_deg, h_asl_m)["u_backward"]

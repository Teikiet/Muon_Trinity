"""Experimental upward backward-ray table (M4b).

Radial quadrature uses v = sqrt(r - r_t) to regularise the perigee.
Direct rays use Chebyshev nodes in cos(theta); grazing rays use Chebyshev
nodes in sqrt(cos(theta) - cos(theta_limit)). The pieces meet at 90 degrees
and use separate four-point Lagrange stencils.
Queries beyond the ground-reach limit or the node range are refused. Source
heights can be stored nodes or between them. An optional downward table handles the initial
descending leg with a separately configured quadrature order. Interpolation
between-height lookups use the existing height nodes. The full gate is not yet met.
"""
from __future__ import annotations

import math

import numpy as np

from .atmosphere import EARTH_RADIUS_M
from .exact_tracer import C_LIGHT, GROUND_ASL_M, OBSERVER_ASL_M
from .model import model_label

__all__ = ["BackwardTable", "DownwardTable", "gauss_legendre", "lagrange4"]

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
                 ground_asl_m=GROUND_ASL_M, downward_heights=None,
                 downward_n_p=None, downward_n_gauss=16, build_values=True):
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
        if build_values:
            self._build_values()
        else:
            # Values left for the caller to fill (e.g. tbr/backward_table_numba.py).  This is what
            # makes a dedicated table per photon affordable: the Python build costs 10-25 s at
            # n_p=500, and even at n_p=4 the constructor pays a few hundred milliseconds.
            self.direct = np.empty((self.n_p, self.n_h, 4))
            self.grazing = np.empty((self.n_p, self.n_h, 4))
        self.downward = None
        if downward_heights is not None:
            self.downward = DownwardTable(
                model, extinction, wavelength_nm, n_p=downward_n_p or n_p,
                heights=downward_heights, n_gauss=downward_n_gauss,
                observer_asl_m=observer_asl_m, ground_asl_m=ground_asl_m)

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
            if hi - lo <= 2.0e-9:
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
        if r_t >= self.r_ground - 2.0e-9:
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
        """Build endpoint-inclusive Chebyshev nodes in the signed-angle coordinate."""
        import time
        t0 = time.time()
        if self.adaptive:
            raise ValueError("adaptive node placement is not supported")
        if self.n_p < 4:
            raise ValueError("at least four nodes are required")
        # The primary model supplies the ground-reach limit. q is monotone,
        # so the invariant gives the same tight root without iterative angle search.
        self.cos_limit = -math.sqrt(max(0.0, 1.0 - (self.q_ground / self.q_obs)**2))
        k = np.arange(self.n_p)
        edge = (1.0 - np.cos(np.pi * k / (self.n_p - 1))) / 2.0
        self.u_nodes = edge
        self.w_nodes = math.sqrt(-self.cos_limit) * edge
        self.direct_theta_deg = np.degrees(np.arccos(self.u_nodes))
        self.grazing_theta_deg = np.degrees(np.arccos(
            np.clip(self.cos_limit + self.w_nodes**2, -1.0, 1.0)))
        self.grazing_theta_deg[-1] = 90.0
        self.build_time_s = time.time() - t0

    def _build_values(self):
        import time
        t0 = time.time()
        self.direct = np.empty((self.n_p, self.n_h, 4))
        self.grazing = np.empty((self.n_p, self.n_h, 4))
        for piece, coords, output in (("direct", self.u_nodes, self.direct),
                                      ("grazing", self.w_nodes, self.grazing)):
            for i, x in enumerate(coords):
                cos_theta = x if piece == "direct" else self.cos_limit + x*x
                p = self.q_obs * math.sqrt(max(0.0, 1.0 - cos_theta*cos_theta))
                if piece == "grazing" and i == 0:
                    p = self.q_ground
                for j, h in enumerate(self.heights):
                    direct, grazing = self.quadrature(p, EARTH_RADIUS_M + h)
                    output[i, j] = direct if piece == "direct" else grazing
        # A common directly computed node at 90 degrees.
        self.grazing[-1] = self.direct[0]
        self.build_time_s += time.time() - t0
        return self

    @property
    def memory_bytes(self):
        size = sum(a.nbytes for a in (self.direct, self.grazing, self.u_nodes,
                                       self.w_nodes, self.direct_theta_deg,
                                       self.grazing_theta_deg))
        return int(size + (self.downward.memory_bytes if self.downward is not None else 0))


    # ---- lookup -------------------------------------------------------------
    def lookup(self, theta_deg, h_asl_m, phi_deg=0.0):
        """The table's answer for one (theta, phi, h).

        Exact stored heights retain the original angular lookup. Between heights,
        a stored-height answer is corrected by the intervening ray segment.
        `u_backward` is the
        propagation direction of the *backward* ray at E, the same convention the
        control set stores, so the direction residual is a plain angle between two
        unit vectors.
        """
        if float(h_asl_m) < self.r_ground - EARTH_RADIUS_M:
            return {"valid": False, "status": "ground-blocked"}
        if float(h_asl_m) < self.r_obs - EARTH_RADIUS_M:
            if self.downward is None:
                return {"valid": False, "status": "outside-table"}
            return self.downward.lookup(theta_deg, h_asl_m, phi_deg)
        h = float(h_asl_m)
        if h < self.heights[0] or h > self.heights[-1]:
            return {"valid": False, "status": "outside-table"}
        j = int(np.argmin(np.abs(self.heights - h)))
        if abs(self.heights[j] - h) > 1e-6:
            return self._lookup_between_heights(theta_deg, h, phi_deg, downward=False)
        th = math.radians(float(theta_deg))
        p = self.q_obs * math.sin(th)
        sigma = 1.0 if math.cos(th) < 0.0 else -1.0
        r_h = EARTH_RADIUS_M + h
        valid = (sigma < 0.0 or p > self.q_ground) and (r_h <= self.r_top)
        r_t = self.turning_radius(p)
        out = {"theta_deg": float(theta_deg), "phi_deg": float(phi_deg),
               "h_asl_m": float(h_asl_m), "p": p, "r_t": r_t,
               "r_t_asl_m": r_t - EARTH_RADIUS_M, "sigma": sigma,
               "status": "valid" if valid else "ground-blocked",
               "valid": bool(valid)}
        if not valid:
            return out
        if float(theta_deg) <= 90.0:
            xs, ys, x, piece = self.u_nodes, self.direct[:, j, :], math.cos(th), "direct"
            if float(theta_deg) == 90.0:
                x = 0.0
        else:
            delta = math.cos(th) - self.cos_limit
            if delta < 0.0:
                out.update(status="outside-table", valid=False)
                return out
            xs, ys, x, piece = self.w_nodes, self.grazing[:, j, :], math.sqrt(delta), "grazing"
        if not (xs[0] <= x <= xs[-1]):
            out.update(status="outside-table", valid=False)
            return out
        out["piece"] = piece
        if x == xs[0]:
            values = ys[0]
        elif x == xs[-1]:
            values = ys[-1]
        else:
            values = [lagrange4(xs, ys[:, m], x) for m in range(4)]
        vals = dict(zip(QUANTITIES, values))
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

    def _lookup_between_heights(self, theta_deg, h, phi_deg, downward):
        """Correct a stored-height lookup by the intervening physical segment."""
        theta = float(theta_deg)
        if h < self.heights[0] or h > self.heights[-1]:
            return {'valid': False, 'status': 'outside-table'}
        p = self.q_obs * math.sin(math.radians(theta))
        if downward:
            if theta <= 90. or p > self.q(EARTH_RADIUS_M+h):
                return {'valid': False, 'status': 'unreachable', 'piece': 'downward'}
            if theta > self.theta_max_deg:
                return {'valid': False, 'status': 'outside-table', 'piece': 'downward'}
        elif not self.status(theta) == 'valid':
            return {'valid': False, 'status': 'ground-blocked'}
        i = int(np.searchsorted(self.heights, h)-1)
        if i < 0 or i >= len(self.heights)-1:
            return {'valid': False, 'status': 'outside-table'}
        sample = [self.lookup(theta, float(x), phi_deg) for x in self.heights]
        anchors = [j for j, row in enumerate(sample) if row['valid']]
        if not anchors:
            return {'valid': False, 'status': 'outside-table'}
        j = min(anchors, key=lambda k: abs(self.heights[k]-h))
        anchor = sample[j]
        rt = self.turning_radius(p)
        v0 = math.sqrt(max(0., EARTH_RADIUS_M+min(h,self.heights[j])-rt))
        v1 = math.sqrt(max(0., EARTH_RADIUS_M+max(h,self.heights[j])-rt))
        # Upward optical path grows with height; downward path shrinks.
        delta = (self._downward_integrate(rt,p,v0,v1) if downward else
                 self.integrate(rt,p,v0,v1))
        sign = (1. if h < self.heights[j] else -1.) if downward else (
               1. if h > self.heights[j] else -1.)
        values = [anchor[name]+sign*dv for name,dv in zip(QUANTITIES,delta)]
        method = 'stored-node-physical-segment'
        vals = dict(zip(QUANTITIES,values))
        phi=math.radians(float(phi_deg));radial=np.array([1.,0.,0.])
        tangent=np.array([0.,math.sin(phi),math.cos(phi)])
        rh=EARTH_RADIUS_M+h
        E=rh*(math.cos(vals['Phi'])*radial+math.sin(vals['Phi'])*tangent)
        rhat=E/rh;that=tangent-float(tangent@rhat)*rhat;that/=np.linalg.norm(that)
        sinpsi=min(1.,p/self.q(rh));cospsi=math.sqrt(max(0.,1.-sinpsi*sinpsi))
        u=(-cospsi if downward else cospsi)*rhat+sinpsi*that
        result={'theta_deg':theta,'phi_deg':float(phi_deg),'h_asl_m':h,
                'valid':True,'status':'valid','piece':'downward' if downward else
                ('direct' if theta<=90. else 'grazing'), 'height_method':method,
                'E':E,'u_backward':u,'u_photon':-u,'p':p,'t_ns':vals['Lopt']/C_LIGHT*1e9}
        result.update(vals)
        if not downward:
            rt=self.turning_radius(p)
            result.update(rho=rh,x=E[0],y=E[1],z=E[2],r_t=rt,r_t_asl_m=rt-EARTH_RADIUS_M,
                          sigma=1. if math.cos(math.radians(theta))<0 else -1.)
        return result

    def direction_at_E(self, theta_deg, h_asl_m):
        """The backward-ray unit direction at E, without building the position."""
        return self.lookup(theta_deg, h_asl_m)["u_backward"]


class DownwardTable(BackwardTable):
    """Experimental pre-perigee downward rays, at supplied source heights.

    Each height has its own critical-angle endpoint and Chebyshev grid in
    sqrt(cos(theta_c) - cos(theta)). Heights between nodes are not supported.
    """

    def __init__(self, model, extinction=None, wavelength_nm=400.0, n_p=500,
                 heights=None, theta_max_deg=95.0, n_gauss=16,
                 observer_asl_m=OBSERVER_ASL_M, ground_asl_m=GROUND_ASL_M,
                 critical_cosines=None, quadrature_mode="adaptive",
                 quadrature_rtol=1e-12, sea_gap_fix=True, build_values=True):
        import time
        if heights is None:
            raise ValueError('downward heights are required')
        self.model, self.extinction = model, extinction
        self.label = model_label(model)
        self.wavelength_nm = float(wavelength_nm)
        self.f_phase = float(getattr(model, 'f_phase', 1.0))
        self.n_p, self.n_gauss = int(n_p), int(n_gauss)
        if quadrature_mode not in ("adaptive", "legacy"):
            raise ValueError("unknown downward quadrature mode")
        self.quadrature_mode = quadrature_mode
        self.quadrature_rtol = float(quadrature_rtol)
        self.sea_gap_fix = bool(sea_gap_fix)
        if self.n_p < 4:
            raise ValueError('at least four nodes are required')
        self.heights = np.asarray(heights, float)
        self.n_h = len(self.heights)
        if np.any(self.heights < ground_asl_m) or np.any(self.heights >= observer_asl_m):
            raise ValueError('downward heights must be between ground and observer')
        self.r_obs = EARTH_RADIUS_M + observer_asl_m
        self.r_ground = EARTH_RADIUS_M + ground_asl_m
        self.h_top_m = float(observer_asl_m)
        self.r_top = self.r_obs
        self.q_obs, self.q_ground = self.q(self.r_obs), self.q(self.r_ground)
        self.theta_max_deg = float(theta_max_deg)
        start = time.time()
        if critical_cosines is not None:
            critical_cosines = np.asarray(critical_cosines, float)
            if critical_cosines.shape != (self.n_h,):
                raise ValueError("critical_cosines must match the heights")
        self.cos_critical = np.empty(self.n_h)
        self.xi_nodes = np.empty((self.n_h, self.n_p))
        self.values = np.empty((self.n_h, self.n_p, 4))
        edge = (1.0 - np.cos(np.pi * np.arange(self.n_p)/(self.n_p-1))) / 2.0
        for j, h in enumerate(self.heights):
            r_h = EARTH_RADIUS_M + h
            q_h = self.q(r_h)
            self.cos_critical[j] = (-math.sqrt(max(0., 1. - (q_h/self.q_obs)**2))
                                    if critical_cosines is None else critical_cosines[j])
            xi_max = math.sqrt(self.cos_critical[j] - math.cos(math.radians(self.theta_max_deg)))
            self.xi_nodes[j] = xi_max * edge
            if not build_values:
                continue
            for i, xi in enumerate(self.xi_nodes[j]):
                cos_theta = self.cos_critical[j] - xi*xi
                p = self.q_obs * math.sqrt(max(0., 1. - cos_theta*cos_theta))
                r_t = self.turning_radius(p)
                ground_gap = (self.sea_level_gap(xi, self.cos_critical[j]) if self.quadrature_mode == "adaptive" and self.sea_gap_fix
                              and h == 0.0 and self.r_ground == EARTH_RADIUS_M else None)
                if i == 0:
                    p, r_t = q_h, r_h
                v_h = math.sqrt(ground_gap) if ground_gap is not None else math.sqrt(max(0., r_h-r_t))
                v_obs = (math.sqrt(self.r_obs-self.r_ground+ground_gap) if ground_gap is not None
                         else math.sqrt(max(0., self.r_obs-r_t)))
                try:
                    self.values[j, i] = (self._downward_integrate(r_t, p, v_h, v_obs, ground_gap=ground_gap)
                                         if self.quadrature_mode == "adaptive" else
                                         self.integrate(r_t, p, v_h, v_obs))
                except ArithmeticError as exc:
                    raise ArithmeticError(f"downward node h={h}, index={i}, xi={xi}: {exc}") from exc
        self.build_time_s = time.time() - start

    def sea_level_gap(self, xi, cos_critical=None):
        """Formal ground-to-turning gap, without subtracting Earth-scale radii."""
        cc = (-math.sqrt(max(0.0, 1.0-(self.q_ground/self.q_obs)**2))
              if cos_critical is None else float(cos_critical))
        z = float(xi)*float(xi)
        d = self.q_obs*self.q_obs*z*(z-2.0*cc)
        cos_theta = cc-z
        p = self.q_obs*math.sqrt(max(0.0, 1.0-cos_theta*cos_theta))
        return d/((self.q_ground+p)*self.n_of(self.r_ground))

    def _downward_edges(self, r_t, v_lo, v_hi):
        """All spline and extinction boundaries strictly inside the ray leg."""
        altitudes = list(getattr(self.model, "alt_km", ()))
        heights = [1000.0 * h for h in altitudes]
        if self.extinction is not None:
            heights.extend(self.extinction.heights_m)
        heights.append(self.r_ground - EARTH_RADIUS_M)
        edges = [v_lo, v_hi]
        for h in heights:
            delta = EARTH_RADIUS_M + float(h) - r_t
            if delta > 0:
                v = math.sqrt(delta)
                if v_lo < v < v_hi:
                    edges.append(v)
        return sorted(set(edges))

    def _downward_integrate(self, r_t, p, v_lo, v_hi, ground_gap=None):
        """Adaptive Gauss-Kronrod, on physical panels, with stable q differences.

        A formal turning point below the ground is only a coordinate origin;
        the integrated segment starts at the source height, at or above ground.
        """
        from scipy.integrate import quad
        from functools import lru_cache
        import bisect
        h_t = -ground_gap if ground_gap is not None else r_t - EARTH_RADIUS_M
        n_t = self.model.N0 if h_t <= 0 else self.N_derivs(r_t)[0]
        knots = self.model.alt_km
        def spline_delta(h, v2):
            """Difference of cubic spline values without subtracting large logs."""
            base = max(0.0, h_t)
            if h <= base and not (h_t >= 0 and v2 > 0):
                return 0.0
            cursor = base
            result = 0.0
            while cursor < h or (cursor == base == h and h_t >= 0 and v2 > 0):
                k = min(max(bisect.bisect_right(knots, cursor*1e-3)-1, 0), len(knots)-2)
                left, right = knots[k], knots[k+1]
                end = min(h, right*1000.0)
                x = cursor*1e-3-left
                if cursor == base and end == h and h_t >= 0:
                    dx = v2*1e-3
                else:
                    dx = (end-cursor)*1e-3
                y = x+dx
                width = right-left
                c0, c1 = self.model.c[k], self.model.c[k+1]
                slope = ((self.model.lnN[k+1]-self.model.lnN[k])/width
                         - width*(2*c0+c1)/3.0)
                cubic = (c1-c0)/(3.0*width)
                result += dx*(slope+c0*(x+y)+cubic*(x*x+x*y+y*y))
                if end >= h:
                    break
                cursor = end
            return result
        def integrand(v):
            v2 = v*v
            h = max(0.0, math.fsum((h_t, v2)))
            dn = n_t*math.expm1(spline_delta(h, v2))
            radius = EARTH_RADIUS_M + h
            dq_per_v2 = 1.0 + self.f_phase*n_t + radius*self.f_phase*dn/v2
            dq = dq_per_v2*v2
            b = dq_per_v2*(2.0*p + dq)
            if b <= 0.0:
                raise ArithmeticError(f"nonpositive downward integrand B: {b}")
            n = 1.0 + self.f_phase*(n_t+dn)
            q = p+dq
            ds = 2.0*q/math.sqrt(b)
            return np.array([2.0*p/(radius*math.sqrt(b))*EARTH_RADIUS_M,
                             ds, n*ds, self.alpha(radius)*ds*1e4])
        accum = np.zeros(4)
        if ground_gap is None:
            edges = self._downward_edges(r_t, v_lo, v_hi)
        else:
            heights = [1000.0*h for h in self.model.alt_km]
            if self.extinction is not None:
                heights.extend(self.extinction.heights_m)
            edges = [v_lo, v_hi]
            for h in heights:
                v = math.sqrt(ground_gap+float(h))
                if v_lo < v < v_hi:
                    edges.append(v)
            edges = sorted(set(edges))
            # The first panel resolves the physical ground endpoint.  Its end
            # follows the existing v coordinate and leaves the xi grid intact.
            first_end = max(16.0*v_lo, 1.0)
            if v_lo > 0.0 and first_end < edges[1]:
                edges.insert(1, first_end)
        for panel, (lo, hi) in enumerate(zip(edges[:-1], edges[1:])):
            # QUADPACK's scalar adaptive Gauss-Kronrod estimator can reach the
            # requested tolerance here when the vector estimator reports a
            # roundoff stop. Share equal abscissae across the four components.
            cached = lru_cache(maxsize=4096)(integrand)
            for component in range(4):
                panel_abs = (self.quadrature_rtol*abs(cached((lo+hi)*0.5)[component])*(hi-lo)*0.1
                             if ground_gap is not None and panel == 0 else 0.0)
                result = quad(lambda v: cached(v)[component], lo, hi,
                              epsabs=panel_abs, epsrel=self.quadrature_rtol,
                              limit=200, full_output=1)
                if len(result) != 3:
                    raise ArithmeticError(f"downward quadrature failed on [{lo}, {hi}], "
                                          f"component={component}: {result[3]}; "
                                          f"error={result[1]}")
                accum[component] += result[0]
        accum[0] /= EARTH_RADIUS_M
        accum[3] /= 1e4
        return tuple(accum)

    @property
    def memory_bytes(self):
        return self.values.nbytes + self.xi_nodes.nbytes + self.cos_critical.nbytes

    def lookup(self, theta_deg, h_asl_m, phi_deg=0.0):
        theta, h = float(theta_deg), float(h_asl_m)
        out = {'theta_deg': theta, 'phi_deg': float(phi_deg), 'h_asl_m': h,
               'valid': False, 'status': 'unreachable', 'piece': 'downward'}
        if h < self.r_ground-EARTH_RADIUS_M:
            out['status'] = 'ground-blocked'
            return out
        if h < self.heights[0] or h > self.heights[-1]:
            out['status'] = 'outside-table'
            return out
        j = int(np.argmin(abs(self.heights-h)))
        if abs(self.heights[j]-h) > 1e-6:
            return self._lookup_between_heights(theta, h, phi_deg, downward=True)
        cos_theta = math.cos(math.radians(theta))
        delta = self.cos_critical[j] - cos_theta
        if theta <= 90. or delta < 0.:
            return out
        xi = math.sqrt(delta)
        xs = self.xi_nodes[j]
        if not (xs[0] <= xi <= xs[-1]):
            out['status'] = 'outside-table'
            return out
        if xi == xs[0]:
            values = self.values[j, 0]
        elif xi == xs[-1]:
            values = self.values[j, -1]
        else:
            values = [lagrange4(xs, self.values[j, :, m], xi) for m in range(4)]
        vals = dict(zip(QUANTITIES, values))
        phi = math.radians(phi_deg)
        radial = np.array([1., 0., 0.])
        tangent = np.array([0., math.sin(phi), math.cos(phi)])
        r_h = EARTH_RADIUS_M + h
        E = r_h*(math.cos(vals['Phi'])*radial + math.sin(vals['Phi'])*tangent)
        rhat = E/r_h
        t_hat = tangent - float(tangent @ rhat)*rhat
        t_hat /= np.linalg.norm(t_hat)
        p = self.q_obs * math.sin(math.radians(theta))
        sinpsi = min(1., p/self.q(r_h))
        u_back = -math.sqrt(max(0., 1.-sinpsi*sinpsi))*rhat + sinpsi*t_hat
        out.update(vals)
        out.update(valid=True, status='valid', E=E, u_backward=u_back,
                   u_photon=-u_back, p=p, t_ns=vals['Lopt']/C_LIGHT*1e9)
        return out

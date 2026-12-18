"""Numba build for BackwardTable: the per-node quadrature, compiled.

The Python build in `backward_table.py` runs `n_p x n_h x 2` quadratures, each a Python loop
over ~50 extinction-slab panels x `n_gauss` points with a spline evaluation per point.  At
`n_p=500`, `n_h=1` that is ~400 000 spline evaluations per table - measured 12-29 s per build,
which is what made the M5b map sample (974 photons, one dedicated table each) take ~18 min on
16 cores.

This module compiles exactly that loop (njit + prange over the nodes).  The table OBJECT stays
the Python one: `lookup`, the between-height correction and the refusal rules are untouched, so
only the expensive `direct` / `grazing` arrays come from here:

    tab = BackwardTable(model, extinction=ex, n_p=500, heights=[h], observer_asl_m=ho)
    tab.direct, tab.grazing = build_values_numba(tab)

`tests/test_m5b_numba_build.py` checks those arrays against the Python build on the same tables.

Only the PRIMARY model (the 50-node spline, denominator 3, analytic slope) is supported - that is
what every M5b number uses.  The production model (10 m stepped slope) would need its own kernel.
"""
from __future__ import annotations

import math

import numpy as np
from numba import njit, prange

from .atmosphere import EARTH_RADIUS_M
from .backward_table import gauss_legendre

__all__ = ["build_values_numba", "build_values_numba_downward", "numba_available",
           "KERNEL_VERSION"]

KERNEL_VERSION = "m5b-1"
SPLINE_DENOMINATOR = 3.0          # the primary model's denominator (model.py)


def numba_available():
    try:
        import numba  # noqa: F401
        return True
    except Exception:                     # pragma: no cover
        return False


# --------------------------------------------------------------------------- model kernels
@njit(cache=True, inline="always")
def _spline_S(alt, lnN, c, x_km):
    """(S, dS/dh [1/m], d2S/dh2 [1/m2]) of the primary spline at height x_km."""
    n = alt.size
    i2 = np.searchsorted(alt, x_km, side="right")
    if i2 < 1:
        i2 = 1
    elif i2 > n - 1:
        i2 = n - 1
    i1 = i2 - 1
    x1 = alt[i1]
    x2 = alt[i2]
    hw = x2 - x1
    a = (x2 - x_km) / hw
    b = (x_km - x1) / hw
    y1 = lnN[i1]
    y2 = lnN[i2]
    c1 = c[i1]
    c2 = c[i2]
    s = (a * y1 + b * y2
         + ((a * a * a - a) * c1 + (b * b * b - b) * c2) * (hw * hw) / SPLINE_DENOMINATOR)
    ds_km = ((y2 - y1) / hw
             + hw / SPLINE_DENOMINATOR * (-(3.0 * a * a - 1.0) * c1 + (3.0 * b * b - 1.0) * c2))
    d2s_km2 = 2.0 * (a * c1 + b * c2)
    return s, ds_km * 1.0e-3, d2s_km2 * 1.0e-6


@njit(cache=True, inline="always")
def _N_derivs(alt, lnN, c, top_m, N0, h_m):
    """(N, dN/dh, d2N/dh2) with the primary model's above/below-grid policy."""
    if h_m <= 0.0:
        return N0, 0.0, 0.0
    if h_m >= top_m:
        return 0.0, 0.0, 0.0
    s, ds, d2s = _spline_S(alt, lnN, c, h_m * 1.0e-3)
    N = math.exp(s)
    return N, N * ds, N * (d2s + ds * ds)


@njit(cache=True, inline="always")
def _q(r, alt, lnN, c, top_m, N0, fph):
    N, _, _ = _N_derivs(alt, lnN, c, top_m, N0, r - EARTH_RADIUS_M)
    return (1.0 + fph * N) * r


@njit(cache=True, inline="always")
def _qp(r, alt, lnN, c, top_m, N0, fph):
    N, d1, _ = _N_derivs(alt, lnN, c, top_m, N0, r - EARTH_RADIUS_M)
    return 1.0 + fph * (N + r * d1)


@njit(cache=True, inline="always")
def _qpp(r, alt, lnN, c, top_m, N0, fph):
    N, d1, d2 = _N_derivs(alt, lnN, c, top_m, N0, r - EARTH_RADIUS_M)
    return fph * (2.0 * d1 + r * d2)


@njit(cache=True, inline="always")
def _alpha(lam, h_m, wl, hs, aslab, n_slab):
    """Extinction [1/m]: per-slab, lambda-interpolated, clamped - as Extinction.alpha."""
    i2 = np.searchsorted(wl, lam, side="right")
    if i2 < 1:
        i2 = 1
    elif i2 > wl.size - 1:
        i2 = wl.size - 1
    i1 = i2 - 1
    if i1 < 0:
        i1 = 0
    span = wl[i2] - wl[i1]
    t = 0.0 if span == 0.0 else (lam - wl[i1]) / span
    k2 = np.searchsorted(hs, h_m, side="right")
    if k2 < 1:
        k2 = 1
    elif k2 > hs.size - 1:
        k2 = hs.size - 1
    k = k2 - 1
    if k < 0:
        k = 0
    elif k > n_slab - 1:
        k = n_slab - 1
    a = aslab[i1, k] + t * (aslab[i2, k] - aslab[i1, k])
    return a if a > 0.0 else 0.0


@njit(cache=True)
def _turning_radius(p, r_ground, r_top, alt, lnN, c, top_m, N0, fph):
    """r_t with q(r_t) = p, exactly as BackwardTable.turning_radius."""
    if p <= _q(r_ground, alt, lnN, c, top_m, N0, fph):
        N, _, _ = _N_derivs(alt, lnN, c, top_m, N0, r_ground - EARTH_RADIUS_M)
        return p / (1.0 + fph * N)
    lo = r_ground
    hi = r_top
    for _ in range(200):
        mid = 0.5 * (lo + hi)
        if _q(mid, alt, lnN, c, top_m, N0, fph) < p:
            lo = mid
        else:
            hi = mid
        if hi - lo <= 2.0e-9:
            break
    return 0.5 * (lo + hi)


@njit(cache=True, inline="always")
def _B(v, r_t, p, r_ground, alt, lnN, c, top_m, N0, fph):
    """(q(r_t+v^2)^2 - p^2)/v^2, with the series near the turning point."""
    v2 = v * v
    if v2 < 1.0 and (r_t + v2) >= r_ground:
        qp_ = _qp(r_t, alt, lnN, c, top_m, N0, fph)
        qpp_ = _qpp(r_t, alt, lnN, c, top_m, N0, fph)
        return 2.0 * p * qp_ + (qp_ * qp_ + p * qpp_) * v2
    qr = _q(r_t + v2, alt, lnN, c, top_m, N0, fph)
    return (qr * qr - p * p) / v2


@njit(cache=True)
def _panel(v_a, v_b, r_t, p, r_ground, alt, lnN, c, top_m, N0, fph, lam, wl, hs, aslab,
           n_slab, gx, gw, out):
    """Gauss-Legendre over [v_a, v_b] -> (Phi, L, L_opt, tau) increments in `out`."""
    jac = 0.5 * (v_b - v_a)
    mid = 0.5 * (v_a + v_b)
    a0 = 0.0
    a1 = 0.0
    a2 = 0.0
    a3 = 0.0
    for k in range(gx.size):
        v = jac * gx[k] + mid
        r = r_t + v * v
        sq = math.sqrt(_B(v, r_t, p, r_ground, alt, lnN, c, top_m, N0, fph))
        q = _q(r, alt, lnN, c, top_m, N0, fph)
        N = _N_derivs(alt, lnN, c, top_m, N0, r - EARTH_RADIUS_M)[0]
        n = 1.0 + fph * N
        w = jac * gw[k]
        a0 += w * (2.0 * p / (r * sq))
        a1 += w * (2.0 * q / sq)
        a2 += w * (2.0 * n * q / sq)
        a3 += w * (2.0 * _alpha(lam, r - EARTH_RADIUS_M, wl, hs, aslab, n_slab) * q / sq)
    out[0] = a0
    out[1] = a1
    out[2] = a2
    out[3] = a3


@njit(cache=True)
def _integrate(r_t, p, v_a, v_b, r_ground, r_top, alt, lnN, c, top_m, N0, fph, lam, wl, hs,
               aslab, n_slab, slab_r, gx, gw, out):
    """INT from v_a to v_b of the four integrands, split at the extinction slabs."""
    out[:] = 0.0
    if not (v_b > v_a):
        return
    tmp = np.zeros(4)
    lo = v_a
    for k in range(slab_r.size):
        r = slab_r[k]
        if r <= r_t:
            continue
        if r >= r_top:
            break
        v = math.sqrt(r - r_t)
        if v <= v_a:
            continue
        if v >= v_b:
            break
        _panel(lo, v, r_t, p, r_ground, alt, lnN, c, top_m, N0, fph, lam, wl, hs, aslab,
               n_slab, gx, gw, tmp)
        out[:] += tmp
        lo = v
    _panel(lo, v_b, r_t, p, r_ground, alt, lnN, c, top_m, N0, fph, lam, wl, hs, aslab,
           n_slab, gx, gw, tmp)
    out[:] += tmp


@njit(cache=True)
def _quadrature(p, r_target, r_obs, r_ground, r_top, alt, lnN, c, top_m, N0, fph, lam, wl, hs,
                aslab, n_slab, slab_r, gx, gw, direct, grazing, which=2):
    """(direct, grazing) four-quantity values from the observer to r_target.

    `which` selects the work: 0 = the direct leg only, 1 = the grazing legs only, 2 = both.  The
    table build needs one piece per call, so computing both would double the cost.
    """
    r_t = _turning_radius(p, r_ground, r_top, alt, lnN, c, top_m, N0, fph)
    v_obs = math.sqrt(max(r_obs - r_t, 0.0))
    v_h = math.sqrt(max(r_target - r_t, 0.0))
    if which != 1:
        _integrate(r_t, p, v_obs, v_h, r_ground, r_top, alt, lnN, c, top_m, N0, fph, lam, wl, hs,
                   aslab, n_slab, slab_r, gx, gw, direct)
    if which == 0:
        return
    if r_t >= r_ground - 2.0e-9:
        leg_h = np.zeros(4)
        leg_o = np.zeros(4)
        _integrate(r_t, p, 0.0, v_h, r_ground, r_top, alt, lnN, c, top_m, N0, fph, lam, wl, hs,
                   aslab, n_slab, slab_r, gx, gw, leg_h)
        _integrate(r_t, p, 0.0, v_obs, r_ground, r_top, alt, lnN, c, top_m, N0, fph, lam, wl, hs,
                   aslab, n_slab, slab_r, gx, gw, leg_o)
        for m in range(4):
            grazing[m] = leg_h[m] + leg_o[m]
    else:
        for m in range(4):
            grazing[m] = math.nan


@njit(parallel=True, cache=True)
def _build_all(cos_theta, use_ground_p, which, q_obs, q_ground, r_obs, r_ground, r_top,
               r_heights, alt, lnN, c, top_m, N0, fph, lam, wl, hs, aslab, n_slab, slab_r,
               gx, gw, out):
    """Fill `out[i, j, :]` for every (node, height); `which` picks direct (0) or grazing (1)."""
    n_h = r_heights.size
    for i in prange(cos_theta.size):
        ct = cos_theta[i]
        p = q_obs * math.sqrt(max(0.0, 1.0 - ct * ct))
        if use_ground_p and i == 0:
            p = q_ground
        for j in range(n_h):
            d = np.zeros(4)
            g = np.zeros(4)
            _quadrature(p, r_heights[j], r_obs, r_ground, r_top, alt, lnN, c, top_m, N0, fph,
                        lam, wl, hs, aslab, n_slab, slab_r, gx, gw, d, g, which)
            for m in range(4):
                out[i, j, m] = d[m] if which == 0 else g[m]


def build_values_numba(table):
    """(direct, grazing) arrays of a `BackwardTable`, built by the compiled kernel.

    Drop-in for the numbers `BackwardTable._build_values` produces; the object's `lookup`,
    between-height correction and refusal rules are untouched.
    """
    model = table.model
    if getattr(model, "kind", None) != "primary":
        raise ValueError("the numba build implements the primary model only "
                         f"(got {getattr(model, 'kind', None)!r})")
    alt = np.ascontiguousarray(np.asarray(model.alt_km, dtype=float))
    lnN = np.ascontiguousarray(np.asarray(model.lnN, dtype=float))
    c = np.ascontiguousarray(np.asarray(model.c, dtype=float))
    top_m = float(model.top)
    N0 = float(model.N0)
    fph = float(table.f_phase)

    ex = table.extinction
    if ex is None:
        # A transparent dummy: 2 wavelengths and 2 heights bracketing anything, alpha = 0.
        # (A 1-row table makes the interpolation brackets degenerate, and numba then reports
        # a confusing "returned a result with an exception set".)
        lam0 = float(table.wavelength_nm)
        wl = np.ascontiguousarray([lam0 - 1.0, lam0 + 1.0])
        hs = np.ascontiguousarray([0.0, 1.0e6])
        aslab = np.ascontiguousarray(np.zeros((2, 1)))
        n_slab = 1
        slab_r = np.ascontiguousarray(np.zeros(0))
    else:
        wl = np.ascontiguousarray(np.asarray(ex.wavelengths_nm, dtype=float))
        hs = np.ascontiguousarray(np.asarray(ex.heights_m, dtype=float))
        aslab = np.ascontiguousarray(np.asarray(ex.alpha_slab, dtype=float))
        n_slab = int(aslab.shape[1])
        slab_r = np.ascontiguousarray(EARTH_RADIUS_M + hs)

    gx, gw = (np.ascontiguousarray(np.asarray(v, dtype=float))
              for v in gauss_legendre(table.n_gauss))
    r_heights = np.ascontiguousarray(EARTH_RADIUS_M + np.asarray(table.heights, dtype=float))
    n_p, n_h = int(table.n_p), int(table.n_h)
    direct = np.zeros((n_p, n_h, 4))
    grazing = np.zeros((n_p, n_h, 4))
    lam = float(table.wavelength_nm)

    coords = np.ascontiguousarray(np.asarray(table.u_nodes, dtype=float))
    _build_all(coords, False, 0, table.q_obs, table.q_ground, table.r_obs, table.r_ground,
               table.r_top, r_heights, alt, lnN, c, top_m, N0, fph, lam, wl, hs, aslab,
               n_slab, slab_r, gx, gw, direct)
    coords = np.ascontiguousarray(table.cos_limit + np.asarray(table.w_nodes, dtype=float) ** 2)
    _build_all(coords, True, 1, table.q_obs, table.q_ground, table.r_obs, table.r_ground,
               table.r_top, r_heights, alt, lnN, c, top_m, N0, fph, lam, wl, hs, aslab,
               n_slab, slab_r, gx, gw, grazing)
    grazing[-1] = direct[0]              # the shared node at 90 degrees
    return direct, grazing


if __name__ == "__main__":                  # pragma: no cover - a timing demo
    import sys
    import time
    from .backward_table import BackwardTable
    from .model import make_model
    from .paths import ABS_FILE
    from .atmosphere import Extinction

    ex = Extinction.from_file(ABS_FILE)
    model = make_model("primary")
    heights = np.array([3500.0, 20000.0])
    n_p = int(sys.argv[1]) if len(sys.argv) > 1 else 100

    # Warm up the kernel (JIT) on a tiny table so the numbers below are steady state.
    small = BackwardTable(model, extinction=ex, n_p=8, heights=np.array([3500.0]),
                          observer_asl_m=3050.0)
    build_values_numba(small)

    t0 = time.perf_counter()
    py = BackwardTable(model, extinction=ex, n_p=n_p, heights=heights, observer_asl_m=3050.0)
    t_py = time.perf_counter() - t0

    # The numba path fills the same arrays from the kernel.  A fresh BackwardTable would run the
    # PYTHON build inside its constructor (which is what the previous version of this demo was
    # timing), so build a minimal table and redo only the nodes.
    nb = BackwardTable(model, extinction=ex, n_p=4, heights=heights, observer_asl_m=3050.0)
    nb.n_p = n_p
    nb._build_nodes()
    t0 = time.perf_counter()
    nb.direct, nb.grazing = build_values_numba(nb)
    t_nb = time.perf_counter() - t0

    for name, a, b in (("direct", py.direct, nb.direct), ("grazing", py.grazing, nb.grazing)):
        d = np.nanmax(np.abs(a - b) / np.maximum(np.abs(a), 1e-300))
        print(f"{name}: max relative difference {d:.3e}")
    print(f"python build {t_py:.2f} s ; numba fill {t_nb:.3f} s ; speed-up {t_py / t_nb:.1f}x "
          f"(n_p={n_p}, n_h={heights.size}, n_gauss={nb.n_gauss})")


@njit(parallel=True, cache=True)
def _build_all_down(xi_nodes, cos_critical, q_obs, r_obs, r_ground, r_heights, alt, lnN, c,
                    top_m, N0, fph, lam, wl, hs, aslab, n_slab, slab_r, gx, gw, out):
    """DownwardTable.values[j, i, :]: the observer -> r_h leg of a below-detector sight line."""
    n_h, n_p = xi_nodes.shape
    for j in range(n_h):
        r_h = r_heights[j]
        q_h = _q(r_h, alt, lnN, c, top_m, N0, fph)
        for i in prange(n_p):
            xi = xi_nodes[j, i]
            cos_theta = cos_critical[j] - xi * xi
            p = q_obs * math.sqrt(max(0.0, 1.0 - cos_theta * cos_theta))
            r_t = _turning_radius(p, r_ground, r_obs, alt, lnN, c, top_m, N0, fph)
            v_h = math.sqrt(max(r_h - r_t, 0.0))
            v_obs = math.sqrt(max(r_obs - r_t, 0.0))
            if i == 0:                      # the tangent node is stored directly
                p = q_h
                r_t = r_h
                v_h = 0.0
                v_obs = math.sqrt(max(r_obs - r_t, 0.0))
            acc = np.zeros(4)
            _integrate(r_t, p, v_h, v_obs, r_ground, r_obs, alt, lnN, c, top_m, N0, fph, lam,
                       wl, hs, aslab, n_slab, slab_r, gx, gw, acc)
            for m in range(4):
                out[j, i, m] = acc[m]


def build_values_numba_downward(table, n_p=None):
    """`table.values` of a `DownwardTable` (quadrature_mode='legacy'), from the kernel.

    Only the non-adaptive path is implemented: it is the same regularised panel integral the
    upward build uses.  The adaptive mode (`scipy.integrate.quad`) stays Python-side.

    `n_p` re-nodes the table first (nodes only, mirroring the constructor's Chebyshev grid in
    xi = sqrt(cos(theta_c) - cos(theta))), so a table built cheaply at n_p=4 can be resized and
    then filled here - which is what makes a per-photon build affordable for the whole record.
    """
    if getattr(table, "quadrature_mode", None) != "legacy":
        raise ValueError("the numba downward build implements quadrature_mode='legacy' only")
    if n_p is not None and int(n_p) != int(table.n_p):
        n_p = int(n_p)
        if n_p < 4:
            raise ValueError("at least four nodes are required")
        table.n_p = n_p
        table.xi_nodes = np.empty((table.n_h, n_p))
        table.values = np.empty((table.n_h, n_p, 4))
        edge = (1.0 - np.cos(np.pi * np.arange(n_p) / (n_p - 1))) / 2.0
        for j in range(table.n_h):
            xi_max = math.sqrt(table.cos_critical[j]
                               - math.cos(math.radians(table.theta_max_deg)))
            table.xi_nodes[j] = xi_max * edge
    model = table.model
    if getattr(model, "kind", None) != "primary":
        raise ValueError("the numba build implements the primary model only")
    alt = np.ascontiguousarray(np.asarray(model.alt_km, dtype=float))
    lnN = np.ascontiguousarray(np.asarray(model.lnN, dtype=float))
    c = np.ascontiguousarray(np.asarray(model.c, dtype=float))
    top_m = float(model.top)
    N0 = float(model.N0)
    fph = float(table.f_phase)
    ex = table.extinction
    if ex is None:
        lam0 = float(table.wavelength_nm)
        wl = np.ascontiguousarray([lam0 - 1.0, lam0 + 1.0])
        hs = np.ascontiguousarray([0.0, 1.0e6])
        aslab = np.ascontiguousarray(np.zeros((2, 1)))
        n_slab = 1
        slab_r = np.ascontiguousarray(np.zeros(0))
    else:
        wl = np.ascontiguousarray(np.asarray(ex.wavelengths_nm, dtype=float))
        hs = np.ascontiguousarray(np.asarray(ex.heights_m, dtype=float))
        aslab = np.ascontiguousarray(np.asarray(ex.alpha_slab, dtype=float))
        n_slab = int(aslab.shape[1])
        slab_r = np.ascontiguousarray(EARTH_RADIUS_M + hs)
    gx, gw = (np.ascontiguousarray(np.asarray(v, dtype=float))
              for v in gauss_legendre(table.n_gauss))
    xi_nodes = np.ascontiguousarray(np.asarray(table.xi_nodes, dtype=float))
    cos_critical = np.ascontiguousarray(np.asarray(table.cos_critical, dtype=float))
    r_heights = np.ascontiguousarray(EARTH_RADIUS_M + np.asarray(table.heights, dtype=float))
    values = np.zeros((table.n_h, table.n_p, 4))
    _build_all_down(xi_nodes, cos_critical, table.q_obs, table.r_obs, table.r_ground, r_heights,
                    alt, lnN, c, top_m, N0, fph, float(table.wavelength_nm), wl, hs, aslab,
                    n_slab, slab_r, gx, gw, values)
    return values

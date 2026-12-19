"""Regularized spherical quadrature: emission point -> detector state (M5).

Extracted verbatim from `SphericalRayTracingRegularizedQuandrature.ipynb`, cell 3
(2026-12-17), which remains the development surface; `tests/test_m5b_module_matches_notebook.py`
executes that cell and fails if the two ever disagree.  Only the notebook's driver part
(photon loading, timing, plotting, SAVE) is absent, plus the notebook's `sys.path` hack,
replaced by package-relative imports.

Contents: the regularized leg `_leg_quadrature`, the stable `_u_rise`, the three-branch
root find (`solve_sight` / `forward_state`, the *inverse* problem), and - added for M5b -
the production shape `forward_state_leg` (one leg, no root find: the sight zenith is an
input, as it is in the C++, where it is arithmetic from the photon's own direction -
reviewer decision Q1, 2026-12-17), `theta_from_invariant`, and the optional composite leg
`_leg_quadrature_split` used to reach the reviewer's 3 cm / 0.1 ns optical-path target.
"""

from functools import cache

import numpy as np

from .atmosphere import EARTH_RADIUS_M, dispersion_factors
from .model import make_model, model_label, spline_S_and_dS

# ---------------------------- user settings ----------------------------
SOLVER         = "brent"   # "brent" (aliases "secant"/"illinois") | "bisect" | "table"
SOLVE_STEPS    = 30        # max sweeps per branch (bisect: fixed; polish: cap)
SOLVE_XTOL_DEG = 9.0e-8    # resolved theta bracket [deg]  (= 90 deg / 2^30)
SOLVE_XTOL_KM  = 1.4e-9    # resolved perigee-depth bracket [km]
SOLVE_PHI_RTOL = 1.0e-12   # ... or |phi - target| <= this * target
QUAD_NODES     = 24        # Gauss-Legendre nodes per leg (reference cell uses 32)
MARGIN_TOL_M   = 1.0e-6    # a margin this far below zero still counts as reachable
CHUNK          = 2000      # photons per timing chunk

# ---- "brent" and "table" solvers ----
SECANT_BRACKET_DEG = 2.0   # half-width around the straight-chord prediction [deg]
SECANT_BRACKET_KM  = 0.2   # ... around the mid-depth guess on the perigee branch [km]
TABLE_POLISH_STEPS = 30    # Brent sweeps after the predictor (0 = pure table)
TABLE_RESID_RTOL   = 1.0e-6  # safety-net threshold for the residual re-solve
TABLE_N_OBS        = 6     # detector-altitude nodes across the queried range
TABLE_N_PROD       = 24    # emission-altitude nodes (log-spaced, ground..top)
TABLE_N_Q          = 21    # nodes in q = phi / phi_max, clustered toward q = 1
TABLE_Q_POWER      = 2.0   # q = 1 - (1 - k/(N-1))**power
TABLE_BRACKET_DEG  = 1.0   # half-width around the interpolated theta [deg]
TABLE_BRACKET_KM   = 0.05  # ... around the interpolated perigee depth [km]

R_E    = EARTH_RADIUS_M            # m
R_E_KM = R_E / 1000.0
H_GROUND_KM = 1.5        # ground level [km]; must match the generator (checked below)

# ---------------------------- atmosphere (primary spline) ----------------------------
exact_model = make_model("primary")
if not hasattr(exact_model, "c"):
    raise RuntimeError("The regularized lookup needs the primary model (spline coefficients).")
_ALT_KM   = np.asarray(exact_model.alt_km, dtype=float)
_LNN      = np.asarray(exact_model.lnN, dtype=float)
_SPLC     = np.asarray(exact_model.c, dtype=float)
_FPH      = float(exact_model.f_phase)
_H_TOP_KM = float(_ALT_KM[-1])


def _N_and_dNdh(h_km):
    """(N = n-1, dN/dh [1/m]) of the primary model, vectorised, above-top policy."""
    h_km = np.asarray(h_km, dtype=float)
    above = h_km >= _H_TOP_KM
    S, dS = spline_S_and_dS(_ALT_KM, _LNN, _SPLC, np.clip(h_km, 0.0, _H_TOP_KM))
    N = np.exp(S)
    return np.where(above, 0.0, N), np.where(above, 0.0, N * dS)


def _u_and_uprime(h_km, f_phase=_FPH):
    """u = n r [m] and du/dr of the primary model, vectorised."""
    N, dN = _N_and_dNdh(h_km)
    r = R_E + np.asarray(h_km, dtype=float) * 1000.0
    n = 1.0 + f_phase * N
    return n * r, n + f_phase * r * dN


def _u_rise(h_low_km, rise_m, N_low, f_phase=_FPH):
    """Stable u(h_low + rise) - u(h_low) [m]; h_low and N_low shaped to broadcast.

    rise + f * [(N_hi - N_low) r_hi + N_low rise], so no two Earth-sized numbers
    are ever subtracted.
    """
    d = np.asarray(rise_m, dtype=float)
    h_low_km = np.asarray(h_low_km, dtype=float)
    N_low = np.asarray(N_low, dtype=float)
    h_high = h_low_km + d / 1000.0
    N_hi, _ = _N_and_dNdh(h_high)
    r_hi = (R_E + h_low_km * 1000.0) + d
    N_rise = N_hi - N_low
    # Near a turning point the first quadrature node can be nanometres from
    # the lower endpoint. Subtracting spline values there can overwhelm d.
    # A midpoint derivative gives the index rise with cubic error in d.
    tiny = (np.abs(d) < 1e-3) & (h_high < _H_TOP_KM)
    if np.any(tiny):
        _, slope = _N_and_dNdh((h_low_km + 0.0005 * d)[tiny])
        N_rise = np.array(N_rise, copy=True)
        N_rise[tiny] = np.broadcast_to(d, N_rise.shape)[tiny] * slope
    return d + f_phase * (N_rise * r_hi + N_low * d)


_QUAD_X, _QUAD_W = np.polynomial.legendre.leggauss(QUAD_NODES)


def _leg_quadrature(h_low_km, rise_m, p, margin, uprime_low, N_low, want_lengths=False,
                    quad=None, f_phase=_FPH, f_group=_FPH):
    """One monotone radial leg: central angle [rad], geometric and optical length [m].

    All inputs are 1-D arrays of n rays; margin = u(h_low) - p >= 0 anchors the
    regularisation, rise_m is the rise above h_low.  `quad` overrides the Gauss rule
    (defaults to the module-level QUAD_NODES rule, so the notebook's behaviour is
    reproduced exactly); it is an M5b addition for the composite leg.
    """
    rise_m = np.asarray(rise_m, dtype=float)
    n = rise_m.size
    angle = np.zeros(n)
    length = np.zeros(n)
    optical = np.zeros(n)
    moving = rise_m > 0.0
    if not np.any(moving):
        return (angle, length, optical) if want_lengths else angle

    qx, qw = (_QUAD_X, _QUAD_W) if quad is None else quad
    h = h_low_km[moving]
    d_end = rise_m[moving]
    impact = p[moving]
    mar = np.maximum(margin[moving], 0.0)
    a = np.sqrt(mar / uprime_low[moving])
    phase_factor = np.broadcast_to(f_phase, rise_m.shape)[moving, None]

    # t = sqrt(d + a^2) - a without cancellation, and d = t (t + 2a)
    t_end = d_end / (np.sqrt(d_end + a * a) + a)
    t = 0.5 * t_end[:, None] * (1.0 + qx)
    d = t * (t + 2.0 * a[:, None])
    r = (R_E + h[:, None] * 1000.0) + d
    delta = mar[:, None] + _u_rise(h[:, None], d, N_low[moving][:, None], phase_factor)
    denominator = np.sqrt(np.maximum(delta * (2.0 * impact[:, None] + delta), 0.0))
    base = t_end[:, None] * qw * (t + a[:, None]) / np.maximum(denominator, 1e-300)

    angle[moving] = np.sum(base * impact[:, None] / r, axis=1)
    if want_lengths:
        u_node = impact[:, None] + delta          # u = p + delta, exactly
        length[moving] = np.sum(base * u_node, axis=1)
        N_node, _ = _N_and_dNdh(h[:, None] + d / 1000.0)
        group_factor = np.broadcast_to(f_group, rise_m.shape)[moving, None]
        optical[moving] = np.sum(base * u_node * (1.0 + group_factor * N_node), axis=1)
    return (angle, length, optical) if want_lengths else angle


# ---------------------------- forward map ----------------------------
def prepare_query(h_obs_km, h_p_km, f_phase=_FPH):
    """Per-photon constants of the forward map (computed once per query)."""
    h_obs_km = np.asarray(h_obs_km, dtype=float)
    h_p_km = np.asarray(h_p_km, dtype=float)
    u_obs, upr_obs = _u_and_uprime(h_obs_km, f_phase)
    u_p, upr_p = _u_and_uprime(h_p_km, f_phase)
    N_obs, _ = _N_and_dNdh(h_obs_km)
    N_p, _ = _N_and_dNdh(h_p_km)
    return {"h_obs": h_obs_km, "h_p": h_p_km, "u_obs": u_obs, "upr_obs": upr_obs,
            "u_p": u_p, "upr_p": upr_p, "N_obs": N_obs, "N_p": N_p,
            "up": h_p_km >= h_obs_km}


_QUERY_KEYS = ("h_obs", "h_p", "u_obs", "upr_obs", "u_p", "upr_p", "N_obs", "N_p", "up")


def _slice_query(q, idx):
    """Sub-query for a subset, so each solver sweep only touches live entries."""
    return {k: q[k][idx] for k in _QUERY_KEYS}


def forward_from_theta(q, theta_deg, lengths=True):
    """Direct-crossing map: (phi [rad], local zenith at the emission point [deg],
    s [m], L_opt [m]).  One leg: the detector to the first crossing of h_p."""
    theta = np.asarray(theta_deg, dtype=float)
    p = q["u_obs"] * np.sin(np.deg2rad(theta))
    margin_obs = 2.0 * q["u_obs"] * np.sin(0.5 * np.deg2rad(theta - 90.0)) ** 2
    phi = np.full(theta.shape, np.nan)
    theta_emit = np.full(theta.shape, np.nan)
    s = np.zeros(theta.shape)
    optical = np.zeros(theta.shape)

    # emission above the detector: one ascending leg from the detector
    iu = np.flatnonzero(q["up"])
    if iu.size:
        rise = (q["h_p"][iu] - q["h_obs"][iu]) * 1000.0
        a_i, s_i, o_i = _leg_quadrature(q["h_obs"][iu], rise, p[iu], margin_obs[iu],
                                        q["upr_obs"][iu], q["N_obs"][iu], True)
        phi[iu] = a_i
        if lengths:
            s[iu], optical[iu] = s_i, o_i
        delta = margin_obs[iu] + _u_rise(q["h_obs"][iu], rise, q["N_obs"][iu])
        theta_emit[iu] = np.rad2deg(np.arctan2(
            p[iu], np.sqrt(np.maximum(delta * (2.0 * p[iu] + delta), 0.0))))

    # emission below the detector: one descending leg, first crossing
    idn = np.flatnonzero(~q["up"])
    if idn.size:
        rise = (q["h_obs"][idn] - q["h_p"][idn]) * 1000.0
        margin_p = margin_obs[idn] - _u_rise(q["h_p"][idn], rise, q["N_p"][idn])
        reachable = margin_p >= -MARGIN_TOL_M
        if np.any(reachable):
            sub = idn[reachable]
            a_i, s_i, o_i = _leg_quadrature(q["h_p"][sub], rise[reachable], p[sub],
                                            margin_p[reachable], q["upr_p"][sub],
                                            q["N_p"][sub], True)
            phi[sub] = a_i
            if lengths:
                s[sub], optical[sub] = s_i, o_i
            delta = np.maximum(margin_p[reachable], 0.0)
            radial = np.sqrt(np.maximum(delta * (2.0 * p[sub] + delta), 0.0))
            theta_emit[sub] = np.rad2deg(np.arctan2(p[sub], -radial))

    return phi, theta_emit, s, optical


def _turn_geometry(q, ids, depth_km, f_phase=_FPH):
    h_turn = q["h_obs"][ids] - depth_km
    p, upr_turn = _u_and_uprime(h_turn, f_phase)
    N_turn, _ = _N_and_dNdh(h_turn)
    rise_up = (q["h_p"][ids] - h_turn) * 1000.0
    return h_turn, p, upr_turn, N_turn, rise_up


def _turned_legs(q, ids, depth_km, lengths=True):
    """Perigee branch: the sight line dips below the horizon, turns, climbs to h_p.

    The root-find variable is the perigee depth below the detector, so no inner
    solve is needed: u at the perigee IS the invariant p.
    """
    u_obs = q["u_obs"][ids]
    h_turn, p, upr_turn, N_turn, rise_up = _turn_geometry(q, ids, depth_km)
    zero = np.zeros_like(p)
    a_dn, s_dn, o_dn = _leg_quadrature(h_turn, depth_km * 1000.0, p, zero,
                                       upr_turn, N_turn, True)
    a_up, s_up, o_up = _leg_quadrature(h_turn, rise_up, p, zero,
                                       upr_turn, N_turn, True)
    delta_p = _u_rise(h_turn, rise_up, N_turn)
    theta_emit = np.rad2deg(np.arctan2(p, np.sqrt(np.maximum(delta_p * (2.0 * p + delta_p), 0.0))))
    theta_sight = 180.0 - np.rad2deg(np.arcsin(np.clip(p / u_obs, 0.0, 1.0)))
    if lengths:
        return a_dn + a_up, theta_emit, s_dn + s_up, o_dn + o_up, theta_sight
    return a_dn + a_up, theta_emit, theta_sight


# ---------------------------- root find ----------------------------
def _solve_bracketed(eval_phi, x_lo, x_hi, f_lo, f_hi, target, ok, max_iter, x_tol, phi_rtol,
                     method="brent"):
    """Vectorized root find of phi(x) = target on brackets where phi increases in x.

    eval_phi(x_subset, global_idx) -> phi for those entries only, so frozen entries
    cost nothing.  "bisect" halves the bracket.  "brent" takes an Illinois-damped
    regula-falsi step, but only when the step lands in the inner half of the bracket;
    otherwise it bisects.  That guarantees the retained width shrinks by a factor two
    every sweep (so x is resolved in at most the bisection number of sweeps) while a
    well-behaved interpolation step converges superlinearly.  The true bracket values
    are kept separate from the damped secant weights, and the best evaluated point is
    returned (the secant point is far better than the bracket midpoint).
    """
    target = np.asarray(target, dtype=float)
    ok = np.asarray(ok, dtype=bool)
    a = np.array(x_lo, dtype=float)
    b = np.array(x_hi, dtype=float)
    fa = np.array(f_lo, dtype=float)
    fb = np.array(f_hi, dtype=float)
    x = 0.5 * (a + b)
    best_x = x.copy()
    best_res = np.full(target.shape, np.inf)
    weight_a = fa.copy()          # interpolation weights (the bracket uses true fa/fb)
    weight_b = fb.copy()
    side = np.zeros(target.shape, dtype=np.int8)
    active = np.flatnonzero(ok)
    if active.size == 0:
        return x

    for _ in range(max_iter):
        if active.size == 0:
            break
        ta, tb, tfa, tfb, tt = a[active], b[active], fa[active], fb[active], target[active]
        if method == "bisect":
            frac = np.full(active.size, 0.5)
        else:
            twa, twb = weight_a[active], weight_b[active]
            den = twb - twa
            frac = np.where(den != 0.0, (tt - twa) / np.where(den != 0.0, den, 1.0), 0.5)
            frac = np.clip(frac, 1.0 / 64.0, 1.0 - 1.0 / 64.0)
            if method == "brent":
                # Brent/Dekker safeguard: an interpolation step is only taken when it
                # falls in the inner half of the bracket.  The retained side therefore
                # always shrinks by at least a factor two per sweep (bisection grade),
                # while a well-behaved secant step still converges superlinearly.
                safeguarding = (frac < 0.25) | (frac > 0.75)
                frac = np.where(safeguarding, 0.5, frac)
        tx = ta + (tb - ta) * frac
        fx = eval_phi(tx, active)
        left = np.isfinite(fx) & (fx < tt)          # root lies to the right of x
        right = np.isfinite(fx) & ~left
        new_a = np.where(left, tx, ta)
        new_fa = np.where(left, fx, tfa)
        new_b = np.where(right, tx, tb)
        new_fb = np.where(right, fx, tfb)
        if method != "bisect":
            # damping lives in the weights only: the bracket keeps the true values
            new_wa = np.where(left, fx, twa)
            new_wb = np.where(right, fx, twb)
            new_wa = np.where(right & (side[active] == 1), 0.5 * new_wa, new_wa)
            new_wb = np.where(left & (side[active] == -1), 0.5 * new_wb, new_wb)
            weight_a[active], weight_b[active] = new_wa, new_wb
            side[active] = np.where(left, -1, np.where(right, 1, side[active]))
        a[active], b[active], fa[active], fb[active] = new_a, new_b, new_fa, new_fb
        x[active] = 0.5 * (a[active] + b[active])

        resid = np.abs(fx - tt)
        width = np.abs(new_b - new_a)
        # Convergence is measured in x, not in phi: near the horizon dphi/dx -> 0, so
        # a tiny phi residual can still sit degrees away from the root.  The residual
        # test is therefore weighted by the local bracket slope (with a safety factor).
        slope = np.abs(new_fb - new_fa) / np.maximum(width, 1.0e-300)
        resid_tol = np.maximum(phi_rtol * np.abs(tt), 0.1 * x_tol * slope)
        if method != "bisect":
            # the interpolation point is far better than the bracket midpoint
            better = resid < best_res[active]
            best_res[active[better]] = resid[better]
            best_x[active[better]] = tx[better]
        converged = ((width <= x_tol) if method == "bisect"
                     else ((width <= x_tol) | (resid <= resid_tol)))
        active = active[~converged]
    if method != "bisect":
        return np.where(np.isfinite(best_res), best_x, x)
    return x


# ---------------------------- sight table ("table" solver) ----------------------------
_TABLE_CACHE = {}


def _sight_table(h_obs_km):
    """Cached theta(h_obs, h_p, q) grid (and perigee depth) for the tight bracket.

    q = phi / phi_max on the first-crossing branches and
    q = (phi - phi_first_max) / (phi_turn_max - phi_first_max) on the perigee branch.
    The grid is coarse: its only job is to put the bracket within a degree.
    """
    h_obs_km = np.asarray(h_obs_km, dtype=float)
    lo, hi = float(h_obs_km.min()), float(h_obs_km.max())
    key = (round(lo, 6), round(hi, 6), TABLE_N_OBS, TABLE_N_PROD, TABLE_N_Q,
           TABLE_Q_POWER, QUAD_NODES)
    if key in _TABLE_CACHE:
        return _TABLE_CACHE[key]

    o_nodes = np.linspace(lo - 1.0e-3, hi + 1.0e-3, max(2, TABLE_N_OBS))
    p_nodes = np.geomspace(H_GROUND_KM, _H_TOP_KM, max(2, TABLE_N_PROD))
    k = np.arange(max(2, TABLE_N_Q)) / (max(2, TABLE_N_Q) - 1.0)
    q_nodes = 1.0 - (1.0 - k) ** TABLE_Q_POWER

    O, P, Q = np.meshgrid(o_nodes, p_nodes, q_nodes, indexing="ij")
    shape = O.shape
    flat_o, flat_p, flat_q = O.ravel(), P.ravel(), Q.ravel()

    qn = prepare_query(flat_o, flat_p)
    up = qn["up"]
    x_max = np.where(up, 90.0,
                     np.rad2deg(np.arcsin(np.clip(qn["u_p"] / qn["u_obs"], 0.0, 1.0))))
    theta_at_max = np.where(up, x_max, 180.0 - x_max)
    phi_first_max = forward_from_theta(qn, theta_at_max, lengths=False)[0]
    phi_turn_max = np.full(flat_q.shape, np.nan)
    idx_up = np.flatnonzero(up)
    if idx_up.size:
        d_max = np.maximum(qn["h_obs"][idx_up] - H_GROUND_KM, 0.0)
        phi_turn_max[idx_up] = _turned_legs(qn, idx_up, d_max, lengths=False)[0]

    target_first = flat_q * phi_first_max
    direct_ok = np.isfinite(phi_first_max) & np.isfinite(target_first)

    def eval_direct(x, idx):
        qs = _slice_query(qn, idx)
        return forward_from_theta(qs, np.where(qs["up"], x, 180.0 - x), lengths=False)[0]

    zeros = np.zeros(flat_q.shape)
    x_first = _solve_bracketed(eval_direct, zeros, x_max, zeros, np.nan_to_num(phi_first_max),
                               np.nan_to_num(target_first), direct_ok, SOLVE_STEPS,
                               SOLVE_XTOL_DEG, SOLVE_PHI_RTOL, method="bisect")
    theta_first = np.where(up, x_first, 180.0 - x_first)

    theta_turn = np.full(flat_q.shape, np.nan)
    depth_turn = np.full(flat_q.shape, np.nan)
    turn_ok = (up & np.isfinite(phi_turn_max) & np.isfinite(phi_first_max)
               & (phi_turn_max > phi_first_max))
    idx_t = np.flatnonzero(turn_ok)
    if idx_t.size:
        span = phi_turn_max[idx_t] - phi_first_max[idx_t]
        tgt = np.zeros(flat_q.shape)
        tgt[idx_t] = phi_first_max[idx_t] + flat_q[idx_t] * span

        def eval_turn(d, idx):
            return _turned_legs(qn, idx, d, lengths=False)[0]

        d_max_all = np.where(turn_ok, np.maximum(qn["h_obs"] - H_GROUND_KM, 0.0), 0.0)
        depth = _solve_bracketed(eval_turn, zeros, d_max_all,
                                 np.nan_to_num(phi_first_max), np.nan_to_num(phi_turn_max),
                                 np.nan_to_num(tgt), turn_ok, SOLVE_STEPS,
                                 SOLVE_XTOL_KM, SOLVE_PHI_RTOL, method="bisect")
        depth_turn[idx_t] = depth[idx_t]
        theta_turn[idx_t] = _turned_legs(qn, idx_t, depth[idx_t], lengths=False)[2]

    table = {
        "o_nodes": o_nodes, "p_nodes": p_nodes, "q_nodes": q_nodes,
        "theta_first": theta_first.reshape(shape),
        "theta_turn": theta_turn.reshape(shape),
        "depth_turn": depth_turn.reshape(shape),
    }
    _TABLE_CACHE[key] = table
    print(f"  sight table built: {shape[0]}x{shape[1]}x{shape[2]} nodes "
          f"({int(turn_ok.sum())} perigee nodes)")
    return table


def _interp3(table, field, h_obs, h_p, q):
    """Trilinear interpolation in (h_obs, log h_p, q)."""
    o_nodes, p_nodes, q_nodes = table["o_nodes"], table["p_nodes"], table["q_nodes"]
    lp_nodes = np.log10(p_nodes)
    lp = np.log10(np.clip(h_p, p_nodes[0], p_nodes[-1]))

    def cell(nodes, v):
        i = np.clip(np.searchsorted(nodes, v, side="right") - 1, 0, nodes.size - 2)
        w = nodes[i + 1] - nodes[i]
        f = np.clip(np.where(w != 0.0, (v - nodes[i]) / np.where(w != 0.0, w, 1.0), 0.0),
                    0.0, 1.0)
        return i, f

    io, fo = cell(o_nodes, np.clip(h_obs, o_nodes[0], o_nodes[-1]))
    ip, fp = cell(lp_nodes, lp)
    iq, fq = cell(q_nodes, np.clip(q, 0.0, 1.0))
    out = np.zeros(np.shape(h_obs))
    for do in (0, 1):
        wo = fo if do else 1.0 - fo
        for dp in (0, 1):
            wp = fp if dp else 1.0 - fp
            for dq in (0, 1):
                wq = fq if dq else 1.0 - fq
                out = out + wo * wp * wq * field[io + do, ip + dp, iq + dq]
    return out


# ---------------------------- sight zenith ----------------------------
def _solve_iterative(q, phi_target, direct_ok, turn_ok, x_max, phi_first_max, phi_turn_max,
                     method):
    """Bisection or Brent on both branches; returns (theta_deg, depth_turn_km)."""
    shape = phi_target.shape
    theta = np.full(shape, np.nan)
    depth_turn = np.full(shape, -1.0)
    zeros = np.zeros(shape)
    up = q["up"]

    idx = np.flatnonzero(direct_ok)
    if idx.size:
        def eval_direct(x, act):
            qs = _slice_query(q, act)
            return forward_from_theta(qs, np.where(qs["up"], x, 180.0 - x), lengths=False)[0]

        x = _solve_bracketed(eval_direct, zeros, np.where(direct_ok, x_max, 0.0),
                             zeros, np.where(direct_ok, phi_first_max, 0.0),
                             phi_target, direct_ok, SOLVE_STEPS,
                             SOLVE_XTOL_DEG, SOLVE_PHI_RTOL, method=method)
        theta[idx] = np.where(up[idx], x[idx], 180.0 - x[idx])

    idx_t = np.flatnonzero(turn_ok)
    if idx_t.size:
        def eval_turn(d, act):
            return _turned_legs(q, act, d, lengths=False)[0]

        d_max = np.where(turn_ok, np.maximum(q["h_obs"] - H_GROUND_KM, 0.0), 0.0)
        d = _solve_bracketed(eval_turn, zeros, d_max,
                             np.where(turn_ok, phi_first_max, 0.0),
                             np.where(turn_ok, phi_turn_max, 0.0),
                             phi_target, turn_ok, SOLVE_STEPS,
                             SOLVE_XTOL_KM, SOLVE_PHI_RTOL, method=method)
        depth_turn[idx_t] = d[idx_t]
        theta[idx_t] = _turned_legs(q, idx_t, d[idx_t], lengths=False)[2]
    return theta, depth_turn


def _solve_from_guess(q, phi_target, direct_ok, turn_ok, x_max, phi_first_max, phi_turn_max,
                      guess_x, guess_depth, bracket_deg, bracket_km):
    """Brent polish inside a tight bracket; the residual re-solve is only a net.

    guess_x is the branch coordinate (theta above the detector, 180 - theta below),
    so a coarse predictor is enough: it only has to place the bracket.
    """
    shape = phi_target.shape
    theta = np.full(shape, np.nan)
    depth_turn = np.full(shape, -1.0)
    zeros = np.zeros(shape)
    up = q["up"]
    n_fix = 0

    idx = np.flatnonzero(direct_ok)
    if idx.size:
        centre = np.clip(guess_x, 0.0, x_max)
        lo = np.clip(centre - bracket_deg, 0.0, x_max)
        hi = np.clip(centre + bracket_deg, 0.0, x_max)
        lo = np.minimum(lo, hi)

        def eval_direct(x, act):
            qs = _slice_query(q, act)
            return forward_from_theta(qs, np.where(qs["up"], x, 180.0 - x), lengths=False)[0]

        x = _solve_bracketed(eval_direct, lo, hi, zeros, zeros, phi_target, direct_ok,
                             max(1, TABLE_POLISH_STEPS), SOLVE_XTOL_DEG, SOLVE_PHI_RTOL,
                             method="brent")
        theta = np.where(direct_ok, np.where(up, x, 180.0 - x), np.nan)

        if TABLE_POLISH_STEPS > 0:
            resid = np.abs(eval_direct(np.where(up[idx], x[idx], 180.0 - x[idx]), idx)
                           - phi_target[idx])
            bad = np.zeros(shape, dtype=bool)
            bad[idx[resid > TABLE_RESID_RTOL * np.maximum(np.abs(phi_target[idx]), 1.0e-30)]] = True
            n_fix = int(bad.sum())
            if n_fix:
                th_fix, _ = _solve_iterative(q, phi_target, direct_ok & bad,
                                             np.zeros(shape, dtype=bool), x_max,
                                             phi_first_max, phi_turn_max, method="bisect")
                theta = np.where(bad, th_fix, theta)

    idx_t = np.flatnonzero(turn_ok)
    if idx_t.size:
        d_max = np.where(turn_ok, np.maximum(q["h_obs"] - H_GROUND_KM, 0.0), 0.0)
        centre = np.clip(guess_depth, 0.0, d_max)
        lo = np.clip(centre - bracket_km, 0.0, d_max)
        hi = np.clip(centre + bracket_km, 0.0, d_max)
        lo = np.minimum(lo, hi)

        def eval_turn(d, act):
            return _turned_legs(q, act, d, lengths=False)[0]

        d = _solve_bracketed(eval_turn, lo, hi, zeros, zeros, phi_target, turn_ok,
                             max(1, TABLE_POLISH_STEPS), SOLVE_XTOL_KM, SOLVE_PHI_RTOL,
                             method="brent")
        depth_turn[idx_t] = d[idx_t]
        theta[idx_t] = _turned_legs(q, idx_t, d[idx_t], lengths=False)[2]

        if TABLE_POLISH_STEPS > 0:
            resid = np.abs(eval_turn(d[idx_t], idx_t) - phi_target[idx_t])
            bad_t = idx_t[resid > TABLE_RESID_RTOL * np.maximum(np.abs(phi_target[idx_t]), 1.0e-30)]
            if bad_t.size:
                mask = np.zeros(shape, dtype=bool)
                mask[bad_t] = True
                th_fix, dep_fix = _solve_iterative(q, phi_target, np.zeros(shape, dtype=bool),
                                                   mask, x_max, phi_first_max, phi_turn_max,
                                                   method="bisect")
                theta[mask] = th_fix[mask]
                depth_turn[mask] = dep_fix[mask]
                n_fix += int(mask.sum())
    return theta, depth_turn, n_fix


def _solve_from_table(q, phi_target, direct_ok, turn_ok, x_max, phi_first_max, phi_turn_max):
    """Table predictor for both branches, then the shared Brent polish."""
    table = _sight_table(q["h_obs"])
    shape = phi_target.shape
    up = q["up"]

    q_first = np.where(np.isfinite(phi_first_max) & (phi_first_max > 0.0),
                       phi_target / np.where(phi_first_max > 0.0, phi_first_max, 1.0), 0.0)
    guess = _interp3(table, table["theta_first"], q["h_obs"], q["h_p"], q_first)
    guess_x = np.where(up, guess, 180.0 - guess)

    guess_depth = np.zeros(shape)
    idx_t = np.flatnonzero(turn_ok)
    if idx_t.size:
        span = phi_turn_max[idx_t] - phi_first_max[idx_t]
        q_turn = np.zeros(shape)
        q_turn[idx_t] = np.clip((phi_target[idx_t] - phi_first_max[idx_t])
                                / np.where(span > 0.0, span, 1.0), 0.0, 1.0)
        guess_depth = _interp3(table, table["depth_turn"], q["h_obs"], q["h_p"], q_turn)

    return _solve_from_guess(q, phi_target, direct_ok, turn_ok, x_max, phi_first_max,
                             phi_turn_max, guess_x, guess_depth,
                             TABLE_BRACKET_DEG, TABLE_BRACKET_KM)


def _solve_from_chord(q, phi_target, direct_ok, turn_ok, x_max, phi_first_max, phi_turn_max):
    """Straight-chord predictor (no table at all), then the shared Brent polish."""
    shape = phi_target.shape
    r_obs = R_E_KM + q["h_obs"]
    r_p = R_E_KM + q["h_p"]
    theta_chord = np.degrees(np.arctan2(r_p * np.sin(phi_target),
                                        r_p * np.cos(phi_target) - r_obs))
    guess_x = np.where(q["up"], theta_chord, 180.0 - theta_chord)
    guess_depth = np.full(shape, 0.5) * np.maximum(q["h_obs"] - H_GROUND_KM, 0.0)
    return _solve_from_guess(q, phi_target, direct_ok, turn_ok, x_max, phi_first_max,
                             phi_turn_max, guess_x, guess_depth,
                             SECANT_BRACKET_DEG, SECANT_BRACKET_KM)


def solve_sight(q, phi_target):
    """Invert phi(theta); returns (theta_deg, ok, depth_turn_km).

    Three monotone branches, all with phi increasing in their variable:
      1) emission above the detector, direct sight line : x = theta in [0, 90]
      2) emission above the detector, perigee path      : x = perigee depth
      3) emission below the detector                    : x = 180 - theta
    depth_turn is -1 except on branch 2.
    """
    phi_target = np.asarray(phi_target, dtype=float)
    up = q["up"]

    # branch 1 / 3 limit: horizontal sight line above, chord tangent to r_p below
    x_max = np.where(up, 90.0,
                     np.rad2deg(np.arcsin(np.clip(q["u_p"] / q["u_obs"], 0.0, 1.0))))
    theta_at_max = np.where(up, x_max, 180.0 - x_max)
    phi_first_max = forward_from_theta(q, theta_at_max, lengths=False)[0]

    # branch 2 limit: perigee on the ground
    idx_up = np.flatnonzero(up)
    phi_turn_max = np.full(phi_target.shape, np.nan)
    if idx_up.size:
        d_max = np.maximum(q["h_obs"][idx_up] - H_GROUND_KM, 0.0)
        phi_turn_max[idx_up] = _turned_legs(q, idx_up, d_max, lengths=False)[0]

    tol = 1.0e-12 * np.maximum(np.abs(phi_first_max), 1.0e-12) + 1.0e-15
    direct_ok = (np.isfinite(phi_first_max) & np.isfinite(phi_target)
                 & (phi_target <= phi_first_max + tol) & (phi_target >= -tol))
    turn_ok = (up & ~direct_ok & np.isfinite(phi_turn_max)
               & (phi_target <= phi_turn_max + tol))
    ok = direct_ok | turn_ok

    if SOLVER == "table":
        theta, depth_turn, _ = _solve_from_table(q, phi_target, direct_ok, turn_ok, x_max,
                                                 phi_first_max, phi_turn_max)
    elif SOLVER in ("brent", "secant", "illinois"):
        theta, depth_turn, n_fix = _solve_from_chord(q, phi_target, direct_ok, turn_ok, x_max,
                                                    phi_first_max, phi_turn_max)
        if n_fix:
            print(f"  {SOLVER}: {n_fix} entries re-solved on the full bracket")
    elif SOLVER == "bisect":
        theta, depth_turn = _solve_iterative(q, phi_target, direct_ok, turn_ok, x_max,
                                             phi_first_max, phi_turn_max, method="bisect")
    else:
        raise ValueError('SOLVER must be "bisect", "brent" (aliases "secant"/"illinois") '
                         'or "table"')

    return np.where(ok, theta, np.nan), ok, depth_turn


def forward_state(h_obs_km, h_p_km, x_p_km):
    """Emission point -> arrival state, vectorised over photons.

    x_p_km is the horizontal coordinate of the emission point from the detector:
    x = (R_E + h_p) sin(phi).  Returns (theta_sight_deg, theta_emit_deg, s_m,
    L_opt_m, ok, phi_rad).
    """
    h_obs_km = np.asarray(h_obs_km, dtype=float)
    h_p_km = np.asarray(h_p_km, dtype=float)
    x_p_km = np.asarray(x_p_km, dtype=float)
    phi_target = np.arcsin(np.clip(x_p_km / (R_E_KM + h_p_km), -1.0, 1.0))
    q = prepare_query(h_obs_km, h_p_km)
    theta, ok, depth_turn = solve_sight(q, phi_target)

    theta_safe = np.where(ok, theta, np.where(q["up"], 0.0, 180.0))
    phi, theta_emit, s, optical = forward_from_theta(q, theta_safe, lengths=True)

    idx_turn = np.flatnonzero(depth_turn >= 0.0)
    if idx_turn.size:
        a_t, te_t, s_t, L_t, th_t = _turned_legs(q, idx_turn, depth_turn[idx_turn], True)
        phi[idx_turn], theta_emit[idx_turn] = a_t, te_t
        s[idx_turn], optical[idx_turn] = s_t, L_t
        theta[idx_turn] = th_t

    return np.where(ok, theta, np.nan), theta_emit, s, optical, ok, phi


# =================== M5b: the production shape (the sight zenith is known) ===================
#
# The production C++ per-photon call is traceCurvedGround(x0,y0,z0, dx,dy,dz, lambda): the
# photon's own direction is an INPUT, so the arrival zenith is algebra from the Bouguer
# invariant (sin(theta) = p / (n_obs r_obs)) and no root find is needed - only the inverse
# formulation, where a position is given and the direction is not, needs one.  Reviewer
# decision Q1, 2026-12-17.  forward_state() above stays as the harder *inverse* test.

LEG_PANELS = 1   # sub-panels per leg; 1 reproduces the M5 single-panel quadrature exactly


def _leg_quadrature_split(h_low_km, rise_m, p, margin, uprime_low, N_low,
                          panels=LEG_PANELS, want_lengths=False, edges_km=None, quad=None,
                          f_phase=_FPH, f_group=_FPH):
    """`_leg_quadrature` over sub-intervals of [h_low, h_low + rise].

    The primary spline is only C^2 across its 50 file knots, so a single Gauss panel
    converges algebraically and that is what limits |dL_opt| (measured 16.8 m at 24 nodes
    over the 20 000-photon record, against the reviewer's 3 cm / 0.1 ns target).  `panels`
    splits the rise into that many equal parts; `edges_km`, when given, splits at the
    caller's own relative rises above h_low instead - e.g. at the model's spline knots,
    which is the split the kinks actually ask for.  panels=1 with no edges calls
    `_leg_quadrature` once and is bit-identical to M5.
    """
    h = np.asarray(h_low_km, dtype=float)
    rise = np.asarray(rise_m, dtype=float)
    n = rise.size
    angle = np.zeros(n)
    length = np.zeros(n)
    optical = np.zeros(n)
    moving = rise > 0.0
    if not np.any(moving):
        return (angle, length, optical) if want_lengths else angle

    mar = np.asarray(margin, dtype=float)
    upr = np.asarray(uprime_low, dtype=float)
    Nl = np.asarray(N_low, dtype=float)
    left = rise.copy()

    def _step(step):
        nonlocal h, mar, upr, Nl, left, angle, length, optical
        step = np.clip(np.asarray(step, dtype=float), 0.0, left)
        a_i, s_i, o_i = _leg_quadrature(h, step, p, mar, upr, Nl, True, quad=quad,
                                          f_phase=f_phase, f_group=f_group)
        angle += a_i
        length += s_i
        optical += o_i
        mar = mar + _u_rise(h, step, Nl, f_phase)
        h = h + step / 1000.0
        _, upr = _u_and_uprime(h, f_phase)
        Nl, _ = _N_and_dNdh(h)
        left = left - step
        return step

    if edges_km is None:
        for k in range(int(panels)):
            _step(left / float(int(panels) - k))
    else:
        # ABSOLUTE altitudes [km]: each ray is split wherever the grid falls inside its
        # own leg, which is what a spline-knot grid asks for (knots are absolute).
        h_start_m = np.asarray(h_low_km, dtype=float) * 1000.0
        done = np.zeros(n)
        for g_m in np.asarray(edges_km, dtype=float) * 1000.0:
            done = done + _step(np.maximum(g_m - h_start_m - done, 0.0))
        _step(left)
    return (angle, length, optical) if want_lengths else angle


def _depth_from_p(h_obs_km, p, iters=60, f_phase=_FPH):
    """Perigee depth h_obs - h_turn with u(h_turn) = p (vectorized bisection).

    u is monotone with du/dr = O(1), so this is a well-conditioned scalar solve on the
    (few) perigee entries - unlike the near-horizon theta root find it replaces.
    """
    p = np.asarray(p, dtype=float)
    h_obs_km = np.asarray(h_obs_km, dtype=float)
    lo = np.full(p.shape, float(H_GROUND_KM))
    hi = np.array(h_obs_km, dtype=float)
    for _ in range(int(iters)):
        mid = 0.5 * (lo + hi)
        u_mid, _ = _u_and_uprime(mid, f_phase)
        left = u_mid < p
        lo = np.where(left, mid, lo)
        hi = np.where(left, hi, mid)
    return h_obs_km - 0.5 * (lo + hi)


def forward_state_leg(h_obs_km, h_p_km, theta_deg, panels=LEG_PANELS, edges_km=None,
                      quad=None):
    """Production shape: the sight zenith is KNOWN, so there is no root find.

    Same inputs as the table's lookup (theta, h_obs) plus the emission altitude, and the
    same physical outputs; one regularized leg (two for a perigee path).  Returns
    (theta_sight_deg, theta_emit_deg, s_m, L_opt_m, ok, branch) with branch 1 = direct
    sight line above the detector, 2 = perigee path, 3 = emission below the detector,
    0 = refused.  In production theta_sight is algebra from the photon's own direction:
    sin(theta) = p / u(h_obs).  `panels` / `edges_km` / `quad` control the composite leg
    (see `_leg_quadrature_split`); the defaults reproduce the M5 single-panel quadrature.
    """
    return _forward_state_leg(h_obs_km, h_p_km, theta_deg, panels, edges_km, quad)[:6]


_TAU_QUAD = np.polynomial.legendre.leggauss(64)


@cache
def _group_quadrature():
    return np.polynomial.legendre.leggauss(256)


def _leg_optical_depth(h_low_km, rise_m, p, margin, N_low, f_phase, profile):
    """Integrate alpha * ds, splitting exactly at each extinction slab boundary."""
    heights_m, alpha_slab = profile
    h_low_m = 1000.0 * h_low_km
    h_high_m = h_low_m + rise_m
    tau = np.zeros_like(rise_m)
    phases = np.broadcast_to(f_phase, rise_m.shape)
    for k in np.flatnonzero(alpha_slab > 0.0):
        lo = np.maximum(h_low_m, heights_m[k]) if k else h_low_m
        hi = np.minimum(h_high_m, heights_m[k + 1])
        ids = np.flatnonzero(hi > lo)
        if not ids.size:
            continue
        h = lo[ids] / 1000.0
        phase = phases[ids]
        mar = margin[ids] + _u_rise(h_low_km[ids], lo[ids] - h_low_m[ids], N_low[ids], phase)
        _, upr = _u_and_uprime(h, phase)
        N, _ = _N_and_dNdh(h)
        _, length, _ = _leg_quadrature(h, hi[ids] - lo[ids], p[ids], mar, upr, N, True,
                                       quad=_TAU_QUAD, f_phase=phase)
        tau[ids] += alpha_slab[k] * length
    return tau


def _extinction_profile(extinction, wavelength_nm):
    lo, hi, fraction = extinction._lambda_weights(wavelength_nm)
    alpha = extinction.alpha_slab[lo] + fraction * (
        extinction.alpha_slab[hi] - extinction.alpha_slab[lo])
    return extinction.heights_m, alpha


def forward_state_extinction(h_obs_km, h_p_km, theta_deg, extinction, *,
                             wavelength_nm=400.0, dispersion=True, quad=None):
    """As forward_state_leg, with group optical length and a final optical depth array.

    A single wavelength applies to the batch. The phase index sets the trajectory.
    Refused rays have NaN optical depth. The extinction table is transparent above
    its last height, matching the exact tracer. By default the geometric and group
    optical paths use a 256-node rule per leg.
    """
    f_phase, f_group = dispersion_factors(wavelength_nm, dispersion)
    profile = _extinction_profile(extinction, wavelength_nm)
    if quad is None:
        quad = _group_quadrature()
    return _forward_state_leg(h_obs_km, h_p_km, theta_deg, LEG_PANELS, None, quad,
                              f_phase, f_group, profile)


def _forward_state_leg(h_obs_km, h_p_km, theta_deg, panels, edges_km, quad,
                       f_phase=_FPH, f_group=_FPH, profile=None):
    q = prepare_query(h_obs_km, h_p_km, f_phase)
    theta = np.asarray(theta_deg, dtype=float)
    p = q["u_obs"] * np.sin(np.deg2rad(theta))
    up = q["up"]
    descending = np.cos(np.deg2rad(theta)) > 0.0
    direct = up & descending
    turned = up & ~descending

    shape = theta.shape
    theta_emit = np.full(shape, np.nan)
    s = np.zeros(shape)
    optical = np.zeros(shape)
    tau = np.full(shape, np.nan) if profile is not None else None
    ok = np.ones(shape, dtype=bool)
    branch = np.zeros(shape, dtype=np.int8)

    def integrate(h, rise, impact, margin, upr, N):
        _, length, group = _leg_quadrature_split(
            h, rise, impact, margin, upr, N, panels, True, edges_km=edges_km, quad=quad,
            f_phase=f_phase, f_group=f_group)
        depth = (None if profile is None else
                 _leg_optical_depth(h, rise, impact, margin, N, f_phase, profile))
        return length, group, depth

    iu = np.flatnonzero(direct)
    if iu.size:
        rise = (q["h_p"][iu] - q["h_obs"][iu]) * 1000.0
        # margin = u_obs - p in the stable form (never a difference of two Earth-sized
        # numbers): 2 u sin^2((theta - 90)/2), as in the M5 inverse.
        margin = 2.0 * q["u_obs"][iu] * np.sin(0.5 * np.deg2rad(theta[iu] - 90.0)) ** 2
        s[iu], optical[iu], depth = integrate(
            q["h_obs"][iu], rise, p[iu], margin, q["upr_obs"][iu], q["N_obs"][iu])
        if tau is not None:
            tau[iu] = depth
        delta = margin + _u_rise(q["h_obs"][iu], rise, q["N_obs"][iu], f_phase)
        theta_emit[iu] = np.rad2deg(np.arctan2(
            p[iu], np.sqrt(np.maximum(delta * (2.0 * p[iu] + delta), 0.0))))
        branch[iu] = 1

    idn = np.flatnonzero(~up)
    if idn.size:
        rise = (q["h_obs"][idn] - q["h_p"][idn]) * 1000.0
        # Same stable form for the margin at the detector, then walk it DOWN to h_p by the
        # stable difference of u: margin_p = margin_obs - Delta u(h_p -> h_obs).  Writing
        # u_p - p directly costs 10.8 m on the near-tangent below-detector rays.
        margin_obs = 2.0 * q["u_obs"][idn] * np.sin(0.5 * np.deg2rad(theta[idn] - 90.0)) ** 2
        margin = margin_obs - _u_rise(q["h_p"][idn], rise, q["N_p"][idn], f_phase)
        reach = margin >= -MARGIN_TOL_M
        ok[idn] = reach
        sub = idn[reach]
        if sub.size:
            s[sub], optical[sub], depth = integrate(
                q["h_p"][sub], rise[reach], p[sub], margin[reach], q["upr_p"][sub],
                q["N_p"][sub])
            if tau is not None:
                tau[sub] = depth
            delta = np.maximum(margin[reach], 0.0)
            radial = np.sqrt(np.maximum(delta * (2.0 * p[sub] + delta), 0.0))
            theta_emit[sub] = np.rad2deg(np.arctan2(p[sub], -radial))
            branch[sub] = 3

    it = np.flatnonzero(turned)
    if it.size:
        u_ground, _ = _u_and_uprime(H_GROUND_KM, f_phase)
        reach = p[it] >= u_ground - MARGIN_TOL_M
        ok[it] = reach
        sub = it[reach]
        if sub.size:
            depth = _depth_from_p(q["h_obs"][sub], p[sub], f_phase=f_phase)
            h, impact, upr, N, rise_up = _turn_geometry(q, sub, depth, f_phase)
            margin = np.zeros_like(impact)
            s_dn, group_dn, tau_dn = integrate(h, 1000.0 * depth, impact, margin, upr, N)
            s_up, group_up, tau_up = integrate(h, rise_up, impact, margin, upr, N)
            s[sub], optical[sub] = s_dn + s_up, group_dn + group_up
            if tau is not None:
                tau[sub] = tau_dn + tau_up
            delta = _u_rise(h, rise_up, N, f_phase)
            radial = np.sqrt(np.maximum(delta * (2.0 * impact + delta), 0.0))
            theta_emit[sub] = np.rad2deg(np.arctan2(impact, radial))
            branch[sub] = 2

    return theta, theta_emit, s, optical, ok, branch, tau


def theta_from_invariant(h_obs_km, p_m):
    """The arrival zenith from the invariant alone: sin(theta) = p / u(h_obs).

    This is the one line that replaces the root find in the production direction
    (reviewer decision Q1): theta is not solved for, it is arithmetic from the photon's
    own direction.  Returns degrees in [0, 90]; a turned (perigee) ray's theta is
    180 - this value, which the caller resolves from the emission point's central angle.
    """
    h_obs_km = np.asarray(h_obs_km, dtype=float)
    u_obs, _ = _u_and_uprime(h_obs_km)
    return np.rad2deg(np.arcsin(np.clip(np.asarray(p_m, dtype=float) / u_obs, -1.0, 1.0)))


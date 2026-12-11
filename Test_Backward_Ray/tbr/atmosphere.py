"""Atmosphere -> refractive index -> extinction, transcribed from CORSIKA 8.

Anchors are `applications/muon_cherenkov_3d.cpp` unless noted (commit in ../README.md):

  :1904-1935  read the atmprof file (alt_km, rho, thick, n-1), sorted by altitude
  :1912-1927  y = ln(max(n-1, 1e-10))                      <- the 1e-10 floor
  :1930-1966  natural cubic spline of y over the nodes (NR 'spline' recurrence)
  :1968-2024  resample on a uniform 0.01 km grid, alt_min..alt_max
  :2066-2110  runtime lookup: linear in y on that grid; clamp below the grid;
              EXPONENTIAL extrapolation above it, scale height from the last two
              grid nodes, hard ln(1e-10) floor -> n-1 = 0
  :2131-2137  n_phase = 1 + N*f_phase, n_group = 1 + N*f_group, with
              f_phase = 0.967 + 0.033*(400/lam)^2.5
              f_group = 0.967 + 0.1155*(400/lam)^2.5
              (f = 1 in production: every run used --disable-dispersion)

Three details that are easy to get wrong and are asserted in the tests:

  1. The fine grid has **12000** nodes with its TOP at **119.99 km**, not 120 km:
     the C++ accumulates `alt_km += 0.01` in binary floating point and the 12001st
     value overshoots the last table node.  The app logs "12000 nodes,
     z=[6371000, 6490990] m" and 6490990 - 6371000 = 119990 m.
  2. Above that top node the profile is NOT vacuum: it decays exponentially
     until ln(N) < ln(1e-10), and only then becomes 0.
  3. The dispersion factors are a two-parameter FIT that is identical at 400 nm
     by construction - not a Sellmeier/Edlen formula.  Disabled => exactly 1.

`RefractiveIndexTable` mirrors corsika/modules/cherenkov/RefractiveIndexTable.hpp:
same grid, same interpolation written as N(z) = N_i*exp(b_i*(z-z_i)), plus the
vertical column integral A(z) = int_{z_min}^{z} N dz' and dNdz = b_i*N(z).

`Extinction` reads the CHASM-format optical-depth table the C++ reader expects
(corsika/modules/cherenkov/AtmosphericAbsorption.hpp:11-31):
    line 1: n_wavelengths n_heights
    line 2: lambda [nm] ...
    line 3: height [m] ...
    rows  : tau(lambda, h), one row per wavelength, one column per height
The shipped file is modules/data/CHERENKOV/atmosphere/abstable_MODTRAN_new.dat and
is **bottom-up** (tau = 0 at h = 0, growing with height).  The C++ header comment
says "from height h to the top of the atmosphere", which contradicts the data; the
code's difference tau(h_emit) - tau(h_det) is nevertheless correct for a bottom-up
table.  alpha = d(tau)/dh is built exactly as the C++ does.
"""

from __future__ import annotations

import math
from dataclasses import dataclass
from pathlib import Path

import numpy as np

EARTH_RADIUS_M = 6_371_000.0  # constants::EarthRadius::Mean
N_FLOOR = 1.0e-10
LN_FLOOR = math.log(N_FLOOR)
FINE_STEP_KM = 0.01
B_SMALL = 1.0e-12


def read_atmprof(path):
    """(alt_km, n_minus_1) of a CORSIKA atmprof file, sorted by altitude."""
    alt, n1 = [], []
    with open(path) as fh:
        for line in fh:
            s = line.strip()
            if not s or s.startswith("#"):
                continue
            parts = s.split()
            if len(parts) < 4:
                continue
            alt.append(float(parts[0]))
            n1.append(float(parts[3]))
    alt = np.asarray(alt, float)
    n1 = np.asarray(n1, float)
    if alt.size < 3:
        raise ValueError(f"{path}: need >= 3 atmosphere nodes, got {alt.size}")
    order = np.argsort(alt)
    return alt[order], n1[order]


def natural_cubic_spline_second_derivatives(x, y):
    """Numerical Recipes 'spline', natural end conditions.

    Line-by-line transcription of the C++ tridiagonal solve, so the coefficients
    are comparable: alpha_i = 3/h_i*dY_i - 3/h_{i-1}*dY_{i-1}, forward sweep
    (l, mu, z), back substitution c[i] = z[i] - mu[i]*c[i+1] with c[n-1] = 0.
    The result is the array the C++ calls `atmSplineCoeffs`.
    """
    x = np.asarray(x, float)
    y = np.asarray(y, float)
    n = x.size
    c = np.zeros(n)
    if n < 3:
        return c
    h = np.diff(x)
    alpha = np.zeros(n)
    for i in range(1, n - 1):
        alpha[i] = 3.0 / h[i] * (y[i + 1] - y[i]) - 3.0 / h[i - 1] * (y[i] - y[i - 1])
    l = np.zeros(n)
    mu = np.zeros(n)
    z = np.zeros(n)
    l[0] = 1.0
    for i in range(1, n - 1):
        l[i] = 2.0 * (x[i + 1] - x[i - 1]) - h[i - 1] * mu[i - 1]
        mu[i] = h[i] / l[i]
        z[i] = (alpha[i] - h[i - 1] * z[i - 1]) / l[i]
    l[n - 1] = 1.0
    for j in range(n - 1, 0, -1):
        c[j - 1] = z[j - 1] - mu[j - 1] * c[j]
    return c


def spline_eval(x, y, c, xq, denominator=6.0):
    """The C++ interpolation formula, vectorised:
        S(xq) = A*y1 + B*y2 + ((A^3-A)*c1 + (B^3-B)*c2)*h^2/denominator

    `denominator=6.0` is the C++ as it stands.  That is a **defect**: the
    coefficients the C++ solves for are the Burden-Faires quadratic
    coefficients c_j of S_j(x) = a + b(x-x_j) + c(x-x_j)^2 + d(x-x_j)^3, whose
    correct companion in this formula is h^2/**3**, not h^2/6.  Verified against
    the C++'s own CHER_DUMP_TABLE dump: dividing by 3 reproduces a true natural
    cubic spline to 7e-15, dividing by 6 does not (max |d ln N| = 0.036, i.e.
    3.7 % in n-1, worst near 102 km).  Use denominator=6.0 to match the C++
    bit-for-bit, 3.0 to see the magnitude of the defect.
    """
    x = np.asarray(x, float)
    y = np.asarray(y, float)
    xq = np.asarray(xq, float)
    scalar = xq.ndim == 0
    xq = np.atleast_1d(xq)
    i2 = np.clip(np.searchsorted(x, xq, side="right"), 1, x.size - 1)
    i1 = i2 - 1
    h = x[i2] - x[i1]
    A = (x[i2] - xq) / h
    B = (xq - x[i1]) / h
    out = (A * y[i1] + B * y[i2]
           + ((A ** 3 - A) * c[i1] + (B ** 3 - B) * c[i2]) * (h * h) / denominator)
    return float(out[0]) if scalar else out


def dispersion_factors(wavelength_nm, enabled=True):
    """(f_phase, f_group) - the C++'s fitted factors, verbatim.

    Both are 1.0 at 400 nm by construction.  `enabled=False` (the production
    configuration) gives exactly 1.0, 1.0.
    """
    if not enabled or wavelength_nm is None or float(wavelength_nm) <= 0.0:
        return 1.0, 1.0
    p = (400.0 / float(wavelength_nm)) ** 2.5
    return 0.967 + 0.033 * p, 0.967 + 0.1155 * p


@dataclass
class AtmProfile:
    """The C++ atmosphere chain, resampled and ready for lookup."""

    path: Path
    alt_km: np.ndarray          # the file's nodes
    n_minus_1: np.ndarray       # the file's (n-1) at those nodes
    ln_n_minus_1: np.ndarray    # ln(max(n-1, 1e-10))
    spline_c: np.ndarray        # natural-spline coefficients of ln(n-1)
    fine_alt_km: np.ndarray     # uniform grid, 0.01 km step, 12000 nodes
    fine_ln_n: np.ndarray       # ln(n-1) on the fine grid

    @property
    def fine_n(self):
        """N = (n-1) on the fine grid."""
        return np.exp(self.fine_ln_n)

    @property
    def top_km(self):
        return float(self.fine_alt_km[-1])

    @classmethod
    def from_file(cls, path, fine_step_km=FINE_STEP_KM, spline_denominator=6.0):
        """spline_denominator=6.0 reproduces the C++ exactly; 3.0 evaluates the
        very same coefficients correctly (see spline_eval)."""
        alt, n1 = read_atmprof(path)
        ln_n = np.log(np.maximum(n1, N_FLOOR))
        c = natural_cubic_spline_second_derivatives(alt, ln_n)
        # The C++ accumulation loop reproduced as-is.  This is what makes the grid
        # 12000 nodes long with its top at 119.99 km instead of 120.0/120.01 km.
        alts, a, top = [], float(alt[0]), float(alt[-1])
        while a <= top:
            alts.append(a)
            a += fine_step_km
        fine = np.asarray(alts, float)
        fine_ln = spline_eval(alt, ln_n, c, fine,
                              denominator=spline_denominator)
        return cls(Path(path), alt, n1, ln_n, c, fine, fine_ln)

    # ---- the runtime lookup (muon_cherenkov_3d.cpp refrIndexFunc) ---------------
    def ln_n_at_alt_km(self, alt_km):
        """ln(n-1) with the C++ clamp/extrapolate rules; -inf means 'floored to 0'."""
        v = np.atleast_1d(np.asarray(alt_km, float))
        fine = self.fine_alt_km
        out = np.empty(v.shape, float)
        below = v <= fine[0]
        above = v >= fine[-1]
        inner = ~(below | above)
        out[below] = self.fine_ln_n[0]
        if above.any():
            ln_top, ln_prev = self.fine_ln_n[-1], self.fine_ln_n[-2]
            scale_km = (fine[-1] - fine[-2]) / (ln_prev - ln_top)
            extrap = ln_top - (v[above] - fine[-1]) / scale_km
            out[above] = np.where(extrap < LN_FLOOR, -np.inf, extrap)
        if inner.any():
            i2 = np.clip(np.searchsorted(fine, v[inner], side="right"), 1, fine.size - 1)
            i1 = i2 - 1
            t = (v[inner] - fine[i1]) / (fine[i2] - fine[i1])
            out[inner] = self.fine_ln_n[i1] + t * (self.fine_ln_n[i2] - self.fine_ln_n[i1])
        return out

    def n_minus_1_at(self, h_asl_m):
        """N(h) = (n-1) at height above sea level [m]."""
        return np.exp(self.ln_n_at_alt_km(np.asarray(h_asl_m, float) / 1000.0))

    def dln_n_dh(self, h_asl_m):
        """d ln(N)/dh [1/m]: 0 below the grid, -(1/H_ext) in the extrapolation zone."""
        v = np.atleast_1d(np.asarray(h_asl_m, float)) / 1000.0
        fine = self.fine_alt_km
        out = np.zeros(v.shape, float)
        above = v >= fine[-1]
        inner = (v > fine[0]) & ~above
        if inner.any():
            i2 = np.clip(np.searchsorted(fine, v[inner], side="right"), 1, fine.size - 1)
            i1 = i2 - 1
            out[inner] = (self.fine_ln_n[i2] - self.fine_ln_n[i1]) / (
                (fine[i2] - fine[i1]) * 1000.0)
        if above.any():
            ln_top, ln_prev = self.fine_ln_n[-1], self.fine_ln_n[-2]
            scale_m = ((fine[-1] - fine[-2]) / (ln_prev - ln_top)) * 1000.0
            out[above] = -1.0 / scale_m
        return out

    def refractive_index(self, h_asl_m, wavelength_nm=None, dispersion=False):
        """(n_phase, n_group) - the C++ primaries, verbatim."""
        n1 = self.n_minus_1_at(h_asl_m)
        f_ph, f_gr = dispersion_factors(wavelength_nm, dispersion)
        return 1.0 + n1 * f_ph, 1.0 + n1 * f_gr


class RefractiveIndexTable:
    """Mirror of corsika/modules/cherenkov/RefractiveIndexTable.hpp.

    Same uniform grid as the runtime lookup, with the interpolation written in
    the exponential form and the vertical column integral A(z) integrated
    exactly over it.  Indexed by ABSOLUTE z [m]; z_min = EarthRadius::Mean.
    """

    def __init__(self, profile):
        self.z_min = EARTH_RADIUS_M + float(profile.fine_alt_km[0]) * 1000.0
        self.dz = (float(profile.fine_alt_km[1]) - float(profile.fine_alt_km[0])) * 1000.0
        self.N = np.array(profile.fine_n, dtype=float)
        self.ln_N = np.array(profile.fine_ln_n, dtype=float)
        n = self.N.size
        self.B = np.zeros(n - 1)
        good = (self.N[:-1] > 0.0) & (self.N[1:] > 0.0)
        self.B[good] = np.log(self.N[1:][good] / self.N[:-1][good]) / self.dz
        self.A = np.zeros(n)
        for i in range(n - 1):
            b = self.B[i]
            if abs(b) < B_SMALL:
                dA = self.dz * 0.5 * (self.N[i] + self.N[i + 1])   # trapezoid
            else:
                dA = (self.N[i + 1] - self.N[i]) / b               # exact
            self.A[i + 1] = self.A[i] + dA
        ln_ratio = self.ln_N[-1] - self.ln_N[-2]
        self.H_ext = self.dz / (-ln_ratio) if ln_ratio < -1e-12 else self.dz
        self.N_min = self.N[0]
        self.N_max = self.N[-1]

    @property
    def size(self):
        return self.N.size

    @property
    def z_max(self):
        return self.z_min + (self.N.size - 1) * self.dz

    def cell_index(self, abs_z_m):
        z = abs_z_m - self.z_min
        if z <= 0.0:
            return 0
        i = int(z / self.dz)
        return min(i, self.N.size - 2)

    def N_of(self, abs_z_m):
        """N(z) = (n-1) at absolute z, with clamp below and exponential above."""
        z = abs_z_m - self.z_min
        if z <= 0.0:
            return float(self.N_min)
        if z >= (self.N.size - 1) * self.dz:
            if self.H_ext <= 0.0:
                return float(self.N_max)
            dz_up = abs_z_m - self.z_max
            ln_n = (math.log(self.N_max if self.N_max > 1e-300 else 1e-300)
                    - dz_up / self.H_ext)
            return 0.0 if ln_n < LN_FLOOR else math.exp(ln_n)
        i = self.cell_index(abs_z_m)
        t = z / self.dz - i
        b = self.B[i]
        if abs(b) < B_SMALL:
            return float(self.N[i] + t * (self.N[i + 1] - self.N[i]))
        return float(self.N[i] * math.exp(b * t * self.dz))

    def A_of(self, abs_z_m):
        """A(z) = int_{z_min}^{z} N dz' [m]; A(z_min) = 0."""
        z = abs_z_m - self.z_min
        if z <= 0.0:
            return float(self.N_min * z)
        if z >= (self.N.size - 1) * self.dz:
            if self.H_ext <= 0.0:
                return float(self.A[-1])
            dz_up = abs_z_m - self.z_max
            dz_floor = (self.H_ext * (math.log(self.N_max) - LN_FLOOR)
                        if self.N_max > N_FLOOR else 0.0)
            dz_eff = min(dz_up, dz_floor)
            return float(self.A[-1] + self.N_max * self.H_ext
                         * (1.0 - math.exp(-dz_eff / self.H_ext)))
        i = self.cell_index(abs_z_m)
        t = z - i * self.dz
        b = self.B[i]
        if abs(b) < B_SMALL:
            return float(self.A[i] + self.N[i] * t
                         + 0.5 * (self.N[i + 1] - self.N[i]) * t * t / self.dz)
        return float(self.A[i] + (self.N[i] * math.exp(b * t) - self.N[i]) / b)

    def dNdz(self, abs_z_m):
        """Analytic N'(z) = b_i * N(z) (no finite differences, as the C++)."""
        return float(self.B[self.cell_index(abs_z_m)] * self.N_of(abs_z_m))


@dataclass
class Extinction:
    """CHASM-format optical-depth table (AtmosphericAbsorption.hpp:11-31)."""

    path: Path
    wavelengths_nm: np.ndarray
    heights_m: np.ndarray
    tau: np.ndarray            # [lam, h], cumulative optical depth from the ground
    alpha_slab: np.ndarray     # [lam, slab] = max(0, dtau/dh)   [1/m]

    @classmethod
    def from_file(cls, path):
        with open(path) as fh:
            head = fh.readline().split()
            n_w, n_h = int(head[0]), int(head[1])
            waves = np.array([float(x) for x in fh.readline().split()[:n_w]], float)
            heights = np.array([float(x) for x in fh.readline().split()[:n_h]], float)
            rows = []
            for line in fh:
                if not line.strip():
                    continue
                vals = [float(x) for x in line.split()]
                if len(vals) < n_h:
                    continue
                rows.append(vals[:n_h])
        tau = np.asarray(rows, float)
        if tau.shape != (n_w, n_h):
            raise ValueError(f"{path}: expected {n_w}x{n_h} tau rows, got {tau.shape}")
        alpha = np.zeros((n_w, n_h - 1))
        for k in range(n_h - 1):
            dh = heights[k + 1] - heights[k]
            if dh > 0.0:
                alpha[:, k] = np.maximum(0.0, (tau[:, k + 1] - tau[:, k]) / dh)
        return cls(Path(path), waves, heights, tau, alpha)

    def _lambda_weights(self, lam_nm):
        w = self.wavelengths_nm
        i2 = int(np.clip(np.searchsorted(w, lam_nm, side="right"), 1, w.size - 1))
        i1 = i2 - 1
        t = (lam_nm - w[i1]) / (w[i2] - w[i1])
        return i1, i2, t

    def _height_bracket(self, h_m):
        k2 = int(np.clip(np.searchsorted(self.heights_m, h_m, side="right"),
                         1, self.heights_m.size - 1))
        k1 = k2 - 1
        dh = self.heights_m[k2] - self.heights_m[k1]
        f = 0.0 if dh == 0.0 else (h_m - self.heights_m[k1]) / dh
        return k1, k2, f

    def alpha(self, lam_nm, h_m):
        """Extinction [1/m] in the slab containing h (per-slab, as the C++)."""
        i1, i2, t = self._lambda_weights(lam_nm)
        k = max(0, min(self._height_bracket(h_m)[0], self.alpha_slab.shape[1] - 1))
        a = self.alpha_slab[i1, k] + t * (self.alpha_slab[i2, k] - self.alpha_slab[i1, k])
        return float(max(0.0, a))

    def _tau_interp(self, lam_nm, h_m):
        i1, i2, t = self._lambda_weights(lam_nm)
        k1, k2, f = self._height_bracket(h_m)
        t1 = self.tau[i1, k1] + t * (self.tau[i2, k1] - self.tau[i1, k1])
        t2 = self.tau[i1, k2] + t * (self.tau[i2, k2] - self.tau[i1, k2])
        return t1 + f * (t2 - t1)

    def tau_vertical(self, lam_nm, h_from_m, h_to_m):
        """tau of the layer between two heights on a vertical path.

        The table is bottom-up, so this is tau(h_to) - tau(h_from) - which is
        exactly the difference the C++ forms (`getTransmission`).  Above the
        table top the value saturates at the last column, matching the C++'s
        clamping bilinear interpolation.
        """
        return float(self._tau_interp(lam_nm, h_to_m) - self._tau_interp(lam_nm, h_from_m))

    @property
    def transparent(self):
        return self.tau.size == 0


# ==== END ====




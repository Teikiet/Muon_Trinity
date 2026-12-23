"""ctypes wrapper for the compiled M4 launch-only route and C8 route."""
import ctypes
from pathlib import Path

import numpy as np

DP = np.ctypeslib.ndpointer(dtype=np.float64, flags="C_CONTIGUOUS")
IP = np.ctypeslib.ndpointer(dtype=np.int32, flags="C_CONTIGUOUS")
PTR = ctypes.c_void_p
INT = ctypes.c_int
DOUBLE = ctypes.c_double

OUT_FIELDS = (
    "x", "y", "z", "dx", "dy", "dz", "L", "Lopt", "tau", "step",
    "L_sphere", "Lopt_group_sphere", "tau_sphere", "r_aperture",
    "theta_sight_deg", "theta_inv_deg", "branch", "sx", "sy", "sz",
    "Lopt_phase_sphere", "n_valid", "sag_m", "r_turn",
)
INFO_FIELDS = ("status", "hit", "branch", "reason", "n_valid", "n_exists",
               "row_status", "height_method")


def load_library(path):
    lib = ctypes.CDLL(str(path))
    lib.m4_create.argtypes = [
        DP, DP, DP, INT, DOUBLE, DOUBLE, DOUBLE, DOUBLE, DOUBLE, DOUBLE, DOUBLE,
        DP, INT, DP, DP, DP, DP, DOUBLE,
        DP, INT, DP, DP, DP, DOUBLE,
        DP, INT, DP, INT, INT]
    lib.m4_create.restype = PTR
    lib.m4_free.argtypes, lib.m4_free.restype = [PTR], None
    lib.m4_lookup.argtypes = [PTR, DOUBLE, DOUBLE, DP, IP]
    lib.m4_lookup.restype = INT
    lib.m4_route.argtypes = [PTR, DP, DP, DOUBLE, DP, IP]
    lib.m4_route.restype = INT
    lib.m4_route_timed.argtypes = [PTR, DP, DP, DOUBLE, DP, IP, DP, INT]
    lib.m4_route_timed.restype = INT
    lib.c8_create.argtypes = [DP, DP, INT, DOUBLE, DOUBLE]
    lib.c8_create.restype = PTR
    lib.c8_create_cached.argtypes = [DP, DP, INT, DOUBLE, DOUBLE, ctypes.c_char_p]
    lib.c8_create_cached.restype = PTR
    lib.c8_free.argtypes, lib.c8_free.restype = [PTR], None
    lib.c8_route.argtypes = [PTR, DP, DP, DOUBLE, DP, IP]
    lib.c8_route.restype = INT
    lib.c8_route_timed.argtypes = [PTR, DP, DP, DOUBLE, DP, IP, DP, INT]
    lib.c8_route_timed.restype = INT
    return lib


def _arr(x, dtype=np.float64):
    return np.ascontiguousarray(x, dtype=dtype)


def build_m4(lib, upper, lower, model, ext_heights, ext_alpha, wavelength):
    """Create a C++ M4 table from Python BackwardTable/DownwardTable rows."""
    alt = _arr([float(v) for v in model.alt_km])
    ln = _arr([float(v) for v in model.lnN])
    coeff = _arr([float(v) for v in model.c])
    heights_up = _arr(upper.heights)
    heights_down = _arr(lower.heights)
    n_up, n_down = len(heights_up), len(heights_down)
    n_p = int(upper.n_p)
    ptr = lib.m4_create(
        alt, ln, coeff, len(alt),
        float(upper.f_phase), float(model.f_group),
        float(upper.r_obs), float(upper.r_ground), float(upper.r_top),
        float(upper.q_obs), float(upper.q_ground),
        heights_up, n_up, _arr(upper.u_nodes), _arr(upper.w_nodes),
        _arr(upper.direct), _arr(upper.grazing), float(upper.cos_limit),
        heights_down, n_down, _arr(lower.xi_nodes), _arr(lower.cos_critical),
        _arr(lower.values), float(lower.theta_max_deg),
        _arr(ext_heights), len(ext_heights), _arr(ext_alpha), len(ext_alpha), n_p)
    if not ptr:
        raise RuntimeError("m4_create failed")
    return ptr


def build_c8(lib, profile_path, obs, top, cache_path=None):
    alt, ln = np.loadtxt(profile_path).T
    if cache_path:
        ptr = lib.c8_create_cached(_arr(alt), _arr(ln), len(alt), float(obs), float(top),
                                   str(cache_path).encode())
    else:
        ptr = lib.c8_create(_arr(alt), _arr(ln), len(alt), float(obs), float(top))
    if not ptr:
        raise RuntimeError("c8_create failed")
    return ptr


def lookup_m4(lib, ptr, theta_deg, h):
    out = np.empty(8, dtype=np.float64)
    info = np.empty(8, dtype=np.int32)
    lib.m4_lookup(ptr, float(theta_deg), float(h), out, info)
    return dict(zip(("Phi", "L", "Lopt", "tau", "r_t", "p", "theta_deg", "h"), out)), \
        dict(zip(("status", "piece", "height_method", "valid"), info[:4]))


def query(launch, direction, center, normal, fp=1.0, fg=1.0):
    return _arr(np.r_[np.asarray(launch, float), np.asarray(direction, float),
                      np.asarray(center, float), np.asarray(normal, float),
                      float(fp), float(fg)])


def basis_array(plane_x, plane_y, normal):
    return _arr(np.r_[np.asarray(plane_x, float), np.asarray(plane_y, float),
                      np.asarray(normal, float)])


def route_m4(lib, ptr, q, basis, radius, reps=0):
    out = np.empty(24, dtype=np.float64)
    info = np.empty(8, dtype=np.int32)
    if reps > 0:
        ns = np.empty(1, dtype=np.float64)
        lib.m4_route_timed(ptr, q, basis, float(radius), out, info, ns, int(reps))
        ns = float(ns[0])
    else:
        lib.m4_route(ptr, q, basis, float(radius), out, info)
        ns = np.nan
    return dict(zip(OUT_FIELDS, out)), dict(zip(INFO_FIELDS, info)), ns


def route_c8(lib, ptr, q, basis, radius, reps=0):
    out = np.empty(24, dtype=np.float64)
    info = np.empty(8, dtype=np.int32)
    if reps > 0:
        ns = np.empty(1, dtype=np.float64)
        lib.c8_route_timed(ptr, q, basis, float(radius), out, info, ns, int(reps))
        ns = float(ns[0])
    else:
        lib.c8_route(ptr, q, basis, float(radius), out, info)
        ns = np.nan
    return dict(zip(OUT_FIELDS, out)), dict(zip(INFO_FIELDS, info)), ns

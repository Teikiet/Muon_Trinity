#!/usr/bin/env python3
"""Run C8, M4 (500/800 nodes, launch-only) and M5 on one ray shard.

Both C8 and M4 receive only emission position, unit direction, wavelength and
the exact detector geometry.  M4 solves the arrival angle and selects the
branch from the invariant; C8 uses the copied fork table.  The timed production
route is the compiled straight projection; the certified DOP853 sphere-to-plane
continuation is the accuracy diagnostic.  Per-photon results keep the original
row IDs.
"""
import argparse
import ctypes
from pathlib import Path
import sys
import time

import numpy as np
from dataclasses import replace

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from scripts import m5e_plane_replay as cartesian
from scripts import m7_production_common as common
from scripts import m7_production_cpp as cpp
from scripts import telescope_hybrid_scan as scan
from tbr.atmosphere import Extinction, dispersion_factors
from tbr.model import make_model
from tbr.paths import ABS_FILE

M4_BRANCH_NAMES = ("direct", "returning", "down", "below-returning")
M5_STATUS_CODE = {"hit": 0, "miss": 1, "ambiguous": 2}


def padded_profile(ext):
    return replace(ext, heights_m=np.r_[ext.heights_m, scan.TOP + 1.0],
                   tau=np.column_stack((ext.tau, ext.tau[:, -1])),
                   alpha_slab=np.pad(ext.alpha_slab, ((0, 0), (0, 1))))


def build_tables(lib, ext, wavelengths, nodes, profile_1m, profile_10m,
                 cache_1m, cache_10m, only_cache=False):
    padded = padded_profile(ext)
    profiles = {lam: scan._profile(padded, lam) for lam in wavelengths}
    m4 = {}
    if not only_cache:
        for n in nodes:
            cached = scan._build_tables(ext, wavelengths, n)
            for lam in wavelengths:
                upper, lower = cached[lam]
                model = make_model("primary", wavelength_nm=lam, dispersion=True)
                m4[(lam, n)] = cpp.build_m4(lib, upper, lower, model,
                                            padded.heights_m, profiles[lam][1], lam)
    c8_1 = cpp.build_c8(lib, profile_1m, scan.OBS, scan.TOP, cache_1m)
    c8_10 = cpp.build_c8(lib, profile_10m, scan.OBS, scan.TOP, cache_10m)
    return m4, c8_1, c8_10, profiles


def eval_cpp(func, ptr, q, basis, radius, reps, dispatch_repeats=3):
    out = np.empty(24, dtype=np.float64)
    info = np.empty(8, dtype=np.int32)
    ns = np.empty(1, dtype=np.float64)
    times = []
    for _ in range(dispatch_repeats):
        t0 = time.perf_counter_ns()
        func(ptr, q, basis, float(radius), out, info, ns, 0)
        times.append(time.perf_counter_ns() - t0)
    ns.fill(np.nan)
    func(ptr, q, basis, float(radius), out, info, ns, int(reps))
    return out.copy(), info.copy(), float(ns[0]), float(np.median(times))


def unpack(out, info, kernel_ns, dispatch_ns):
    return dict(
        status=int(info[0]), reason=int(info[3]), branch=int(info[2]),
        pos=out[0:3].copy(), dir=out[3:6].copy(), sphere_pos=out[17:20].copy(),
        L=float(out[6]), Lopt=float(out[7]), tau=float(out[8]), step=float(out[9]),
        L_sphere=float(out[10]), Lopt_sphere=float(out[11]), tau_sphere=float(out[12]),
        r_ap=float(out[13]), hit=int(info[1]), theta_sight=float(out[14]),
        theta_inv=float(out[15]), sag=float(out[22]), r_turn=float(out[23]),
        kernel_ns=kernel_ns, dispatch_ns=dispatch_ns,
    )


def certified_from(res, is_c8, lam, row, profile, top, radius):
    if res["status"] != 0:
        return dict(status=-1, pos=np.full(3, np.nan), dir=np.full(3, np.nan),
                    L=np.nan, Lopt=np.nan, tau=np.nan, r_ap=np.nan, hit=0,
                    theta_sight=np.nan, ns=np.nan)
    t0 = time.perf_counter_ns()
    cont = common.certified_continuation(
        res["sphere_pos"], res["dir"], res["step"], lam, row["plane_center"],
        row["plane_normal"], profile, top)
    ns = float(time.perf_counter_ns() - t0)
    if cont["status"] != "ok":
        return dict(status=-2, pos=np.full(3, np.nan), dir=np.full(3, np.nan),
                    L=np.nan, Lopt=np.nan, tau=np.nan, r_ap=np.nan, hit=0,
                    theta_sight=np.nan, ns=ns)
    L = res["L_sphere"] + cont["s"]
    Lopt = res["Lopt_sphere"] + cont["group"]
    tau = np.nan if is_c8 else res["tau_sphere"] + cont["tau"]
    r_ap = common.aperture_radius(row["plane_center"], row["plane_x"], row["plane_y"],
                                  cont["pos"])
    theta = common.sight_zenith_deg(cont["pos"], cont["direction"])
    return dict(status=0, pos=cont["pos"], dir=cont["direction"], L=L, Lopt=Lopt,
                tau=tau, r_ap=r_ap, hit=int(r_ap <= radius), theta_sight=theta, ns=ns)


FIELDS = ("status", "reason", "branch", "pos", "dir", "sphere_pos", "L", "Lopt",
          "tau", "step", "L_sphere", "Lopt_sphere", "tau_sphere", "r_ap", "hit",
          "theta_sight", "theta_inv", "sag", "r_turn", "kernel_ns", "dispatch_ns")
CERT_FIELDS = ("status", "pos", "dir", "L", "Lopt", "tau", "r_ap", "hit",
               "theta_sight", "ns")


def empty_result():
    nan3 = np.full(3, np.nan)
    return dict(status=3, reason=3, branch=-1, pos=nan3.copy(), dir=nan3.copy(),
                sphere_pos=nan3.copy(), L=np.nan, Lopt=np.nan, tau=np.nan,
                step=np.nan, L_sphere=np.nan, Lopt_sphere=np.nan, tau_sphere=np.nan,
                r_ap=np.nan, hit=0, theta_sight=np.nan, theta_inv=np.nan,
                sag=np.nan, r_turn=np.nan, kernel_ns=np.nan, dispatch_ns=np.nan)


def evaluate_ray(lib, m4tabs, c8_1, c8_10, profiles_cert, ext, row, nodes, reps,
                 do_cert, do_m5):
    lam = float(row["wavelength_nm"])
    fp, fg = dispersion_factors(lam, True)
    q = cpp.query(row["launch"], row["direction"], row["plane_center"],
                  row["plane_normal"], fp, fg)
    basis = cpp.basis_array(row["plane_x"], row["plane_y"], row["plane_normal"])
    radius = float(row["radius_m"])
    out = {}
    o, i, k, d = eval_cpp(lib.c8_route_timed, c8_1, q, basis, radius, reps)
    out["c8"] = unpack(o, i, k, d)
    o, i, k, d = eval_cpp(lib.c8_route_timed, c8_10, q, basis, radius, 0, 1)
    out["c8_10m"] = unpack(o, i, k, d)
    for n in nodes:
        o, i, k, d = eval_cpp(lib.m4_route_timed, m4tabs[(lam, n)], q, basis, radius, reps)
        out[f"m4_{n}"] = unpack(o, i, k, d)
    if do_m5:
        times, m5 = [], None
        for _ in range(2):
            t0 = time.perf_counter_ns()
            m5 = common.m5_route(row["launch"], row["direction"], lam,
                                 row["plane_center"], row["plane_normal"], ext)
            times.append(time.perf_counter_ns() - t0)
        m5_ns = float(np.median(times))
        code = M5_STATUS_CODE.get(m5["status"], 3)
        if m5["status"] == "hit":
            r_ap = common.aperture_radius(row["plane_center"], row["plane_x"],
                                          row["plane_y"], m5["pos"])
            hit = int(r_ap <= radius)
            theta = common.sight_zenith_deg(m5["pos"], m5["direction"])
        else:
            r_ap = np.nan; hit = 0; theta = np.nan
        out["m5"] = dict(status=code, reason=code, branch=-1, pos=m5["pos"],
                         dir=m5["direction"], sphere_pos=np.full(3, np.nan),
                         L=m5["s"], Lopt=m5["group"], tau=m5["tau"], step=np.nan,
                         L_sphere=np.nan, Lopt_sphere=np.nan, tau_sphere=np.nan,
                         r_ap=r_ap, hit=hit, theta_sight=theta, theta_inv=np.nan,
                         sag=np.nan, r_turn=np.nan, kernel_ns=m5_ns, dispatch_ns=0.0)
    else:
        out["m5"] = empty_result()
    if do_cert:
        for key, is_c8 in (("c8", True), ("m4_500", False), ("m4_800", False)):
            if key in out:
                out[key + "_cert"] = certified_from(out[key], is_c8, lam, row,
                                                    profiles_cert[lam], scan.TOP, radius)
    return out


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--rays", type=Path, nargs="*", default=[])
    parser.add_argument("--output", type=Path, default=Path("/dev/null"))
    parser.add_argument("--library", type=Path, required=True)
    parser.add_argument("--profile-1m", type=Path, required=True)
    parser.add_argument("--profile-10m", type=Path, required=True)
    parser.add_argument("--cache-1m", type=Path, required=True)
    parser.add_argument("--cache-10m", type=Path, required=True)
    parser.add_argument("--nodes", default="500,800")
    parser.add_argument("--reps", type=int, default=32)
    parser.add_argument("--no-certified", action="store_true")
    parser.add_argument("--no-m5", action="store_true")
    parser.add_argument("--build-c8-cache", action="store_true")
    parser.add_argument("--limit", type=int)
    args = parser.parse_args()
    nodes = tuple(int(v) for v in args.nodes.split(",") if v)
    ext = Extinction.from_file(ABS_FILE)
    cartesian._init_worker()
    lib = cpp.load_library(args.library)
    if args.build_c8_cache:
        build_tables(lib, ext, (), (), args.profile_1m, args.profile_10m,
                     args.cache_1m, args.cache_10m, only_cache=True)
        print("built C8 caches", flush=True)
        return
    if not args.rays:
        parser.error("--rays is required unless --build-c8-cache is used")
    parts = []
    for path in args.rays:
        with np.load(path) as z:
            parts.append({k: z[k] for k in z.files})
    rays = {k: np.concatenate([p[k] for p in parts]) for k in parts[0]}
    order = np.argsort(rays["row_id"], kind="stable")
    rays = {k: v[order] for k, v in rays.items()}
    if args.limit:
        rays = {k: v[:args.limit] for k, v in rays.items()}
    wavelengths = tuple(sorted(set(rays["wavelength_nm"].tolist())))
    m4tabs, c8_1, c8_10, _ = build_tables(
        lib, ext, wavelengths, nodes, args.profile_1m, args.profile_10m,
        args.cache_1m, args.cache_10m)
    profiles_cert = {lam: scan._profile(ext, lam) for lam in wavelengths}
    base = ("row_id", "launch", "direction", "height_m", "view_theta_deg",
            "wavelength_nm", "offset_m", "plane_center", "plane_normal", "plane_x",
            "plane_y", "radius_m", "target", "reference_direction",
            "reference_length_m", "reference_optical_m", "reference_tau",
            "reference_sight_zenith_deg", "reference_aperture_radius_m",
            "reference_hit", "branch", "theta_index")
    result = {k: rays[k] for k in base}
    method_keys = ["c8", "c8_10m"] + [f"m4_{n}" for n in nodes] + ["m5"]
    cert_keys = [f"{k}_cert" for k in ("c8", "m4_500", "m4_800") if k in method_keys]
    n_rays = len(rays["row_id"])
    for key in method_keys:
        for field in FIELDS:
            shape = (n_rays, 3) if field in ("pos", "dir", "sphere_pos") else (n_rays,)
            dtype = np.int32 if field in ("status", "reason", "branch", "hit") else np.float64
            fill = -1 if dtype == np.int32 else np.nan
            result[f"{key}_{field}"] = np.full(shape, fill, dtype=dtype)
    for key in cert_keys:
        for field in CERT_FIELDS:
            shape = (n_rays, 3) if field in ("pos", "dir") else (n_rays,)
            dtype = np.int32 if field in ("status", "hit") else np.float64
            fill = -1 if dtype == np.int32 else np.nan
            result[f"{key}_{field}"] = np.full(shape, fill, dtype=dtype)
    start = time.time()
    for j in range(n_rays):
        row = {k: rays[k][j] for k in base}
        out = evaluate_ray(lib, m4tabs, c8_1, c8_10, profiles_cert, ext, row,
                           nodes, args.reps, not args.no_certified, not args.no_m5)
        for key in method_keys:
            for field in FIELDS:
                result[f"{key}_{field}"][j] = out[key][field]
        for key in cert_keys:
            if key in out:
                for field in CERT_FIELDS:
                    result[f"{key}_{field}"][j] = out[key][field]
        if j % 25 == 0 or j == n_rays - 1:
            print(f"  {j+1}/{n_rays} rays, {time.time()-start:.1f} s", flush=True)
    args.output.parent.mkdir(parents=True, exist_ok=True)
    np.savez_compressed(args.output, **result)
    print(f"wrote {args.output} with {n_rays} rays", flush=True)


if __name__ == "__main__":
    main()



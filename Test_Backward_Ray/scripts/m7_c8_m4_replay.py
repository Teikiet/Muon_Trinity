"""Generate paired C8/M4 plane predictions and matched C++ timings."""
import argparse
from concurrent.futures import ProcessPoolExecutor
import ctypes
from pathlib import Path
import sys

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from scripts.m5b_headtohead import _build_table
from scripts.m7_record_provenance import selection
from scripts.m7_c8_m4_stencil import build_stencil
from tbr.atmosphere import EARTH_RADIUS_M

DP = np.ctypeslib.ndpointer(dtype=np.float64, flags="C_CONTIGUOUS")
PTR = ctypes.c_void_p
INT = ctypes.c_int
DOUBLE = ctypes.c_double

def load_library(path):
    lib = ctypes.CDLL(str(path))
    lib.map_build.argtypes = [DP, DP, INT, DOUBLE]
    lib.map_build.restype = PTR
    lib.map_free.argtypes, lib.map_free.restype = [PTR], None
    lib.map_c8.argtypes = [PTR, DP, DP, DP, INT]
    lib.map_c8_sphere.argtypes = [PTR, DP, DP]
    lib.map_m4.argtypes = [PTR, DP, DP, DP, INT, DP, DP, DP, INT]
    return lib


def init_worker(library, profile, repeats, full_m4):
    global LIB, ALT, LN, REPEATS, FULL_M4
    LIB = load_library(library)
    ALT, LN = np.ascontiguousarray(np.loadtxt(profile).T)
    REPEATS = repeats
    FULL_M4 = full_m4


def m4_args(table, kind, theta):
    if kind == "down":
        return table.xi_nodes[0], table.values[0], table.cos_critical[0], 2
    if theta > 90:
        return table.w_nodes, table.grazing[:, 0], table.cos_limit, 1
    return table.u_nodes, table.direct[:, 0], 0., 0


def run_bin(job):
    height, ids, queries, obs, source_h, theta = job
    table = LIB.map_build(ALT, LN, len(ALT), height)
    if not table:
        raise RuntimeError(f"C8 table failed to build at {height} m")
    values = np.full((len(ids), 2, 12), np.nan)
    runtime = np.full((len(ids), 2), np.nan)
    status = np.full((len(ids), 2), 24)
    m4_residual = np.full((len(ids), 2), np.nan)
    try:
        for j, (query, ho, hp, angle) in enumerate(zip(queries, obs, source_h, theta)):
            ns = np.full(1, np.nan)
            status[j, 0] = LIB.map_c8(table, query, values[j, 0], ns, REPEATS)
            runtime[j, 0] = ns[0]
            if FULL_M4 or ids[j] % 113 == 0:
                m4, kind = _build_table(ho, hp, angle, 500, [hp], 150.)
            else:
                m4, kind = build_stencil(ho, hp, angle)
            nodes, data, limit, branch = m4_args(m4, kind, angle)
            meta = np.array([angle, limit, EARTH_RADIUS_M+ho, hp, branch])
            ns.fill(np.nan)
            status[j, 1] = LIB.map_m4(table, query, np.ascontiguousarray(nodes),
                                      np.ascontiguousarray(data), len(nodes), meta,
                                      values[j, 1], ns, REPEATS)
            runtime[j, 1] = ns[0]
            # Audit a deterministic set including returning lookups against
            # the original Python implementation for the identical table row.
            if ids[j] % 113 == 0:
                original = m4.lookup(angle, hp)
                sparse, _ = build_stencil(ho, hp, angle)
                check = sparse.lookup(angle, hp)
                if bool(check["valid"]) != bool(original["valid"]):
                    raise RuntimeError(f"M4 stencil validity mismatch on {ids[j]}")
                if original["valid"]:
                    np.testing.assert_allclose([check[k] for k in ("Phi","L","Lopt","tau")],
                                               [original[k] for k in ("Phi","L","Lopt","tau")],
                                               rtol=0, atol=1e-12)
                if bool(original["valid"]) != (status[j, 1] == 0):
                    raise RuntimeError(f"M4 validity mismatch on record row {ids[j]}")
                if original["valid"]:
                    m4_residual[j] = values[j, 1, 10:12] - [original["L"], original["Lopt"]]
    finally:
        LIB.map_free(table)
    return ids, values, runtime, status, m4_residual


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--library", type=Path, required=True)
    p.add_argument("--profile", type=Path, required=True)
    p.add_argument("--output", type=Path, required=True)
    p.add_argument("--map", type=Path, required=True)
    p.add_argument("--workers", type=int, default=6)
    p.add_argument("--repeats", type=int, default=96)
    p.add_argument("--smoke", action="store_true")
    p.add_argument("--full-m4", action="store_true", help="Build every M4 node before each query")
    args = p.parse_args()
    with np.load(ROOT/"random_photons_numba_with_returns.npz") as record:
        rec = {key: record[key] for key in record.files}
    with np.load(args.map) as original:
        ids = original["idx"]
        if not np.array_equal(ids, selection(rec)):
            raise ValueError("historical M4 archive does not match the canonical plotted-plane rows")
    ho = 1000 * rec["obs_h_km"][ids]
    hp = 1000 * rec["end_h_km"][ids]
    angle = rec["zenith_deg"][ids]
    upper = 3000+np.ceil(ho-3000)
    edge = upper-(hp<ho)
    if args.smoke:
        keep = (edge==3081) & (ids%3==0)
        ids, ho, hp, angle, edge = (x[keep] for x in (ids, ho, hp, angle, edge))
    center = 1000 * np.column_stack([rec[f"start_{axis}_km"][ids] for axis in "xyz"])
    launch = 1000 * np.column_stack([rec[f"end_{axis}_km"][ids] for axis in "xyz"])
    direction = -np.column_stack([rec[f"end_dir_{axis}"][ids] for axis in "xyz"])
    normal = np.column_stack([rec[f"start_dir_{axis}"][ids] for axis in "xyz"])
    direction /= np.linalg.norm(direction, axis=1)[:, None]
    normal /= np.linalg.norm(normal, axis=1)[:, None]
    queries = np.column_stack((launch, direction, center, normal, np.ones((len(ids), 2))))
    groups = []
    for height in np.unique(edge):
        take = edge == height
        groups.append((height, ids[take], queries[take], ho[take], hp[take], angle[take]))
    parts = []
    with ProcessPoolExecutor(max_workers=args.workers, initializer=init_worker,
                             initargs=(args.library.resolve(), args.profile, args.repeats, args.full_m4)) as pool:
        for index, result in enumerate(pool.map(run_bin, groups), 1):
            parts.append(result)
            if index % 5 == 0 or index == len(groups):
                print(f"{index}/{len(groups)} height bins completed", flush=True)
    out_ids, values, runtime, status, audit = (np.concatenate(a) for a in zip(*parts))
    order = np.argsort(out_ids)
    if not np.array_equal(out_ids[order], ids):
        raise RuntimeError("row coverage differs from the selected M4 input")
    np.savez_compressed(args.output, idx=ids, values=values[order], runtime_ns=runtime[order],
                        status=status[order], audit=audit[order], sphere_altitude_m=edge)
    print(f"wrote {args.output}", flush=True)


if __name__ == "__main__":
    main()

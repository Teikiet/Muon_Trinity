"""Checks for the M7 production comparison (C8, launch-only M4, M5)."""
from dataclasses import replace
from pathlib import Path
import shutil
import subprocess

import numpy as np
import pytest

from scripts import m7_profile_export as export
from scripts import m7_production_cpp as cpp
from scripts import m7_production_rays as rays
from scripts import telescope_hybrid_scan as scan
from tbr.atmosphere import EARTH_RADIUS_M
from tbr.model import make_model

ROOT = Path(__file__).resolve().parents[1]
ARCHIVE = Path("/scratch/general/vast/u1520754/tbr/Telescope_hybrid_scan.npz")
GXX = shutil.which("g++")
FORK = Path("/uufs/chpc.utah.edu/common/home/u1520754/corsika")


def test_profile_export_grids():
    a = export.grid(0.01)
    b = export.grid(0.001)
    assert len(a) == 12000 and len(b) == 120000
    assert a[0] == 0.0 and b[0] == 0.0
    assert abs(a[-1] - 119.99) < 1e-6 and abs(b[-1] - 119.999) < 1e-6


@pytest.fixture(scope="session")
def library(tmp_path_factory):
    if GXX is None:
        pytest.skip("g++ not available")
    out = tmp_path_factory.mktemp("m7prod") / "m4_route.so"
    subprocess.run([GXX, "-O3", "-std=c++17", "-fPIC", "-shared", "-I",
                    str(ROOT / "c8_standalone" / "include"),
                    str(ROOT / "c8_standalone" / "m4_route.cpp"), "-o", str(out)],
                   check=True)
    return cpp.load_library(out)


@pytest.fixture(scope="session")
def m4_table(library, extinction):
    upper, lower = scan._build_tables(extinction, (400.0,), 500)[400.0]
    model = make_model("primary", wavelength_nm=400.0, dispersion=True)
    padded = replace(extinction, heights_m=np.r_[extinction.heights_m, scan.TOP + 1.0],
                     tau=np.column_stack((extinction.tau, extinction.tau[:, -1])),
                     alpha_slab=np.pad(extinction.alpha_slab, ((0, 0), (0, 1))))
    profile = scan._profile(padded, 400.0)
    ptr = cpp.build_m4(library, upper, lower, model, padded.heights_m, profile[1], 400.0)
    yield library, ptr, upper, lower, model
    library.m4_free(ptr)


def test_cpp_lookup_matches_python(library, m4_table):
    lib, ptr, upper, lower, _ = m4_table
    thetas = (0.0, 45.0, 88.0, 89.5, 90.0, 90.5, 95.0, 150.0)
    heights = (25.0, 250.0, 125.0, 1500.0, 2900.0, 2940.0, 2948.0, 3500.0,
               6000.0, 50000.0, 119900.0)
    for th in thetas:
        for h in heights:
            table = upper if h >= scan.OBS else lower
            py = table.lookup(th, h)
            out, info = cpp.lookup_m4(lib, ptr, th, h)
            assert bool(info["valid"]) == bool(py.get("valid", False)), (th, h)
            if py.get("valid"):
                for key in ("Phi", "L", "Lopt", "tau"):
                    assert abs(py[key] - out[key]) < 1e-6, (th, h, key)


def test_ray_branch_and_near_rim_labels(extinction):
    if not ARCHIVE.exists():
        pytest.skip("detector-plane archive not present")
    with np.load(ARCHIVE) as a:
        d = {k: a[k] for k in a.files}
    heights = np.asarray(d["height_m"], float)
    theta_deg = np.asarray(d["theta_deg"], float)
    groups = {}
    for i, key in enumerate(zip(d["theta_index"].tolist(), d["wavelength_nm"].tolist(),
                                d["offset_m"].tolist())):
        groups.setdefault(key, []).append(i)
    archive = {k: dict(row_id=np.asarray(v, int),
                       height_index=np.asarray(d["height_index"][v], int))
               for k, v in groups.items()}
    rays._init(extinction, heights, archive, theta_deg)
    for target, expected in ((0.0, {"direct"}),
                             (90.5, {"returning", "down", "below-returning"}),
                             (95.0, {"down"})):
        key = next(k for k in groups if abs(theta_deg[k[0]] - target) < 1e-9
                   and k[1] == 550.0 and abs(k[2]) < 1e-9)
        p = rays._view(key)
        assert set(p["branch"].tolist()) <= expected
    hits = {}
    for offset in (0.0, 14.99, -15.01):
        key = next(k for k in groups if abs(theta_deg[k[0]]) < 1e-9 and k[1] == 400.0
                   and abs(k[2] - offset) < 1e-9)
        p = rays._view(key)
        j = int(np.argmin(np.abs(p["height_m"] - 3500.0)))
        hits[offset] = bool(p["reference_hit"][j])
        assert abs(p["reference_aperture_radius_m"][j] - abs(offset)) < 1e-9
    assert hits == {0.0: True, 14.99: True, -15.01: False}


def _route(lib, ptr, launch, direction, center, normal, radius=15.0):
    q = cpp.query(launch, direction, center, normal, 1.0, 1.0)
    ex = np.array([1.0, 0.0, 0.0]) if abs(normal[2]) > 0.5 else np.array([0.0, 0.0, 1.0])
    ex = ex - np.dot(ex, normal) * normal
    ex /= np.linalg.norm(ex)
    ey = np.cross(normal, ex)
    basis = cpp.basis_array(ex, ey, normal)
    return cpp.route_m4(lib, ptr, q, basis, radius, reps=0)


def test_m4_selector_rejects_wrong_direct_crossing(m4_table, extinction):
    if not ARCHIVE.exists():
        pytest.skip("detector-plane archive not present")
    lib, ptr, _, _, _ = m4_table
    with np.load(ARCHIVE) as a:
        d = {k: a[k] for k in a.files}
    heights = np.asarray(d["height_m"], float)
    theta_deg = np.asarray(d["theta_deg"], float)
    groups = {}
    for i, key in enumerate(zip(d["theta_index"].tolist(), d["wavelength_nm"].tolist(),
                                d["offset_m"].tolist())):
        groups.setdefault(key, []).append(i)
    archive = {k: dict(row_id=np.asarray(v, int),
                       height_index=np.asarray(d["height_index"][v], int))
               for k, v in groups.items()}
    rays._init(extinction, heights, archive, theta_deg)
    key = next(k for k in groups if abs(theta_deg[k[0]] - 90.5) < 1e-9
               and k[1] == 400.0 and abs(k[2]) < 1e-9)
    p = rays._view(key)
    j = int(np.argmin(np.abs(p["height_m"] - 5000.0)))
    assert p["branch"][j] == "returning"
    out, info, _ = _route(lib, ptr, p["launch"][j], p["direction"][j],
                          p["plane_center"][j], p["plane_normal"][j])
    assert info["status"] == 0
    assert info["branch"] == 1
    assert info["n_exists"] == 2 and info["n_valid"] == 1
    pos = np.array([out["x"], out["y"], out["z"]])
    assert np.linalg.norm(pos - p["target"][j]) < 1e-3


def test_m4_selector_near_turn_is_refused(m4_table):
    lib, ptr, _, _, _ = m4_table
    launch = np.array([0.0, 0.0, EARTH_RADIUS_M + 5000.0])
    direction = np.array([0.0, 0.0, -1.0])
    center = np.array([0.0, 0.0, EARTH_RADIUS_M + 50.0])
    _, info, _ = _route(lib, ptr, launch, direction, center, np.array([0.0, 0.0, -1.0]))
    assert info["status"] != 0
    assert info["reason"] == 5


def test_m4_selector_near_horizon_direct_is_answered(m4_table, extinction):
    if not ARCHIVE.exists():
        pytest.skip("detector-plane archive not present")
    lib, ptr, _, _, _ = m4_table
    with np.load(ARCHIVE) as a:
        d = {k: a[k] for k in a.files}
    heights = np.asarray(d["height_m"], float)
    theta_deg = np.asarray(d["theta_deg"], float)
    groups = {}
    for i, key in enumerate(zip(d["theta_index"].tolist(), d["wavelength_nm"].tolist(),
                                d["offset_m"].tolist())):
        groups.setdefault(key, []).append(i)
    archive = {k: dict(row_id=np.asarray(v, int),
                       height_index=np.asarray(d["height_index"][v], int))
               for k, v in groups.items()}
    rays._init(extinction, heights, archive, theta_deg)
    key = next(k for k in groups if abs(theta_deg[k[0]] - 89.8) < 1e-9
               and k[1] == 400.0 and abs(k[2]) < 1e-9)
    p = rays._view(key)
    j = int(np.argmin(np.abs(p["height_m"] - 5000.0)))
    out, info, _ = _route(lib, ptr, p["launch"][j], p["direction"][j],
                          p["plane_center"][j], p["plane_normal"][j])
    assert info["status"] == 0
    assert info["branch"] == 0
    pos = np.array([out["x"], out["y"], out["z"]])
    assert np.linalg.norm(pos - p["target"][j]) < 1e-3


def test_m4_selector_parallel_and_behind(m4_table):
    lib, ptr, _, _, _ = m4_table
    launch = np.array([0.0, 0.0, EARTH_RADIUS_M + 5000.0])
    direction = np.array([0.0, 0.0, -1.0])
    center = np.array([0.0, 0.0, EARTH_RADIUS_M + 1000.0])
    _, info, _ = _route(lib, ptr, launch, direction, center, np.array([1.0, 0.0, 0.0]))
    assert info["status"] == 5 and info["reason"] == 2
    _, info, _ = _route(lib, ptr, launch, direction,
                        np.array([0.0, 0.0, EARTH_RADIUS_M + 6000.0]),
                        np.array([0.0, 0.0, -1.0]))
    assert info["status"] == 5 and info["reason"] == 3


def test_m4_selector_below_returning_is_refused(m4_table):
    lib, ptr, _, _, _ = m4_table
    launch = np.array([0.0, 0.0, EARTH_RADIUS_M + 2700.0])
    theta = np.radians(90.5)
    direction = np.array([0.0, -np.cos(theta), -np.sin(theta)])
    plane = scan.TelescopePlane.from_corsika(scan.OBS, 15.0, 90.5, 270.0)
    _, info, _ = _route(lib, ptr, launch, direction, plane.center_m, plane.normal)
    assert info["status"] != 0


def test_m4_near_rim_hits_and_misses(m4_table):
    lib, ptr, _, _, _ = m4_table
    plane = scan.TelescopePlane.from_corsika(scan.OBS, 15.0, 0.0, 270.0)
    launch = np.array([0.0, 0.0, EARTH_RADIUS_M + 3500.0])
    direction = np.array([0.0, 0.0, -1.0])
    for offset, expected in ((0.0, 1), (14.99, 1), (-15.01, 0)):
        center = plane.center_m + offset * plane.basis[1]
        out, info, _ = _route(lib, ptr, launch, direction, center, plane.normal)
        assert info["status"] == 0
        assert abs(out["r_aperture"] - abs(offset)) < 1e-6
        assert info["hit"] == expected


def test_dopri_plane_reference_matches_analytic(tmp_path):
    if GXX is None or not FORK.exists():
        pytest.skip("g++ or the fork Dopri5 header not available")
    binary = tmp_path / "dp5_plane_ref"
    subprocess.run([GXX, "-O3", "-std=c++17", "-I", str(FORK),
                    str(ROOT / "ref" / "dp5_plane_ref.cpp"), "-o", str(binary)],
                   check=True)
    launch = [0.0, 0.0, EARTH_RADIUS_M + 5000.0]
    center = [0.0, 0.0, EARTH_RADIUS_M + 1000.0]
    vals = [7, *launch, 0.0, 0.0, -1.0, 1.0, 1.0, *center, 0.0, 0.0, -1.0, 0.0, 120000.0]
    cp = subprocess.run([str(binary), str(ROOT / "ref" / "spline50.txt")],
                        input=" ".join(format(float(v), ".17g") for v in vals) + "\n",
                        text=True, capture_output=True, check=True)
    row = cp.stdout.strip().splitlines()[1].split(",")
    assert row[1] == "hit"
    assert abs(float(row[2]) - center[0]) < 1e-6
    assert abs(float(row[3]) - center[1]) < 1e-6
    assert abs(float(row[4]) - center[2]) < 1e-6
    assert abs(float(row[8]) - 4000.0) < 1e-5
    assert float(row[9]) > 4000.0


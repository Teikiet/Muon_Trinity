"""Shared constants, geometry bins and continuations for the M7 production bench."""
import numpy as np

from scripts import m5e_plane_replay as cartesian
from scripts import telescope_hybrid_scan as scan
from tbr.atmosphere import EARTH_RADIUS_M
from tbr.plane_inversion import forward_to_plane

C8_STATUS = {
    0: "answered", 1: "invalid-table", 2: "invalid-input", 3: "emission-below-obs",
    4: "above-table", 5: "upgoing", 6: "beyond-critical", 7: "dispersion-out-of-range",
    8: "grazing", 20: "parallel-plane", 21: "behind-plane",
}
M4_STATUS = {
    0: "answered", 1: "no-sphere-crossing", 2: "no-candidate", 5: "no-valid-candidate",
    6: "ambiguous",
}
M4_REASON = {
    0: "ok", 1: "table", 2: "parallel", 3: "behind", 4: "turn-ground-top",
    5: "near-turn-edge", 6: "curvature-budget", 7: "below-ground-top",
    8: "radial-range", 9: "multiple-candidates",
}
M4_BRANCH = {0: "direct", 1: "returning", 2: "down", 3: "below-returning", -1: "none"}

ZENITH_BINS = ((0.0, 10.0), (10.0, 30.0), (30.0, 45.0), (45.0, 85.0),
               (85.0, 90.0), (90.0, 101.0))
HEIGHT_EDGES_KM = np.array([0.0, 0.25, 0.5, 1.0, 2.0, 2.944, 3.5, 5.0, 7.0, 10.0,
                            15.0, 20.0, 30.0, 50.0, 80.0, 120.0])
PATH_EDGES_KM = np.array([0.0, 10.0, 30.0, 100.0, 200.0, 400.0, 700.0, 1500.0])


def angle_deg(a, b):
    a = np.asarray(a, float)
    b = np.asarray(b, float)
    cross = np.linalg.norm(np.cross(a, b))
    dot = np.sum(a * b)
    return np.degrees(np.arctan2(cross, dot))


def certified_continuation(point, arrival, step, wavelength, plane_center,
                           plane_normal, profile, top, ground=0.0):
    """DOP853 continuation from a sphere state to the plane (accuracy diagnostic)."""
    point = np.asarray(point, float)
    arrival = np.asarray(arrival, float)
    sign = 1 if step >= 0 else -1
    if abs(step) < 1e-6:
        pos = point + step * arrival
        return dict(status="ok", pos=pos, direction=arrival, s=step,
                    group=step, tau=0.0)
    result = cartesian._cartesian_trace(
        point, sign * arrival, float(wavelength), True, ground, top,
        center=np.asarray(plane_center, float),
        normal=np.asarray(plane_normal, float), dense_output=True)
    ray = cartesian._plane_state(result, point)
    if not np.isfinite(ray).all():
        return dict(status="continuation-refusal", pos=np.full(3, np.nan),
                    direction=np.full(3, np.nan), s=np.nan, group=np.nan, tau=np.nan)
    _, depth = scan._radial_paths(result, point, np.array([]), profile)
    ray[3:8] *= sign
    return dict(status="ok", pos=ray[:3], direction=ray[3:6], s=ray[6],
                group=ray[7], tau=sign * depth)


def m5_route(launch, direction, wavelength, plane_center, plane_normal, extinction,
             top=scan.TOP, ground=0.0):
    """256-node M5 plane transport on one photon."""
    ray = forward_to_plane(
        np.asarray(launch, float)[None], np.asarray(direction, float)[None],
        np.asarray(plane_center, float), np.asarray(plane_normal, float),
        ground_asl_m=ground, top_asl_m=top, wavelength_nm=float(wavelength),
        dispersion=True, extinction=extinction)
    status = str(ray.status[0])
    pos = ray.position_m[0]
    direction_out = ray.direction[0]
    return dict(status=status, pos=pos, direction=direction_out,
                s=float(ray.s_m[0]), group=float(ray.group_path_m[0]),
                tau=float(ray.tau[0]) if ray.tau is not None else np.nan)


def aperture_radius(plane_center, plane_x, plane_y, pos):
    d = np.asarray(pos, float) - np.asarray(plane_center, float)
    return float(np.hypot(np.dot(d, plane_x), np.dot(d, plane_y)))


def sight_zenith_deg(pos, direction):
    r = np.linalg.norm(pos)
    if r <= 0 or not np.isfinite(r):
        return np.nan
    c = -float(np.dot(pos, direction)) / (r * np.linalg.norm(direction))
    return float(np.degrees(np.arccos(np.clip(c, -1.0, 1.0))))


def geometry(row):
    """Region labels for one ray (row is a mapping of per-ray arrays at one index)."""
    zen = float(row["view_theta_deg"])
    zb = next(f"{lo:g}-{hi:g}" for lo, hi in ZENITH_BINS if lo <= zen < hi)
    height_km = float(row["height_m"]) / 1000.0
    hb = int(np.clip(np.searchsorted(HEIGHT_EDGES_KM, height_km, side="right") - 1,
                     0, len(HEIGHT_EDGES_KM) - 2))
    hlabel = f"{HEIGHT_EDGES_KM[hb]:g}-{HEIGHT_EDGES_KM[hb+1]:g}"
    path_km = float(row["reference_length_m"]) / 1000.0
    pb = int(np.clip(np.searchsorted(PATH_EDGES_KM, path_km, side="right") - 1,
                     0, len(PATH_EDGES_KM) - 2))
    plabel = f"{PATH_EDGES_KM[pb]:g}-{PATH_EDGES_KM[pb+1]:g}"
    return dict(
        zenith_bin=zb,
        source="above" if float(row["height_m"]) >= scan.OBS else "below",
        branch=str(row["branch"]),
        height_bin=hlabel,
        offset=f"{float(row['offset_m']):+.2f}",
        wavelength=f"{float(row['wavelength_nm']):.0f}",
        path_bin=plabel,
        near_rim=bool(abs(float(row["reference_aperture_radius_m"]) - float(row["radius_m"])) <= 0.1),
    )

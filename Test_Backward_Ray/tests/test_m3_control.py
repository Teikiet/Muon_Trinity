"""M3 tests: the control-set generator and the azimuth-flatness claim.

Three things must hold for the 10^5-pair set to be usable as a control:
  1. the grids are exactly the committed ones (100 x 100 x 10, top 119 900 m);
  2. one task produces exactly 1000 (theta, phi, h) rows, each with a status,
     and a ground-blocked ray still produces rows;
  3. the azimuth spread of every scalar is NUMERICAL - it shrinks when the
     tolerance that causes it is tightened.  That is what makes "flat in phi"
     a check rather than a hope, and it is the difference between the primary
     model and the C++-as-built one.
"""
import subprocess
import sys
from pathlib import Path

import numpy as np
import pytest

from tbr.atmosphere import EARTH_RADIUS_M
from tbr.exact_tracer import C_LIGHT, ExactTracer
from tbr.model import make_model
from tbr.paths import REPO_ROOT
from scripts.gen_control import (  # noqa: E402
    heights, out_path, phi_nodes, theta_nodes)

SCRIPTS = REPO_ROOT / "scripts"
PHIS = [0.0, 9.090909091, 45.454545455, 90.0, 180.0]


def test_grids_are_the_committed_ones():
    th, ph, hs = theta_nodes(), phi_nodes(), heights()
    assert len(th) == 100 and len(ph) == 100 and len(hs) == 10
    assert th[0] == 0.0 and abs(th[-1] - 92.0) < 1e-9
    assert ph[0] == 0.0 and abs(ph[-1] - 180.0) < 1e-9
    assert hs[-1] == 119_900.0 and all(b > a for a, b in zip(th, th[1:]))
    # 60 uniform in cos over 0-85 then 40 uniform in theta over 85-92
    assert abs(th[59] - 85.0) < 1e-9 and abs(th[60] - 85.175) < 1e-9


def test_one_task_is_1000_rows_with_statuses(tmp_path):
    """Run the real generator for the cheapest theta and inspect its output."""
    r = subprocess.run([sys.executable, str(SCRIPTS / "gen_control.py"),
                        "--model", "primary", "--task", "0",
                        "--out-root", str(tmp_path)],
                       capture_output=True, text=True)
    assert r.returncode == 0, r.stderr
    path = out_path(tmp_path, "primary", 0)
    assert path.exists()
    z = np.load(path, allow_pickle=False)
    meta = z["meta"].item()
    assert "model_label" in meta and "primary" in meta
    assert "ground_asl_m   : 0.0" in meta
    n = z["theta"].size
    assert n == 1000
    assert set(z["status"].tolist()) <= {"valid", "ground-blocked", "failed"}
    assert (z["status"] == "valid").sum() == 1000      # theta=0 reaches everything
    assert len({(round(t, 6), round(p, 6), round(h, 6))
                for t, p, h in zip(z["theta"], z["phi"], z["h"])}) == 1000
    # every emission point is the production height, and the radius is consistent
    assert np.allclose(np.sqrt(z["ex"] ** 2 + z["ey"] ** 2 + z["ez"] ** 2)
                       - EARTH_RADIUS_M, z["h"], atol=1e-3)
    # second call must be a no-op (Plan.md 5: resubmission is safe)
    r2 = subprocess.run([sys.executable, str(SCRIPTS / "gen_control.py"),
                         "--model", "primary", "--task", "0",
                         "--out-root", str(tmp_path)],
                        capture_output=True, text=True)
    assert r2.returncode == 0 and "exists - nothing to do" in r2.stdout


def test_blocked_rays_still_produce_rows(tmp_path):
    """theta = 92 deg is below the horizon: rows with a status, not missing rows."""
    r = subprocess.run([sys.executable, str(SCRIPTS / "gen_control.py"),
                        "--model", "primary", "--task", "99",
                        "--out-root", str(tmp_path)],
                       capture_output=True, text=True)
    assert r.returncode == 0, r.stderr
    z = np.load(out_path(tmp_path, "primary", 99), allow_pickle=False)
    assert z["theta"].size == 1000
    assert set(z["status"].tolist()) == {"ground-blocked"}
    assert np.isnan(z["L"]).all() and np.isnan(z["tau"]).all()


def test_azimuth_spread_is_numerical_not_physical(extinction):
    """The largest phi-spread is the tolerance that causes it - and it shrinks.

    Measured on the primary model at a low theta (where the set's largest
    spreads live): tightening the crossing tolerance shrinks L and rho by ~100x,
    and tightening atol_tau makes the tau spread vanish.  A real phi dependence
    would do neither.
    """
    model = make_model("primary", extinction, 400.0)
    theta, h = 36.9799, 5000.0

    def scan(init=None, trace_kw=None):
        tr = ExactTracer(model, **(init or {}))
        out = {"L": [], "tau": [], "rho": []}
        for p in PHIS:
            c = tr.trace_backward(theta, p, h_targets=[h],
                                  **(trace_kw or {})).crossing(h)
            out["L"].append(c.L)
            out["tau"].append(c.tau)
            out["rho"].append(float(np.linalg.norm(c.x)))
        return {k: float(np.ptp(v)) for k, v in out.items()}

    base = scan()
    tight_radius = scan(trace_kw=dict(tol_radius_m=1e-6))
    tight_tau = scan(init=dict(atol_tau=1e-6))
    assert base["rho"] < 2e-4 and base["L"] < 2e-4        # at the crossing floor
    assert base["tau"] < 2e-3                             # at the atol_tau floor
    assert tight_radius["L"] < 0.02 * base["L"]           # 1e-4 -> 1e-6 m
    assert tight_radius["rho"] < 0.02 * base["rho"]
    assert tight_tau["tau"] < 0.01 * base["tau"]
    assert base["L"] / C_LIGHT * 1e12 < 1.0               # the t spread, in ps

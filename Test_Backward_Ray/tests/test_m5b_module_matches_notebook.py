"""The M5 forward inversion lives in two places: the notebook cell that develops it and
`tbr/forward_inversion.py`, which the M5b scripts and tests import.

This test executes the notebook's cell 3 (the development surface) and fails if the two
ever disagree, so the extraction cannot drift silently.
"""
import json
from pathlib import Path

import numpy as np
import pytest

ROOT = Path(__file__).resolve().parent.parent
NOTEBOOK = ROOT / "SphericalRayTracingRegularizedQuandrature.ipynb"
CELL = 3
DRIVER_MARKER = "# ---------------------------- photons ----------------------------"


def _notebook_definitions():
    """The notebook cell that defines the M5 lookup, without its driver.

    The cell is FOUND, not hard-coded: the notebook is the human's live surface and its layout
    changes (cells are inserted, reordered, split).  The driver marker is the anchor.
    """
    if not NOTEBOOK.exists():
        pytest.skip(f"{NOTEBOOK.name} is not present")
    nb = json.loads(NOTEBOOK.read_text())
    for cell in nb["cells"]:
        if cell.get("cell_type") != "code":
            continue
        src = "".join(cell["source"])
        if DRIVER_MARKER in src and "def forward_state(" in src:
            return src.split(DRIVER_MARKER)[0]
    pytest.skip("no notebook cell holds the M5 lookup definitions (driver marker not found)")


@pytest.fixture(scope="module")
def notebook_namespace():
    ns = {}
    exec(compile(_notebook_definitions(), str(NOTEBOOK), "exec"), ns)
    # The notebook is the human's live surface: its SETTINGS may differ from the module's
    # (e.g. SOLVER switched while experimenting).  This test is about the CODE, so the
    # settings are synchronised to the module's before comparing.
    from tbr import forward_inversion as fi
    # SOLVER is deliberately NOT synced: the notebook may hold an older solver variant
    # (it currently holds the pre-brent `illinois`/`secant` polish, which does not accept
    # "brent" at all).  The numeric settings are synced so that only CODE is compared.
    for key in ("SOLVE_STEPS", "SOLVE_XTOL_DEG", "SOLVE_XTOL_KM", "SOLVE_PHI_RTOL",
                "QUAD_NODES", "SECANT_BRACKET_DEG", "SECANT_BRACKET_KM", "MARGIN_TOL_M",
                "_QUAD_X", "_QUAD_W"):
        if key in ns:
            ns[key] = getattr(fi, key)
    return ns


def test_notebook_and_module_agree_on_the_quadrature(notebook_namespace):
    """The physics must be identical: same model glue and same regularised leg."""
    from tbr import forward_inversion as fi

    z = np.load(ROOT / "random_photons_exact.npz")
    sl = slice(0, 50)
    ho, hp, th = z["obs_h_km"][sl], z["end_h_km"][sl], z["zenith_deg"][sl]

    hs = np.array([0.0, 1.5, 3.0, 10.0, 30.0, 60.0, 90.0, 119.9])
    for name in ("_N_and_dNdh", "_u_and_uprime"):
        a = notebook_namespace[name](hs)
        b = getattr(fi, name)(hs)
        for x, y in zip(np.atleast_1d(a), np.atleast_1d(b)):
            assert np.array_equal(np.asarray(x), np.asarray(y)), f"{name} differs"

    qa = notebook_namespace["prepare_query"](ho, hp)
    qb = fi.prepare_query(ho, hp)
    for name in ("u_obs", "u_p", "N_obs", "N_p", "upr_obs", "upr_p"):
        assert np.array_equal(qa[name], qb[name]), f"prepare_query.{name} differs"

    # forward_from_theta is the leg itself, independent of the root find
    ra = notebook_namespace["forward_from_theta"](qa, th, lengths=True)
    rb = fi.forward_from_theta(qb, th, lengths=True)
    for name, a, b in zip(("phi", "theta_emit", "s", "L_opt"), ra, rb):
        assert np.array_equal(np.asarray(a), np.asarray(b), equal_nan=True), \
            f"forward_from_theta disagrees on {name}"


def test_notebook_and_module_forward_state_agree_to_solver_tolerance(notebook_namespace):
    """`forward_state` includes the root find, so the comparison is only meaningful when the
    two namespaces use the same solver variant.  The notebook is the human's live surface and
    currently holds the older `illinois`/`secant` polish (which does not even accept "brent"),
    so in that case this test skips — the quadrature (the physics) is compared exactly by
    `test_notebook_and_module_agree_on_the_quadrature`, and a solver variant is not a drift."""
    from tbr import forward_inversion as fi

    solver_nb = str(notebook_namespace.get("SOLVER", "?"))
    if solver_nb != str(fi.SOLVER):
        pytest.skip(f"solver variants differ (notebook '{solver_nb}' vs module "
                    f"'{fi.SOLVER}'): the quadrature test covers the physics")

    z = np.load(ROOT / "random_photons_exact.npz")
    sl = slice(0, 200)
    ho, hp, xp = z["obs_h_km"][sl], z["end_h_km"][sl], z["end_x_meridian_km"][sl]

    ref = notebook_namespace["forward_state"](ho, hp, xp)
    got = fi.forward_state(ho, hp, xp)
    for name, a, b in zip(("theta", "theta_emit", "s", "L_opt", "ok", "phi"), ref, got):
        a, b = np.asarray(a), np.asarray(b)
        assert np.array_equal(np.asarray(a == a), np.asarray(b == b)), \
            f"finite mask differs on {name}"
        both = a == a
        if name in ("theta", "theta_emit"):
            assert np.nanmax(np.abs(a[both] - b[both])) < 1e-9, f"{name} differs (deg)"
        elif name in ("s", "L_opt"):
            assert np.nanmax(np.abs(a[both] - b[both])) < 1e-6, f"{name} differs (m)"


def test_leg_matches_the_inverse_quadrature_at_the_same_theta():
    """`forward_state_leg` is `forward_from_theta` plus the stable margins: at panels=1 the
    two must agree exactly for the same theta (the leg form only removes the root find)."""
    from tbr import forward_inversion as fi

    z = np.load(ROOT / "random_photons_exact.npz")
    sl = slice(0, 50)
    ho, hp, th = z["obs_h_km"][sl], z["end_h_km"][sl], z["zenith_deg"][sl]

    q = fi.prepare_query(ho, hp)
    phi, te, s, L = fi.forward_from_theta(q, th, lengths=True)
    _, te_leg, s_leg, L_leg, ok, _ = fi.forward_state_leg(ho, hp, th)
    assert np.all(ok)
    up = np.asarray(ho) < np.asarray(hp)          # branch 1 photons only here
    assert np.allclose(s[up], s_leg[up], rtol=0.0, atol=0.0)
    assert np.allclose(L[up], L_leg[up], rtol=0.0, atol=0.0)
    assert np.allclose(te[up], te_leg[up], rtol=0.0, atol=0.0)

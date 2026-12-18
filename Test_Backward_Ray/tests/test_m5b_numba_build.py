"""The numba build must reproduce the Python build's `direct` / `grazing` arrays.

`tbr/backward_table_numba.py` compiles the per-node quadrature only; the table object (lookup,
between-height correction, refusals) stays the Python one.  These tests pin that equivalence, so
a future build can use the compiled kernel without re-opening any M5b number.
"""
import numpy as np
import pytest

from tbr.atmosphere import Extinction
from tbr.backward_table import BackwardTable
from tbr.backward_table_numba import build_values_numba, numba_available
from tbr.model import make_model
from tbr.paths import ABS_FILE

pytestmark = pytest.mark.skipif(not numba_available(), reason="numba is not installed")

HEIGHTS = np.array([3500.0, 20000.0])
OBSERVER_M = 3050.0


def _pair(n_p=24, extinction=True):
    ex = Extinction.from_file(ABS_FILE) if extinction else None
    model = make_model("primary")
    kwargs = dict(n_p=n_p, heights=HEIGHTS, observer_asl_m=OBSERVER_M)
    py = BackwardTable(model, extinction=ex, **kwargs)
    nb = BackwardTable(model, extinction=ex, **kwargs)
    nb.direct, nb.grazing = build_values_numba(nb)
    return py, nb


@pytest.mark.parametrize("extinction", [True, False])
def test_numba_build_matches_the_python_build(extinction):
    py, nb = _pair(n_p=24, extinction=extinction)
    for name in ("direct", "grazing"):
        a = getattr(py, name)
        b = getattr(nb, name)
        assert np.array_equal(np.isfinite(a), np.isfinite(b)), f"{name}: validity differs"
        both = np.isfinite(a)
        scale = np.maximum(np.abs(a[both]), 1e-12)
        rel = float(np.max(np.abs(a[both] - b[both]) / scale))
        assert rel < 1e-9, f"{name}: max relative difference {rel:.3e}"


def test_lookup_is_unchanged_after_the_swap():
    """A lookup on a numba-built table equals the Python-built one, refusals included."""
    py, nb = _pair(n_p=64)
    for theta, h in ((20.0, 3500.0), (60.0, 20000.0), (85.0, 3500.0), (89.9, 3500.0),
                     (90.5, 3500.0), (91.0, 3500.0)):
        a = py.lookup(theta, h)
        b = nb.lookup(theta, h)
        assert a["valid"] == b["valid"], f"validity differs at theta={theta}, h={h}"
        assert a["status"] == b["status"]
        if a["valid"]:
            for key in ("Phi", "L", "Lopt"):
                assert abs(a[key] - b[key]) <= 1e-9 * max(abs(a[key]), 1e-12), key


def test_build_refuses_the_production_model():
    model = make_model("production")
    table = BackwardTable(model, n_p=8, heights=HEIGHTS, observer_asl_m=OBSERVER_M)
    with pytest.raises(ValueError):
        build_values_numba(table)


def test_numba_downward_build_matches_the_python_build():
    """The compiled downward fill (quadrature_mode='legacy') equals the Python one."""
    from tbr.backward_table import DownwardTable
    from tbr.backward_table_numba import build_values_numba_downward

    ex = Extinction.from_file(ABS_FILE)
    model = make_model("primary")
    kwargs = dict(n_p=24, heights=np.array([2000.0, 3000.0]), observer_asl_m=3100.0,
                  theta_max_deg=150.0, quadrature_mode="legacy")
    py = DownwardTable(model, extinction=ex, **kwargs)
    nb = DownwardTable(model, extinction=ex, **kwargs)
    nb.values = build_values_numba_downward(nb)
    assert np.array_equal(np.isfinite(py.values), np.isfinite(nb.values))
    both = np.isfinite(py.values)
    rel = float(np.max(np.abs(py.values[both] - nb.values[both])
                       / np.maximum(np.abs(py.values[both]), 1e-12)))
    assert rel < 1e-9, f"max relative difference {rel:.3e}"


def test_downward_lookup_is_unchanged_after_the_swap():
    from tbr.backward_table import DownwardTable
    from tbr.backward_table_numba import build_values_numba_downward

    ex = Extinction.from_file(ABS_FILE)
    model = make_model("primary")
    kwargs = dict(n_p=64, heights=np.array([2000.0]), observer_asl_m=3100.0,
                  theta_max_deg=150.0, quadrature_mode="legacy")
    py = DownwardTable(model, extinction=ex, **kwargs)
    nb = DownwardTable(model, extinction=ex, **kwargs)
    nb.values = build_values_numba_downward(nb)
    for theta in (90.5, 93.0, 100.0, 120.0):
        a = py.lookup(theta, 2000.0)
        b = nb.lookup(theta, 2000.0)
        assert a["valid"] == b["valid"], f"validity differs at theta={theta}"
        if a["valid"]:
            for key in ("Phi", "L", "Lopt"):
                assert abs(a[key] - b[key]) <= 1e-9 * max(abs(a[key]), 1e-12), key


def test_downward_resize_matches_a_direct_build():
    """`build_values_numba_downward(table, n_p=...)` re-nodes exactly as the constructor does.

    The per-photon worker builds a cheap n_p=4 table and then resizes it, so this path has to give
    the same nodes (and values) as building at the target n_p directly.
    """
    from tbr.backward_table import DownwardTable
    from tbr.backward_table_numba import build_values_numba_downward

    ex = Extinction.from_file(ABS_FILE)
    model = make_model("primary")
    base = dict(extinction=ex, heights=np.array([2000.0]), observer_asl_m=3100.0,
                theta_max_deg=150.0, quadrature_mode="legacy")
    resized = DownwardTable(model, n_p=4, **base)
    resized.values = build_values_numba_downward(resized, n_p=32)
    direct = DownwardTable(model, n_p=32, **base)
    direct.values = build_values_numba_downward(direct)
    assert resized.n_p == direct.n_p == 32
    assert np.array_equal(resized.xi_nodes, direct.xi_nodes)
    assert np.array_equal(np.isfinite(resized.values), np.isfinite(direct.values))
    both = np.isfinite(direct.values)
    rel = float(np.max(np.abs(resized.values[both] - direct.values[both])
                       / np.maximum(np.abs(direct.values[both]), 1e-12)))
    assert rel < 1e-12, f"max relative difference {rel:.3e}"


def test_downward_build_refuses_the_adaptive_mode():
    from tbr.backward_table import DownwardTable
    from tbr.backward_table_numba import build_values_numba_downward

    table = DownwardTable(make_model("primary"), n_p=8, heights=np.array([2000.0]),
                          observer_asl_m=3100.0, quadrature_mode="adaptive")
    with pytest.raises(ValueError):
        build_values_numba_downward(table)


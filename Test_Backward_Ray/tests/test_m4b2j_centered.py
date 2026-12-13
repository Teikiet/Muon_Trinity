import numpy as np
import pytest

from scripts.m4b2j_centered import centered_lagrange4, indices


def test_centered_stencil_and_inward_edge_shifts():
    xs = np.arange(8, dtype=float)
    assert indices(xs, 3.2, True) == (2, 3, 4, 5)
    assert indices(xs, 0.2, True) == (0, 1, 2, 3)
    assert indices(xs, 6.8, True) == (4, 5, 6, 7)
    assert indices(xs, 3.2, False) == (3, 4, 5, 6)


def test_centered_lagrange_reproduces_cubic_on_uneven_grid():
    xs = np.array([0., .2, .7, 1.3, 2.2, 4., 7.])
    f = lambda x: 2*x**3 - 3*x**2 + .5*x - 4
    for x in (.1, .9, 3., 6.):
        assert centered_lagrange4(xs, f(xs), x) == pytest.approx(f(x), abs=1e-12)

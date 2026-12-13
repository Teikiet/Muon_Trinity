import math

import numpy as np
import pytest

from scripts.m4b2i_decision import nodal_product, score_lookup
from tbr.exact_tracer import C_LIGHT


def test_gate_score_uses_vector_distance_raw_time_and_tau_ratio():
    result = {'E': np.array([3.0, 4.0, 0.0]), 'Lopt': C_LIGHT * 2e-9, 'tau': 0.5}
    reference = {'E': np.zeros(3), 'Lopt': 0.0, 'tau': 0.4}
    position, time_ns, tau_ratio = score_lookup(result, reference)
    assert position == 5.0
    assert time_ns == pytest.approx(2.0)
    assert tau_ratio == pytest.approx(1.25)


def test_nodal_product_vanishes_at_each_saved_node():
    nodes = [-2., -0.5, 1., 4.]
    assert all(nodal_product(node, nodes) == 0 for node in nodes)
    assert nodal_product(0., nodes) == pytest.approx(4.)
    with pytest.raises(ValueError):
        nodal_product(0., nodes[:3])

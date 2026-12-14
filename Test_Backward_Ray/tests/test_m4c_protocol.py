from scripts.m4c_convergence import classify


def test_m4c_floor_classification_has_priority():
    assert classify(0.004, 0.0002, 0.001) == ('floor-limited', '')


def test_m4c_order_classification_uses_standing_threshold():
    assert classify(0.08, 0.01, 0.001) == ('converged', 3.0)
    assert classify(0.04, 0.01, 0.001)[0] == 'not converged'

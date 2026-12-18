"""M5b stage H: the selection logic that the table's node-budget finding rests on.

The measurement itself is `scripts/m5b_stage_h.py` (it needs the map npz on scratch and a few
dozen table builds).  What is pinned here is the *selection*: the 12 worst failures plus controls
taken from the same geometric corner on the passing side, because that is what makes the ladder a
controlled experiment rather than a search for photons that happen to converge.
"""
import numpy as np
import pytest

from scripts.m5b_stage_h import N_CONTROL, N_WORST, TOL_M, pick


def _synthetic(n_fail=20, n_pass=10):
    """A record shaped like the real one: failures in the corner, passes both in and out of it."""
    rng = np.random.default_rng(20261217)
    d = {}
    n = n_fail + n_pass + 20
    hp = np.full(n, 3.05)
    th = np.full(n, 89.9)
    s_km = np.full(n, 20.0)
    dL = np.full(n, 1.0e-5)
    # the failing corner: same geometry, errors above tolerance, descending
    hp[:n_fail] = rng.uniform(3.0, 3.7, n_fail)
    th[:n_fail] = rng.uniform(88.9, 90.0, n_fail)
    s_km[:n_fail] = rng.uniform(1.0, 37.0, n_fail)
    dL[:n_fail] = np.linspace(0.74, 0.031, n_fail)
    # passes in the same corner, nearest the boundary
    hp[n_fail:n_fail + n_pass] = rng.uniform(3.0, 3.7, n_pass)
    th[n_fail:n_fail + n_pass] = rng.uniform(88.9, 90.0, n_pass)
    s_km[n_fail:n_fail + n_pass] = rng.uniform(1.0, 37.0, n_pass)
    dL[n_fail:n_fail + n_pass] = np.linspace(0.0299, 0.005, n_pass)
    # far-tail passes, outside the corner: must never be picked
    hp[-20:] = 110.0
    th[-20:] = 89.8
    s_km[-20:] = 1200.0
    dL[-20:] = 1.0e-6
    d.update(h_p_km=hp, theta_deg=th, s_exact_m=s_km * 1e3, table_dL_m=dL)
    return d


def test_pick_takes_the_worst_and_controls_from_the_same_corner():
    d = _synthetic()
    ids, kind = pick(d)
    assert ids.size == N_WORST + N_CONTROL
    assert int((kind == "fail").sum()) == N_WORST
    assert int((kind == "control").sum()) == N_CONTROL

    dL = np.abs(d["table_dL_m"])
    # every failure is a real failure, and the worst one is in the set
    assert np.all(dL[ids[kind == "fail"]] > TOL_M)
    assert ids[kind == "fail"][0] == int(np.argmax(dL))
    # controls are on the passing side, inside the corner
    assert np.all(dL[ids[kind == "control"]] <= TOL_M)
    assert np.all(d["h_p_km"][ids[kind == "control"]] <= 3.75)
    assert np.all(d["s_exact_m"][ids[kind == "control"]] <= 40e3)
    # the far-tail passes (s = 1200 km) are excluded from both sets
    assert np.all(d["s_exact_m"][ids] <= 40e3)
    # controls are the nearest to the boundary, not the best
    assert dL[ids[kind == "control"]].min() > 1e-3


def test_csv_indices_name_the_photons_they_claim():
    """The `idx` column must be a RECORD row, not a position in the map sample.

    `rec["end_h_km"][idx]` has to equal the `h_p_km` column, otherwise the published table points
    at a different photon (the sample drops ~1 500 ground-blocked photons, so the two differ by
    hundreds of rows).
    """
    import csv
    from pathlib import Path

    root = Path(__file__).resolve().parent.parent
    csv_path = root / "results" / "M5b_stage_h.csv"
    rec_path = root / "random_photons_exact.npz"
    if not (csv_path.exists() and rec_path.exists()):
        pytest.skip("stage H outputs not present")
    with np.load(rec_path) as z:
        end_h_km = z["end_h_km"].astype(float)
    with csv_path.open() as fh:
        rows = list(csv.DictReader(fh))
    assert rows, "stage H csv is empty"
    for r in rows:
        i = int(r["idx"])
        assert abs(end_h_km[i] - float(r["h_p_km"])) < 1e-6, \
            "idx %d is not the photon its h_p column claims" % i

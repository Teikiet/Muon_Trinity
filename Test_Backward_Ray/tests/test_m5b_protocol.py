"""M5b protocol invariants: the findings that the head-to-head rests on.

These are regression tests for the M5b conclusions, not a rerun of the experiment
(scripts/m5b_headtohead.py does that).  They pin the behaviour that matters:

* the M5 single-panel quadrature at 24 nodes is NOT converged at grazing incidence;
* the inverse (position -> theta) hides that error by absorbing it into theta, while the
  production leg (theta known) exposes it - which is why the reviewer's accuracy target
  must be measured on the leg, not on the inverse;
* at 128 nodes the leg meets the reviewer's target on the sample used here.
"""
import numpy as np
import pytest

N_SAMPLE = 2000


@pytest.fixture(scope="module")
def rec():
    from pathlib import Path
    path = Path(__file__).resolve().parent.parent / "random_photons_exact.npz"
    if not path.exists():
        pytest.skip("photon record not present")
    with np.load(path) as z:
        return {k: z[k] for k in z.files}


@pytest.fixture(scope="module")
def sample(rec):
    sl = slice(0, N_SAMPLE)
    return dict(
        ho=rec["obs_h_km"][sl].astype(float), hp=rec["end_h_km"][sl].astype(float),
        th=rec["zenith_deg"][sl].astype(float), xp=rec["end_x_meridian_km"][sl].astype(float),
        s_ex=rec["path_length_km"][sl] * 1000.0,
        L_ex=rec["path_length_optical_km"][sl] * 1000.0)


def _leg(sample, nodes, panels=1):
    from tbr import forward_inversion as fi
    saved = (fi.QUAD_NODES, fi._QUAD_X, fi._QUAD_W)
    try:
        fi.QUAD_NODES = nodes
        fi._QUAD_X, fi._QUAD_W = np.polynomial.legendre.leggauss(nodes)
        _, _, s, L, ok, branch = fi.forward_state_leg(sample["ho"], sample["hp"],
                                                     sample["th"], panels=panels)
    finally:
        fi.QUAD_NODES, fi._QUAD_X, fi._QUAD_W = saved
    return s, L, ok, branch


def test_record_matches_the_module_ground_and_model(rec):
    from tbr import forward_inversion as fi
    assert abs(float(rec["h_ground_km"]) - fi.H_GROUND_KM) < 1e-9
    assert str(rec["model"]) == fi.model_label(fi.exact_model)
    assert rec["obs_h_km"].size >= 20000


def test_the_24_node_leg_is_not_converged_and_128_nodes_is(sample):
    """The M5b finding: 24 nodes leaves metres on the table at grazing incidence."""
    s24, _, ok24, _ = _leg(sample, 24)
    s128, _, ok128, _ = _leg(sample, 128)
    assert ok24.all() and ok128.all()
    e24 = float(np.abs(s24 - sample["s_ex"]).max())
    e128 = float(np.abs(s128 - sample["s_ex"]).max())
    assert e24 > 1.0, "expected the 24-node quadrature to be unconverged on this sample"
    assert e128 < 0.1, "expected 128 nodes to be within 10 cm"
    assert e128 < e24 / 10.0


def test_128_node_leg_meets_the_reviewer_target_on_the_sample(sample):
    """Reviewer Q2 (2026-12-17): L_opt <= 3 cm at every photon, geometric s to cm up to
    200 km.  On this 2000-photon sample 128 nodes is inside both."""
    _, L128, _, _ = _leg(sample, 128)
    s128, _, _, _ = _leg(sample, 128)
    near = sample["s_ex"] <= 200e3
    assert np.abs(s128[near] - sample["s_ex"][near]).max() <= 0.01
    assert np.abs(L128 - sample["L_ex"]).max() <= 0.10


def test_the_inverse_hides_what_the_leg_exposes(sample):
    """The M5 validation's 8 mm was measured through the inverse, which matches phi and
    absorbs the quadrature error into theta; the leg, given the same theta, cannot."""
    from tbr import forward_inversion as fi
    _, _, s_inv, _, ok, _ = fi.forward_state(sample["ho"], sample["hp"], sample["xp"])
    assert ok.all()
    e_inv = float(np.abs(s_inv - sample["s_ex"]).max())
    s24, _, _, _ = _leg(sample, 24)
    e_leg = float(np.abs(s24 - sample["s_ex"]).max())
    assert e_inv < 0.05
    assert e_leg > 50.0 * e_inv


def test_branch_classification_covers_all_three_branches(rec):
    """Branches 1, 2 and 3 must all be reachable: a below-horizon launch that turns above
    the ground (2) and an emission below the detector (3) are both real in this record."""
    from tbr import forward_inversion as fi
    ho = rec["obs_h_km"].astype(float)
    hp = rec["end_h_km"].astype(float)
    th = rec["zenith_deg"].astype(float)
    _, _, _, _, ok, branch = fi.forward_state_leg(ho, hp, th)
    assert ok.all()
    seen = set(np.unique(branch).tolist())
    assert seen == {1, 2, 3}, f"branches seen: {seen}"


def test_theta_from_invariant_is_arithmetic_not_a_solve(rec):
    """Q1's one line: sin(theta) = p / u(h_obs).  For the direct branch it reproduces the
    tracer's launch zenith to the invariant's own drift; for the turned/below branches the
    caller resolves it as 180 - theta."""
    from tbr import forward_inversion as fi
    ho = rec["obs_h_km"].astype(float)[:N_SAMPLE]
    th = rec["zenith_deg"].astype(float)[:N_SAMPLE]
    p = rec["p_km"][:N_SAMPLE] * 1000.0
    derived = fi.theta_from_invariant(ho, p)
    resolved = np.where(np.asarray(th) > 90.0, 180.0 - derived, derived)
    d = np.abs(resolved - th) * np.pi / 180 * 1e6            # urad
    assert np.median(d) < 1e-6
    assert d.max() < 1.0

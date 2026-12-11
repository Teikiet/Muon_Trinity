"""M1 GATE: compare against CORSIKA 8's own refractive-index table dump.

`scripts/dump_cpp_table.sh` runs the installed `muon_cherenkov_3d` with
CHER_DUMP_TABLE set, which makes it write (right after it builds its
RefractiveIndexTable):

    SEAL  <R_earth> <size> <alt0_km> <dz_m>
    NODE  <alt_km> <ln(N)>                     x size
    PROBE <z_abs> <N> <A> <dNdz>               at nodes and between nodes

Nothing is linked: the binary runs as-is and we read a text file.  Matching
these 12000 + 32 numbers is what makes every downstream python ray trustworthy.
"""
import numpy as np
import pytest

from tbr.paths import ATM_FILE, CPP_DUMP


def read_dump(path):
    seal, nodes, probes = None, [], []
    with open(path) as fh:
        for line in fh:
            p = line.split()
            if not p:
                continue
            if p[0] == "SEAL":
                seal = dict(r_earth=float(p[1]), size=int(p[2]),
                            alt0_km=float(p[3]), dz_m=float(p[4]))
            elif p[0] == "NODE":
                nodes.append((float(p[1]), float(p[2])))
            elif p[0] == "PROBE":
                probes.append(tuple(float(x) for x in p[1:5]))
    if seal is None or not nodes or not probes:
        raise ValueError(f"{path}: incomplete dump")
    return seal, np.asarray(nodes, float), np.asarray(probes, float)


@pytest.fixture(scope="module")
def dump():
    if not CPP_DUMP.exists():
        pytest.skip(f"C++ dump {CPP_DUMP} not found - run scripts/dump_cpp_table.sh")
    return read_dump(CPP_DUMP)


def test_seal_reproduces_the_cpp_constants(atm, dump):
    seal, _, _ = dump
    assert seal["r_earth"] == 6371000.0          # constants::EarthRadius::Mean
    assert seal["size"] == atm.fine_alt_km.size == 12000
    assert seal["dz_m"] == pytest.approx(10.0, rel=1e-12)
    assert seal["alt0_km"] == atm.fine_alt_km[0] == 0.0


def test_altitude_nodes_match_exactly(atm, dump):
    _, nodes, _ = dump
    assert nodes.shape[0] == atm.fine_alt_km.size
    assert np.abs(nodes[:, 0] - atm.fine_alt_km).max() == 0.0


def test_ln_n_nodes_match(atm, dump):
    """The whole spline + resampling chain, node by node."""
    _, nodes, _ = dump
    d = np.abs(nodes[:, 1] - atm.fine_ln_n)
    assert d.max() < 1e-12, f"max |d ln N| = {d.max():.3e} at " \
                            f"{atm.fine_alt_km[int(d.argmax())]:.2f} km"


def test_probe_values_match(ri_table, dump):
    """N, A and dNdz at every probe, including between-node points."""
    _, _, probes = dump
    worst = {"N": 0.0, "A": 0.0, "dNdz": 0.0}
    rows = []
    for z_abs, n_cpp, a_cpp, d_cpp in probes:
        got = (ri_table.N_of(z_abs), ri_table.A_of(z_abs), ri_table.dNdz(z_abs))
        for key, g, w in zip(("N", "A", "dNdz"), got, (n_cpp, a_cpp, d_cpp)):
            rel = abs(g - w) / max(abs(w), 1e-6)
            worst[key] = max(worst[key], rel)
            rows.append((z_abs, key, g, w, rel))
    assert worst["N"] < 1e-12, worst
    assert worst["A"] < 1e-12, worst
    assert worst["dNdz"] < 1e-12, worst

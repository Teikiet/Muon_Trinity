"""Generate the committed control-set grids (config/theta.txt, config/phi.txt).

Deterministic, so the files in git and a re-run agree.  See Plan.md section 3.

  theta: 100 nodes, 0 -> 92 deg.
           60 uniform in cos(theta) over 0..85  (uniform sky solid angle)
           40 uniform in theta       over 85..92 (denser at the horizon)
  phi:   100 nodes, 0 -> 180 deg, uniform, endpoints inclusive.
"""
import math
from pathlib import Path

HERE = Path(__file__).resolve().parent
N_COS, TH_COS = 60, 85.0
N_NEAR, TH_MIN, TH_MAX = 40, 85.0, 92.0


def theta_nodes():
    out = []
    c_hi = math.cos(math.radians(TH_COS))
    for i in range(N_COS):                       # includes 0 and 85
        c = 1.0 - i * (1.0 - c_hi) / (N_COS - 1)
        out.append(math.degrees(math.acos(max(-1.0, min(1.0, c)))))
    for i in range(N_NEAR):                      # excludes 85, includes 92
        out.append(TH_MIN + (i + 1) * (TH_MAX - TH_MIN) / N_NEAR)
    return out


def phi_nodes():
    return [i * 180.0 / 99.0 for i in range(100)]


def _write(path, header, values):
    with open(path, "w") as fh:
        fh.write(header)
        for v in values:
            fh.write(f"{v:.9f}\n")
    print(f"wrote {path} ({len(values)} nodes)")


if __name__ == "__main__":
    th = theta_nodes()
    assert len(th) == 100 and th[0] == 0.0 and abs(th[-1] - 92.0) < 1e-9
    assert all(b > a for a, b in zip(th, th[1:])), "theta must be strictly increasing"
    ph = phi_nodes()
    assert len(ph) == 100 and ph[0] == 0.0 and ph[-1] == 180.0
    _write(HERE / "theta.txt",
           "# 100 zenith nodes [deg]: 60 uniform in cos(theta) over 0-85, then 40\n"
           "# uniform in theta over 85-92 (see config/make_grids.py, Plan.md 3).\n", th)
    _write(HERE / "phi.txt",
           "# 100 azimuth nodes [deg], uniform 0-180 inclusive.\n", ph)

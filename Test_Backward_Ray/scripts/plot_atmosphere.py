"""M1 validation plot: n(h), the C++ spline defect, and alpha(h) from the table.

Writes results/M1_atmosphere.png.
"""
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.interpolate import CubicSpline

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))

from tbr.atmosphere import AtmProfile, Extinction, spline_eval  # noqa: E402
from tbr.paths import ABS_FILE, ATM_FILE  # noqa: E402

OUT = ROOT / "results" / "M1_atmosphere.png"
OUT.parent.mkdir(exist_ok=True)

atm = AtmProfile.from_file(ATM_FILE)
ex = Extinction.from_file(ABS_FILE)

fig, ax = plt.subplots(2, 2, figsize=(12.5, 8.5))

# ---- 1: n-1 against the raw file nodes -------------------------------------
a = ax[0, 0]
h = np.linspace(0.0, 120.0, 4000)
a.semilogy(h, atm.n_minus_1_at(h * 1e3), "-", lw=1.6, label="chain (spline + 0.01 km grid)")
a.semilogy(atm.alt_km, atm.n_minus_1, "o", ms=3.5, mfc="none",
           label=f"raw file nodes ({atm.alt_km.size})")
a.axhline(1e-10, color="r", ls="--", lw=1, label="C++ floor 1e-10")
a.set(xlabel="height a.s.l. [km]", ylabel="n - 1",
      title="atmprof6 -> n(h), production chain")
a.grid(alpha=0.3, which="both")
a.legend(fontsize=8, loc="lower left")

# ---- 2: the h^2/6 vs h^2/3 defect ------------------------------------------
b = ax[0, 1]
cs = CubicSpline(atm.alt_km, atm.ln_n_minus_1, bc_type="natural")
probe = np.linspace(0.0, atm.top_km, 20001)
d6 = np.interp(probe, atm.fine_alt_km, atm.fine_ln_n) - cs(probe)
d3 = spline_eval(atm.alt_km, atm.ln_n_minus_1, atm.spline_c, probe,
                 denominator=3.0) - cs(probe)
b.semilogy(probe, np.abs(d3) + 1e-18, lw=1.6,
           label="h^2/3 (mathematically correct)")
b.semilogy(probe, np.abs(d6) + 1e-18, lw=1.6,
           label="h^2/6 (what the C++ does)")
b.set(xlabel="height a.s.l. [km]", ylabel="|delta ln(n-1)| vs a true natural spline",
      title="C++ spline defect: the cubic term is halved")
b.grid(alpha=0.3, which="both")
b.legend(fontsize=8)
b2 = b.twinx()
b2.plot(probe, np.exp(d6) - 1.0, "k:", lw=1.2)
b2.set_ylabel("exp(delta ln N) - 1  (relative error in n-1)", fontsize=9)

# ---- 3: alpha(h) at several wavelengths ------------------------------------
c = ax[1, 0]
hs = np.linspace(0.0, 50000.0, 400)
for lam, col in ((300.0, "#6a3d9a"), (400.0, "#1f78b4"),
                 (550.0, "#33a02c"), (700.0, "#e31a1c")):
    c.semilogy(hs / 1e3, [ex.alpha(lam, x) for x in hs], color=col, lw=1.6,
               label=f"{lam:.0f} nm")
c.set(xlabel="height a.s.l. [km]", ylabel="alpha(h) [1/m]",
      title="abstable_MODTRAN_new: extinction")
c.grid(alpha=0.3, which="both")
c.legend(fontsize=8)

# ---- 4: residuals against the C++ dump ------------------------------------
d = ax[1, 1]
from tests.test_atmosphere_vs_cpp import read_dump  # noqa: E402
from tbr.paths import CPP_DUMP  # noqa: E402
from tbr.atmosphere import EARTH_RADIUS_M, RefractiveIndexTable  # noqa: E402
if CPP_DUMP.exists():
    _, nodes, probes = read_dump(CPP_DUMP)
    t = RefractiveIndexTable(atm)
    d.semilogy(nodes[:, 0], np.abs(nodes[:, 1] - atm.fine_ln_n) + 1e-18, lw=0.8,
               color="#666666", label="|d ln N| at the 12000 nodes")
    for k, (idx, lab, col) in enumerate((("N", 1, "#1f78b4"), ("A", 2, "#33a02c"),
                                         ("dNdz", 3, "#e31a1c"))):
        z = probes[:, 0]
        got = [getattr(t, {"N": "N_of", "A": "A_of", "dNdz": "dNdz"}[idx])(zi ** 0)
               for zi in z]
        want = probes[:, lab]
        rel = np.abs(np.array(got) - want) / np.maximum(np.abs(want), 1e-6)
        d.semilogy(z - EARTH_RADIUS_M, rel + 1e-18, "o", ms=4, mfc="none",
                   color=col, label=f"{idx} at the 32 probes")
    d.axhline(1e-12, color="k", ls=":", lw=1, label="gate 1e-12")
    d.set(xlabel="height a.s.l. [m]", ylabel="relative difference vs the C++ dump",
          title="M1 GATE: python vs CORSIKA 8's own table dump")
    d.grid(alpha=0.3, which="both")
    d.legend(fontsize=8, loc="upper left")
else:
    d.text(0.5, 0.5, "no C++ dump found\nrun scripts/dump_cpp_table.sh",
           ha="center", va="center", transform=d.transAxes)

fig.suptitle("Test_Backward_Ray M1: atmosphere chain vs CORSIKA 8", fontsize=13)
fig.tight_layout(rect=(0, 0, 1, 0.97))
fig.savefig(OUT, dpi=140)
print(f"wrote {OUT}")

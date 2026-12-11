"""M2 plots -> results/M2_convergence.png

Panel A: tracer error against a tight reference vs the tolerance scale.
Panel B: reciprocity residual vs path length, faithful model vs a continuous
         derivative (the attribution of the grazing-angle limit).
"""
import bisect
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))
from tbr.atmosphere import AtmProfile, Extinction  # noqa: E402
from tbr.exact_tracer import C_LIGHT, AtmFast, ExactTracer  # noqa: E402
from tbr.paths import ABS_FILE, ATM_FILE  # noqa: E402

HEIGHTS = [3500.0, 5000.0, 10000.0, 20000.0, 50000.0]


class Smoothed(AtmFast):
    """Diagnostic: continuous dN/dh across the 10 m cell faces."""

    def N_and_dNdh(self, h):
        N, _ = super().N_and_dNdh(h)
        if h <= 0.0 or h >= self.top:
            return N, 0.0
        i = bisect.bisect_right(self.alt, h) - 1
        b0 = self.b[i - 1] if i > 0 else self.b[i]
        b1 = self.b[i]
        b2 = self.b[i + 1] if i + 1 < len(self.b) else b1
        t = (h - self.alt[i]) / self.dh
        lo, hi = 0.5 * (b0 + b1), 0.5 * (b1 + b2)
        return N, (lo + t * (hi - lo)) * N


atm = AtmProfile.from_file(ATM_FILE)
ex = Extinction.from_file(ABS_FILE)

fig, ax = plt.subplots(1, 2, figsize=(13, 5.2))

# ---- A: convergence ---------------------------------------------------------
for theta, col in ((30.0, "#1f78b4"), (90.5, "#e31a1c")):
    ref = ExactTracer(atm, None, 400.0, atol_pos=1e-6, atol_dir=1e-15,
                      atol_tau=1e-3, rtol=1e-13)
    rc = ref.trace_backward(theta, 0.0, h_targets=[119900.0]).crossing(119900.0)
    xs, ys, yt = [], [], []
    for scale in (1e3, 3e2, 1e2, 3e1, 1e1, 1.0):
        t = ExactTracer(atm, None, 400.0, atol_pos=1e-4 * scale,
                        atol_dir=1e-13 * scale, atol_tau=1e-3, rtol=1e-11 * scale)
        c = t.trace_backward(theta, 0.0, h_targets=[119900.0]).crossing(119900.0)
        xs.append(scale)
        ys.append(float(np.linalg.norm(c.x - rc.x)))
        yt.append(abs(c.L_opt - rc.L_opt) / C_LIGHT * 1e9)
    ax[0].loglog(xs, ys, "o-", color=col, label=f"|drho|, theta={theta:g} deg")
    ax[0].loglog(xs, yt, "s--", color=col, alpha=0.6, label=f"|dt| ns, theta={theta:g}")
ax[0].axhline(0.01, color="k", lw=1, ls=":")
ax[0].axhline(1e-2, color="gray", lw=0.8, ls=":")
ax[0].text(1.2e3, 1.3e-2, "1 cm target / 0.01 ns target", fontsize=8)
ax[0].set(xlabel="tolerance scale (1 = shipped setting)", ylabel="error vs tight reference",
          title="A: convergence of the tracer")
ax[0].grid(alpha=0.3, which="both")
ax[0].legend(fontsize=8)

# ---- B: reciprocity vs path length, faithful vs smoothed --------------------
for cls, lbl, col in ((AtmFast, "faithful (piecewise-constant b)", "#e31a1c"),
                      (Smoothed, "continuous dN/dh (diagnostic)", "#33a02c")):
    tr = ExactTracer(cls(atm, ex, 400.0))
    x, y = [], []
    for hp in HEIGHTS:
        b = tr.trace_backward(90.5, 0.0, h_targets=[hp])
        out = tr.reciprocity(90.5, 0.0, hp)
        if out is not None:
            x.append(b.L)
            y.append(max(out[0], 1e-9))
    ax[1].loglog(x, y, "o-", color=col, label=lbl)
ax[1].axhline(1e-3, color="k", lw=1, ls=":")
ax[1].set(xlabel="path length L [m]", ylabel="|drho| of the reciprocity check [m]",
          title="B: the grazing limit is the table's kinked derivative")
ax[1].grid(alpha=0.3, which="both")
ax[1].legend(fontsize=8)

fig.suptitle("Test_Backward_Ray M2: exact tracer", fontsize=13)
fig.tight_layout(rect=(0, 0, 1, 0.96))
out = ROOT / "results" / "M2_convergence.png"
fig.savefig(out, dpi=140)
print(f"wrote {out}")

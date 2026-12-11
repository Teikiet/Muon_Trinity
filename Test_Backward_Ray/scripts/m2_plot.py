"""M2b plots -> results/M2_convergence.png

Panel A: tracer error against a tight reference vs the tolerance scale.
Panel B: reciprocity residual vs path length for three models - production (the
         kink), the primary smooth model, and the M2 blend prototype that
         diagnosed the kink.  Every panel title carries the model it used.
Panel C: the grazing gate - |drho| and |dt| vs tolerance for the primary model at
         90.5 and 91 deg, read from results/M2b_primary_convergence.csv.

Model labelling is mandatory in M2b: "primary" is the corrected spline
(denominator 3) with the analytic slope; "production" is the C++ as built.
"""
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
from tbr.model import AtmosphereModel, make_model, model_label  # noqa: E402
from tbr.paths import ABS_FILE, ATM_FILE  # noqa: E402

HEIGHTS = [3500.0, 5000.0, 10000.0, 20000.0, 50000.0]
CONV_CSV = ROOT / "results" / "M2b_primary_convergence.csv"


class Smoothed(AtmFast):
    """M2's diagnostic prototype: dN/dh blended ACROSS the cell faces.

    Kept for the M2 attribution story only - it is not a model, it is a hack that
    proves the kink was the cause.  The model is `AtmosphereModel`.
    """

    def N_and_dNdh(self, h):
        import bisect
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
fig, ax = plt.subplots(1, 3, figsize=(18, 5.4))

# ---- A: convergence of the tracer (production profile, as in M2) ------------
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
ax[0].text(1.2e3, 1.3e-2, "1 cm / 0.01 ns target", fontsize=8)
ax[0].set(xlabel="tolerance scale (1 = shipped setting)", ylabel="error vs tight reference",
          title="A: tracer convergence\n[model: production - the C++ as built]")
ax[0].grid(alpha=0.3, which="both")
ax[0].legend(fontsize=8)

# ---- B: reciprocity vs path length, three models ---------------------------
for cls, lbl, col in (
        (AtmFast, "production (stepped dN/dh, h^2/6)", "#e31a1c"),
        (Smoothed, "M2 blend prototype (diagnostic, not a model)", "#33a02c"),
        (AtmosphereModel, "PRIMARY: spline denom 3 + analytic dN/dh", "#6a3d9a")):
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
ax[1].text(1.2e5, 1.2e-3, "1 mm", fontsize=8)
ax[1].set(xlabel="path length L [m]", ylabel="|drho| of the reciprocity check [m]",
          title="B: the grazing limit was the table's kinked\nderivative - the primary model removes it")
ax[1].grid(alpha=0.3, which="both")
ax[1].legend(fontsize=8)

# ---- C: the grazing gate, from the measured table --------------------------
vals = np.genfromtxt(CONV_CSV, delimiter=",", comments="#", dtype=str)
mark = {"1e+03": 1e3, "1e+02": 1e2, "1e+01": 1e1, "1e+00": 1.0}
for theta, col in ((90.5, "#e31a1c"), (91.0, "#1f78b4")):
    for q, mk, ls in ((3, "o", "-"), (4, "s", "--")):
        pts = {}
        for row in vals:
            try:
                th = float(row[1])
            except ValueError:
                continue                      # the column header
            if abs(th - theta) > 1e-9:
                continue
            s = mark.get(row[3], float(row[3].replace("e", "E")))
            pts.setdefault(s, []).append(float(row[q]))
        xs = sorted(pts)
        ax[2].loglog(xs, [max(pts[s]) for s in xs], mk + ls, color=col,
                     label=f"|drho| m, theta={theta:g}" if q == 3 else
                           f"|dt| ns, theta={theta:g}")
ax[2].axhline(0.01, color="k", lw=1, ls=":")
ax[2].text(1.3e3, 1.2e-2, "1 cm / 0.01 ns gate", fontsize=8)
ax[2].set(xlabel="tolerance scale", ylabel="worst over 10 heights, python vs C++",
          title="C: grazing gate on the smooth model\n[primary: python RK4 vs C++ DP5]")
ax[2].grid(alpha=0.3, which="both")
ax[2].legend(fontsize=8, loc="lower left")

fig.suptitle("Test_Backward_Ray M2b: primary model = corrected spline (3.0) + "
             "continuous analytic dN/dh; production = the C++ as built", fontsize=12)
fig.tight_layout(rect=(0, 0, 1, 0.94))
out = ROOT / "results" / "M2_convergence.png"
fig.savefig(out, dpi=140)
print(f"wrote {out}")
print(f"primary label: {model_label(make_model('primary', ex, 400.0))}")

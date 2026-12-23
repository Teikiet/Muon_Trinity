# Result.md — Test_Backward_Ray

One section per milestone.  Numbers are reproducible from the committed code;
the exact commands are in `README.md`.

---

## M1 — atmosphere chain, refractive-index table, extinction

**Status: PASS, gate met with zero residual.**

### The gate

`tests/test_atmosphere_vs_cpp.py` compares the Python chain against CORSIKA 8's
own `CHER_DUMP_TABLE` output (produced by running the installed binary; nothing
is linked):

| comparison | points | worst difference |
|---|---|---|
| node altitudes vs `NODE` lines | 12 000 | **0.0 m** (bit-identical) |
| `ln N` at every node | 12 000 | **0.0** (bit-identical) |
| `N`, `A`, `dNdz` at every `PROBE` | 32 × 3 | **0.0** (bit-identical) |

The 32 probes include between-node points, cell boundaries and five
`z_min + k·dz` in-cell cases, so this pins the interpolation, not just storage.

### What was built

* `tbr/atmosphere.py` — `AtmProfile` (file → ln-spline → 0.01 km grid → clamp /
  exponential extrapolation), `RefractiveIndexTable` (N, A, dNdz),
  `Extinction` (CHASM reader, per-slab α, bilinear τ), `dispersion_factors`.
* `tbr/geometry.py` — frames, telescope basis, central azimuth.
* 34 pytest cases, 0.75 s on the login node.

### Numbers worth keeping

* Grid: **12 000 nodes**, `alt ∈ [0, 119.99] km`, `dz = 10 m`,
  `z ∈ [6371000, 6490990.000000024] m`.
* `A(z_max) = 2.389126 m` (vertical column integral of `n-1`).
* Extinction table: 105 λ (180–700 nm) × 51 h (0–50 km);
  `τ_vert(400 nm, 0→50 km) = 0.4092`, `τ(300) = 4.894`, `τ(700) = 0.1078`;
  `α(400 nm, 3 km) = 3.31e-5 /m` (mean free path 30.2 km).

### Five C++ findings (all measured, not inferred)

1. **The atmosphere spline halves its cubic term — a real defect.**
   The recurrence solves for the *Burden-Faires quadratic coefficients* `c_j`
   (proved: evaluating them with `h²/3` reproduces a true natural cubic spline
   to 7e-15), but the interpolation formula divides by **6**
   (`muon_cherenkov_3d.cpp:2015`).  Against a true natural spline the C++
   table is off by up to **0.036 in ln N** (3.7 % in `n-1`, worst at 102 km)
   and up to **1.245e-7 in absolute `n-1`** (at 10.6 km, where the stratospheric
   log-curvature peaks).  Integrated over the vertical column this is
   **0.30 mm of optical path = 1.0 ps of time**, and grazing rays have 10–30×
   the path, so **10–30 ps** for the rays this project cares about.  That is
   the same order as the project's own 0.1 ns target, so the bench reproduces
   the C++ value exactly by default (`spline_denominator=6.0`) and can evaluate
   the same coefficients correctly with `3.0`.
   *This needs a decision from the reviewer: fix the C++ (and re-run any
   affected campaign), or keep it as the reference.*
2. **The grid top is 119.99 km, not 120 km.**  The C++ accumulates
   `alt_km += 0.01` in binary floating point and the 12001st value overshoots
   the last file node; the app logs "12000 nodes, z=[6371000, 6490990]".
   Anything at ≥ 119.99 km therefore takes the extrapolation branch.
3. **The runtime lookup and the table disagree above the grid top.**  The table
   guards its extrapolation scale height (`H_ext = dz/−ln_ratio if ln_ratio <
   −1e-12 else dz`) and returns exactly 0; the runtime `refrIndexFunc` has no
   guard, so for this profile it returns ~1e-10 instead of 0.  |Δn| < 1e-10,
   i.e. < 0.1 mm of path — irrelevant physically, but it means the two C++
   entry points are not interchangeable in that region.
4. **Above 100 km the profile is numerically flat**: the file's last four nodes
   (105, 110, 115, 120 km) are all at or below the 1e-10 floor, so the spline
   ends with zero curvature and `ln N` wiggles by ~1e-16 with a sign change.
   Consequence: the extrapolation scale height comes out negative and `n-1`
   grows (very slightly) above the top instead of decaying.  For `atmprof6`
   this is invisible; for a profile whose top is well above the floor the
   branch behaves as designed (tested with a synthetic profile).
5. **Dispersion is a two-parameter fit, not a physical formula**, and it is
   *not* normalised at the reference wavelength for the group index:
   `f_phase(400 nm) = 1.0000` but `f_group(400 nm) = 1.0825`.  With
   `--disable-dispersion` (all production runs) both are exactly 1.

Also noted: the shipped `abstable_MODTRAN_new.dat` is **bottom-up**
(`τ = 0` at h = 0, growing upward), while the `AtmosphericAbsorption.hpp`
header comment describes a top-down table.  The code's
`τ(h_emit) − τ(h_det)` is correct for the bottom-up data.

### Deliverables

`tbr/atmosphere.py`, `tbr/geometry.py`, `tbr/paths.py`, `tests/` (34 cases),
`scripts/dump_cpp_table.sh`, `scripts/plot_atmosphere.py`,
`results/M1_atmosphere.png`, this file, `README.md`, `Plan.md`.

### Next (M3)

Control-set generation on CHPC (10⁵ ray–height pairs, 100-task array), the
valid / ground-blocked count against θ, and the φ-flatness metrics.

---

## M2 — the exact tracer

**Status: PASS for θ ≤ 85° with a large margin; the grazing-angle limit is
explained and attributed.**

### What was built

`tbr/exact_tracer.py` (adaptive RK4 with step doubling, `L`, `L_opt` and `τ`
carried inside the stages), `ref/dp5_ref.cpp` (a ~200-line standalone C++
program that includes the C++'s own `Dopri5.hpp` + `RefractiveIndexTable.hpp`
and integrates the same equations — no CORSIKA build, no link), and 27 new
tests.  `scripts/m2_compare.py`, `scripts/m2_plot.py`.

**One deviation from Plan.md, deliberately:** the plan said to use the
`v = √(r−r_t)` regularisation for the perigee.  That is needed for the *table*
(M4), whose independent variable is `r` — but the tracer integrates in the
geometric path `s`, where there is **no singularity at all**: the ray is smooth
through the turning point.  So the tracer needs no special case, and the θ > 90°
rays are exact by construction rather than by a fix-up.  The regularisation will
be used where it is actually required (M4).

### Gate: 20 rays vs the C++ reference

The C++ side integrates the *production binary's own table* (read from
`CHER_DUMP_TABLE`, i.e. the h²/6 spline variant, as the reviewer required) with
the C++'s own Dormand–Prince 5(4) stepper.  Two independent integrators on one
model.  20 θ values × 10 heights = 200 pairs; **180 compared** (θ = 91.7° and
92° hit the ground before reaching any height, as predicted).

| quantity | median | p99 | max |
|---|---|---|---|
| \|Δρ\| (landing position) | 4.0e-3 m | 8.5e-2 m | **9.5e-2 m** |
| \|Δt\| (arrival time) | 1.3e-2 ns | 2.8e-1 ns | **3.1e-1 ns** |
| \|ΔL\| (geometric path) | −4.8e-4 m | 4.1e-2 m | 5.7e-2 m |

By angle:

| θ | \|Δρ\| max | \|Δt\| max | verdict vs the 1 cm / 0.01 ns target |
|---|---|---|---|
| 0° | 4.1e-5 m | 1.5e-4 ns | met, 240× / 66× margin |
| 30° | 5.7e-4 m | 1.1e-3 ns | met, 17× / 9× margin |
| 90.5° | 5.5e-2 m | 1.8e-1 ns | inter-integrator scatter, see below |
| 91.6° | 6.6e-2 m | 2.1e-1 ns | same |

The target is therefore met for the direct rays with ≥ 17× margin.  Below 85°
the agreement degrades smoothly (median 13 ps), which is the *same*
kink-limited behaviour attributed below — not a tolerance problem.

### Invariant and reciprocity

`p = n r sinψ` is conserved to **≤ 9.8e-10 relative** on every ray including the
perigee rays (θ = 90.5°, 91°, 91.6°, whose turning radii are 2662 m, 1810 m and
5 m a.s.l.); the radial ray (p = 0) is checked with the absolute metric and
drifts 0.

Reciprocity (backward to the production height, then forward from E with the
reversed direction; targets 1 mm / 1 ps):

| θ | h_prod | \|Δρ\| | \|Δt\| |
|---|---|---|---|
| 0° | 119.9 km | 1.3e-5 m | 0.08 ps |
| 30° | 119.9 km | 9.9e-6 m | 0.008 ps |
| 85° | 50 km | 8.4e-4 m | 2.8 ps |
| 90.5° | 50 km | 3.8e-2 m | 125 ps |

### The grazing-angle limit, attributed (the M2 finding)

For perigee rays the reciprocity residual grows like **L²** and is **not
tolerance-controlled**: tightening `atol_dir` from 1e-12 to 1e-14 only halves
it, and 1e-15 does not improve it.  The cause is the refractive-index table's
**piecewise-constant log slope** — `dN/dh` jumps at every 10 m cell face, and
RK4 carries a first-order error that no tolerance can remove (halving the step
halves the residual: confirmed).

Proof: re-running the same check with a derivative that is merely made
continuous across the cell faces (`tests/test_exact_tracer.py::
test_kinks_limit_the_grazing_reciprocity`) collapses the residual by **38×**:

| 90.5°, h = 50 km | \|Δρ\| | \|Δt\| |
|---|---|---|
| faithful (piecewise-constant `b`) | 3.7e-2 m | 125 ps |
| continuous `dN/dh` (diagnostic) | **9.8e-4 m** | **3.3 ps** |

**Actionable for the C++:** interpolating the derivative continuously instead of
per-cell-constant would remove a systematic error that is concentrated exactly
in the 85°–92° population this project cares about.  It is a model change, so it
belongs in the same decision as the spline fix.

### Other numbers worth keeping

* τ (vertical, 2944 m → 119.9 km): tracer 0.259392 vs the absorption table's own
  column 0.259286 → **4e-4 relative**, well inside the 0.99–1.01 target.  τ needs
  a deliberately loose local tolerance (`atol_tau = 1e-3`) because α is
  piecewise constant per 1 km slab and the RK4 error estimator is O(h) and
  pessimistic for it; the accuracy is therefore verified against the table, not
  through the estimator.
* Cost: 3.9 ms for the vertical ray (71 steps), 20 ms at 30° (252 steps),
  0.22 s at 85° (2753 steps), 1.1 s at 91.6° (17314 steps).  Extrapolating to
  M3: 10⁵ rays ≈ 1.5 h serial, i.e. **~1 min per task** on a 100-task array —
  pure Python is fast enough, no C++ port needed for the control set.
* Two bugs in my own C++ reference were found by the comparison itself and are
  worth knowing: (a) retrying rejected steps *inside* the step helper made the
  caller's `s` advance by the requested rather than the accepted size (caught
  because `L` disagreed with `L_opt` by exactly the accumulated mismatch), and
  (b) locating a crossing with an *adaptive* attempt breaks the bisection's
  monotonicity in `h` (fixed by locating crossings with a fixed-step RK4, the
  same method the Python tracer uses).

### Deliverables

`tbr/exact_tracer.py`, `ref/dp5_ref.cpp` (+ built binary + `rays.txt`),
`tests/test_exact_tracer.py` (27 cases), `scripts/m2_compare.py`,
`scripts/m2_plot.py`, `results/M2_cpp_compare.csv`, `results/M2_cpp_rows.csv`,
`results/M2_convergence.png`.

---

## M2b — the smooth model becomes the primary reference

**Status: PASS at every angle, including 85°–92°, on the primary model.**
The gate is met with ≥20× margin everywhere; the M2 grazing limit is gone, not
relaxed — it was the production model's kinked derivative, and the primary model
does not have it.

### What changed

* **`tbr/model.py` (new).**  `AtmosphereModel` = the **primary** model:
  `N(h) = exp(S(h))` with `S` the natural cubic spline of `ln(n-1)` over the
  **50 file nodes** evaluated with the **corrected denominator 3.0** (the true
  natural cubic — verified against `scipy.interpolate.CubicSpline` to 7.1e-15),
  and `dN/dh = N·S′(h)` analytic from the same coefficients.  `S′` is C¹ at
  every node to **2.8e-17**, and there is no 10 m grid at all.  `AtmFast`
  (production: `h²/6` spline + stepped per-cell slope) is kept as the
  **secondary** model.  `make_model(kind)` builds either; `model_label(model)`
  is stamped into every output file; the extinction/dispersion parts are
  *delegated* to a shared `AtmFast`, so the two variants cannot drift in `α`.
* **`ref/dp5_ref.cpp`** now takes `--model spline|production`: `spline` reads
  `ref/spline50.txt` (the 50 nodes `alt_km lnN c_j`, `%.17g`) and evaluates the
  *identical* smooth model, so the comparison is **one model, two integrators**
  (python RK4 vs C++ Dopri5) — which is what the 1 cm / 0.01 ns gate is about.
  `--tol-scale` moves both sides along the same tolerance sequence.  The
  production mode is a thin adapter on `cc::RefractiveIndexTable`, so the
  secondary numbers reproduce M2 exactly (they do — see the table below).
* `ExactTracer` now accepts a model object as well as an `AtmProfile`
  (`is_model()` duck-typing, 3 lines); no default behaviour changed, so every M1
  and M2 number stays reproducible.
* 13 new tests (`tests/test_model.py`); **74 tests pass in 25 s**.

### Gate: 20 θ × 10 heights, 180 pairs, both models, same rays

| quantity | primary median | primary p99 | **primary max** | production median | production p99 | production max |
|---|---|---|---|---|---|---|
| \|Δρ\| | 2.8e-5 m | 2.4e-4 m | **4.9e-4 m** | 4.0e-3 m | 8.5e-2 m | 9.5e-2 m |
| \|Δt\| | 8.8e-5 ns | 7.5e-4 ns | **1.4e-3 ns** | 1.3e-2 ns | 2.8e-1 ns | 3.1e-1 ns |
| \|ΔL\| | 6.0e-6 m | 1.5e-4 m | **2.0e-4 m** | −4.8e-4 m | 4.1e-2 m | 5.7e-2 m |

The production column is bit-for-bit M2's (median 4.0e-3 m / 1.3e-2 ns, max
9.5e-2 m / 3.1e-1 ns) — that is the regression proof that the model refactor and
the new `--model` switch changed nothing for the C++-as-built path.

By angle, primary vs production (max over the 10 heights):

| θ | primary \|Δρ\| / \|Δt\| | production \|Δρ\| / \|Δt\| | improvement |
|---|---|---|---|
| 0° | 7.2e-5 m / 2.9e-4 ns | 4.1e-5 m / 1.5e-4 ns | — (both ~noise) |
| 30° | 8.8e-5 m / 2.9e-4 ns | 5.7e-4 m / 1.1e-3 ns | 6.5× |
| 60° | 4.9e-4 m / 1.4e-3 ns | 1.1e-4 m / 3.3e-4 ns | (max of the whole set) |
| 80° | 1.1e-4 m / 3.5e-4 ns | 3.0e-2 m / 9.7e-2 ns | 274× |
| 84° | 2.0e-4 m / 6.6e-4 ns | 4.7e-2 m / 1.5e-1 ns | 231× |
| 88° | 7.2e-5 m / 2.5e-4 ns | 7.8e-2 m / 2.6e-1 ns | 1080× |
| **90.5°** | **1.46e-4 m / 5.02e-4 ns** | 5.46e-2 m / 1.79e-1 ns | **375× / 356×** |
| 91° | 1.04e-4 m / 3.37e-4 ns | 9.5e-2 m / 3.1e-1 ns | 918× |
| **91.6°** | **1.38e-4 m / 4.51e-4 ns** | 6.56e-2 m / 2.15e-1 ns | **475× / 477×** |

The reviewer's expectation for the fixed model ("90.5° should drop to ≈1 cm /
0.01 ns") is met with an extra factor of 69× / 20×: the smooth model is
**1.5e-4 m / 5.0e-4 ns** at 90.5°.


### The measurements the reviewer asked for, at θ = 90.5° and 91°

Primary model, all ten production heights, python RK4 vs the standalone C++ DP5
on the **same** smooth model (`results/M2b_primary_convergence.csv`).  Shipped
tolerances (`tol_scale = 1`):

| h [m] | θ=90.5° \|Δρ\| [m] | θ=90.5° \|Δt\| [ns] | θ=91° \|Δρ\| [m] | θ=91° \|Δt\| [ns] |
|---|---|---|---|---|
| 3 500 | 9.0e-6 | 2.4e-5 | 4.9e-6 | 1.0e-5 |
| 5 000 | 1.1e-5 | 3.3e-5 | 1.1e-5 | 3.6e-5 |
| 7 000 | 2.1e-5 | 6.7e-5 | 4.3e-5 | 1.4e-4 |
| 10 000 | 2.9e-5 | 9.5e-5 | 5.4e-6 | 4.4e-6 |
| 15 000 | 1.3e-5 | 4.1e-5 | 3.8e-5 | 1.3e-4 |
| 20 000 | 1.2e-4 | 4.0e-4 | 1.2e-5 | 4.1e-5 |
| 30 000 | 2.1e-5 | 6.5e-5 | 3.0e-5 | 1.0e-4 |
| 50 000 | 1.2e-4 | 4.1e-4 | 2.2e-5 | 7.4e-5 |
| 80 000 | 1.3e-4 | 4.4e-4 | 1.0e-4 | 3.4e-4 |
| 119 900 | 1.5e-4 | 5.0e-4 | 8.1e-5 | 2.6e-4 |

Convergence: worst over the ten heights, both integrators walking the *same*
tolerance scale (the C++ DP5 step is heuristic-limited down here, so it barely
moves; the python side converges, and the residual floor is the crossing
bisection's 1e-4 m):

| tol_scale | θ=90.5° \|Δρ\| max / \|Δt\| max | θ=91° \|Δρ\| max / \|Δt\| max | py steps |
|---|---|---|---|
| 1e3 | 2.5e-4 m / 8.1e-4 ns | 7.6e-4 m / 2.5e-3 ns | 744 / 862 |
| 1e2 | 3.0e-4 m / 9.8e-4 ns | 7.9e-4 m / 2.6e-3 ns | 744 / 862 |
| 10 | 2.7e-4 m / 9.0e-4 ns | 2.8e-4 m / 9.1e-4 ns | 748 / 863 |
| **1 (shipped)** | **1.5e-4 m / 5.0e-4 ns** | **1.0e-4 m / 3.4e-4 ns** | 755 / 872 |

Every row is inside the 1 cm / 0.01 ns gate by ≥13× (loosest) and the shipped
setting by 69× / 20× — and unlike M2, tightening the tolerance *improves* the
agreement (7.6e-4 → 1.0e-4 m at 91°), because there is no kink left to dominate.

**`p` through the perigee** (`results/M2b_primary_invariant.csv`):

| θ | r_t [m a.s.l.] | p [m] | drift, whole trace | drift up to 119.9 km | tight (1e-2) |
|---|---|---|---|---|---|
| 90.5° | 2662.0 | 6375045.884338 | 9.99e-11 | **1.43e-13** | 8.18e-15 |
| 91° | 1809.8 | 6374317.648456 | 1.00e-10 | **9.63e-14** | 5.99e-15 |

Target ≤ 1e-9: met by ≥10× on the whole trace and by **1e4×** through the
perigee itself.  The whole-trace number is *not* the integrator: the error
control legitimately overshoots the model's 120 km top node, where the above-grid
policy sets `n-1 = 0` and `p` therefore jumps by up to 1e-10.  That is what M2's
"≤ 9.8e-10 including the perigee" was as well — same cause, production model.

### The production-vs-primary gap (the "how far is the current C++" number)

Same (θ, h), same python integrator at a tight tolerance, so this is the **model**
difference and not an integrator artefact
(`results/M2b_primary_vs_production.csv`):

| variant vs primary | θ | \|Δρ\| range over the 10 heights | Δt at the **same (θ,h)** |
|---|---|---|---|
| **production** (`h²/6` + stepped slope — the C++ today) | 90.5° | **55.5 – 58.9 m** | 182 – 197 ns |
| | 91° | **60.5 – 61.9 m** | 198 – 207 ns |
| `spline3_stepped` (corrected spline, slope still stepped) | 90.5° | 7.4e-2 m | 0.25 ns |
| | 91° | 7.9e-2 m | 0.26 ns |

**CORRECTED at M3b — the 182–207 ns is geometry, not a timing error.**  The two
models were traced from the **same zenith angle**, so their rays cross a given
height at points ~60 m apart, and 60 m / c is ~200 ns: **99.97 %** of the "Δt"
above is `n (û·Δx)/c` — the ray travelling to a different place.  The reviewer
caught this.  What the table really says is:

* **geometry**: 55.5–61.9 m of landing-point offset — a genuine near-grazing
  sensitivity (a ~1e-7 change in `n−1` shifts the perigee by ~0.5 m and the
  landing point by tens of metres, `dL/dr_t ≈ −120 m per metre of perigee`).
  Its **direction** consequence, measured properly at M3b from the optical
  invariant, is **4.85–7.56 µrad of arrival direction** (not the 0.43–0.54 mrad
  that comparing directions at two different crossing points would suggest);
  that matters for the direction gate (M5), not for timing.
* **timing at fixed endpoints**: **13–38 ps** (measured at M3b), 5000× smaller
  than the raw number and consistent with M1's own 10–30 ps estimate — i.e. 3×
  inside the 0.1 ns table budget.
* **decomposition**: `spline3_stepped` gives 0.079 m / 0.25 ns of *geometry*, so
  the `h²/6` defect accounts for 99.9 % of the geometry; its share of the
  fixed-endpoint time is re-measured in M3b.

Both halves of the defect are still worth fixing (**M2c**, pending, `corsika/`
untouched) — for the direction and the path, not for a 200 ns delay.

### Other numbers worth keeping

* **Reciprocity, primary model** — 90.5°/50 km: **5.8e-5 m / 0.19 ps**; 91°/30 km:
  **6.2e-5 m / 0.21 ps**; 85°/50 km: 2.9e-6 m / 0.007 ps.  The brief's own
  1 mm / 1 ps is met with 17× / 5× margin **at 90.5°**, where production gives
  3.7e-2 m / 125 ps.  M2's relaxed grazing bound is therefore no longer needed
  *for this model*; it stays in the production test, as approved.
* **Cost**: 755 python steps at 90.5° to 119.9 km vs 8824 for production (11.7×
  fewer) — the kink-driven step-size floor is gone; the C++ spline mode runs the
  20 rays in 0.036 s, so M3's ~1 min/task estimate has room to spare.
* **τ (primary, vertical 2944 m → 119.9 km)**: tracer 0.259671 vs the absorption
  table's own column 0.259286 = **1.5e-3 relative** at the shipped loose
  `atol_tau = 1e-3`, converging to **4.0e-5** at `atol_tau = 1e-7` (production's
  4e-4 in M2 was a lucky draw of its 71-step sequence).  Both inside the
  0.99–1.01 target; the estimator, not the integral, is the limit.
* **Azimuth flatness (primary)**: over φ, `L` and `L_opt` spread 1e-10 relative
  (the rotation only changes rounding, the step sequence is identical), `p`
  2e-16, but **τ 5e-6** — `α` is piecewise constant per 1 km slab, so a
  rounding-level shift of where a large step crosses a slab boundary moves the
  quadrature by that much.  M3 reports the measured spreads per quantity rather
  than one global "flatness" number.

### Discrepancies found on disk (handoff §1 vs the files)

1. **`results/*.csv` were never committed.**  The *repo-root* `.gitignore` has a
   bare `*.csv` (line 3), so M2's stated deliverables `results/M2_cpp_compare.csv`
   and `results/M2_cpp_rows.csv` were silently excluded — only the two PNGs were
   tracked.  Fixed in this commit with `!results/*.csv` in
   `Test_Backward_Ray/.gitignore`; all M2 and M2b CSVs are now in git.
2. `$SCRATCH` is not exported in this environment; the real root is
   `/scratch/general/vast/$USER`.  `tbr/paths.py::OUT_ROOT` resolves
   `$TBR_OUT` → `$SCRATCH/tbr` → `/scratch/general/vast/$USER/tbr` →
   `~/tbr_scratch`, never inside the git tree.
3. The C++ headers are at `~/corsika/corsika/modules/cherenkov/`, not
   `~/corsika/modules/cherenkov/` (that `modules/` holds only the data tree).
   Build with `-I ~/corsika` as before; the **spack gcc 13.3.0** is the compiler
   of the committed binary (the system `g++` is 8.5).
4. `Plan.md` was numbered `…5, 6, 7, 8, 6` (two sections called 6); renumbered.
5. M2's `results/M2_cpp_rows.csv` is replaced by
   `results/M2_cpp_rows_{primary,production}.csv` (the model now appears in the
   file name *and* in the header); the old file was removed.
   `results/M2b_cpp_rows_primary_<θ>_<scale>.csv` are the raw C++ rows of the
   convergence runs.

### Deliverables

`tbr/model.py`, `tbr/paths.py::OUT_ROOT`, the 3-line `tbr/exact_tracer.py`
change, `ref/dp5_ref.cpp` (+ built binary), `ref/spline50.txt`,
`scripts/dump_spline.py`, `scripts/m2_compare.py` (both models),
`scripts/m2b_primary.py`, `scripts/m2_plot.py` (3 panels, model-stamped),
`tests/test_model.py` (13 cases), `results/M2_cpp_compare.csv`,
`results/M2_cpp_rows_{primary,production}.csv`, `results/M2b_*.csv`/`.txt`,
`results/M2_convergence.png`, `Plan.md`, `README.md`, this file.

(`dL/dr_t ≈ −120 m per metre of perigee`).  Both are still above the 0.1 ns table
budget, so the C++ fix (**M2c**, pending, `corsika/` untouched) must do *both*
halves: `h²/3` **and** a continuous derivative.



---

## M3 — the 10⁵ control set on CHPC

**Status: PASS.**  Completeness is exact for both models; the azimuth-flatness
check passes for the primary model (and fails for the production one, for the
reason M2b identified — see below, that failure *is* a result).

### How it was generated

`slurm/submit_all.sh` → two `--array=0-99` jobs (`owner-guest`,
`kingspeak-guest`, 1 CPU / 4 G / 1 h each) + one merge job with
`--dependency=afterok`.  One task = one θ, all 100 φ × 10 heights, one backward
trace per (θ, φ) with `h_targets = HEIGHTS` so all ten crossings come from a
single pass and every emission point provably connects to the observer.  Output:
`$OUT_ROOT/control/<model>/theta_<idx>.npz` on scratch, with the full header
(model label, grid, observer/ground/earth, wavelength, counts, runtime).

**Two infrastructure events, both handled:** 52 of the 200 tasks died with
`slurmstepd: error: couldn't chdir to .../Test_Backward_Ray: No such file or
directory` — a transient NFS hiccup on some compute nodes, not a code error.
Because a task exits 0 immediately when its output exists, the 52 were simply
re-run (`slurm/submit_all.sh --local 8`; the missing-file list is the ground
truth, not the job state).  The merge job was cancelled (it was stuck in
`DependencyNeverSatisfied`) and run afterwards.

| model | tasks | runtime per task (min / median / max) | total |
|---|---|---|---|
| primary | 100 | 0.74 s / 2.64 s / 9.79 s | 295.5 s |
| production | 100 | 1.09 s / 6.34 s / 90.15 s | 2462.7 s |

(The production model is 8× slower: its kinked derivative forces the step size
down.  Its worst task is θ = 91.475°, 86 s for 100 rays.)  **No C++ port is
needed**, as M2 predicted.

### The completeness check (the exact wording the reviewer asked for)

> the merged output has exactly 100 000 `(θ, φ, h)` rows, each with a status;
> `valid + ground-blocked + failed = 100 000`

| model | rows | unique (θ,φ,h) | valid | ground-blocked | failed | missing of the 100×100×10 grid |
|---|---|---|---|---|---|---|
| primary | **100 000** | 100 000 | **97 000** | **3 000** | **0** | 0 |
| production | **100 000** | 100 000 | **97 000** | **3 000** | **0** | 0 |

So the count is **complete**, not short: a ground-blocked ray is a row with a
status (`ground-blocked`, with `L`, `L_opt`, `τ` = NaN), never a missing row.

### The horizon: 91.62°, not 91.74°

The handoff quotes θ ≈ 91.74° for the horizon at 2944 m; that is the
**geometric** value (`sin θ = R_E/r_obs`).  The **refracted** horizon — where the
perigee actually reaches the ground — is **91.62°**: the tracer (both models
agree to 0.05 m in `r_t`) gives `r_t = 5.2 m` at 91.60° and hits the ground at
91.65°.  Refraction bends a grazing ray *into* the ground, so the blocked range
is 0.12° wider than the geometric one.  Three of the 100 θ nodes (91.65, 91.825,
92.0) are therefore fully blocked — 3000 rows.

Per-θ numbers for every θ > 90° that is *not* blocked, from
`results/M3_control_summary.csv` (primary model; `r_t` is the perigee above sea
level, "gap" = smallest height − perigee over the ten heights):

| θ [°] | valid rows | r_t [m a.s.l.] | smallest gap [m] | median L [m] | median t [ns] | median τ |
|---|---|---|---|---|---|---|
| 90.075 | 1000 | 2937.7 | 562.3 | 466 484 | 1.556e6 | 10.29 |
| 90.250 | 1000 | 2873.6 | 626.4 | 490 233 | 1.635e6 | 11.27 |
| 90.425 | 1000 | 2740.4 | 759.6 | 515 279 | 1.719e6 | 12.35 |
| 90.600 | 1000 | 2537.6 | 962.4 | 541 662 | 1.807e6 | 13.51 |
| 90.775 | 1000 | 2264.8 | 1235.2 | 569 433 | 1.900e6 | 14.73 |
| 90.950 | 1000 | 1921.2 | 1578.8 | 598 658 | 1.997e6 | 16.75 |
| 91.125 | 1000 | 1505.6 | 1994.4 | 629 378 | 2.100e6 | 19.21 |
| 91.300 | 1000 | 1017.0 | 2483.0 | 661 563 | 2.207e6 | 21.38 |
| 91.475 | 1000 | 454.2 | 3045.8 | 695 296 | 2.320e6 | 26.67 |
| 91.650 / 91.825 / 92.000 | 0 | 0 (clamped) | — | — | — | — |

For θ ≤ 90° the ray never turns above the ground, so `r_t` is the tracer's
clamped value 0 m a.s.l. and `min_height_minus_perigee` is NaN by construction
(`r_t_is_perigee = 0` in the CSV).  τ reaches **26.7** at 91.475° (e^−26.7):
horizontal Cherenkov light at 1.5 Mm of path is opaque, as expected.

### Azimuth flatness (the atmosphere has no φ dependence)

Largest spread over all 970 valid (θ, h) cells, from
`results/M3_azimuth_flatness.csv`:

| quantity | primary | production | floor implied by the tracer's own tolerance |
|---|---|---|---|
| ρ = \|E\| | 9.2e-5 m (1.4e-11 rel) | 9.2e-5 m (1.4e-11 rel) | 2e-4 m (`tol_radius_m = 1e-4`) |
| L | **1.5e-4 m** (4.3e-8 rel) | **3.2e-2 m** (1.5e-7 rel) | 2e-4 m |
| t | **0.51 ps** | **107 ps** | 0.67 ps (= 2e-4 m / c) |
| τ | 1.5e-3 (6.2e-3 rel, at θ = 37°, h = 5 km) | 8.3e-4 (2.9e-3 rel) | 2e-3 (`atol_tau = 1e-3`) |
| p | 2.8e-9 m (4.4e-16 rel) | 2.8e-9 m | 1e-8 m (machine) |

**Primary: PASS** — every spread sits at the tracer's own tolerance floor, which
is the right reading of "must be numerical noise".  Probed directly rather than
asserted (and pinned by `tests/test_m3_control.py`):

| probe at θ = 37°, h = 5 km | ρ spread | L spread | τ spread |
|---|---|---|---|
| shipped (`tol_radius_m = 1e-4`, `atol_tau = 1e-3`) | 4.8e-5 m | 6.0e-5 m | 5.0e-4 |
| `tol_radius_m = 1e-6` | **4.9e-7 m** | **6.3e-7 m** | — |
| `atol_tau = 1e-6` | — | — | **0.0** |

So ρ/L/t are the crossing bisection's 1e-4 m and τ is the deliberately loose
`atol_tau` (M2 trap 6: α is piecewise constant per 1 km slab, so the τ estimator
is O(h) and pessimistic).  A real φ dependence would shrink with neither.

**Production: FAIL, and that is M2b again.**  Its L and t spreads are 200× and
210× the floor.  The kinked derivative makes the *adaptive step sequence*
φ-sensitive (different roundings pick different steps across the 10 m faces), so
a control set built on it is not azimuth-flat at the 3 cm / 100 ps level —
independent confirmation of the M2b finding from a completely different
direction (there it was a 7.9e-2 m model gap at grazing angles).  The production
set is kept only for M4's side-by-side comparison.

### Deliverables

`scripts/gen_control.py`, `scripts/merge_results.py`, `slurm/control_array.sbatch`,
`slurm/submit_all.sh`, `tests/test_m3_control.py` (4 cases), and the committed
summaries `results/M3_control_summary.csv` (per θ),
`results/M3_control_bands.csv` (per θ,h medians/min/max over φ — what M4 compares
against), `results/M3_azimuth_flatness.csv`, `results/M3_checks.txt`.  The
10⁵-row products themselves live on scratch
(`/scratch/general/vast/u1520754/tbr/control/<model>/`, 100 `.npz` per model,
~2 MB each) and are regenerated by `slurm/submit_all.sh` in minutes.

### Next (M4)

Build the table against the **primary** control set and show the **production**
one beside it; the θ > 90° perigee handling is already exercised by 9000 control
rows with `r_t` down to 454 m a.s.l.; the τ column needs `atol_tau` tighter than
1e-3 if the 0.99–1.01 target is to be judged at grazing angles (the 6.2e-3
relative spread at low θ is the warning).


---

## M3b — geometry is not timing

**Status: the M2b claim is corrected.**  The "182–207 ns" was geometry.  At fixed
endpoints the production-vs-primary difference is **13–38 ps**, and the same
measurement corrects a second number (the direction offset) as well.

### What was wrong

M2b compared the two models at the **same zenith angle** and read the difference
of the optical paths as a timing error.  But two rays launched from O at the same
θ cross a given height at *different points* — 54–62 m apart here — and 60 m / c
is ~200 ns.  Fermat's principle makes the travel time stationary under path
changes that keep the endpoints fixed, and the gradient of the travel time with
respect to the emission point is the slowness vector, ∇_E T = n(E) û / c, so

```
T_B(E_A) = T_B(E_B) − (n_B/c)(û_B·Δx) + O(|Δx|²),        Δx = E_A − E_B
```

i.e. only the component of the separation **along** the ray survives.  Measured:
that projection is **99.97 %** of the raw Δt.

### The numbers (primary is the trajectory)

| θ | h [m] | \|Δρ\| [m] | Δt raw [ns] | Δt Fermat [ps] | Δt ∫Δn ds [ps] | difference [ps] |
|---|---|---|---|---|---|---|
| 90.5° | 3 500 | 58.94 | −196.63 | **−12.61** | −12.60 | 0.011 |
| 90.5° | 20 000 | 54.26 | −180.58 | **−33.95** | −33.90 | 0.052 |
| 90.5° | 50 000 | 54.78 | −181.45 | **−33.62** | −33.53 | 0.091 |
| 90.5° | 119 900 | 55.51 | −181.89 | **−33.70** | −33.56 | 0.146 |
| 91° | 3 500 | 61.90 | −206.49 | **−18.18** | −18.16 | 0.019 |
| 91° | 50 000 | 59.73 | −197.84 | **−37.06** | −36.95 | 0.109 |
| 91° | 119 900 | 60.52 | −198.28 | **−37.15** | −36.98 | 0.175 |

Over all 20 (θ, h) pairs: raw **−206.5 … −180.2 ns**, fixed-endpoint
**−37.5 … −12.6 ps** — 5000× smaller, and consistent with M1's own 10–30 ps
prediction.  **The two independent methods agree to 0.175 ps worst case**, which
is the internal proof that neither is a first-order artefact: the Fermat
projection is exact to first order in Δx, and `∫(n_B − n_A) ds / c` along the
primary ray (obtained by giving the tracer a synthetic `α(h) = Δn/c`, so its τ
state *is* the integral) is exact to first order in Δn.  τ is decomposed the same
way (∇_E τ = α û): the raw Δτ is geometry-dominated, the fixed-endpoint Δτ is
≤ 2.6e-4 absolute.

**Decomposition at fixed endpoints**: `spline3_stepped` (corrected spline, slope
still stepped) gives **−0.005 ps** and 0.069–0.081 m of geometry, against
production's −37.5…−12.6 ps and 54.1–61.9 m — so the `h²/6` defect is ~99.9 % of
*both*, and the kink's share is ~0.25 ns of raw path / 0.08 m of geometry.

### The direction offset — a second correction

The M2b text also called the geometry "0.43–0.54 mrad of arrival-direction
offset".  That was the angle between the two rays' directions **at their
different crossing points** — a trajectory-rotation artefact, not a direction
error for a fixed source.  Measured properly, from the optical invariant
`p = n r sinψ` of the ray that actually connects the same E and O
(`dp = −0.321 … −0.792 m`):

| quantity | value | meaning |
|---|---|---|
| **arrival** direction offset | **4.85 – 7.56 µrad** | the M5-relevant number: the same source arrives 5–8 µrad away |
| launch rotation at E | 0.34 – 3.17 µrad | solved by Newton on the transverse miss (residual ≤ 0.46 m, i.e. ~0.01 µrad of rotation) |

The two differ by the model's index difference at E (a "medium" term, −2.1 µrad
here) and are consistent to the digits — both follow from the same `dp`.  Note
that **5–8 µrad is 5–8× above the 1 µrad direction gate**, so the `h²/6` defect
matters for M5 even though it is only 13–38 ps of timing.

### The trap, measured (do not repeat it)

You cannot get the fixed-endpoint time by forward-tracing from E_A with the
primary's direction and reading `L_opt`: near the perigee the observer-sphere
crossing is near-tangential and the path length absorbs the transverse miss
*exactly* — a 24.7 m miss gave −82.4 ns, a 60.7 m miss −202.6 ns (both equal
−miss/c to 1e-3 m).  That is the same artefact in another costume, and it is why
Fermat projection or `∫Δn ds` must be used.  It is asserted in
`tests/test_m3b.py::test_forward_trace_from_E_cannot_be_used_for_the_time`.

### Deliverables

`scripts/m3b_fixed_endpoints.py`, `tests/test_m3b.py` (5 cases),
`results/M3b_fixed_endpoint.csv`, `results/M3b_summary.txt`; the M2b text in this
file and the M2b/M4 rows in `Plan.md` are corrected in the same commit.

### Next (M4)

Unchanged in substance, but with the gate now stated at fixed endpoints (§4 of
`Plan.md`): build the table on the **primary** model with the `√(r−r_t)`
substitution, compare at the same (θ,φ,h) — `|Δρ| ≤ 1 cm`, `|Δt| < 0.1 ns` (raw
and with the `n·Δρ_∥/c` term removed), `τ` ratio 0.99–1.01 — report per θ with
85°–92° separate, memory and build time, then repeat on the production set and
report (not mask) any failing cell in 91.4°–91.62°.


---

## M4a — the tighter grazing control (done) and the backward table (partial)

**Status: the Step-0 wording and the Step-1 control are DONE and verified.  The
table is built and its quadrature and validity rule are verified, but its
interpolation across p near native θ = 90° does not yet reach the gate — with the
numbers below and the failures listed, not masked.**

### Step 0 — the gate wording (Plan.md §4)

> **Pass/fail uses the raw |Δt| < 0.1 ns.  The value with n·Δρ∥/c removed is a
> diagnostic only and cannot be used to pass a cell.**

Also mirrored in the `time (table)` row and in every M4 CSV header.

### Step 1 — tighter primary control for θ ∈ [85°, 92°]

`scripts/gen_control.py` gained `--tag/--atol-tau/--tol-radius/--theta-range` and
`scripts/merge_results.py` gained `--tag/--prefix` (subset completeness), so the
band was regenerated with **`atol_tau = 1e-6`, `tol_radius = 1e-5`** into
`$OUT_ROOT/control_TIGHT/primary/` — **the M3 files are untouched**.

* 41 tasks (θ = 85.0° … 92.0°), 3.4–9.5 s each, 214 s total;
* **41 000 rows exactly**, unique 41 000, **missing 0**;
  `38 000 valid + 3 000 ground-blocked + 0 failed = 41 000` ✓
* azimuth spread (worst over the band): ρ **1.85e-6 m**, L **9.7e-6 m**,
  t **0.032 ps**, **τ 2.7e-5 absolute**, p 2.8e-9 m — 50× tighter than M3;
* at the largest optical depth in the set (θ = 91.475°, τ = 26.7) the τ spread is
  **8.1e-10 absolute, 3.0e-11 relative** — so the 0.99–1.01 τ-ratio target is
  judgeable up to τ ≈ 27 by a margin of 10⁸ ✓ (the brief's requirement);
* the largest *relative* τ spread anywhere is 8.0e-6 (θ = 86.05°, h = 15 km,
  where τ is smallest) — still ≪ 1 %.

`results/M4_tight_*.csv`, `results/M4_tight_checks.txt`.

### Step 2/3 — the table, and what it currently achieves

`tbr/backward_table.py` + `scripts/m4_table.py`.  Verified:

| property | measured |
|---|---|
| quadrature at its own nodes | reproduces a direct composite Gauss to ~1e-9 relative (Φ, L, L_opt, τ) |
| vertical ray (θ = 0) | Φ = 0 exactly, L within 3.3e-5 m of the tracer, \|Δt\| = 8.9e-3 ns, τ 1.4 % |
| validity rule | **0 refusals and 0 false accepts** over all 410 cells of the band (the analytic rule `θ < 90 or q(r_ground) < p` *is* the tracer's) |
| horizon | the rule puts it at **91.602°**, matching the tracer (91.74° is the geometric value) |
| perigee regularisation | `B(0) = 2 p q′(r_t)` exactly; series and direct form agree to the O(v⁴) truncation |

**Node convergence** (401 p-nodes × 10 heights at the ten production heights; the
residuals are the worst over the 41 θ of the tight band, at φ = 0):

| nodes | \|Δρ\| max | \|Δt\| raw max | \|τ ratio − 1\| max | θ passing all three | memory | build |
|---|---|---|---|---|---|---|
| 510 | 1.51e4 m | 4.94e4 ns | 5.2e-2 | 6 / 41 | 33 kB | 5.7 s |
| 1010 | 8.58e3 m | 2.81e4 ns | 3.5e-2 | 10 / 41 | 65 kB | 11.3 s |
| 2010 | 4.62e3 m | 1.51e4 ns | 2.1e-2 | 8 / 41 | 130 kB | 22.8 s |
| 4010 | 2.27e3 m | 7.44e3 ns | 1.1e-2 | 9 / 41 | 260 kB | 45.2 s |

**Withdrawn diagnosis:** the following historical paragraph incorrectly asserts a pole. There is no 1/cos θ pole; see the M4b update below.

**Historical claim (withdrawn):**  A ray leaving the observer at
θ → 90° needs a path ≈ h/cos θ to gain height, so Φ(θ) and L(θ) carry a 1/cos θ
structure — a boundary layer of width √(h/R) ≈ 7° at h = 119.9 km.  The measured
convergence is **~Δp^−0.9**, not Δp^−4: the residual is dominated by the few cells
inside that layer (θ ≈ 89.9–91.3°), and 1 cm there would need ~10¹⁰ nodes.
Everywhere else the table behaves as a cubic should.

**The hardest band, 91.4°–91.62°, one cell at a time**
(`results/M4_band_primary.csv`, 4000 nodes) — the θ = 91.475° column, worst over φ:

| h [m] | \|Δρ\| [m] | \|Δt\| raw [ns] | \|Δt\| diagnostic [ns] | τ ratio | dθ [µrad] | verdict |
|---|---|---|---|---|---|---|
| 3 500 | 0.0535 | 0.178 | 1.1e-6 | 1.0000 | 4.09 | ρ ×5.4, t ×1.8, τ ✓ |
| 5 000 | 0.0534 | 0.178 | 1.1e-6 | 1.0000 | 3.82 | ρ ×5.3, t ×1.8, τ ✓ |
| 7 000 … 119 900 | 0.0534 | 0.178 | ≤ 1.1e-6 | 1.0000 | ≤ 4.09 | same |

so the *hardest* cells in the whole set miss by only 5.4× / 1.8×, and the
**diagnostic** |Δt| is 1e-6 ns — the raw Δt is *entirely* the `n·Δρ∥/c` crosstalk
of the 5.3 cm position error (5.3 cm / c = 0.18 ns ✓).  That is precisely why the
reviewer insisted the raw value is the pass/fail quantity: the diagnostic would
have "passed" a cell the gate says fails.

### What is NOT done (and what M4b should be)

1. **The near-horizon interpolation** — the proposed fix and node budget in the
   original M4a diagnosis are withdrawn. Test endpoint-inclusive Chebyshev nodes
   and measure convergence before drawing a conclusion.
2. **The production-model repeat** (Step 5) and its **fixed-endpoint** comparison.
3. **The direction-residual gate table** — the direction is computed and stored
   (4–1500 µrad depending on the cell) but the M5-shaped table is not written yet.

Nothing in `Plan.md` §4 was relaxed: the gate stands, the table fails it above
~89°, and that is reported here rather than hidden.


## M4b — initial extrapolation check (partial)

The existing table silently extrapolated near the primary-model ground-reach
limit. With 101 nominal nodes, h = 3500 m and θ = θ_horizon − 0.00001°,
the query coordinate was 113.418774354 while the last usable node was
110.768004219. `test_no_extrapolation` exposed this on the original table.
The lookup now reports `outside-table` and refuses queries outside its node
range. This is a known valid-ray refusal and does not meet the M4 gate.

The earlier 1/cos θ pole explanation is withdrawn. The downward branch and full gates remain unverified. The three synthetic
handoff files were subsequently supplied and reviewed.


### Primary-model upward Chebyshev trial

The uploaded synthetic report tests **uniform** w for its upward trial; its
endpoint-inclusive Chebyshev result is for the downward branch. Here the primary
model was tested with a single endpoint-inclusive Chebyshev grid in
`w = sqrt(cos(theta) - cos(theta_limit))`. The limit is computed from the
primary model invariant at sea level. The node count is the total across ten
heights (50, 100, 200, 400 angular nodes respectively), not nodes per height.

| total entries | worst position (m) | raw time (ns) | position order |
|---:|---:|---:|---:|
| 500 | 1311.07 | 4374.28 | — |
| 1000 | 71.3278 | 237.974 | 4.20 |
| 2000 | 7.37178 | 24.5950 | 3.27 |
| 4000 | 0.158442 | 0.528586 | 5.54 |
| 8000 | 0.02208 | 0.07366 | 2.84 |

The 38 valid grazing control angles at each of ten heights were retraced more
tightly; the worst position mismatch per height ranges from 3.1e-6 to 1.03e-5 m
(`results/M4b_noise_floor.csv`). Thus the measured worst errors above are well
above the tracer floor. This only covers the existing 85°–92° control grid,
not the full 0°–92° gate. At 4000 entries, 17 of 41 angle rows meet the three
absolute gates, and there are zero refusals and false accepts in those 410 cells.
The worst cell is 89.2°, 3500 m. The direction column is now in µrad (the old
script erroneously converted to degrees before multiplying by 1e6). See the
M4b CSV files. The downward branch, height interpolation and production repeat
have not been validated.

At 8000 entries the measured 4000→8000 position order falls to **2.84**,
above the tracer noise floor but below the required 3. The 8000-entry table
still fails position (2.21 cm worst); raw time is 0.0737 ns worst. In accordance
with the stop rule, the downward implementation, production repeat and M2c were
not started. This is a partial result, not a passing milestone. The supplied
4000-entry convergence CSV's τ field records only the upper-side error; consult
the cell CSVs for both sides of the τ ratio.


## M4b-2 — split upward grid (partial; stopped)

The C++ dump was regenerated with `bash scripts/dump_cpp_table.sh` (12,000
nodes and 32 probes). All four M1 identity tests pass, and the full suite is
**96 passed** with the dump present. The former four skips are resolved.

The upward table now uses separate endpoint-inclusive Chebyshev pieces: direct
in cos θ over 0°–90°, grazing in sqrt(cos θ − cos θ_limit) over 90°–the
primary-model ground reach limit. The 90° node is computed directly and shared;
no interpolation stencil crosses the join. Bounds and branch selection are
tested. The ground-contact endpoint is stored but queries at and beyond ground
contact are refused by the existing strict validity rule.

| nodes per piece per height | total entries | build (s) | memory (MB) | max position (m) | max raw time (ns) | position order | worst cell |
|---:|---:|---:|---:|---:|---:|---:|---|
| 250 | 5000 | 65.29 | 0.168 | 0.399039 | 1.33128 | — | 88.850°, 3500 m |
| 500 | 10000 | 140.05 | 0.336 | 0.0286687 | 0.0956444 | 3.799 | 89.025°, 3500 m |

The position error is well above the previously measured grazing tracer floor
of 3–10 µm. The 500-node worst cell remains in the 89.0°–90.8° near-90 region
identified by the review, so the stop rule was initially applied. This was a
misreading; the 1000- and 2000-node runs were subsequently completed as
reported below.
The two tested grids had zero refusals and zero false accepts over the control
cells. `M4b2_worst_by_height.csv` records all heights; the 85°–92° and
91.4°–91.62° cells are listed separately in the `M4b2_*` CSV files. At 500
nodes per piece, the ten 91.475° cells have worst position 2.94e-5 m and
raw time 9.69e-5 ns.

At 85.175°/119900 m, the split gives 0.00655 m at 250 and 0.000552 m at
500 nodes per piece; the previous unsplit 8000-total-entry result was
0.000239 m. Both tested split values pass the absolute position gate, but the
split has not demonstrated an improvement over that earlier cell.

**Control limitation:** the broad-angle M3 control uses loose τ tolerances.
Its apparent τ ratios span 0.97417–1.01249, but tighter retraces of the two
extreme cells give quadrature/tight ratios 0.9999981 (0°, 7000 m) and
1.0000009 (58.643°, 5000 m), respectively. The loose control therefore cannot
judge the full τ gate; regenerate a tighter broad-angle control before claiming
a pass. At 10.092°/119900 m, direct quadrature and a tighter trace agree to
0.1 µm, while the 250-node table is 0.0911 m away and the 500-node table
is 0.00564 m away.

The downward branch, height interpolation, production repeat and M2c were not
started. No `TBR-M4` passing tag was created.


## M4b-2 continuation — revised join rule and downward trial (partial)

The earlier stop was based on an overly broad reading of the near-90 rule.
The reviewer clarified that the relevant condition is a worst cell within
three actual node intervals of the join; 89.025° at 500 nodes is about 41.6
intervals away. The 250→500 order 3.80 therefore supports continuing.

The 59 broad angles below 85° used by `cells_for` were retraced at φ=0 with
`atol_tau=1e-6`, `tol_radius_m=1e-5`. Independent angle files are cached under
`/tmp/tbr_m4b2_tight_broad/primary` and skipped on rerun. The existing tight
85°–92° controls are reused. As in the existing M4 comparison, the cell
comparison uses φ=0; it is not a full-azimuth retrace. A second tighter
retracing gives per-height broad position differences of 4.0–13.0 µm and
grazing differences of 3.1–10.3 µm (`M4b2_cont_noise_floor.csv`).

At 1000 nodes per piece per height (20000 entries), the worst position error
is 0.00205851 m at 89.2°/3500 m, raw time 0.00686754 ns, and τ ratios
0.998842–1.001174. There are no refusals or false accepts on the control grid.
The 500→1000 position order is 3.7998 and the worst cell lies 75.3 node
intervals from 90°. Build 265.6 s, memory 0.672 MB. The 2000-node trial is
complete: the 1000→2000 position order is 4.056, and 1000 is the smallest
tested size meeting the sampled upward absolute gates. The 2000-node table
has maximum position error 0.000123740 m, raw time 0.000412820 ns,
τ ratios 0.998842–1.001174, zero refusals and false accepts, worst angle
89.025°/3500 m at 166.5 node intervals from 90°, build 529.5 s and memory
1.344 MB. This is a φ=0 control-grid result, not a full M4 pass.


### Downward branch: sea-level gate failure

The downward branch is now available at explicit stored source heights, using
height-specific primary-model critical angles and endpoint-inclusive ξ
Chebyshev nodes. `BackwardTable` dispatches sources below the observer to this
branch when configured, and refuses sources below sea level. Height
interpolation remains unsupported. The dense control compares 400 θ values
from 90° to 95° at eight heights 0–2900 m, φ=0, against primary-model
`ExactTracer` with `atol_tau=1e-6` and `tol_radius_m=1e-5`; tighter retraces
were used to measure a per-height position floor.

At 500 nodes per height (4000 entries), 0 false accepts and 0 valid-control
refusals were found. The τ ratio range was 0.999936–1.000034. However the
sea-level cell at 91.604010° has **0.378926 m** position error and **1.26432
ns** raw time error, so both absolute gates fail. At the other seven heights
the worst position error is at most 3.49e-5 m and the worst raw time is at
most 0.000117 ns. See `M4b2_down_cells_500.csv` and
`M4b2_down_height_500.csv`; no convergence order is claimed from one count.
The sea-level control's maximum difference from the tighter retrace is
7.3e-6 m.

At that angle, evaluating the downward quadrature directly at the query
(rather than interpolating table nodes) gives 0.378920 m position error with
8-point Gauss, 9.4e-6 m with 16 points, and about 1.36e-5 m with 32–128 points,
against a tighter trace. Thus the 8-point quadrature is a measured limiting
factor for this cell; the formal turning point is 8.13 m below sea level.
`M4b2_down_quadrature.csv` contains the reproducible comparison. No assumption
is made that increasing quadrature order alone passes the full gate.

The instruction to stop on a failure applies. Downward convergence, height
interpolation, the production repeat and M2c are not completed; no `TBR-M4`
passing tag was created. The full test suite reports **101 passed** with
the regenerated C++ dump present.


## M4b-2b — downward quadrature and convergence (partial)

The downward controls use independent path-length adaptive RK4 step doubling
and bisection, not the table's Gauss rule (`ExactTracer._try_step` and
`trace`). For this trial the φ=0 controls were tightened to `rtol=1e-13`,
`atol_pos=1e-6`, `atol_dir=1e-15`, `atol_tau=1e-8`, crossing tolerance
`1e-7` m, and compared with another retrace at `rtol=1e-14`, `atol_tau=1e-9`,
crossing tolerance `1e-8` m.

The ten worst old cells were mapped to their nearest stored nodes and those
node values were evaluated with 8, 16, 32 and 64-point Gauss rules. Against
64 points, the maximum position / time differences across those nodes were:

| points | position difference | time difference |
|---:|---:|---:|
| 8 | 0.390146 m | 1301.75 ps |
| 16 | 4.25e-6 m | 0.0142 ps |
| 32 | 7.96e-8 m | 0.000266 ps |

Sixteen points is the cheapest tested rule meeting both 10 µm and 1 ps
stability limits. Full per-node values appear in `M4b2b_node_convergence.csv`.
The downward default was changed to 16; the upward quadrature remains at 8.
A test constructs tables with 8 and 16 downward points and verifies the
stored upward direct and grazing arrays are bit-identical.

| downward nodes per height | max position | max raw time | τ ratio range | refusals / false accepts | build |
|---:|---:|---:|---:|---:|---:|
| 500 | 3.2605e-5 m | 0.0001088 ns | 0.99999942–1.00000034 | 0 / 0 | 5.10 s |
| 1000 | 1.6433e-5 m | 0.00005483 ns | 0.99999942–1.00000034 | 0 / 0 | 10.26 s |
| 2000 | 1.7388e-5 m | 0.00005801 ns | 0.99999942–1.00000034 | 0 / 0 | 23.91 s |

All three sampled absolute gates pass. At 2500 and 2900 m, 500→1000 orders
are 3.816 and 3.841; 1000→2000 orders are **0.496 and 0.391**, with the
2000-node errors 0.955 µm and 1.735 µm against measured tracer floors of
0.033 µm and 0.040 µm, respectively. For other heights, one or both errors
are within three times the control floor, so order is not reported. The
global worst cells at 500, 1000 and 2000 nodes lie about 154, 73 and 146
node intervals from their respective ξ=0 endpoints; the 2000-node worst is
at 1500 m, 91.127820°. CSVs contain each height and each 91.4°–91.62° cell.

The sub-third-order results trigger the requested stop rule. The upward φ
spot check, interpolation between heights, production comparison and M2c
remain pending; no `TBR-M4` tag was made. The full test suite reports
**102 passed**, including the upward invariance test.


## M4b-2c — downward error-floor investigation (partial)

The five worst control cells at each height for 1000 and 2000 nodes, including
ξ and fractional node intervals from ξ=0, are in `M4b2c_worst_cells.csv`.
At 2500/2900 m the 2000-node worst errors are 0.955/1.735 µm, at about
353/199 node intervals from the endpoint.

At all 16000 nodes of 2000-node-per-height tables, node values were compared
for 16, 32 and 64-point Gauss rules (`M4b2c_all_node_stability.csv`). The
maximum position-equivalent 16–64 / 32–64 differences at 2500 m are
2.38 / 2.36 µm, and at 2900 m 1.50 / 1.25 µm: comparable to the observed
lookup floor. This locates numerical instability in the stored node-value
evaluation at a relevant scale, but does not establish its unique cause.

At sea level, the all-node check reveals a much larger issue that the previous
ten-node sample missed: 16–64 differs by up to **187.90 m**, and 32–64 by
up to **74.23 m**, at different nodes near ξ=0 (indices 45 and 79 of 2000).
These are pairwise differences, not claims that 64 points is exact. The
previous 16-point stability claim applied only to the ten sampled nodes; it
does not hold across the table. The 400-angle absolute gate did not resolve
these closely spaced endpoint nodes, so that gate is not evidence of full
node accuracy there.

The critical angle was also recomputed using an 80-digit evaluation of the
analytic invariant root, using the primary model's floating-point q values
as inputs. Existing vs tightened θ_c differences are at most **3.25e-15
rad**, below 1e-14 rad. All old and new angles and differences are in
`M4b2c_critical_angles.csv`; the tightened values were used in independent
1000- and 2000-node rebuilds.

| build rule | 1000→2000 order, 2500 m | 1000→2000 order, 2900 m |
|---|---:|---:|
| 16-point, original θ_c | 0.496 | 0.391 |
| 32-point, original θ_c | 0.437 | 0.621 |
| 64-point, original θ_c | 0.452 | 0.474 |
| 16-point, tightened θ_c | 0.455 | 0.372 |

These errors are above three times their per-height tracer floors; other
height orders near the floors are marked not measurable in
`M4b2c_order_comparison.csv`. Neither tested change restores order ≥3. The
full 500/1000/2000 gate was therefore not rerun, and the requested stop rule
applies. Upward azimuth spot checks, height interpolation, the production
comparison and M2c remain pending; no `TBR-M4` tag was created. The full
test suite reports **103 passed**.


## M4b-2d — sea-level diagnosis and adaptive nodes (partial)

The original worst sea-level node (2000-node grid, index 45) has ξ =
0.0003041268, θ = 91.601403517°, a formal turning point 0.016481 m below
sea level, and a physical ground endpoint at v = 0.1283774. The physical
segment ends at the observer at v = 54.25879. The nearest spline and
extinction boundaries are at 1000 and 2000 m: v = 31.62304 and 44.72154.
`M4b2d_sea_integrand.csv` contains the integrand throughout the interval;
rows below ground are explicitly marked and are diagnostic only.

Below ground the primary model clamps refractivity, so the formal `q²-p²`
is locally linear in `r-r_t`; at ground the derivative changes. For this
node q′ is 1.000282 below ground and about 0.827690 immediately above it.
The old `B` series uses the below-ground derivative even above ground for
`v²<1`; at v=1 (h=0.983519 m) it switches to the direct formula. The
resulting artificial jump in dL/dv is about 3569.59 → 3917.41. This feature
is distinct from the physical derivative change at the ground endpoint.

The reviewer clarified that rays which reach the source before ground contact
remain valid even when their formal perigee lies below sea level. Actual
sources below sea level are refused; no physical segment is integrated below
the ground. The downward builder now uses stable spline differences and
scalar adaptive Gauss–Kronrod panels split at every primary refractivity
spline knot, extinction boundary, and physical endpoint. The ξ layout and
upward builder are unchanged. `M4b2d_upward_invariance.csv` confirms the
upward class AST and representative primary-model stored arrays are
bit-identical to `TBR-M4b-2c` (16 nodes per piece, three heights).

Every downward node at 500, 1000 and 2000 nodes per height was built twice
with relative tolerances 1e-12 and 1e-13. The maxima are:

| nodes / height | nodes checked | max position difference | max time difference | max τ difference | failures |
|---:|---:|---:|---:|---:|---:|
| 500 | 4000 | 6.63e-11 m | 9.71e-8 ps | 3.55e-15 | 0 |
| 1000 | 8000 | 8.84e-11 m | 1.94e-7 ps | 3.55e-15 | 0 |
| 2000 | 16000 | **0.0237903 m** | **79.3784 ps** | **1.56299e-6** | **1** |

All three maxima at 2000 occur at sea level, node index 1, ξ =
1.50248638e-7, θ = 91.601398215505°. The two runs give Φ =
0.03328397390533368 / 0.03328397017117543, Lopt =
212166.71252449608 / 212166.68872745775 m, and τ =
12.020813675454123 / 12.020812112463306. Its formal perigee is about
3.73e-9 m below ground and v_ground is 6.10e-5. Individual node comparisons
are tracked in `M4b2d_node_agreement_*.csv`.

The requested tolerance-pair F_h values are in `M4b2d_node_floors.csv`; the
2000-node sea-level value is 0.0237903 m, while the other 2000-node heights
are recorded as zero because the two tolerance runs produced identical
floating-point results. Such zeros do **not** establish zero physical or
tracer error. The sea-level node violates all three acceptance limits, so
the floors are not accepted and the per-cell convergence and accuracy gate
were not run. No order or new worst lookup error is claimed. The adaptive
downward implementation is currently limited to the primary spline model;
production-model support remains pending.

The requested failure stop applies. The upward azimuth spot check, height
interpolation, production comparison and M2c remain pending; no `TBR-M4`
tag was created. The full test suite reports **106 passed**.


## M4b-2e — analytic sea-level gap and first panel (partial)

The formal sea-level ground-to-turning gap is evaluated without subtracting
Earth-scale radii. With z=ξ², c=cos θ_c, q_g=q(ground) and q_o=q(observer),
`q_g²-p² = q_o² z (z-2c)`, hence the gap is
`q_o² z(z-2c) / ((q_g+p) n_ground)`. The downward builder keeps the same
ξ nodes and v=√(r-r_t) coordinate. Its first ground-endpoint panel ends at
`max(16 v0, 1)` in v when that lies before the next physical panel boundary;
it uses an absolute tolerance scaled to that panel along with the requested
relative tolerance. Other panels retain the knot splitting from M4b-2d.

A 50-digit mpmath calculation independently evaluated L, Φ, t and τ for
2000-grid indices 0–5 and ξ=1e-8, 2e-8, 1e-7, 5e-7, 1e-6
(`M4b2e_reference.csv`). The largest relative analytic-gap error at nonzero
ξ is 2.01e-13; subtracting radii had a worst relative error of 1.0. Across
the eleven references, the 1e-12 run differs by at most 3.66e-10 m in
position, 1.24e-6 ps in time and 2.30e-14 in τ; the 1e-13 run's maxima
are 3.39e-11 m, 1.23e-7 ps and 3.17e-15. The measured L differences are
also recorded. The reference points and both tolerance runs pass the
requested acceptance limits.

| nodes/height | checked | max tolerance-pair position | max time | max τ | failed |
|---:|---:|---:|---:|---:|---:|
| 500 | 4000 | 8.84e-11 m | 9.71e-8 ps | 3.55e-15 | 0 |
| 1000 | 8000 | 3.54e-10 m | 9.71e-7 ps | 2.49e-14 | 0 |
| 2000 | 16000 | 3.54e-10 m | 1.26e-6 ps | 2.31e-14 | 0 |

At 2000, all three maxima occur at sea level, index 2, ξ=6.0099418e-7,
θ=91.601398215525°. `M4b2e_node_agreement_*.csv` records every node.
Across all sizes, the prescribed position floor is 3.54e-10 m at sea level
and zero at the other heights. Identical tolerance-run results do not prove
zero integration or control error; independently retraced control differences
remain recorded beside these floors. Upward code and representative arrays
were checked bit-identical to `TBR-M4b-2c` using
`scripts/m4b2d_upward_invariance.py`.

The φ=0 downward control grid has 2497 valid cells. At 500 and 1000 nodes,
all sampled absolute gates pass with respectively 32.60 and 15.62 µm worst
position, 0.0001088 and 0.00005210 ns worst raw time, τ ratios within
0.99999942–1.00000034, and zero wrong refusals or false accepts. The 1500 m
worst cell is θ=91.12781955°, ξ=0.00340438, at 36.44 / 72.97 node intervals
from the edge for 500 / 1000; its errors are 15.64 / 15.62 µm. Each band
cell and five worst cells per height are in `M4b2e_band_*` and
`M4b2e_worst_*`.

Applying the requested per-cell 5×F_h rule to 500→1000 gives **1410 passes,
1086 below-third-order cells, and 1 at floor**. Of the 1086, 1013 have at
least one comparison error within five times the independently measured
tracer difference; 73 do not. In particular, at 2500 m and 91.528822° the
errors are 0.210→0.823 µm, with F_h=0 and independent tracer difference
0.033 µm. These figures follow the requested definition; the zero F_h
values cannot establish that these are noise-free asymptotic orders. The
stop rule applies, so the 2000-node lookup gate and later M4 stages were
not run. No `TBR-M4` tag was created. The full suite reports **108 passed**.


## M4b-2f — revised reference floors (partial)

The original 500-node global worst cell was h=2900 m, θ=90.42606516°,
ξ=0.06313817, 154.41 node intervals from the endpoint, error 32.5966 µm.
The original 1000-node global worst was h=1500 m, θ=91.12781955°,
ξ=0.00340438, 72.97 intervals, error 15.6156 µm. They are different cells,
so the review's conditional same-cell/node-stencil diagnosis did not apply.

The 73 previously flagged cells (48 at 2500 m, 25 at 2900 m) were retraced
at `atol_tau=1e-9`, `rtol=1e-14` and then compared to a retrace at
`atol_tau=1e-10`, `rtol=5e-15`; their maximum old-to-tight position change
was 3.45e-8 m. The entire 400-angle downward control grid was then
regenerated with those same two settings, and reachability was unchanged.
The primary model was independently integrated with mpmath at 55 and 70
digits at one 500-node worst-cell angle per height. The floor at each height
is the maximum of all-node tolerance-pair difference, the max tight-to-tighter
tracer difference on the grid, and the sampled tracer-to-mpmath and
55-to-70-digit differences. `M4b2f_floors.csv` records all components;
mpmath was sampled at one angle per height, so it is not a demonstrated
upper bound on reference error over every angle.

| h (m) | F_h (m) | dominant estimate |
|---:|---:|---|
| 0 | 1.012e-5 | tracer vs sampled mpmath |
| 250 | 4.396e-6 | tracer retrace |
| 500 | 4.839e-6 | tracer retrace |
| 1000 | 3.405e-6 | tracer retrace |
| 1500 | 9.541e-6 | tracer vs sampled mpmath |
| 2000 | 2.050e-6 | tracer retrace |
| 2500 | 1.094e-7 | tracer vs sampled mpmath |
| 2900 | 1.508e-7 | tracer vs sampled mpmath |

On the tightened φ=0 control grid, the 500-node worst is 32.5621 µm at
2900 m / 90.42606516° / ξ=0.06313817 / 154.41 intervals; the 1000-node
worst is 9.42809 µm at 0 m / 91.60401003° / ξ=0.00675032 / 106.42
intervals. All sampled absolute gates pass: worst raw time 0.000108639 /
0.000031461 ns, τ ratios within 0.9999999382–1.0000000344, zero wrong
refusals and zero false accepts. `M4b2f_band_*` and `M4b2f_worst_*` list
the requested band cells and five worst cells at every height.

The 500→1000 per-cell classification is **52 pass, 39 below order 3, and
2406 at floor**. All 39 failures are at 2500/2900 m. Reclassifying the
previously flagged 73 gives **39 fail and 34 at floor**
(`M4b2f_reclass73.csv`). At 500 nodes no cells at 0–1500 m exceed 5F_h;
those heights have no measurable order and are not counted as passes. The
user-requested stop rule applies to the 39 remaining failures, so the
1000→2000 gate, azimuth spot check, height interpolation, production
comparison and M2c were not run. No `TBR-M4` tag was created. The full
test suite reports **109 passed**.


## M4b-2g — diagnosis of the 39 cells (partial)

No table fix, grid change or variable change was applied. The complete list
of the 39 prior 500→1000 failures, including ξ, both interval distances,
edge-node spacings, errors, floor components, error/floor, order and band
flag, is `M4b2g_failures.csv`. There are 27 cells at 2500 m and 12 at
2900 m. At 2500 m they span θ=90.66416°–91.95489°, ξ=0.02543–0.15221
and 196–532 intervals from ξ=0 on the 1000-node grid; ten lie in
91.4°–91.62°. At 2900 m they span θ=90.21303°–90.90226°,
ξ=0.01638–0.11089 and 153–425 intervals; none is in that band. They are
spread across these ranges rather than concentrated at the critical edge.
All 39 are within 10× their revised per-height F_h at both 500 and 1000
nodes, whether measured against the earlier control or the new mpmath
reference; none is above 10×.

All 39 angles were checked against independent 60-digit mpmath references
(`M4b2g_mpmath_failures.csv`), exceeding the requested five per height.
The maximum tracer-to-mpmath position difference raises F_h to
**0.9152 µm** at 2500 m and **1.7482 µm** at 2900 m. These are maxima of
the sampled differences, not proven bounds for unsampled angles. With
those floors, all 39 prior failures are at floor for both 500→1000 and
1000→2000; no order is assigned to them. Their raw errors and gate metrics
at all three counts remain in the CSV.

Four stored Lagrange-node values were compared to high precision for both
the earlier-control worst and the mpmath-worst cell at each height and both
node counts (`M4b2g_stencil_nodes.csv`). At the mpmath-worst 2500 m cell,
θ=90.98997494°, every checked node has position error below **0.043 µm**,
but the interpolation-only errors are **4.405 → 1.104 µm**, a raw order
of **1.997**. The interpolated stored-node contribution is below 0.010 µm.
This direct decomposition attributes that observed error to interpolation
or ξ-map evaluation rather than the tracer. It is still classified at
floor under the requested F_h rule, so 1.997 is not a gate-qualified order.
At the earlier-control worst 2500 m cell, one node differs by up to
0.139 µm; the other comparisons and the 2900 m stencils are recorded
individually. A possible next diagnostic is to compare more accurate ξ and
weight arithmetic with the same four-node layout, without changing ξ or
introducing grading; no such fix was applied here.

The cached 500, 1000 and 2000 tables were also evaluated on the full φ=0
control grid, substituting the mpmath values for the 39 checked rays. At
each count, all sampled absolute gates pass, with zero wrong refusals and
false accepts; maxima are in `M4b2g_gate_summary.csv`. Both order comparisons
have **0 pass, 0 fail, 2497 at floor**. Thus no above-floor sub-third-order
cell remains in this sample, but the order gate is not proven: at-floor
cells are not passes. The upward φ spot check, height interpolation, M5
direction table and production comparison remain pending. `TBR-M4` was
not created. The full test suite reports **110 passed**.


## M4b-2h — interpolation and tracer-floor diagnosis (partial)

Diagnosis only: no table, interpolation scheme, variable or gate was changed.
The 60-digit calculation evaluates the same four node indices, ξ map and
Lagrange formula with high-precision primary-model node values; a separate
column in `M4b2h_interpolation.csv` also recomputes the Chebyshev grid in
high precision. The latter agrees with the high-precision calculation on
the stored float64 grid to the reported digits. Position-equivalent
interpolation-only errors and raw orders are:

| height / case | θ | 500 error (µm) | 1000 error (µm) | 2000 error (µm) | 500→1000 | 1000→2000 |
|---|---:|---:|---:|---:|---:|---:|
| 2500 m worst | 90.98997494° | 4.405565 | 1.103714 | 0.064316 | 1.997 | 4.101 |
| 2500 m nearby | 91.03997494° | 11.000685 | 0.458406 | 0.000161 | 4.585 | 11.474 |
| 2900 m worst | 90.41353383° | 11.115993 | 2.032294 | 0.093227 | 2.451 | 4.446 |
| 2900 m nearby | 90.46353383° | 3.830081 | 1.646571 | 0.069856 | 1.218 | 4.559 |

The 11.474 value is a near-node coincidence, not evidence of an 11th-order
scheme: the 2000-node query is only 0.000371 of a cell from a node. These are
raw interpolation-only ratios, not floor-qualified gate passes. For the two
worst cells, float64 map/weight evaluation differs from the 60-digit result
by at most 1.83e-10 m (2500 m) and 7.19e-11 m (2900 m), much smaller than
the micrometre errors. Float64 arithmetic is ruled out as the cause of those
low 500→1000 orders.

At 2500 m the query lies 0.0439 of a cell from a node at 500 points and
0.4486 of a cell at 1000. The four-node Lagrange nodal-product scaling gives
order 2.003 over this doubling, matching the measured 1.997; the
error/product factor changes by only about 0.45%. At 2900 m the corresponding
product order is 2.470 versus measured 2.451. This identifies node-phase
alignment as the observed two-grid effect, not a physical discontinuity or
a generally second-order formula. `M4b2h_orders.csv` records the products and
fractional positions; near-node ratios should not be overinterpreted.

All four tested paths run from their source height to 2944 m inside the
2000–3000 m layer; none crosses a primary refractivity knot or extinction
boundary. All 48 checked stencil rays reach the source before perigee.
Details: `M4b2h_boundaries.csv` and `M4b2h_interpolation_nodes.csv`. The
new uneven-grid cubic test reproduces a cubic to 8.88e-16 in float64.
`DownwardTable.lookup` interpolates Φ, L, Lopt and τ with `lagrange4`; the
constructor requires at least four nodes, so its `n<4` linear fallback is
unreachable there. Geometry and direction are then calculated analytically;
there is no intermediate linear interpolation in ξ or height.

The tracer-floor-setting angles are 90.66416040° at 2500 m and
90.21303258° at 2900 m. The float64 tracer differs from the 60-digit radial
reference by 0.915 and 1.748 µm. Tightening rtol from 1e-14 to 5e-15 does
not change either result or its accepted step count (53 and 22); tighter
crossing bisection changes the errors by less than 0.001 µm. Altering maximum
step size makes the error fluctuate non-monotonically, rather than converge
systematically. No layer boundary is crossed.

An independent diagnostic replays exactly those accepted step lengths using
60-digit RK arithmetic, including the tracer's single-RK4 crossing landing.
With the original float64 launch vector, replay errors against the same
reference are **0.000681 µm** and **0.001289 µm**, versus 0.915 and
1.748 µm in the float64 tracer. Thus the large discrepancy arises in
float64 state evolution and/or floating-point crossing evaluation, amplified
by near-tangent geometry, not from RK truncation at those step sizes or
launch rounding alone. At the crossing, high-precision reconstruction gives
invariant shifts of −3.30e-9 and −2.37e-9 m; the corresponding reference
shifts account for about 0.674 and 1.244 µm. These are diagnostics, not a
unique attribution to one floating-point operation. Full tolerance,
crossing, invariant and step-size comparisons are in `M4b2h_tracer.csv`;
the fixed-step replay is in `M4b2h_replay.csv`.

A targeted follow-up would evaluate higher-precision or compensated
Earth-scale state/radius and event-landing arithmetic in the control tracer,
then compare it to the same high-precision references. For interpolation,
test a centered four-node stencil on the existing ξ grid against a dense
phase sweep before considering a change; the present data do not prove that
centering can make every fixed-angle order exceed three. These are proposals
only; no fix or gate change was applied. The upward φ check, height
interpolation, M5 direction table and production comparison remain pending.
No `TBR-M4` tag was created. The full test suite reports **111 passed**.

### M4b-2i: independent control and decision

An independent 50-digit Dormand–Prince control selects its own steps and
locates the height crossing in multiprecision. At the previous floor-setting
angles 90.6641604010025° (2500 m) and 90.21303258145363° (2900 m), its
position differences from direct high-precision radial quadrature are
7.55e-15 m and 2.32e-15 m; optical-path differences are 7.55e-15 m and
2.32e-15 m. The new control is restricted to the 2000–2944 m layer and
was applied only to the two heights needed for this decision.

All 41 previously used reference angles were retained (28 at 2500 m, 13 at
2900 m). The established floor remains the maximum of the table tolerance
pair, independent control tolerance pair, and mpmath reference term. The
revised terms, in metres, are:

| Height | Table tolerance pair | Independent tracer | mpmath reference | Floor-setting term |
|---:|---:|---:|---:|---|
| 2500 m | 0 | 1.528523e-14 | 4.596037e-10 | mpmath reference |
| 2900 m | 0 | 2.292636e-15 | 4.640545e-10 | mpmath reference |

The mpmath term includes the earlier reference precision comparison and the
difference between the float64 reference used in the official gate and cached
quadrature. This conversion now sets both floors; before conversion the maximum
RK-versus-quadrature differences are 1.625359e-16 and 2.399701e-17 m. Other heights retain
their prior floors; their reference rays were not retraced in this run.

The production lookup and original floor-aware order calculation give:

| Height / angle | 500 error | 1000 error | 2000 error | 500→1000 order | 1000→2000 order |
|---|---:|---:|---:|---:|---:|
| 2500 m / 90.98997493734336° | 4.402831 µm | 1.094409 µm | 0.0393411 µm | **2.00828 fail** | 4.79797 pass |
| 2900 m / 90.41353383458646° | 11.102044 µm | 2.018488 µm | 0.0401942 µm | **2.45948 fail** | 5.65014 pass |

Both comparisons are above 5× their respective floors. For these six
lookups the maximum raw time error is 0.00003705 ns, τ ratios are within
1.000000000001–1.000000001711, and all position, time, τ and reachability
checks pass. These are two valid control rays, not a full refusal census.

Separately, the saved four-node Lagrange product predicts 500→1000 error
ratios of 4.00955 and 5.54198; the actual lookup ratios are 4.02302 and
5.50018. At 1000→2000 the predicted ratios are 17.1783 and 21.8628 versus
actual ratios 27.8185 and 50.2184; at these much smaller errors other
numerical contributions are significant. The products explain the
observed first comparison without changing the official gate calculation.

The first counterexample is 2500 m, 90.98997493734336°, with errors
4.402831 and 1.094409 µm, floor 4.596037e-10 m and order 2.00828. Per
the stop rule no full control sweep or later M4 stages were run. Files
`M4b2i_validation.csv`, `M4b2i_reference_angles.csv`, `M4b2i_floors.csv`,
`M4b2i_decision_cells.csv` and `M4b2i_decision_orders.csv` contain the
measurements. No lookup, table, variable or threshold was changed.

### M4b-2j: centered-stencil experiment

The cached M4b-2i tables and controls were reused. Indices are zero-based;
the proposed centered rule uses i−1 through i+2 for a query between i and
i+1, shifted inward at an edge.

| Height | Nodes | Existing indices | Centered indices |
|---:|---:|---|---|
| 2500 m | 500 | 180–183 | 179–182 |
| 2500 m | 1000 | 360–363 | 359–362 |
| 2500 m | 2000 | 721–724 | 720–723 |
| 2900 m | 500 | 152–155 | 151–154 |
| 2900 m | 1000 | 304–307 | 303–306 |
| 2900 m | 2000 | 609–612 | 608–611 |

The experimental centered function was substituted only during the existing
`DownwardTable.lookup` call, preserving the same four-point Lagrange formula,
lookup quantities and official scoring. At 2500 m, θ = 90.98997493734336°,
the 500- and 1000-node position errors were **1.556428 µm** and **0.633520
µm**. The saved floor was **0.000459604 µm**; the measured order was
**1.29678**, below 3. Both comparisons are above 5× the floor. The raw time
errors were below 0.1 ns and τ ratios within 0.99–1.01; both lookups were
valid. Detailed indices, errors and classifications are tracked in
`M4b2j_stencils.csv`, `M4b2j_cells.csv` and `M4b2j_orders.csv`.

Per the early exit, the second ray was not scored with the centered rule,
and no dense sweep, further tracer experiments or later M4 stages were run.
The production lookup, table, grid, upward branch and gates were not changed.

### M4b-2k: remaining checks, original table

The user authorized these checks despite the original downward table's
500→1000 order failures. Those failures remain: order **2.00828** at
2500 m / 90.98997493734336° and **2.45948** at 2900 m /
90.41353383458646°; see M4b-2i. The M4b-2j centered experiment is not used.

* **Upward φ and frozen table — PASS.** Rebuilt 1000-node-per-piece arrays
  at all ten heights match `TBR-M4b-2c` bit for bit, including NaNs. At
  φ = 90°, 180°, 270° across the configured 85°–92° angles and ten heights,
  1140 valid cells have worst position **0.00205851 m** and raw time
  **0.00686754 ns** at φ = 90°, θ = 89.2°, h = 3500 m. τ ratios range
  0.99995386–1.00004274; wrong refusals and false accepts are zero. The
  controls use independently traced azimuths with `atol_tau=1e-6`.
* **Height interpolation — FAIL / unsupported.** Plan.md does not enumerate
  individual between-height cases, so all nine upward and seven downward
  adjacent-height midpoints were tested. Every query raises `ValueError`:
  e.g. upward θ = 85°, h = 4250 m between 3500 and 5000 m; downward
  θ = 91.5°, h = 125 m between 0 and 250 m. No error magnitude is available
  because neither lookup implements height interpolation.
* **Direction — PASS on sampled stored-height controls.** Worst error is
  **0.0261002 µrad**, in the production model at φ = 0°, θ = 91.125°,
  h = 80000 m, below the 1 µrad gate. The primary-model maximum is
  0.000323367 µrad at φ = 90°, θ = 89.2°, h = 3500 m. The table includes the existing broad-angle φ=0 controls,
  the three new upward azimuths, the valid downward cases from the 400 × 8
  grid, and the production-model controls. Downward
  worst is 3.41978e-7 µrad at θ = 90.41353383458646°, h = 2900 m. At
  1000 downward nodes the sampled maximum position and raw time errors are
  9.42810e-6 m and 3.14611e-5 ns at 91.60401002506265° / 0 m; τ ratios
  are 0.999999938–1.000000034, with zero reachability mismatches. The two
  M4b-2i worst-cell errors reproduce exactly on the rebuilt downward table.

The previously skipped C++ comparison used a fresh dump from the installed
binary, with 12000 nodes and 32 probes. The full suite reports **117 passed**.

* **Production model / M3b — FAIL for same-model absolute gates; fixed-endpoint
  comparison reported.** The 1000-node-per-piece production table was
  compared against independent same-model controls at all 100 planned θ
  values and the two M3b angles (φ = 0°, ten heights; 990 valid cells).
  The worst position error is **0.167109 m** and worst raw time error is
  **0.547385 ns**, both at θ = 91.125°, h = 119900 m. Position fails in
  84 cells and raw time fails in 45; τ ranges 0.9988416–1.0003107, with
  zero wrong refusals and false accepts. These are measured differences
  against the production RK control; the stepped production atmosphere has
  a previously documented control floor, so this test does not isolate which
  component causes each error.

  On the 20 planned M3b cases, the original primary table and production
  control differ by up to **61.9014 m** and **206.493 ns raw** at 91° /
  3500 m. These same-angle rays reach different endpoints. The separately
  retained M3b fixed-endpoint Fermat comparison reaches **37.5379 ps** in
  magnitude at 91° / 30000 m (integral method 37.4566 ps); these model
  differences are report-only and the raw same-angle number is not a
  fixed-endpoint timing delay.

Tracked measurements: `M4b2k_identity.csv`, `M4b2k_upward_phi.csv`,
`M4b2k_height.csv`, `M4b2k_downward.csv`, `M4b2k_direction.csv`,
`M4b2k_production.csv`, and `M4b2k_m3b.csv`. Temporary table and control
caches can be regenerated with `scripts/m4b2k_prepare.py`; scoring uses
`scripts/m4b2k_checks.py`. M4 remains partial and M2c was not started.

### M4b-2l: between-height lookup and production discrepancy

Between stored heights, the lookup selects the closest reachable stored-height
result at the same angle, then integrates the physical radial segment between
that height and the query. This is a segment-corrected stored-node lookup,
not a polynomial approximation in height; it introduces no new stored heights
and does not extrapolate angular table entries. It retains the original angular
lookup, handles the downward turning boundary explicitly, and refuses ground
and out-of-table requests. The added segment integration has a runtime cost;
no speed gate was evaluated here.

The 16 M4b-2k midpoint cases have **16/16 correct reachability decisions**:
15 physically reachable and one unreachable. All **15/15 reachable cases**
pass position, raw time and τ separately. The worst position is **0.000294343 m**
and worst raw time is **0.000980764 ns**, both at upward θ = 85°, h = 17500 m.
The largest τ-ratio deviation is **4.65428e-8**, ratio 0.999999953457, at
upward θ = 85°, h = 65000 m (also 99950 m). Independent RK controls used
`atol_tau=1e-9`, `rtol=1e-14`, with 1e-8 m crossing tolerance. Individual
cases and methods are in `M4b2l_height.csv`. This sampled result does not
claim a full between-height grid pass.

Exact stored-height comparison against `TBR-M4b-2k` gives **zero bitwise
lookup mismatches** in 1000 upward and 3200 downward cases, covering Φ, L,
Lopt, τ, E and direction plus validity and status. The saved upward arrays
remain bit-identical to `TBR-M4b-2c`; no stored arrays were modified. See
`M4b2l_exact_invariance.csv` and `M4b2k_identity.csv`.

For the production worst cell, θ = 91.125°, φ = 0°, h = 119900 m, all three
methods use the 10 m log-linear production atmosphere, launch at 2944 m,
follow the upward crossing after perigee, and compare at the same height.
Independent radial quadrature splits every 10 m atmosphere cell, uses 50-digit
arithmetic and 8-point Gauss quadrature per panel. A 40-digit, 6-point repeat
differs by 2.54e-10 m and 8.31e-10 ns. Against the tighter reference:

| Method | Position error | Raw time error |
|---|---:|---:|
| Original production table lookup | 0.163518 m | 0.535620 ns |
| Production RK control | 0.00359166 m | 0.0117645 ns |
| Table's direct quadrature at query | 0.00379259 m | 0.0124210 ns |

The table is the dominant contributor to the 2k table-versus-control gap; the
RK control also differs from the reference. Direct quadrature at the query is
much closer than the lookup, but this comparison alone does not distinguish
angular interpolation error from errors in stored node values. Establishing a
specific in-scope production fix would require further angular/node diagnosis,
which was excluded for this run. Therefore no production correction or blind
grid rerun was made; the 2k baseline remains **84 position and 45 raw-time
failures** and is not a newly measured count. The fixed-endpoint M3b model
comparison remains separate and report-only. Full numeric values and geometry
are in `M4b2l_production_reference.csv`.

The original downward 500→1000 order failures 2.00828 and 2.45948 remain;
M4 remains partial and M2c was not started.

The full test suite reports **120 passed**, including the C++ table-dump
comparisons and the new height-lookup regressions.

### M4b-2m: production lookup error decomposition

The 2l production worst case was reproduced at θ = 91.125°, φ = 0°,
h = 119900 m using the existing 1000-node-per-piece table. It uses the
**grazing branch**, w = 0.09117071356304284, and zero-based node indices
528–531. The nodes, launch angles, Lagrange weights, stored Φ/L/Lopt/τ and
independent high-precision node references are in `M4b2m_nodes.csv`:

| Node | θ (degrees) | Weight |
|---:|---:|---:|
| 528 | 91.126090921807 | 0.417004280740177 |
| 529 | 91.123354888374 | 0.831019044552621 |
| 530 | 91.120611808187 | −0.312084399078010 |
| 531 | 91.117861715392 | 0.064061073785212 |

The references use the same production atmosphere and node cosines, with
50-digit radial quadrature split at the 10 m refractivity knots and extinction
boundaries. Each Φ, L, Lopt and τ value was temporarily substituted into the
selected table nodes; the original lookup then selected the same indices and
performed the original weights and output conversion. The frozen table arrays
on disk were not changed. The query reference is the saved 2l 50-digit result.
Position components below use the common Earth-frame x/z axes, in metres;
time is signed raw table-minus-reference, in ns.

| Evaluation | Δx | Δz | Position magnitude | Signed raw Δt |
|---|---:|---:|---:|---:|
| Original lookup | −0.035937566 | +0.159519698 | 0.163517713 | +0.535620366 |
| Lookup with reference nodes | −0.038079512 | +0.169027369 | 0.173263674 | +0.567542305 |
| Independent 50-digit formula, reference nodes | −0.038079511 | +0.169027369 | 0.173263674 | +0.567542305 |

Subtracting the reference-node result from the original gives the stored-node
contribution: **(+0.002141946, −0.009507671) m** and **−0.031921939 ns**.
It partially cancels the larger approximation error. The reference-node lookup
and independently evaluated formula differ by approximately 2.2e-10 m in
position and 5.1e-11 ns in raw time. Recomputing the query coordinate in
50-digit arithmetic instead of float64 moves the result only 4.66e-10 m and
1.53e-9 ns. Thus neither lookup arithmetic nor coordinate rounding explains the
0.17 m residual; the intended formula on these nodes misses both absolute
gates. `M4b2m_decomposition.csv` and `M4b2m_mapping.csv` retain these values.

Per the stop rule, no fix, stencil sweep or production-grid rerun was made.
A design decision is needed on a production-specific angular representation or
resolution strategy that can meet the existing position and raw-time gates;
the present frozen angular lookup and arrays cannot pass this tested cell.
The separate M3b fixed-endpoint comparison is unchanged. The recorded original
downward order failures remain, so M4 stays partial and M2c was not started.
The full test suite reports **120 passed**, including the C++ comparisons.

### M4b-2n: production angular resolution

The 2m configuration and cached production table both specify **N = 1000**
nodes per angular piece. Candidates are separately built with the existing
`BackwardTable` builder, production atmosphere, ten heights and unchanged
lookup and gates. The old production position/time/τ/direction and reachability
failure union contains **84 cells**. The same-model RK controls and original
comparison cases are reused from 2k; no tracer or stencil investigation was
performed. The previously frozen primary upward arrays and the recorded
downward convergence results were not changed.

At **2N = 2000** nodes per piece, the build took **456.201 s** and the table
occupies **1.344 MB**. The first, requested cell (91.125°, 119900 m) passes
with position **0.00659137 m**, raw time **0.0215889 ns**, τ ratio
0.999997841 and direction error 0.000695268 µrad. The next tested cell,
79.630976314° / 80000 m, has position **0.0140832 m**, exceeding the
**0.01 m** limit; raw time there is 0.0456581 ns. The candidate is rejected
and no further cells are scored at 2N. See `M4b2n_cells_2000.csv`.

At **4N = 4000** nodes per piece, the build took **917.618 s** and the table
occupies **2.688 MB**. The first requested cell passes with position
**0.00151411 m**, raw time **0.00496133 ns**, τ ratio 0.999997861 and
direction error 0.000553477 µrad. The next case, 79.630976314° / 80000 m,
has position **0.0140777 m** against the **≤ 0.01 m** limit; raw time is
0.0456399 ns, τ ratio 0.999981923 and direction error 0.00943368 µrad.
This rejects 4N and triggers the prescribed stop.

Neither candidate cleared the priority cases, so a full production comparison
was not run and the 2k baseline of 84 position and 45 raw-time failures
remains the last full-grid count. These results establish only the official
comparison outcome; no attempt was made to assign the remaining difference to
the table or control. `M4b2n_cells_2000.csv`, `M4b2n_cells_4000.csv` and
`M4b2n_summary.csv` record the cases, decisions and costs. No candidate was
adopted, and the frozen primary upward arrays, original convergence record,
M3b comparison and thresholds are unchanged. M4 stays partial. The full test
suite reports **120 passed**, including the C++ comparisons.

### M4b-2o: one-plane spherical correction, early decision

The planned design traces each zenith once per observer height, wavelength and
atmosphere in one Earth-centred vertical plane, records inward and outward
crossings separately, reuses a trace at every shell, and rotates the results to
azimuth. At lookup it adds interpolated angular, geometric-path and optical-path
corrections to the matching straight ray, recovers direction from the optical
invariant with the proper radial sign, preserves τ and derivative outputs,
and scores full raw time. If the query or any stencil node lacks a matching
straight crossing, the refracted lookup is the fallback and its physical
ground/reachability decisions remain authoritative.

The existing table builder already omits azimuth from the stored arrays and
rotates at lookup, but calls quadrature separately per angular node and height:
**20000 node-height quadrature calls** for the 1000-node-per-piece, ten-height
production build (1999 distinct angular directions including the shared join).
It makes no RK traces. The existing control generator instead performs **10000
RK traces** for 100 zeniths × 100 azimuths per atmosphere and reuses each trace
for ten heights. A one-plane control generation would need **100 traces** for
that grid, a 100-fold azimuth reduction; that is a design projection, not a
measured new build. The two-cell test reused existing production nodes and
controls, performed **zero new RK traces**, made 80 temporary 4-node setup
quadrature calls, and ran two high-precision broad-angle quadrature passes.
See `M4b2o_trace_counts.csv`.

The candidate is a separate, read-only adapter on the existing production
nodes. For the two stored-height outward queries it subtracts the straight-ray
shell angle and path from the selected four node quantities, interpolates the
correction with the original angular coordinate and `lagrange4`, then adds the
query's straight-ray value. It leaves τ and other existing outputs intact and
recovers direction from the production invariant. Neither query needed a
straight-ray fallback. This is the inexpensive experiment, not a completed
one-plane correction-table build; downward and between-height correction
currently use the original refracted fallback and were not fully validated.

| θ / height | Actual branch | Original vs independent reference: position / raw time | Correction vs independent reference: position / raw time | Correction vs official RK: position / raw time |
|---|---|---|---|---|
| 91.125° / 119900 m | grazing | 0.163517713 m / 0.535620366 ns | 0.163517632 m / 0.535620099 ns | **0.167109288 m / 0.547384607 ns** |
| 79.630976314° / 80000 m | direct | 0.000136928 m / 0.000440233 ns | 0.0000635823 m / 0.000197119 ns | **0.014085231 m / 0.045664880 ns** |

Both correction lookups fail the unchanged **official** 0.01 m position gate;
the first also fails raw |Δt| < 0.1 ns against both references. At 91.125° the
correction changes the reference position error by only 8.09e-8 m, so the
existing large interpolation discrepancy remains. The exact residual cause
beyond the previously recorded 2m formula/node decomposition is not established
by this test. At 79.630976314°, the independent quadrature places the official
RK control **0.014021649 m** and **0.0454678 ns** from the reference. The
correction itself passes the position/time limits against that reference, but
the official comparison fails position and remains a failure. `M4b2o_decision.csv`
contains component errors, τ ratios and direction scores; independent
broad-angle results and 6/8-point stability are in `M4b2o_broad_reference.csv`,
while the 91.125° reference is the saved 2l result.

The 79.630976314° query uses the **direct**, not grazing, branch. Its actual
2n stencils were 278–281 at 1000 nodes, 557–560 at 2000 and 1115–1118 at
4000, because those candidate builds increased **both** pieces. Increasing
only the grazing-piece resolution would not change its direct stencil. Exact
coordinates are in `M4b2o_stencils.csv`.

Because the cheap test fails, no full correction build, one-plane production
run, full-grid comparison, speed measurement, between-height/directional
validation, or new order run was made. The historical downward order failures
remain. The primary arrays and the original angular grid and gates are
unchanged; M4 remains partial. Four new regression tests cover straight-shell
geometry, distinct crossing branches, rotation and missing-crossing fallback.

The full suite reports **124 passed**, including the C++ comparison tests.

### M4b-2p: correction remainder and complete 2000-node production comparison

At 91.125° / 119900 m, the saved 2o correction was used at the query and at
each of its four nodes 528–531; all five matching outward straight-shell
crossings existed, so there was **no fallback**. The straight query minus its
four-node straight interpolation is **(+1.65746e-8, −7.92698e-8) m** in the
Earth-frame x/z components and **−2.67164e-7 ns** signed optical time. The
actual correction-minus-original lookup is (+1.76951e-8, −7.89296e-8) m and
−2.67164e-7 ns; small vector differences reflect output rounding and adding
the angle correction to a refracted position. These tiny terms explain the
near-identical 2o scores. The per-node statuses and values are in
`M4b2p_straight_nodes.csv` and `M4b2p_straight_difference.csv`.

The 2n run did not persist its 2000-node arrays. The same production model,
heights, angular grid and original builder are therefore used to regenerate
them, with the two recorded 2n cell scores checked for exact reproduction
before full-grid scoring. The 2o patch for independent review was generated
outside the repository at `/tmp/TBR-M4b-2o.patch`.

The regenerated table exactly reproduces both 2n scored cells. The original
production comparison contains **1020 cells: 990 valid and 30 refusal cases**.
The full official RK comparison at 2000 nodes per piece gives:

| Metric | 2000-node result | 1000-node baseline |
|---|---:|---:|
| Position failures (> 0.01 m) | **66** | 84 |
| Raw-time failures (≥ 0.1 ns) | **6** | 45 |
| τ failures (outside 0.99–1.01) | **0** | 0 |
| Direction failures (≥ 1 µrad) | **0** | 0 |
| False accepts / wrong refusals | **0 / 0** | 0 / 0 |

The worst official position and raw-time differences are **0.0434138 m** and
**0.144808 ns**, both at 91° / 3500 m. τ ratios range from 0.998841618 to
1.000310624. The maximum direction difference is **0.00943454 µrad** at
79.630976314° / 80000 m. `M4b2p_grid.csv` has every cell, including refusals;
`M4b2p_grid_summary.csv` records the totals.

Every one of the **66 cells** failing official position or raw time was then
compared independently with production-model high-precision radial quadrature
at the same launch geometry and shell. The 12 distinct zeniths were integrated
once per quadrature rule and reused for their requested shell crossings. The
reference splits every 10 m production refractivity knot, with 50-digit
arithmetic; a 40-digit, six-point comparison was used as a stability check,
and the 91° cases required refinement to 16 points. Across all failures the
largest final reference-rule differences are **2.85e-7 m** and **9.33e-7 ns**.
The closest compared position and raw-time errors lie 5.84e-5 m and
0.01259 ns, respectively, from their limits, so that numerical stability does
not change these classifications. The new quadrature also agreed with the saved
2l/2o independent references at 91.125° and 79.630976314° to better than
2e-24 m in the validation calculation.

For the entire 66-cell official failure union, the counts against the
independent reference are:

| Limit evaluated | Table only exceeds | RK only exceeds | Both exceed | Neither exceeds |
|---|---:|---:|---:|---:|
| Position | 38 | 13 | 7 | 8 |
| Raw time | 10 | 0 | 0 | 56 |
| Either position or raw time | 38 | 13 | 7 | 8 |

Of the **six official raw-time failures**, all six are table-only against the
independent raw-time limit. The other four table-only raw-time exceedances are
within the 66-cell union because they failed official position. For the worst
official case, table-versus-reference is 0.0444859 m / 0.148385 ns and
RK-versus-reference is 0.00107215 m / 0.00357621 ns. The classifications do
not erase or change the official failures. Per-cell evidence and category
counts are in `M4b2p_independent.csv` and `M4b2p_independent_summary.csv`.

The full test suite passed **124 tests**, including C++ comparisons. No new
angular resolution or correction-table rebuild was performed. The frozen
upward arrays, earlier downward order failures and separate M3b comparison
remain unchanged; M4 remains partial.

### M4b-2q: full independent production grid

The rebuilt 2p production arrays are retained as
`results/M4b2q_production_2000.npz`, SHA-256
`32c093d8ff7ba70c7e739918ea8cf20b94ec87d512827f6028f9a7d633e8f6ed`.
They contain two float64 arrays, direct and grazing, each shaped (2000, 10, 4):
2000 endpoint-inclusive nodes per angular piece, ten original production
heights, Φ/L/Lopt/τ, observer 2944 m, wavelength 400 nm, and the 10 m
log-linear production atmosphere. `M4b2q_configuration.csv` records the
height list and atmosphere/extinction input checksums. These are separate
retained production arrays, not replacements for the frozen primary arrays.

All **990** valid original production cells now have independent radial
quadrature references. The 66 results from 2p were reused; 95 additional
zenith sweeps supplied the remaining 924 cells, reusing each sweep across its
requested heights. Quadrature is split at production 10 m knots, with
50-digit arithmetic and 6/8-point convergence checks (higher order when
needed). The maximum recorded reference-rule difference across the grid is
2.85e-7 m / 9.33e-7 ns. The smallest distance of any compared position error
to its gate is 1.19e-5 m, and of any time error to its gate is 0.01259 ns,
so the measured reference stability does not change the classifications.

| Branch | Valid cells | Official position / raw-time failures | Table vs reference position / raw-time failures | RK vs reference position / raw-time failures |
|---|---:|---:|---:|---:|
| Direct | 880 | 13 / 0 | **0 / 0** | 13 / 0 |
| Grazing | 110 | 53 / 6 | **52 / 10** | 7 / 0 |

The table-versus-reference position failures span **3500–119900 m**, with
5–6 of 11 grazing angles failing at each height; one grazing angle fails the
raw-time gate at each height. `M4b2q_by_branch_height.csv` gives every
height and both branches, with official counts alongside table/reference and
RK/reference counts. `M4b2q_full_grid.csv` contains the individual scores,
while `M4b2q_references.csv` retains the reference values and source/stability.
The worst table-versus-reference result is **0.0453931 m / 0.148693 ns** at
91° / 119900 m on the grazing branch. The worst RK-versus-reference position
is 0.0267381 m and time is 0.0874104 ns, both at 86.225° / 119900 m on the
direct branch. Official τ, direction, false-accept and wrong-refusal results
remain as recorded in 2p; no gates or old scores were changed.

At the requested **91° / 3500 m** grazing cell, the existing lookup uses nodes
1144–1147. Signed position components below use the common Earth-frame x/z
axes in metres; signed raw time is table-minus-independent-reference in ns.

| Evaluation | Δx | Δz | Position magnitude | Signed raw time |
|---|---:|---:|---:|---:|
| Stored-node lookup | +0.002017842 | −0.044440160 | 0.044485948 | −0.148384687 |
| Same lookup, independent node values | +0.001983088 | −0.043674749 | 0.043719748 | −0.145829187 |
| Builder direct quadrature at query | +0.001253531 | −0.027607285 | 0.027635729 | −0.092180009 |
| Independent query reference | 0 | 0 | 0 | 0 |

Both the query quadrature and the reference-node lookup fail the 1 cm position
gate; the latter also fails raw time. The independently evaluated nodes and
stability checks are in `M4b2q_case91_nodes.csv`, and signed results are in
`M4b2q_case91_decomposition.csv`.

The worst independently confirmed table cell, **91° / 119900 m**, uses the
same grazing nodes 1144–1147. Its signed decomposition is:

| Evaluation | Δx (m) | Δz (m) | Position magnitude (m) | Signed raw time (ns) |
|---|---:|---:|---:|---:|
| Stored-node lookup | +0.009840443 | −0.044313659 | 0.045393113 | −0.148693349 |
| Same lookup, independent node values | +0.009650775 | −0.043459540 | 0.044518188 | −0.145829537 |
| Builder direct quadrature at query | +0.006120874 | −0.027563628 | 0.028235061 | −0.092488200 |
| Independent query reference | 0 | 0 | 0 | 0 |

The direct calculation already misses the position gate, and replacing the
four node values with independent references still leaves the intended
interpolation above both position and raw-time gates. The same result holds
at the requested 3500 m cell. Under the prescribed stop rule no correction,
resolution sweep or grid rescore was made: a design change is needed to make
the production grazing representation meet the existing gates. The affected
sampled branch is grazing, with **52 position and 10 raw-time**
table-versus-reference failures across 3500–119900 m; these counts measure
the existing table, not formula-only node substitutions at every cell.
`M4b2q_worst_nodes.csv` and `M4b2q_worst_decomposition.csv` retain the worst
cell's values and reference convergence.

The full test suite passed **124 tests**, including the C++ comparisons. The
2o review patch is attached separately from the repository. The frozen upward
arrays and recorded downward order failures remain unchanged, so M4 remains
partial; M2c was not started.

### M4b-2r: dipping segment plus outward ray

At 91° a spherical ray dips from the observer, passes its perigee, returns to
the observation radius, and then follows the outward ray corresponding to a
local 89° launch. The 2q table's interpolated common dip and the remaining
outward contribution were separated using the exact same original grazing
stencil. Against independent segment quadrature, signed central-angle and raw
optical-time errors are:

| Evaluation / segment | 3500 m angle (nrad) | 3500 m time (ns) | 119900 m angle (nrad) | 119900 m time (ns) |
|---|---:|---:|---:|---:|
| Original interpolated dip | −7.034233 | −0.1495646 | −7.034233 | −0.1495646 |
| Original remainder after return | +0.055498 | +0.00117989 | +0.040887 | +0.000871224 |
| Dip interpolated from independent node values | −6.858556 | −0.14582958 | −6.858556 | −0.14582958 |
| Corresponding independent-node outward remainder | +0.00001837 | +0.000000391 | +0.00000193 | +0.0000000411 |
| Candidate query-angle dip | −0.000000499 | −0.0000000106 | −0.000000499 | −0.0000000106 |
| Candidate complementary-angle outward lookup | +0.0198041 | +0.000421118 | −0.0111344 | −0.000234788 |

The common interpolated dip accounts for essentially all of the previously
observed **−6.86 nrad / −0.14583 ns** reference-node error. The original
stored-node dip has additional node-value error; signed contributions and
methods are tracked in `M4b2r_segments.csv`.

The separate experimental `GrazingSplit` adapter evaluates the dip at the
actual query angle using the perigee variable, production 10 m knots and
extinction boundaries, with high-precision quadrature and convergence checks.
It adds the direct-branch lookup at 180°−θ, combines Φ, geometric length,
optical length and τ, then reconstructs position and direction in the rotated
Earth frame. The dip is cached by zenith for repeated heights. Direct rays,
invalid rays and below-observer lookups delegate to the original table;
the frozen arrays and original lookup are not modified.

Independent validation of the actual 89° outward lookup gives **0.126241 mm /
+0.000421118 ns** at 3500 m and **0.0722723 mm / −0.000234788 ns** at
119900 m. Its separate reference plus the independent dip agrees with the
cached 91° full-ray reference to numerical precision. Details are in
`M4b2r_outward_validation.csv`.

| 91° cell | Candidate vs independent reference: position / raw time | Candidate vs official RK: position / raw time | Decision |
|---|---:|---:|---|
| 3500 m | 0.126238 mm / 0.000421107 ns | 1.19839 mm / 0.00399732 ns | pass both |
| 119900 m | 0.0722757 mm / 0.000234799 ns | **19.2599 mm / 0.0630926 ns** | official position fails |

Both candidate τ ratios and direction errors pass. At 119900 m the official
RK control itself differs from the cached independent reference by **19.3322
mm / 0.0633274 ns** (2q); the candidate is close to the independent result,
but the official comparison remains a failure against the unchanged 10 mm
limit. `M4b2r_decision.csv` retains both scoring systems.

Per the early stop, the 110 grazing cells, applicable refusals, direct-cell
invariance sweep and lookup timing were not run. The candidate has not been
adopted. The old downward order failures and all gates remain; M4 is partial
and M2c was not started.

The full suite passed **126 tests**, including the new rotation, segment
combination, cache reuse and branch pass-through regressions.

### M4b-2s: complete split-candidate validation

The 2r early stop was lifted. The candidate was evaluated using the retained
2q 2000-node arrays on **110 grazing and 880 direct valid cells**, plus all
**30 original refusal cases**. The direct results match the original lookup
bit for bit in all 880 cases; the 30 refusals agree, with zero false accepts
or wrong refusals. Tests of the existing primary downward branch for below-observer emission, a
physically reachable ray whose formal perigee is 21.8 km below ground, and
ground/out-of-range refusals preserve the original behavior (`M4b2s_branch_checks.csv`).

| Comparison | Branch | Position failures | Raw-time failures | τ failures | Direction failures |
|---|---|---:|---:|---:|---:|
| Cached independent quadrature | grazing | **0** | **0** | **0** | **0** |
| Cached independent quadrature | direct | **0** | **0** | **0** | **0** |
| Original official RK | grazing | 7 | 0 | 0 | 0 |
| Original official RK | direct | 13 | 0 | 0 | 0 |

The 2q grazing table had **52 independent position and 10 raw-time failures**;
the split candidate has zero of either on these 110 cells. Worst grazing
independent position and raw time are **0.00162649 m / 0.00532699 ns** at
90.075° / 119900 m; worst independent direction is 0.000250581 µrad there.
Worst direct independent position and raw time are 0.000701483 m /
0.00234005 ns at 89.9° / 3500 m. Against the original RK, the grazing worst
position is 0.0192599 m at 91° / 119900 m; direct worst is 0.0267116 m at
86.225° / 119900 m. Both branches pass τ and direction against that control.

Since 2q retained Φ/position and optical path but not independent τ, an
additional production-model radial quadrature generated τ for all 990 valid
cells. Six- versus 16-point checks at 0°, 89.9°, 91° and 91.475° differ by
at most **8.84e-9 absolute τ**. The maximum independent τ ratio deviation is
1.3934e-8 on grazing and 8.6192e-9 on direct. Detailed values are in
`M4b2s_tau_reference.csv`, `M4b2s_tau_validation.csv` and
`M4b2s_tau_scores.csv`; scores and worst cases for all other metrics are in
`M4b2s_sweep.csv` and `M4b2s_summary.csv`.

On the same 110 grazing queries, the measured median lookup cost for a new
zenith is **307305 µs split versus 307 µs original** (11 samples); for a
subsequent height with the dip cached it is **439 µs split versus 242 µs
original** (99 samples). This is an experimental Python measurement, not a
production implementation benchmark; individual timing ranges are in
`M4b2s_timing.csv`.

The changed grazing calculation was also compared against the cached
independent references at 500, 1000 and 2000 nodes. The worst position errors
are **0.0215726, 0.00192735 and 0.00162649 m**, respectively; orders of the
successive worst magnitudes are **3.485** and **0.245**. With a reference-rule
stability floor by height, 78 individual 500→1000 comparisons and 91
1000→2000 comparisons have measured order below 3, with 3 and 7 respectively
at that floor. The reference-only floor does not establish all terms of the
historical tolerance/tracer floor definition, so those per-cell classifications
are provisional; the slow worst-error reduction itself remains a convergence
blocker to resolve. All cells and orders are tracked in
`M4b2s_convergence_cells.csv`, `M4b2s_convergence_orders.csv`, and
`M4b2s_convergence_summary.csv`. The earlier downward order failures use an
unchanged calculation and remain on record.

The independent multiprecision production RK was extended to sample the same
10 m production atmosphere and use multiprecision adaptive DP5 state and
height-crossing landings. At the required starting cell, the initial tolerance
missed cached quadrature by 17.52 mm / 0.05739 ns; a tighter run reduced that
to **0.00741 mm / 0.0000243 ns**. Every distinct valid production zenith was
then traced to all ten heights: **99 ray geometries / 990 crossings**; some
rays required tighter retries. Each ray
was accepted for rescoring only after every crossing agreed with cached
independent position, optical-time and τ quadrature within 1 mm, 0.01 ns and
1e-5 absolute τ; unsuccessful initial settings were retried more tightly.
The worst accepted differences across the full set are **0.996993 mm** and
**0.00331083 ns**, both at 88.325° / 30000 m, and **2.6591e-7 absolute τ**
at 75.087296782° / 50000 m. The MP tracer's own ground test agrees for all
three blocked zeniths (30 cases). The validation thresholds describe control
credibility and do not replace any production gate.

Rescoring the candidate against those validated MP crossings gives **zero
position, raw-time, τ or direction failures on all 990 cells**. The worst
grazing corrected-control differences are **0.00171939 m / 0.00569298 ns**
at 90.075° / 50000 m; the worst direct values are 0.00100249 m / 0.00332888
ns at 88.325° / 30000 m. The earlier 7 grazing and 13 direct **original
official RK position failures remain recorded**, not rewritten as passes.
`M4b2s_rk_start_validation.csv`, `M4b2s_mp_rk.csv`,
`M4b2s_mp_refusals.csv`, `M4b2s_corrected_rk_scores.csv` and
`M4b2s_corrected_rk_summary.csv` retain validation and rescoring details.

After the MP sweep, the maximum MP-versus-quadrature position difference at
each height was included alongside quadrature-rule stability as a **measured
lower bound** on the per-height floor. The candidate table tolerance-pair term
was not measured. Even with only these available terms, all 110 cells in each
500→1000 and 1000→2000 comparison fall at or below 5× the corresponding floor.
Using this conservative measured floor, the grazing order is **unmeasurable**,
not a confirmed order failure or pass. The complete historical floor is not
verified: its candidate tolerance-pair term was not measured, and validated
RK runs used per-ray tolerance retries. The earlier reference-rule-only counts
and raw worst-magnitude order above remain diagnostic. See
`M4b2s_measured_floor.csv` and `M4b2s_convergence_measured_floor.csv`.

**Verdict:** production absolute accuracy passes the independent quadrature
and validated MP RK comparisons; the original official RK comparison still has
20 position failures. New-zenith lookup cost is substantially higher, with no
cost acceptance limit specified. M4 remains partial because floor-aware
convergence of the changed grazing calculation is unmeasurable, the unchanged
historical downward order failures remain, and a final all-gates review has
not been earned. The candidate remains separate from frozen arrays; M2c was
not started. The full suite passed **128 tests**.

### M4c: measured split floor, original-RK attribution, and performance

**Commands (reproducible from the retained 2000-node array):**

```bash
cd Test_Backward_Ray
python3 scripts/m4c_convergence.py
python3 scripts/m4c_failure_classification.py
python3 scripts/m4c_benchmark.py
```

`m4c_convergence.py` rebuilds the experimental 500- and 1000-node arrays and
loads the retained, checksummed 2000-node array.  The 2s `/tmp/m4b2k` cache was
absent, so no untracked array was used.  Its pre-registered floor is
`F_h=max(F_ref,h,F_candidate,h)`: `F_ref,h` is the existing maximum of
MP-RK-versus-quadrature and quadrature-rule variation, while `F_candidate,h`
is the maximum endpoint-position change over all eleven grazing zeniths when
the candidate's accepted quadrature is replaced by a 64-decimal,
32-point-per-panel calculation with identical production/extinction splits.
The latter is **1.57–1.88 nm** across the ten heights, while the combined
floor is **0.323–0.997 mm**, controlled entirely by `F_ref,h`.

All **110** 500→1000 comparisons and all **110** 1000→2000 comparisons are
at or below `5F_h`; every one is consequently **floor-limited**, with no
reported observed order.  There are zero `converged` and zero `not converged`
cells.  This makes the changed grazing convergence order measurable only in
the sense that its explicit classification is now **unmeasurable/floor-limited**;
it is not a convergence pass.  The cell-level results and floor components are
`M4c_convergence_{cells,floors,orders}.csv`.

The **20** original-RK position failures (13 direct, 7 grazing) were replayed
with the original float64 `ExactTracer` settings (`atol_tau=1e-3`,
`tol_radius_m=1e-4`) and compared directly to the validated MP-RK crossings.
Every one is an **original-integrator error** under the pre-registered rule:
the original RK is 10.507–22.934 mm from MP while the split candidate is
0.041–0.863 mm from MP, hence passes the unchanged 10 mm gate.  No cell was
classified as table-resolution limited or as a real candidate problem.
Coordinates, branch direction, both errors, and replay evidence are retained
in `M4c_original_rk_failure_classification.csv`.

On this host and the same retained production arrays, the benchmark has five
cold samples for each of 11 grazing zeniths and five cached samples for all
110 grazing cells:

| case | median | p95 | calls/s (median) |
|---|---:|---:|---:|
| original, new zenith | 207.345 µs | 224.555 µs | 4822.9 |
| split, new zenith | 276.768 ms | 1187.654 ms | 3.61 |
| original, cached zenith | 170.062 µs | 183.159 µs | 5880.2 |
| split, cached zenith | 370.750 µs | 386.443 µs | 2697.2 |

The cold split cost is dominated by the high-precision perigee/dip quadrature
and its production/extinction panel splits; cached calls are dominated by the
ordinary direct lookup plus reconstruction.  No typical
`muon_cherenkov_3d` output containing a photon-bunch count is available in
this checkout, so a total-runtime increment cannot be estimated without
inventing an input count.  The available logs are CORSIKA-7-style records,
not the requested application output.  **Proposed for reviewer approval, not
adopted:** require p95 ≤1 ms per lookup for any candidate used in a
per-photon-bunch path, and prohibit a cold (new-zenith) integration in that
path.  The current experimental candidate fails the proposed cold limit by
about three orders of magnitude.

**M4 remains partial.**  Its outstanding blockers are the floor-limited
changed-grazing convergence (no demonstrated order ≥3), the historical
unchanged downward order failures (2.008 and 2.459), and an unapproved,
currently failed practical performance requirement.  The frozen arrays and
the candidate implementation are unchanged; M2c was not started.

### M4d: dependency, skip audit and cache-key workload

**M4e review:** the synthetic-direction cache proxy below is superseded by
the recorded-hit emission-direction diagnostic in M4e. Neither proxy measures
observer-arrival keys.

`env/requirements.txt` pins `mpmath==1.3.0`, the version used in M4c. A
fresh Python 3.13 virtual environment installed the complete requirements;
the focused multiprecision tests passed **4/4**:

```bash
cd Test_Backward_Ray
python3 -m venv /tmp/tbr_m4d_venv
/tmp/tbr_m4d_venv/bin/pip install -r env/requirements.txt
/tmp/tbr_m4d_venv/bin/python -m pytest -q tests/test_m4b2i_mp_rk.py tests/test_m4b2s_mp_production.py
```

The CHPC `abstable_MODTRAN_new.dat` was present. `pytest -q -rs` gave
**126 passed, 4 skipped**. Each skip below is in the baseline at `43faa5c`;
the reason is the missing ephemeral C++ dump `/tmp/tbr/ri_dump.txt`, not the
extinction data. This is an environment prerequisite, not evidence of a test
regression. The earlier 128-pass run had a dump. M4c also added two tests.
With the fresh dump, the full suite reported **130 passed in 66.36 s**.

| Skipped test in `tests/test_atmosphere_vs_cpp.py` | Reason |
|---|---|
| `test_seal_reproduces_the_cpp_constants` | missing C++ dump |
| `test_altitude_nodes_match_exactly` | missing C++ dump |
| `test_ln_n_nodes_match` | missing C++ dump |
| `test_probe_values_match` | missing C++ dump |

Reproduce the skip audit and generate a fresh dump with:

```bash
pytest -q -rs
bash scripts/dump_cpp_table.sh /tmp/tbr_m4d_dump.txt
TBR_DUMP=/tmp/tbr_m4d_dump.txt pytest -q -rs
```

The geometry-table production call passes each photon's emission position and
direction to `CurvedRayTable::trace` (`Cherenkov.inl`, near line 3095). The
experimental Python `GrazingSplit` caches only `production_dip` in a
per-instance `functools.lru_cache(maxsize=512)`, keyed by the exact Python
float zenith in degrees. There is no angular quantization or binning: nearby
but unequal floats do not share an entry; LRU evicts after 512 keys. Heights
and azimuths share a dip for the same zenith. Direct, invalid and
below-observer queries return before the dip cache, as do cases whose
complementary lookup is invalid. The existing C++ per-photon direction is an
emission direction, not automatically the observer launch angle required by
the backward split lookup.

The installed `muon_cherenkov_3d` dump run at 100 GeV, 30° and seed 1
completed in 17.703 s but its output `cherenkov_hits.csv` contained only a
header, so it supplies no shower directions. A reproducible **proxy** uses
425 detector-frame photon direction records in the existing
`Muon_pid13_E1e4_R1` vertical chain log. `scripts/m4d_cache_replay.py` reverses
each normalized vector and synthetically rotates the vertical axis by 0° or
91°, then applies the same exact-float 512-entry LRU rule to angles above 90°.
This is not a real grazing shower or a validated observer-launch transform;
it ignores height, ground/refusal checks, and the difference between recorded
detector hits and all attempted production lookups. Input directions were
printed at limited precision. Counts are a cache sensitivity illustration,
not a shower runtime prediction. Run `python3 scripts/m4d_cache_replay.py`;
the result is `results/M4d_cache_proxy.csv`.

| proxy | recorded directions | >90° keys / distinct | cold / cached | median-time sum | sum of per-call p95s |
|---|---:|---:|---:|---:|---:|
| vertical | 425 | 0 / 0 | 0 / 0 | 0 s | 0 s |
| synthetic 91° | 425 | 342 / 342 | 342 / 0 | 94.6656 s | 406.296 s |

Arithmetic uses `cold*0.2768 + cached*0.0003708` seconds for the sum
of per-call medians, and `cold*1.188 + cached*0.0003864` for the sum of
per-call p95s. The latter is not the p95 of shower runtime. Remaining 83
synthetic directions are direct and excluded from the dip-only totals.

**Proposed, not adopted:** target no more than 1 ms p95 per attempted
per-bunch lookup, including cache misses. This would limit 342 such calls to
0.342 s under the same per-call p95 sum scenario; the proxy's cold scenario
is 406.296 s. This is a provisional engineering budget, not a measured shower
overhead or an accepted M4 gate. A real run with recorded observer-launch
directions and attempted-lookup counts is required to set a defensible
shower-level budget. The grazing and historical downward convergence statuses
remain unchanged.

#### M4d follow-up: corrected primary energy and explicit CSV

The earlier 100 GeV dump run used `--mucut 0.9e7`, a 9,000,000 GeV
tracking cutoff, above the primary energy. It was unsuitable for obtaining
shower directions. CSV was already the installed binary's default, but an
explicit `--cherenkov-output-format csv` rerun at the original energy also
produced zero hits and zero lookup attempts. The application reported that it
opened and closed the CSV, confirming that this was not a CSV-format failure.

With the primary energy corrected to **1e7 GeV**, the following run produced
**78,227 recorded bunches**, with reported sum of photon weights **391,152**,
and took **17.585 s**. Its curved-route summary reported **zero attempted
lookups**, so this run does not measure the split candidate's cold/cache-hit
counts. The CSV contains detector hits, not a complete record of attempted
production lookups; the proxy and proposed budget above are unchanged.

Reproduction (use a fresh output directory):

```bash
mkdir -p /tmp/tbr_m4d_energy1e7_replay
cd /tmp/tbr_m4d_energy1e7_replay
/uufs/chpc.utah.edu/common/home/u1520754/corsika-install/bin/muon_cherenkov_3d \
  --pdg 13 --energy 1e7 --zenith 30 --azimuth 270 \
  --injection-height 119990 --observation-level 2944 \
  --emcut 1e7 --mucut 0.9e7 --hadcut 1e7 \
  --cherenkov-projection telescope --cherenkov-output-format csv \
  --telescope-azimuth 270 --telescope-zenith 30 --telescope-radius 1500 \
  --seed 1 --hadronModel SIBYLL-2.3d \
  --atmosphere-file /uufs/chpc.utah.edu/common/home/soldin-group1/software/corsika-78010/bernlohr/atmprof6.dat \
  -f /tmp/tbr_m4d_energy1e7_replay/hits --disable-dispersion \
  --cherenkov-bunch-size 5 --cherenkov-bunch-size-max 5 \
  --emthin 0 --max-weight 1 --cherenkov-plane-table off
wc -l cherenkov_hits.csv
```

The actual run's log and CSV are in `/tmp/tbr_m4d_energy1e7_1J2UUW/` and
are temporary, not tracked reference artifacts.

### M4e: 15 m recorded-hit cache diagnostic

The earlier empty 100 GeV run had a 9e6 GeV muon cutoff and disabled curvature
and dispersion; it is not a shower workload. The other 1e7 GeV sample is
excluded because it used both plane and curved tables and may differ in
version or settings. This study uses only the 15 m, 88°, 1e7 GeV run with
curvature and dispersion on and plane table off, seed 1. Its log records
6,229 bunches, 446,782 curved-table attempts, and 578.171 s runtime. Not all
generated bunches became table attempts: the pre-gate accepted 446,782 of
1,916,651. Recorded hits are a small selected subset of the attempts, not an
attempt-direction sample.

Before replay, the all-cold scenario was 446782 × 0.2768 = 123669.2576 s,
about 34.35 h. If only cold cost is counted, 578.171/0.2768 gives at most
2088 cold calls, requiring at least 99.5327% hits. Including the M4c cached
median makes the limit tighter: `floor((578.171-446782*0.0003708)/
(0.2768-0.0003708)) = 1492` cold calls, or 99.6661% hits. These are cost
scenarios using lookup timings, not a measured end-to-end prediction; no
performance limit is adopted.

**Direction issue:** this run wrote CSV, not eventio. The application says
eventio `cx,cy` are projection coordinates. More importantly,
`Cherenkov.inl` computes `dx_out,dy_out,dz_out` by projecting the sampled
emission `dx,dy,dz` and passes those same `dx,dy,dz` to the recorder's
`dir_ground_*` fields. These are not refracted arrival directions. Thus the
requested `acos(sqrt(1-cx²-cy²))` is telescope-axis offset, not observer
zenith; and reversing the ground-frame recorded vector gives only an emission
proxy, not the backward observer launch. CSV components are written with
limited decimal precision. Casting the derived proxy angle to float32 is an
additional diagnostic, not an effective production key: the actual Python
cache uses float64 degrees.

Source evidence at commit `04b3c93`: photon emission direction `dx,dy,dz`
is constructed in `corsika/corsika/modules/cherenkov/Cherenkov.inl:5288`;
its projection onto the telescope basis is assigned to `dx_out,dy_out` at
`corsika/corsika/modules/cherenkov/Cherenkov.inl:5546`; these values and the
original `dx,dy,dz` are passed to the recorder at
`corsika/corsika/modules/cherenkov/Cherenkov.inl:5832`; the CSV recorder
writes those arguments as `dir_x,dir_y` and `dir_ground_*` at
`corsika/applications/muon_cherenkov_3d.cpp:1812`. The eventio writer also
explicitly describes `cx,cy` as projection coordinates at
`corsika/applications/muon_cherenkov_3d.cpp:1794`.

For the first three records, reconstructing the 88°/270° telescope basis,
reversing the ground vector, and dotting with the radial at the recorded hit
gives 87.773475°, 87.503114°, and 89.185987°. The requested projection formula
gives 1.166635°, 1.160940°, and 1.190294°, respectively. For example the
first row has `cx=-0.0199713`, `cy=-0.00396051`, giving
`acos(sqrt(1-cx²-cy²))=1.166635°`; its ground `dz=-0.0388504` implies a
reversed zenith near `acos(0.0388504)=87.773°`, before the hit-radial
correction. Neither represents a measured refracted arrival.

The diagnostic uses every recorded emission proxy as a hypothetical cached
lookup, even though actual `GrazingSplit` calls its dip cache only for valid
grazing queries. Counts are in recorded order; p95 sums add individual call
p95s and are not the p95 of total runtime.

| Proxy key | distinct | misses | hits | median sum (s) | sum of p95s (s) |
|---|---:|---:|---:|---:|---:|
| float32 radians | 6158 | 6217 | 12 | 1720.870 | 7385.801 |
| 1e-7 rad bins | 6162 | 6219 | 10 | 1721.423 | 7388.176 |
| 1e-6 rad bins | 5629 | 6128 | 101 | 1696.268 | 7280.103 |
| 1e-5 rad bins | 2998 | 5205 | 1024 | 1441.124 | 6183.936 |
| 1e-4 rad bins | 419 | 419 | 5810 | 118.134 | 500.017 |

These results describe **recorded-hit emission proxies only**; they are not
observer cache-hit rates, attempt-level results, or evidence that any bin is
accurate. No width is approved. The CSV is
`results/M4e_recorded_emission_proxy.csv`. Reproduce with
`python3 scripts/m4e_recorded_proxy.py`; the input CSV SHA-256 is
`e778de395ee4728af679db042beac59016d6ec781abf9f628b89971e839ebbde`.
The input and its `run.log` are retained alongside the script for review.

The notebook's `eventio.IACTFile` failed on the excluded eventio file with
NumPy **2.3.4**, eventio **2.1.0**, corsikaio **0.6.1**: `TypeError: object
of type 'int' has no len()` in `numpy._core._internal._makenames_list` while
constructing the run-header dtype. No package pins were changed for this.
The Python split's grazing convergence, historical downward failures, and
unadopted performance limit remain open. Proposed observer-direction
instrumentation is described in Plan.md; no external production file changed.
Validation: `TBR_DUMP=/tmp/tbr_m4d_dump.txt pytest -q -rs` reported
**130 passed in 71.08 s**.

### M4f: straight-line geometric proxy blocked by missing coordinates

The 15 m CSV provides `x_m,y_m,z_m` in the telescope plane and
`z_production_m` for emission altitude, but **no emission x/y coordinates**.
The header is generated at `corsika/applications/muon_cherenkov_3d.cpp:1750`;
the telescope-plane hit projection is computed at
`corsika/corsika/modules/cherenkov/Cherenkov.inl:5529`. Altitude alone does
not determine the emission point, so the requested vector from hit to emission
cannot be computed without an extra assumption. Per the reviewer instruction,
no geometric proxy, key counts, binning replay, or timing estimates were
produced. The existing `CHER_DUMP_RAYS` source describes a separate diagnostic
at `corsika/corsika/modules/cherenkov/Cherenkov.inl:5816`; this run did not
save such a file and it was not enabled retroactively. Instrumentation remains
proposed, not approved. The grazing convergence, downward order failures and
performance limit remain open and unadopted. No code tests were run for this
documentation-only finding.
## M5 — the forward inversion (emission point → detector state), no table

The M4 route tabulated the backward ray on a (zenith, observer-altitude) grid and
interpolated along the stored paths.  M5 inverts the problem instead: given where
the photon **is** — emission altitude `h_p` and horizontal coordinate from the
detector `x_p = (R_E + h_p) sin φ` — and the detector altitude `h_obs`, it returns
the arrival state from the regularized spherical quadrature directly.  There is no
table, no interpolation node set and no branch table; the accuracy reference is
`ExactTracer`, photon by photon.

Everything below is measured on the same machine and the same photon record.
Nothing under `corsika/` was touched.

### What was built

* **Three monotone branches** in one root-find variable `x` (φ increases in `x` on
  each): (1) emission above the detector, direct sight line, `x = θ ∈ [0, 90]`;
  (2) emission above the detector reached *after a perigee*, `x =` perigee depth
  below the detector, `[0, h_obs − H_GROUND]`; (3) emission below the detector,
  `x = 180 − θ`.
* **One regularized leg** per branch leg: the integrable `1/√(r − r_turn)`
  singularity is removed by `t = √(d + a²) − a`, `d = t(t + 2a)`, the same
  substitution the reference cell uses for the exponential profile.
* **The stable difference `Δu` for the *primary spline*** — the one piece the
  reference cell did not have:
  `u(h_low + rise) − u(h_low) = rise + f·[(N_hi − N_low)·r_hi + N_low·rise]`,
  so no two Earth-sized numbers are ever subtracted.  Its error is visible only at
  the tracer-comparison level (`|δs| ≤ 8.7 mm` over the whole record).
* **The API**: `forward_state(h_obs_km, h_p_km, x_p_km)` →
  `(theta_sight_deg, theta_emit_deg, s_m, L_opt_m, ok, phi_rad)`, vectorized over
  photons.  `forward_lookup_check.npz` keeps every key the earlier cells read and
  adds `solver`, `table_polish_steps`, `table_nodes`, so the error-map cell and the
  timing cell run unmodified.

### The control: the exact-tracer photon record

Sampling modes: `"angular"` (uniform launch direction), `"log"` and `"linear"`
(chord-inverted target positions, `x` log-uniform / uniform).  The target draw was
verified as a predictor only: `|x_end − x_target|` median 9 m, 95th 9.9 km,
max 34.4 km — the stored point is always the exact landing, never the request.

| check | value |
|---|---|
| photons | 2 000 (plus 300 / 400 / 20 000 subsets) |
| reciprocity: forward re-trace back to the detector | median 2.06e-5 m, **max 1.9e-4 m** |
| `|r_end − (R_E + h_target)|` | **≤ 4.8e-5 m** |
| Bouguer-invariant drift | relative ≤ 1.6e-9; absolute ≤ 2.0e-3 m |
| tracer cost | 6.32–6.37 ms/photon |
| termination statuses observed | `ok`, `ground` only |

Two traps recorded for reuse: a turned (perigee) ray crosses the detector radius
**twice**, so a reciprocity check must use `record_all=True` with
`crossing_nearest()` — the first crossing is not the detector; and the ground/turn
boundary at `h_obs ≈ 3 km` sits at ≈91.2–91.5°, so "below the horizon" is not the
same as "hits the ground" (5 of 300 angular photons launched below the horizon
turned above it and reached the top).

### Gate: forward lookup vs the exact tracer

Pre-registered wording: *every photon in the record is answered with a sight zenith
inside 1e-2 deg, a path length inside 1 cm, and an emission point recovered inside
1 cm, at ≥10× the speed of `ExactTracer` on the same photons.*

Result: **pass** at `SOLVER="brent"`, `TABLE_POLISH_STEPS=30` — 20 000/20 000
photons answered, 0 refused, 20× the tracer.

### Accuracy, 20 000 photons (`SOLVER="brent"`, cap 30)

| quantity | 50th | 95th | max |
|---|---|---|---|
| sight zenith at the detector `|δθ|` (µrad) | 0.00058 | 0.073 | 2.29 |
| local zenith at the emission point (µrad) | 0.00057 | 0.048 | 0.247 |
| geometric path length `|δs|` (m) | 8.4e-6 | 4.5e-4 | **8.7e-3** |
| optical path `|δL_opt|` (m) | 2.7e-5 | 3.5e-3 | 0.041 |
| equivalent position `s·δθ` (m) | 1.0e-5 | 0.022 | 2.60 |

Split by class: 16 742 photons emitted above the detector (θ 95th 0.095 µrad,
`s` 95th 3.7e-4 m), 3 258 below it (θ 95th 0.005 µrad, `s` 95th 1.1e-3 m).

The straight chord from the same emission points, for scale: `|δθ|` 114 / 1997 /
5882 µrad and `s·δθ` 2.78 / 661.8 / 6750 m.  The quadrature is better for **100 %**
of photons, by ≈5.7e3 (median ratio) to ≈1e10 (max ratio).

Reading of the two tails, recorded because they set the interpretation:

* `|δs|` max 8.7 mm is the solver's own resolution — the centimetre target is met
  at every photon, including the grazing tail.
* `s·δθ` max 2.60 m is **not** a solver error: it is the residual difference
  between the quadrature and `ExactTracer` where `dφ/dθ → 0`.  It is unchanged by
  the sweep cap (1.19 µrad max at cap 30 and at cap 22 on the 400-photon subset),
  which is the test that distinguishes it from a resolution limit.

### Speed, and what the speed costs

| configuration | photons | µs/photon | `|δs|` max (m) | fallbacks |
|---|---|---|---|---|
| `brent`, cap 30, `x_tol` 9e-8 deg | 20 000 | **318** | 8.7e-3 | 1 |
| `secant` (pre-brent polish), cap 8 | 20 000 | 222 | 0.836 | ≈3 700 |
| `bisect`, 30 sweeps | 400 | 471 | 8.3e-3 | 0 |
| straight chord | 20 000 | 0.066 | — | — |
| `ExactTracer` (reference) | 20 000 | 6 373 | — | — |

Two facts govern the cost, both measured on the 400-photon record:

* **The tolerance is not the cost driver.**  `SOLVE_XTOL_DEG` 9e-8 → 1e-4 → 1e-3 deg
  gives 472 → 485 → 484 µs while `|δs|` max goes 6.5e-3 → 7.7 → 37.9 m.  The sweep
  count is set by the sweep **cap**, because the safeguarded interpolation shrinks
  the retained bracket by at most 25 % per sweep (not the factor two claimed in the
  first draft of the comment; corrected in the code).
* **Lowering the cap is not free.**  cap 30 / 22 / 16 / 12 gives 472 / 426 / 587 /
  664 µs with `|δs|` max 0.0065 / 0.05 / 0.53 / 0.27 m and 1 / 1 / 237 / 393
  fallbacks: below ≈22 the residual safety net sends about half the photons to the
  full-bracket bisection, which costs more than letting the iteration finish.  The
  cheap knee is **cap 22** — 426 µs, `|δs|` ≤ 5 cm, 1 fallback.
* Quadrature nodes: 24 → 16 changes nothing measurable (θ max 1.19 → 1.19 µrad on
  the 400-photon record); 12 nodes costs 3.8 µrad; 8 nodes and below is
  bisection-limited (386 / 730 / 766 µrad independent of the node count).  **16
  nodes is free.**
* The measured numpy floor at centimetre accuracy is ≈230 µs/photon.  Per sweep the
  work is ≈15 temporaries of shape (N, 24) plus two spline evaluations, i.e. ≈90 %
  array overhead, which is the basis of the compiled-implementation projection
  below (proposal only, not implemented).

### The conditioning law

`δs ≈ δpos ≈ s · δθ`.  All three tolerances are one tolerance, and the binding one
is the path length at the longest path:

| `SOLVE_XTOL_DEG` | `δs` at `s` = 1.4e6 m | sweeps from the ±2° bracket |
|---|---|---|
| 9e-8 | 2.2 mm | ≈28 |
| 4e-7 | 9.9 mm | ≈26 |
| 1e-5 | 250 mm | ≈20 |

Consequences recorded as findings:

1. "1e-2 deg angle **and** centimetre position" is internally inconsistent: 1e-2 deg
   at `s` = 1.4e6 m is 245 m of position, and 7.3 m at the median path.  Centimetres
   require `δθ` ≤ 4e-7 deg.  The sweep count is only logarithmic in the tolerance,
   so loosening it buys little: this is why no setting reaches 10–100 µs.
2. Near the horizon `dφ/dθ → 0`, so a convergence test written on the φ residual can
   certify a θ that is degrees from the root — observed: 1.5° off with a residual of
   1e-10 rad, and a bias of +565 µrad across the record.  Every tolerance in the
   shipped code is therefore stated in `x` (bracket width), with the residual test
   weighted by the local bracket slope.
3. The same conditioning explains why the θ tail cannot be removed by iterating
   harder: it is a model-versus-tracer difference, not a stopping rule.

### Solver variants measured

| solver | bracket source | 400-photon cost | fallbacks (of 400) |
|---|---|---|---|
| `bisect` | full `[0, x_max]` (90°) | 471 µs | 0 |
| Illinois / secant from the full bracket | — | not usable | — |
| `brent` (chord predictor ±2°) | straight chord | 452 µs | **1** |
| `secant` (chord predictor, cap 8) | straight chord | 297 µs | 77 |
| `table` predictor ±1°, 6×24×21 nodes | cached θ grid | 8 781 µs | 347 |

Findings:

* **Standalone Illinois/secant from the 90° bracket is not usable.**  Bisection is
  optimal per sweep in θ; the interpolation's own convergence test then certifies
  wrong answers near the horizon.  Measured on the record: 95th 4 600 µrad, max
  47 mrad, bias +565 µrad — worse than the straight chord in the tail.
* **The chord predictor is sound.**  In the diagnostic over the whole record the true
  sight zenith lies *inside* the ±2° bracket for every photon (0 misses in 400); on
  the 20 000-photon run the residual net fired once (0.005 %).  The chord's own error
  is at most 5 882 µrad (0.34°), so the predictor only has to place the bracket, never
  to be accurate.
* **The Brent/Dekker safeguard removes the failure mode.**  Accepting an
  interpolation step only when it lands in the inner half of the bracket takes the
  fallback count from 77 to **1** per 400 photons and improves `|δs|` max from
  0.023 m to 0.0065 m at the same time.  Its guarantee is a 25 % shrink per sweep.
* **The `table` predictor is correct but not yet profitable** at 6×24×21 nodes with a
  ±1° bracket: 347 of 400 photons fall back, and the build adds ≈0.4 s.  It needs a
  finer grid (raise `TABLE_N_PROD` / `TABLE_N_Q`, e.g. 40/41) before it competes.
  The pure-table mode (`TABLE_POLISH_STEPS = 0`) is the fastest of all but its
  accuracy is set by the grid and is not yet at centimetre level.

### Three-way comparison: table lookup, exact tracer, forward inversion

Measured per milestone on the same host.  Sources are named in the last column
because the three rows were **not** measured on one common photon sample.

| method | speed per photon | position | direction (sight zenith) | path length / time | source |
|---|---|---|---|---|---|
| **old table** (M4, original frozen arrays) | 170.1 µs median, 183.2 µs p95 — cached zenith; 207.3 µs median, 224.6 µs p95 — new zenith | worst 5.3 cm at the hardest cells (×5.4 the gate); ≤ 1.0 mm worst accepted over the 990-cell set | passes both branches; worst independent 2.5e-4 µrad (grazing) | raw Δt worst 0.178 ns, which is the `n·Δρ∥/c` crosstalk of the 5.3 cm (5.3 cm / c = 0.18 ns); τ within 0.99–1.01 | M4a, M4b-2s, M4c |
| **old table, split candidate** | 370.8 µs median, 386.4 µs p95 — cached; **276.8 ms median, 1.188 s p95 — cold / new zenith** | 19.3 mm worst (grazing 91° / 119.9 km), 26.7 mm (direct 86.2° / 119.9 km) against the MP control | passes both branches | Δt 5.3e-3 ns worst (2q); τ passes | M4b-2s, M4c |
| **exact tracer** (`ExactTracer`) | 6.32–6.37 ms | reference (0 by definition) | reference | reference | M2, M5 record |
| **forward inversion** (M5, `brent` cap 30) | **318 µs** (222 µs at cap 8, `|δs|` max 0.84 m; 452 µs at 400 photons) | emission point is an **input** (exact); diagnostic `s·δθ` = 1.0e-5 / 0.022 / 2.60 m (50/95/max) | 0.00058 / 0.073 / 2.29 µrad | 8.4e-6 / 4.5e-4 / **8.7e-3 m** geometric; 2.7e-5 / 3.5e-3 / 0.041 m optical | M5 |
| straight chord (scale reference) | 0.066 µs | — | 114 / 1997 / 5882 µrad | — | M5 |

**What is comparable, and what is not.**

* **Position.**  The table *reconstructs* the emission position from (θ, h_obs), so its
  position column is a real reconstruction error.  The inversion *takes* the emission
  position as its input, so its column is the direction error times the path
  (`s·δθ`) — a diagnostic, not a reconstruction.  Asked for a position, the inversion
  returns its input exactly.
* **Speed.**  The table's *cached* lookup is ≈1.9× faster per photon than the inversion
  (170 µs vs 318 µs), but it needs a **cold** integration whenever a new zenith
  appears — 276.8 ms median for the split candidate, ≈870× one inversion — and M4b/M4c
  record that its accuracy is grid-limited rather than tolerance-limited.  The
  inversion has no cold case: every photon costs the same 318 µs, and its accuracy is
  set by `SOLVE_XTOL_DEG`.
* **Direction.**  The table stores a per-path direction and interpolates it, hence its
  2.5e-4 µrad residual; the inversion computes it per photon and its 2.29 µrad tail is
  the model-versus-tracer difference near the horizon, not solver resolution (cap 22
  gives the same tail).
* **Path length / time.**  Only the inversion and the tracer are directly comparable
  (8.7 mm vs 0).  The table stores optical path and raw time, and its worst raw Δt is
  itself the crosstalk of its position error, not an independent timing error.
* **Samples differ.**  The table rows are on the M4 control grid (990 cells, production
  model); the inversion row is on the M5 20 000-photon record (primary model).  A
  head-to-head on identical photons has not been run — that is the first task of M5b if
  the reviewer wants the comparison to be like-for-like.

The decision model built on these numbers — cost per photon versus direction reuse, and
the M5b/M5c acceptance criteria — is in `Plan.md` §M5, *Decision block: inversion versus
the table*.

### What the table never had to face

| M4 wall | status in M5 |
|---|---|
| node-count convergence ladder (M4b-2) | absent — no node grid |
| between-height interpolation order (M4b-2l … 2n) | absent — no interpolation |
| sea-level gap / critical angle (M4b-2c/2d) | absent — the ground enters only as the perigee bound |
| 91.62° horizon singularity (M3) | absorbed by the branch split, not tabulated |
| grazing convergence floor and per-cell order (M4c) | replaced by an explicit bracket tolerance in `x` |
| table-versus-table control (M4a–M4e) | replaced by photon-by-photon comparison to `ExactTracer` |
| recorded-hit replay blocked by missing coordinates (M4f) | unchanged — still blocked, but no longer on the critical path |

### What is NOT done

* no compiled implementation (numba `njit` + `prange`, or C++): the 5–10× single-thread
  and 30–100× threaded figures are projections from the measured per-sweep overhead,
  not benchmarks;
* `τ` and `L_opt` are not validated with extinction on (`USE_EXTINCTION = False` here);
* the `table` predictor is not yet tuned to centimetre level;
* no shower-level integration test;
* the reviewer question "does the production C++ need the sight zenith θ at all, or
  only `s`, `L_opt` and the arrival time?" is open — only θ is expensive;
* no new pass/fail threshold is introduced beyond the gate wording above, which is
  proposed for reviewer approval.

## M5b — the like-for-like head-to-head (table, tracer, inversion on identical photons)

Four reviewer decisions were taken on 2026-12-17 before this run (`Plan.md` §M5, *Reviewer
decisions*): θ is not required on the production path (the photon's direction is an input, so
`sin θ = p/u(h_obs)` is arithmetic); `L_opt ≤ 3 cm` at every photon with geometric `s` to cm up
to 200 km and the position gate dropped; τ to 1 % with the extinction-on record deferred to
M5f; and no compiled port until M5b shows the inversion is at least as accurate as the table.

### Provenance

* `random_photons_exact.npz` — **100 000** photons, seed 20261217, `sampling_mode="log"`,
  model `primary [spline denom=3.0, analytic dN/dh, 50 file nodes]`, `h_ground = 1.5 km`,
  `USE_EXTINCTION = False`, one worker, 798 s (written 2026-12-17 15:27).
* `forward_lookup_check.npz` — regenerated 15:33 on the same record with `solver="brent"`,
  24 nodes, cap 30: **303 µs/photon, |δθ| max 2.33 µrad, |δs| max 8.05 mm, 0 refusals**.  This
  is the configuration the M5 sections quote (the earlier on-disk file held the secant/cap-8
  run, which is why its 221 µs / 0.84 m numbers did not match the documents).
* One host, one model, one photon sample.  The M4 990-cell control grid (production model) is
  used nowhere in M5b.  Nothing under `corsika/` was touched.

### Domain audit: the record is not the shape a table takes

| property | value |
|---|---|
| photons | 100 000 |
| distinct `h_obs` | **100 000** (uniform 3.0000–3.1000 km) |
| distinct `h_p` | 100 000 |
| distinct θ | 99 913 |
| emission above the detector | 83 826 |
| emission below the detector | 16 174 |
| `h_p` ∈ [1.5, 3.5) km (below M4's lowest stored height) | 19 268 |
| `h_p` > 119.9 km | 23 |
| ended on the ground | 1 443 |

The table's observer altitude is a **build** input (`BackwardTable.r_obs`), not a query axis:
one table serves one `h_obs`.  Answering this record's own (θ, h_obs) pairs therefore needs
**one cold build per photon** — measured in stage B.  That is a property of the M5 record
(which deliberately samples `h_obs` across a band), not of production, where one build serves
the run and is cached on disk (29.5 s / 214 MB, `corsika/applications/README_CHERENKOV.md`
§13.2).

### Stage A — the two inversion shapes on all 100 000 photons

| method | µs/photon | refusals | `\|δs\|` 50/95/max [m] | `\|δL_opt\|` 50/95/max [m] |
|---|---|---|---|---|
| inverse (position → θ, `brent` cap 30) | 398.3 | 0 | 8.5e-6 / 4.7e-4 / **8.05e-3** | 2.7e-5 / 3.3e-3 / **0.0406** |
| leg, 24 nodes (**the M5 setting**) | **18.0** | 0 | 2.5e-5 / 0.123 / **16.8** | 3.2e-5 / 0.12 / **16.8** |
| leg, 64 nodes | 51.4 | 0 | 2.0e-5 / 1.0e-3 / 0.13 | 2.0e-5 / 1.0e-3 / 0.129 |
| leg, 128 nodes | 101.3 | 0 | 1.9e-5 / 1.2e-4 / 0.0459 | 1.9e-5 / 1.2e-4 / 0.0458 |
| leg, 8 equal panels × 24 nodes | 130.2 | 0 | 1.9e-5 / 8.4e-5 / 0.0631 | 1.9e-5 / 8.2e-5 / 0.0629 |

Angles (inverse, vs the tracer): `|δθ|` 0.0006 / 0.070 / 2.33 µrad, `|δθ_emit|` 0.0006 / 0.046 /
0.259 µrad — the M5 numbers reproduced on the larger record.  `theta_from_invariant` (the one
line that replaces the root find) reproduces the tracer's launch zenith to 2.5e-10 µrad at the
median once the turned/below branches are resolved as `180 − θ`.

**The finding that reframes M5.**  The M5 validation's "`|δs|` ≤ 8.7 mm" is a property of the
*inverse*: solving θ from `x_p` matches φ, and matching φ absorbs the quadrature's error into
θ.  Given the same θ — the production shape, which is what the C++ asks — the M5 default of
24 nodes is **16.8 m** off at the worst photon (2 000× worse than the inverse's number), and it
converges only slowly: 64 nodes 0.13 m, 128 nodes 0.046 m, 8×24 panels 0.063 m.  The
reviewer's `L_opt ≤ 3 cm` gate is **not met by any measured configuration**; the best is 4.6 cm
at 128 nodes over the full record.

Mechanism (measured, not inferred): the regularised integrand's scale is
`a = √(margin/u′)`, and near the horizon `margin = 2u sin²((θ−90)/2)` can be ~1e-4 m, so `a` is
centimetres while the leg spans 1e4–1e6 m — the Gauss nodes never resolve the region `t ≲ a`.
At the worst photon (index 3390, θ = 89.785168°, `h_p` = 63.98 km) the error is a *common
relative* error of **1.376e-5 in both φ and s**, it is unchanged by the sweep cap (so it is not
a solver issue), and a fresh `ExactTracer` trace reproduces the record bit-for-bit (0.000000 m
in `x_p`, `s` and `L_opt`), which is what makes the quadrature the culprit.  Splitting the leg
at the model's spline knots was tried and is **worse** (1 550 m at 4 nodes/panel, 120 m at 16),
so knot alignment is not the cause; the equal-panel and high-node families both converge,
slowly, from ~1e-5 relative.


### Stage B — the table at each photon's own (θ, h_obs, h_p)

Configuration: `BackwardTable(model=primary, extinction=<abscissa table>, n_p=500,
heights=[h_p])`, built **per photon** at that photon's own observer altitude, so the
comparison is exact in all three inputs and the build is excluded from the per-photon cost
(the gate wording).  The extinction table is loaded **only** because the table's `_slab_v`
uses its slab boundaries as *panel splits*: without it the table integrates each leg as a
single 8-point Gauss panel and is 1.56 m off at *any* `n_p` (measured on photon 2736).  Φ, L
and L_opt do not involve α, so this changes nothing physical; M4 built its tables with the
extinction table loaded for the same reason.

| quantity | 50th | 95th | max |
|---|---|---|---|
| cold build per table [s] | 9.75 | 27.09 | 30.35 |
| warm lookup [µs] | 186.2 / 196.5 (two runs) | 306.4 | — |
| position `\|ΔE\|` [m] | 1.54e-4 | 0.121 | **4.34** |
| central `\|Δφ\|·r_p` [m] | 1.53e-4 | 0.121 | 4.34 |
| geometric `\|δs\|` [m] | 3.1e-5 | 3.4e-3 | **0.026** |
| optical `\|δL_opt\|` [m] | 3.1e-5 | 3.4e-3 | **0.026** |
| direction [µrad] | 0 | 0.0211 | 0.674 |
| answered / refused | **210 / 0** | | |

Reading, on identical photons — **and the correction of an earlier draft of this section**: the
table's 26 mm was a maximum over these 210 photons, while the leg's 16.8 m / 46 mm are maxima
over all 100 000, so the two were not comparable (the repo's own rule: do not close a gate by
mixing samples).  On the **same 210 photons**:

| method | `\|δs\|` 50/95/max [m] | `\|δL_opt\|` max [m] | position [m] | direction [µrad] |
|---|---|---|---|---|
| table, `n_p=500`, per-photon build | 3.1e-5 / 3.4e-3 / **0.026** | 0.026 | **4.34** (reconstructed) | 0.674 |
| leg, 24 nodes (the M5 default) | 2.8e-5 / 0.188 / 3.95 | 3.94 | exact (input) | θ_emit 0.002 |
| leg, 64 nodes | 2.2e-5 / 1.3e-3 / 0.032 | 0.032 | exact | " |
| leg, **128 nodes** | 1.8e-5 / 1.8e-4 / **0.0013** | 0.0013 | exact | " |
| leg, 256 nodes | 1.8e-5 / 4.4e-5 / **0.00017** | 0.00017 | exact | " |

So the table wins only against the **unconverged** 24-node leg.  At 128 nodes the production leg
is **20× more accurate on path length** (1.3 mm vs 26 mm), ~300× on direction, and exact on
position where the table reconstructs it and is 4.34 m off.  The table's length accuracy is bought
with ~50 panels × 8 nodes ≈ **400 000 integrand evaluations per photon** (9.75 s), against 128
evaluations for the leg; its advantage is *amortisation*, which this record — 100 000 distinct
directions and observer altitudes — does not provide.

Three further readings:

* the table's **direction is analytic from p** (`sin ψ = p/q(r)`), so its residual is 0 at the
  median and 0.674 µrad at worst — but it *inherits* the table's Φ error, because the local frame
  at E is rebuilt from the reconstructed position, so it is not an independent accuracy test;
* the table's **angle is weaker than its length for near-vertical rays**: the worst position error
  (4.34 m at θ = 1.14°, h_p = 61.8 km) has `|δs| = 1.1e-5 m`, i.e. a Φ error of 6.8e-7 rad.  The
  record is not at fault — a 64-node quadrature reproduces that photon's `x_p` to 3.5e-7 m — so
  the table's Φ interpolation is;
* the cost of that configuration is one **9.75 s cold build per photon** (95th 27 s) plus ~190 µs
  per lookup, against the inversion's 18–111 µs with no build at all.  For this record the table
  needs 100 000 builds; in production one build serves the run and is cached on disk
  (29.5 s / 214 MB).

*(The direction column was inflated by 206 265× in the first run of this script — degrees
multiplied by 3600·10⁶ instead of π/180·10⁶.  The values above are the corrected ones; the
`|Δφ|·r_p` and `|ΔE|` columns never depended on the conversion.)*



### Stage C — the table's own node convergence on the record's photons

Three photons spanning the emission altitudes, each with its own per-photon build
(`heights=[h_p]`), errors against the tracer:

| photon | n_p | build [s] | lookup [µs] | `\|ΔE\|` [m] | `\|δs\|` [m] | `\|δL_opt\|` [m] |
|---|---|---|---|---|---|---|
| idx 57384, h_p 3.50 km | 100 | 0.31 | 264.9 | 0.2748 | 0.2748 | 0.2748 |
| | 200 | 1.19 | 393.1 | 0.0603 | 0.0603 | 0.0603 |
| | **500** | 2.24 | 287.8 | 9.13e-5 | 9.13e-5 | 9.14e-5 |
| | 1000 | 3.89 | 270.8 | 7.96e-5 | 7.96e-5 | 7.96e-5 |
| idx 42133, h_p 18.90 km | 100 | 2.70 | 293.7 | 2.46e-4 | 2.56e-4 | 2.56e-4 |
| | 200 | 4.54 | 323.7 | 1.52e-3 | 1.56e-3 | 1.56e-3 |
| | **500** | 10.38 | 274.9 | 4.65e-5 | 4.65e-5 | 4.65e-5 |
| | 1000 | 19.52 | 302.5 | 4.86e-5 | 4.89e-5 | 4.89e-5 |
| idx 19078, h_p 119.90 km | 100 | 6.19 | 254.7 | 0.1637 | 0.1661 | 0.1661 |
| | 200 | 11.30 | 244.2 | 0.01047 | 0.01061 | 0.01061 |
| | **500** | 26.57 | 266.5 | 3.22e-5 | 3.74e-5 | 3.68e-5 |
| | 1000 | 52.85 | 291.3 | 1.71e-5 | −1.24e-5 | −1.30e-5 |

Reading:

* at `n_p = 500` the table is at **0.03–0.09 mm** and doubling to 1000 does not improve it
  (0.0913 → 0.0796 mm; 0.0465 → 0.0486 mm; 0.0374 → −0.0124 mm).  **No order is observable**,
  which is M4c's floor-limited verdict reproduced on the record's own photons with the primary
  model.  The floor here (~5e-5 m) is the table's own quadrature/interpolation floor;
* the build cost scales with `n_p` **and with the leg length**: 0.31 s (3.5 km, 100 nodes) to
  52.85 s (119.9 km, 1000 nodes);
* the lookup cost is flat at **244–393 µs** — interpolation, independent of `n_p`.

### Stage D — the production-shape table (10 stored heights, between-height lookup)

| photon | build [s] | lookup [µs] | `\|ΔE\|` [m] | `\|δs\|` [m] | `\|δL_opt\|` [m] |
|---|---|---|---|---|---|
| idx 201, h_p 19.90 km | 121.00 | 2161.6 | 2.56e-5 | 2.91e-5 | 2.91e-5 |
| idx 54237, h_p 5.99 km | 121.30 | 2147.9 | 2.94e-5 | −2.91e-5 | −2.91e-5 |
| idx 99637, h_p 55.48 km | 122.55 | 2126.0 | 1.98e-3 | 1.98e-3 | 1.98e-3 |

With M4's ten stored heights (3.5 km … 119.9 km) a photon at an arbitrary `h_p` goes through
`_lookup_between_heights`: ten sub-lookups plus one `integrate`, which is why the warm lookup
costs **2.13–2.16 ms** — 11× the stored-height case and ~117× the production leg at 24 nodes.
Accuracy stays inside the gates (2 mm worst).

### Stage G — the table on the leg's hardest photons (the tail stage B missed)

Stage B's stratified sample did not contain the photons that dominate the 128-node leg's error,
so the tail had never been compared like-for-like.  Stage G takes the ten largest `|δL_opt|` of
the 128-node leg plus the five worst `|δs|` with `s ≤ 200 km`, builds one table per photon (same
configuration as stage B) and prints the table's error beside the leg's at 24 / 64 / 128 / 256
nodes on the same photons:

| idx | h_p [km] | θ [deg] | s [km] | table `\|δs\|` [m] | leg `\|δs\|`: 24 / 64 / 128 / 256 [m] |
|---|---|---|---|---|---|
| 6324 | 21.25 | 85.32 | 191.1 | 1.73e-4 | 9.7e-3 / 2.8e-4 / 1.3e-4 / 4.6e-5 |
| 11993 | 106.25 | 89.76 | 1160.1 | 1.73e-5 | 14.3 / 8.0e-3 / 2.7e-2 / 1.5e-3 |
| 13698 | 27.89 | 83.64 | 198.6 | 1.74e-3 | 5.1e-2 / 4.6e-4 / 1.2e-4 / 3.4e-5 |
| 14253 | 3.00 | 90.00 | 1.1 | 2.19e-3 | 7.6e-5 / 4.5e-4 / 1.6e-3 / 1.4e-3 |
| 27326 | 21.49 | 85.26 | 191.4 | 3.87e-3 | 8.5e-3 / 5.7e-4 / 1.5e-4 / 5.3e-5 |
| 29414 | 103.94 | 89.87 | 1160.6 | 4.4e-6 | 1.52 / 4.5e-2 / 3.1e-2 / 1.6e-3 |
| 35513 | 114.57 | 89.60 | 1187.6 | 5.7e-6 | 4.05 / 3.0e-2 / 2.8e-2 / 7.3e-4 |
| 42686 | 117.89 | 89.66 | 1212.5 | 6.1e-7 | 3.03 / 6.8e-2 / 3.1e-2 / 4.8e-4 |
| 56852 | 117.23 | 89.66 | 1208.6 | 2.0e-5 | 3.36 / 5.6e-2 / 3.0e-2 / 9.4e-5 |
| 63501 | 29.96 | 82.97 | 197.2 | 2.9e-3 | 5.0e-2 / 4.2e-4 / 1.3e-4 / 6.7e-5 |
| 67615 | 105.08 | 89.91 | 1172.2 | 2.4e-5 | 0.36 / 2.0e-2 / 3.3e-2 / 4.3e-4 |
| 69104 | 108.51 | 89.81 | 1179.9 | 1.1e-4 | 14.1 / 2.9e-2 / 3.3e-2 / 9.8e-4 |
| 71924 | 110.43 | 89.99 | 1212.8 | 1.8e-4 | 1.43 / 1.9e-3 / 4.6e-2 / 3.1e-4 |
| 77049 | 107.77 | 89.87 | 1183.4 | 1.3e-4 | 8.27 / 7.8e-2 / 3.1e-2 / 7.1e-4 |
| 80864 | 109.66 | 89.74 | 1177.9 | 1.2e-4 | 14.2 / 0.13 / 2.9e-2 / 9.3e-4 |

On this tail **the table wins**: max 3.9 mm against the 128-node leg's 46 mm (12×) and the
24-node leg's 14.3 m (3 700×).  Only the 256-node leg beats the table there (max 1.6 mm), at
201 µs/photon.

### The complete, sample-corrected comparison

All rows on identical photons, same model; the first two rows are the two samples that were
measured (they are disjoint in the tail):

| sample | leg 24 | leg 64 | leg 128 | leg 256 | table, `n_p=500` |
|---|---|---|---|---|---|
| bulk — 210 stratified photons, max `\|δL_opt\|` [m] | 3.94 | 0.032 | **0.0013** | 0.00017 | 0.026 |
| tail — 15 hardest photons, max `\|δL_opt\|` [m] | 14.3 | 0.13 | 0.046 | **0.0016** | 0.0039 |
| cost [µs/photon, numpy] | 18–20 | 40–56 | 100–111 | 201 | 190–252, plus a 10–18 s build |
| winner, bulk / tail | table / table | leg / table | leg / table | leg / **leg** | — |

Reading: the table beats the leg at 24 / 64 / 128 nodes on the tail and at 24 nodes in the bulk;
the leg beats the table in the bulk from 64 nodes on, and on the tail only at 256 nodes.  **At
256 nodes (201 µs, no build) the leg is better than the table on every photon measured** — bulk
max 0.17 mm vs 26 mm, tail max 1.6 mm vs 3.9 mm.

**Correction (2026-12-17, after the whole-record map).**  An earlier version of this paragraph said
the reviewer's `L_opt ≤ 3 cm` is met "by the table at its best configuration (its floor is
~5e-5 m)".  That is **false on the full record**: the table exceeds 3 cm on **495 of 98 499 photons**
(0.50 %), max **0.736 m**, and every one of them is at `s ≤ 37.4 km` — inside the 200 km qualifier,
so it fails under either reading of the gate.  The claim came from the 210-photon bulk and the
15-photon tail, which were long-leg-biased and contained none of the table's failing regime.  The
leg's own status at 128 nodes likewise depends on whether `L_opt ≤ 3 cm` carries the `s ≤ 200 km`
qualifier (Q5, below): 6 photons fail, **all at `s` = 1 160-1 213 km**.

*(The 256-node numbers here are new; the stage-A table above stops at 128.  The node counts were
chosen before this stage and are not a search for a passing setting: 256 is simply the next
doubling after 128, and it is the first one that clears the tail.)*


### The six figures (`plot/m5b_*.png`)

Each quantity gets its own figure - one 3-panel row `[forward inversion | curve table | which wins]`
per quantity - drawn by the **notebook's own error-map code** (`scripts/m5b_plot_map.py` finds the
error-map cell, executes its definitions and calls `make_comparison_row`).  The 30 x 25 log bins, the
sigma = 0.9 normalised Gaussian smoothing, the log-space upsampling with a 60-level `contourf`, the
grey / black / hatched coverage bins with their legend, the labelled straight-chord sight-zenith
guide lines, the ground and top arcs, the detector marker and the decade-ticked colour bar are the
notebook's, not a re-implementation; only the wording is patched.

| figure | quantity | unit | photons compared | leg better on | median leg / table | max leg / table |
|---|---|---|---|---|---|---|
| `m5b_direction.png` | arrival zenith from each method's own direction output | urad | 84 572 | 18.7 % | 5.0e-10 / 9.9e-10 | 9.0e-6 / **44.1** |
| `m5b_position.png` | arrival position across the detector plane, `\|ds\| * sin(theta_obs)` | m | 98 072 | 94.2 % | 9.5e-11 / 2.0e-5 | **0.0154** / **0.736** |
| `m5b_timing.png` | arrival time, `\|dL_opt\| / c` | ns | 98 852 | 83.9 % | 7.9e-9 / 7.0e-5 | **0.0513** / **2.45** |
| `m5b_path.png` | geometric path `\|ds\|` | m | 98 072 | 94.2 % | 2.2e-10 / 2.2e-5 | 0.0154 / 0.736 |
| `m5b_optical_path.png` | optical path `\|dL_opt\|` | m | 98 852 | 83.9 % | 2.4e-9 / 2.1e-5 | 0.0154 / 0.736 |
| `m5b_lookup_steady.png` | lookup cost with the table **reused** (steady state) | us | 103 499 | **0.0 %** | 225.5 / **154.8** | — |

The rows are on identical photons, so the ratio needs no common-sample logic; the "photons compared"
column is the count where both panels are finite and positive (the direction row loses the photons
whose table direction is exactly zero).  **The statistics are computed on the raw values**, never on
the floored ones - with a floor per panel the floored comparison would be decided by the floors
themselves.  The leg wins the median on every accuracy row and the table wins every photon on cost;
the leg's *worst* case is better on every quantity, by 29-48x.

The direction row is the one where the table is often comparable: its interpolated direction is at
round-off level for most photons that are not exactly zero (median 9.9e-10 urad against the leg's
5.0e-10), and only a tail reaches the 44 urad maximum - which is why the win fraction is 18.7 % while
the maximum differs by four orders of magnitude.

Three presentation choices changed with this set:

* **Each panel has its own colour scale.**  The notebook's `make_comparison_row` builds ONE log norm
  and shares it between the two map panels; on this data the leg's low-error half of the plane is
  ~1e4 below the table's worst case (measured: 377 of 660 occupied bins sat below the shared floor),
  so the shared scale squeezed it into the bottom decade and the clamped bins rendered as one flat
  plateau whose edge follows the bin grid - a carpet of tiles that reads as an artifact rather than
  as a result.  `scripts/m5b_plot_map.py` therefore assembles the row from the notebook's own
  primitives (`bin_stats`, `reachable_bin_mask`, `gaussian_smooth_log`, `_draw_map`, `decorate_axes`,
  `_make_log_colorbar`) with a norm and a colour bar per panel; nothing is re-implemented.
* **The plotting floor is explicit and per panel** (`panel max * 1e-6`, stated in each bar's label).
  It exists only to keep the smoothed log map free of the denormals `contourf` rejects, and the
  printed statistics use the **raw** values, never the floored ones.
* **No tolerance marker or contour**: the notebook's black bar line, its `tol = X` label and the
  magenta contour are all switched off, so the bars span the data.
* **Bigger type**: panel titles 11 pt (wrapped at 56 characters) and in-panel notes 9 pt (wrapped at
  44), which the one-row-per-figure layout makes possible.

The leg is the **256-node** setting throughout - the only one that passes the `L_opt` gate - so every
figure compares the usable configuration rather than the M5 default.

**The reference, named once.**  Every error is measured against the same reference, and it is neither
method under test: the photon record, whose state comes from the tracer
(`random_photons_numba_with_returns.npz`, `trace_backend="numba"`, 105 000 photons = 100 000 base +
5 000 *returning*, primary model, extinction off).  That numba backend agrees with the M2-validated
Python `ExactTracer` on the 100 000 shared photons to **0.16 mm** in path length and **2.2e-6 urad**
in direction - three orders below the smallest error quoted here - so it is a sound reference; unlike
the exact record it does not carry the `p_drift` / landing-radius diagnostics.

**Record and coverage.**  105 000 photons, **103 499** inside the plotted plane (`h_p` 1.6-119.9 km,
`x_p` 1-2000 km): 88 803 above the detector and 14 696 below it, sight zenith 0.50-144.88 deg,
**0 refusals**.  Its table data was rebuilt for this record: **103 499 dedicated builds in 542.9 s** wall on 8
workers (`$SCRATCH/log/map_kp257.log`), each build timed and excluded from the per-photon cost.  Each photon gets a dedicated table at its own `(theta, h_obs, h_p)` (`n_p = 500`,
`heights = [h_p]`, build timed and excluded from the per-photon cost), which is what
`tbr/backward_table_numba.py` makes affordable (1366x measured).

**Plot geometry.**  The vertical axis is the **Cartesian** height `z = r_p cos(phi) - R_E`, the plane
the notebook's own straight-chord guide lines are drawn in; plotting the photons at their radial
altitude instead leaves the cloud and the lines inconsistent by up to 154 km at the grazing tail.

**The forward question.**  Two of the six rows are the *arrival* state: the emission point is the
input and the measured quantity is what the photon does at the detector.  The path error `ds` splits
into `ds * sin(theta_obs)` (**across** the detector plane - the position figure) and
`ds * cos(theta_obs)` (**along** the radius, which appears as the timing figure instead); and the
arrival zenith itself is **arithmetic** from the photon's own direction,
`sin(theta_obs) = p / u(h_obs)` (turned rays: `180 - arcsin`), so the direction figure's leg panel is
the record's own round-trip rather than a quadrature error.  That is the content of reviewer
decision Q1, and it is why the arrival direction has no cost attached to either method.

**The cost figure, and why its verdict depends on the protocol.**  `m5b_lookup_steady.png` plots the
lookup with the table **reused** - 154.8 us from `results/M5b_lookup_bench.csv` - because that is how
a table is used.  The same table costs 262.0 us on its first lookup (a fresh build) and 24.7 ms per
photon when the build is charged to it, so the answer to "which is faster" flips with the protocol:
the leg (225.5 us batched, 1127 us per call) wins on a per-photon-build protocol, the table wins on
reuse.  Against the **compiled** C++ table (0.449 us/photon with its build cached) every Python number
here is 345-55 000x away, which is the number that matters for production.

### Per-photon gate accounting — the canonical record (task #1, 2026-12-19)

`scripts/m5b_gate.py` recomputes the accounting on the map npz the figures are drawn from
(`M5b_table_vs_inversion_numawr.npz`, built from `random_photons_numba_with_returns.npz`:
**103 499** photons in the plane, **5 000** of them returning, **89 265** at `s ≤ 200 km`,
88 803 above / 14 696 below the detector).  Source: `$SCRATCH/log/gate_kp363.log`,
`results/M5b_gate.csv`, `results/M5b_gate_worst.csv`.

| config | `\|δL_opt\|` > 3 cm | of those, `s ≤ 200 km` | max `\|δL_opt\|` | `\|δs\|` > 1 cm | of those, `s ≤ 200 km` | max `\|δs\|` |
|---|---|---|---|---|---|---|
| curve table | **495** (0.478 %) | **495** | 0.736 m | 2 434 (2.35 %) | 2 434 | 0.7358 m |
| leg 24 | 8 969 (8.67 %) | 389 | 19.66 m | 12 008 (11.6 %) | 1 814 | 19.71 m |
| leg 128 | 86 (0.083 %) | **0** | 0.0559 m | 274 (0.265 %) | **0** | 0.0560 m |
| **leg 256** | **0** | 0 | **0.01539 m** | **2** (0.002 %) | 1 | 0.01538 m |

**The table's counts are identical to the 98 499-photon record (495 / 2 434), because its failures
are a property of the base sample** — the 5 000 returning rays add none.  The leg's counts grow,
because the returning rays are new hard cases for it.

**Where each failure lives** (from `M5b_gate_worst.csv`):

| configuration | worst photons | regime |
|---|---|---|
| curve table | all **base**, `h_p` 3.00-3.09 km, θ 89.9-90.0°, `s` 1.1-3.5 km | short, near-horizontal legs just above the detector |
| leg 128 (and leg 24) | all **returning**, `h_p` 107-119 km, θ 90.4-91.1°, `s` 1 296-1 405 km | the far grazing tail |
| leg 256 | no `L_opt` failure; max 0.01539 m | the same returning tail, now 1.9x inside the gate |

So on the canonical record the 256-node leg passes `L_opt ≤ 3 cm` at every photon **with only 1.9×
margin** (15.4 mm against 30 mm, where the 98 499-photon record gave 1.65 mm and 18×) — the margin is
eaten by the returning rays at 107-119 km altitude arriving at 90.4-91.1° after 1 300-1 400 km.  It
still fails `|δs| ≤ 1 cm` on 2 photons (max 15.38 mm, one inside 200 km), and the table fails 54×
more often on `L_opt` (495 against 0) and 1 217× more often on `|δs|` (2 434 against 2).  The two
failure regimes remain disjoint, as on the larger sample.

### Per-photon gate accounting — the original 98 499-photon record

The reviewer's gate (Q2) is `L_opt ≤ 3 cm` (0.1 ns) **at every photon**, geometric `s` to 1 cm up to
≈200 km and unconstrained beyond, the position gate dropped.  A gate of that form has to be quoted as
a **count of failing photons**, not as percentiles: the 95th and 99th percentiles in the rows above
sit far inside tolerance while the verdict is decided by a handful of photons.  Measured per photon on
the whole record (`valid` = 98 499; 87 649 of them at `s ≤ 200 km`):

| config | `\|δL_opt\|` > 3 cm | of those, `s ≤ 200 km` | max `\|δL_opt\|` | `\|δs\|` > 1 cm (total / `s ≤ 200 km`) | max `\|δs\|` |
|---|---|---|---|---|---|
| leg 24 (the M5 default) | 7 738 (7.86 %) | **390** | 16.79 m | 10 624 / 1 816 | 16.83 m |
| leg 128 | **6** (0.0061 %) | **0** | 45.8 mm | 58 / **0** | 45.9 mm |
| leg 256 | **0** | 0 | **1.65 mm** | 0 / 0 | 1.65 mm |
| curve table (Python, `n_p=500`, stored height at `h_p`) | **495** (0.50 %) | **495** | **735.9 mm** | 2 434 / 2 434 | 735.8 mm |

Three things follow.

1. **Only the 256-node leg passes, and it passes everywhere**: 0 failures on both quantities, max
   1.65 mm — 18× inside the `L_opt` tolerance, at 204.9 µs/photon and no build.
2. **The table fails under either reading of the qualifier**: all 495 of its failures are at
   `s ≤ 37.4 km`, well inside 200 km.
3. **Q5 (open, recorded in `Plan.md`).**  Whether the 128-node leg passes depends on whether
   `L_opt ≤ 3 cm` carries the `s ≤ 200 km` qualifier that Q2 attached to the geometric `s` tolerance.
   *Reading A* (it does): 128 nodes passes — 0 failures inside 200 km.  *Reading B* (it does not):
   128 nodes fails by 6 photons, max 45.8 mm, all at `s` = 1 160-1 213 km.  M5c decides which reading
   is binding; both are recorded rather than one being assumed.

**The two failures live in disjoint regimes**, which is why no single sample ever showed both:

| | failing photons | `s` [km] | θ [deg] | `h_p` [km] |
|---|---|---|---|---|
| leg 128 | 6 | 1 160-1 213 | 89.66-89.99 | 104-118 |
| curve table | 495 | **1.1-37.4** | 88.9-90.0 (488 above 89) | **3.00-3.71** |

The leg's tail is the far grazing ray, where the regularised integrand's scale `a = √(margin/u′)` is
centimetres against a leg of ~10³ km.  The table's tail is the opposite corner — a **short,
near-horizontal leg with the emission 0-0.7 km above a 3.0-3.1 km detector** — where its error is
0.736 m on a 1.4 km leg (5e-4 relative) and `δL_opt ≈ δs` to five digits, i.e. purely geometric.  The
map build stores a height at exactly the photon's own `h_p` (`heights=[h_p]`), so this is **not** the
between-height interpolation: it is the table's own path quadrature / regularisation at short
near-horizontal legs.  Stages B, D and G could not have found it: all three sample long legs or the
*leg's* worst photons.  Mechanism check (stage H) below.

Finally, the plotting caveat this accounting makes explicit: the figures bin 30 × 25 and smooth with
σ = 0.9, so a 736 mm error on one photon inside a bin whose mean is ~4 cm does not paint the map red,
and the magenta tolerance contour marks only where a **binned mean** crosses tolerance.  An absent
contour means "never crosses", which is equally true when every photon passes and when every photon
fails — it is not a pass signal, and the per-photon counts above are the evidence.

### Stage H — why the table fails on the 495 (short near-horizontal legs)

`scripts/m5b_stage_h.py` rebuilds 12 of the 495 (spread over the error range) plus 3 controls from
the same corner that already pass, at `n_p` = 500 / 1000 / 2000 / 4000, with the map's own
configuration (`heights=[h_p]`, primary model, extinction off), so the only variable is the table's
path-node count.  `results/M5b_stage_h.csv`.

| idx | `h_p` [km] | θ [deg] | `s` [km] | `\|δL_opt\|` n_p=500 | 1000 | 2000 | 4000 | leg 128 = 256 |
|---|---|---|---|---|---|---|---|---|
| 63345 | 3.05 | 89.9692 | 1.4 | **7.36e-1** | 2.68e-2 | 2.98e-3 | 5.3e-5 | 2.2e-5 |
| 23168 | 3.07 | 89.8934 | 5.5 | 1.31e-1 | 1.32e-2 | 1.28e-4 | 4.8e-6 | 2.1e-5 |
| 58541 | 3.10 | 89.7391 | 14.4 | 7.94e-2 | 4.81e-4 | 2.52e-5 | 5.9e-6 | 8.4e-6 |
| 66082 | 3.35 | 89.2913 | 24.1 | 4.30e-2 | 7.39e-4 | 8.05e-5 | 2.2e-5 | 1.5e-5 |
| 65862 | 3.33 | 89.5780 | 32.1 | 3.01e-2 | 1.31e-3 | 7.67e-5 | 3.3e-5 | 3.6e-5 |
| *control* 86432 | 3.37 | 89.4149 | 26.6 | 2.998e-2 | 2.76e-3 | 8.6e-5 | 2.6e-5 | 1.9e-5 |
| *control* 11823 | 3.70 | 89.0362 | 34.8 | 2.989e-2 | 1.14e-3 | 8.7e-5 | 2.2e-5 | 2.6e-5 |

The `idx` column is the row in `random_photons_exact.npz` — the photon the row is about.  An earlier
version of this table printed the photon's *position in the map sample* instead (≈900 rows low,
since the sample drops the ground-blocked photons), so those indices named a different photon if
looked up in the record; the errors were never affected (the `(θ, h_obs, h_p)` always came from the
sample).  `scripts/m5b_stage_h.py` now takes the azimuth from the matching record row and asserts
the round-trip `rec["end_h_km"][idx] == h_p` before running.

Convergence over the 12 failing photons, max / median `|δL_opt|` [m]:

| `n_p` | max | median |
|---|---|---|
| 500 | **7.36e-1** | 4.53e-2 |
| 1000 | 2.68e-2 | 2.10e-3 |
| 2000 | 2.98e-3 | 1.17e-4 |
| 4000 | **5.3e-5** | 1.8e-5 |

Reading.  **The 495 are a node-budget failure of the table's own path quadrature, not a structural
limit.**  The error falls monotonically, by four to five orders over an 8× node increase, and the
three controls — chosen to pass at `n_p=500` by design, max 2.999e-2 — converge on exactly the same
ladder, so this is one mechanism seen on both sides of the 3 cm line rather than a pathology of the
failing set.  The absolute error grows as the leg shortens (736 mm at 1.4 km, 30 mm at 32 km, i.e.
the *relative* error ~1/s²): the table's node layout is built for the long leg and under-resolves
the short near-horizontal one.

Two consequences.

* The table's failure here is **fixable** — `n_p = 4000` reaches 53 µm — but not free: the build
  cost scales with `n_p` (0.037 s → ~0.3 s per dedicated table at 8× the nodes), and it is the same
  knob that would have to be paid on every build, including in production.
* On these photons the inversion's leg is already converged at **128** nodes (8.4e-6 to 4.0e-5 m,
  identical at 128 and 256) — 10³–10⁴× better than the table at its benchmark `n_p = 500`, and
  10⁴× inside the tolerance.  So the regime where the leg loses (the far grazing tail, 6 photons)
  and the regime where the table loses (this one, 495 photons) are disjoint — and the leg's is the
  smaller and the cheaper of the two.

### The cost rows

The lookup cost is `m5b_lookup_steady.png`, and the reasoning behind its verdict is in
*The cost figure, and why its verdict depends on the protocol* above; the per-photon build
cost and the compiled C++ yardstick are in the table that follows.

### The build cost, and the numba kernel

`tbr/backward_table_numba.py` compiles the per-node quadrature (`njit` + `prange`) that
`BackwardTable._build_values` runs in Python.  The table object — lookup, between-height
correction, refusal rules — is unchanged; only `direct` / `grazing` come from the kernel, and
`tests/test_m5b_numba_build.py` pins the two builds together (max relative difference 4.2e-16 on
`direct`, 5.0e-16 on `grazing`: summation order only).

| table | python build | numba build, steady state |
|---|---|---|
| `n_p=100`, `n_h=2` | 2.26 s | — |
| `n_p=500`, `n_h=2` | 11.70 s | **0.009 s (1361x)** |

Both branches are compiled: `build_values_numba` fills `direct` / `grazing` of a `BackwardTable`,
`build_values_numba_downward` fills `values` of a `DownwardTable` in `quadrature_mode="legacy"`
(the adaptive `scipy.integrate.quad` path stays Python-side and the function refuses it).
`tests/test_m5b_numba_build.py` (7 tests) pins both against the Python builds: max relative
difference 5.5e-16 on `direct`, 5.2e-16 on `grazing`, and 1e-9-level agreement on the downward
`values` and its lookups.

The first call in a fresh process pays ~0.8-1.6 s of JIT / cache load; with `cache=True` that is
once per process.  Three further things matter when a dedicated table is built per photon, all
measured: `NUMBA_NUM_THREADS=1` in the workers (the kernel uses `prange`, so 16 workers x 16 threads
on 16 cores is *slower* than 16 x 1 — 19 ms vs 28 ms per job), a pool `chunksize` above 1, and
`which` in `_quadrature` so each table piece computes only the leg it stores (the build median fell
47 -> 33 ms, p95 137 -> 91 ms).

Measured effect: the full-record map run — **98 499 dedicated builds, both branches — took 444.5 s**,
364.7 s of it table builds, against 28.6 min for a 974-photon upper-branch-only run before the
kernel; and the per-photon table build in the M5b head-to-head falls from 10-25 s to **0.037 s
median**.  That is what turns the M5b' gate in `Plan.md` (the whole 10^5-photon record, one build
per photon) from a multi-day job into a seven-minute one.

### Cost table — every yardstick named


| route | per photon | source |
|---|---|---|
| C++ `traceCurvedGround` (table + integration) | **0.449 µs** | corsika README §13.2 |
| C++ `CurvedRayTable` bare lookup | 0.32 µs | " |
| C++ telescope-plane table lookup | 2.5 µs | " |
| C++ legacy exact curved trace (mu = 0.5) | 16.74 µs | " |
| C++ table build (once per configuration, cached on disk) | 29.5 s / 214 MB | " |
| inversion, **inverse** (position → θ, numpy, brent cap 30) | 411.6 µs | M5b stage A |
| inversion, **production leg**, 24 nodes | **18.3 µs** | M5b stage A |
| inversion, leg, 64 / 128 nodes / 8×24 panels | 52.7 / 110.9 / 132.5 µs | M5b stage A |
| inversion, leg, **256 nodes** | **201 µs** | M5b stage G / map |
| inversion, leg, **one photon per call** (24 / 128 / 256 nodes) | **981 / 1 037 / 1 127 µs** | `M5b_lookup_bench.csv` |
| table, per-photon build (cold) | **10.0–12.4 s** (95th 27–29, max 30–69) | M5b stage B / map |
| table, warm lookup at a stored height | 196–252 µs first lookup / **155 µs steady state** | M5b stage B / map, bench |
| table, production shape (10 heights, between-height) | build 121–216 s, lookup **2.15–3.26 ms** first / **2 968 µs** steady | M5b stage D, bench |
| `ExactTracer` (python) | 6373 µs | Result.md M5 |

### Test state

**150 passed, 5 skipped** (2026-12-19T12:08:26-07:00, `$SCRATCH/log/suite4_kp363.log`).  Six of the
tests pin the figure labelling (`tests/test_m5b_plot_labels.py`), one the stage-H index round-trip
(`tests/test_m5b_stage_h.py`), the rest the M5b protocol, module-vs-notebook, numba-build and
photon-record checks.  `scripts/m5b_gate.py` has **no unit test** - its numbers are checkable
through `results/M5b_gate.csv`.

### What M5b settles, and what it does not

Settled:

1. **θ is not needed on the production path** (decision 1).  `forward_state_leg` takes the same
   input as the table's `lookup` and returns the same physical outputs with **one leg and no
   root find**, at 18 µs/photon (numpy) — 22× cheaper than the inverse's 412 µs and 11× cheaper
   than the table's between-height lookup.  `theta_from_invariant` reproduces the tracer's
   launch zenith to 2.5e-10 µrad (median).
2. **The M5 24-node quadrature is not converged, and the M5 "8.7 mm" was an artifact of the
   inverse's freedom to move θ.**  The production shape needs ≥128 nodes (45.8 mm worst) and it is
   the **256-node** leg that clears the reviewer's `L_opt ≤ 3 cm` at every photon: 1.65 mm worst,
   **0 failures of 98 499**.  At 128 nodes the verdict depends on Q5 — 0 failures inside
   `s ≤ 200 km`, 6 (max 45.8 mm, all at `s` > 1 100 km) beyond it.
3. **The table and the leg trade places depending on the sample.**  On the bulk (the 210
   stratified photons) the 128-node leg is 20× better on path length (1.3 mm vs 26 mm); on the
   15 hardest tail photons the table is 12× better (3.9 mm vs 46 mm), and only the **256-node**
   leg beats it there (1.6 mm vs 3.9 mm).  At 256 nodes (201 µs/photon, no build) the leg is
   better than the table on every photon measured, in both samples.  The table's costs: a cold
   build per observer altitude (10.0 s median on kp064, 18.1 s on kp108; 95th 27–47 s),
   196–252 µs per stored-height lookup and 2.1–3.3 ms between heights (both node-dependent).
   Its production advantage remains the compiled constant factor (0.449 µs with the build cached)
   and amortisation across photons that share a direction.
   **On the whole record the table does not meet the gate either**: 495 photons (0.50 %) exceed
   3 cm, max 0.736 m, all at `s ≤ 37.4 km` — short near-horizontal legs with the emission 0-0.7 km
   above the detector, a regime none of the earlier samples contained (*Per-photon gate
   accounting*).  So the accuracy comparison is not "the leg still fails where the table passes":
   at 256 nodes the leg passes where the table fails — on the worst photon by 447×, on the count by
   495 to 0, and at the same time as the table's own failing corner is untouched by the leg.
4. **The cost model must be rebuilt on the C++ yardstick.**  The C++ table is 0.449 µs/photon
   with a 29.5 s / 214 MB build cached on disk, so an 18 µs numpy leg is ~40× *slower* than the
   table it would replace; the inversion's case is memory, no build, no refusal classes, no grid
   floor and tolerance-driven accuracy — **not speed**.

Open at the end of M5b:

* τ and the group index with extinction on are evaluated separately in **M5f** below.
* the **downward branch** is now measured in the map figure (14 696 below-detector photons, sight
  zenith to 144.88 deg): 0 refusals, table `|dE|` ≤ 0.53 mm and inversion `|ds|` ≤ 0.050 mm, at
  0.004 s median per dedicated build.  What is *not* exercised is the adaptive (`scipy.integrate.quad`)
  downward mode and the downward between-height correction — both used only when a query height
  is not one of the stored heights;
* any compiled implementation — deferred by decision 4 until the accuracy case is made;
* the leg's convergence fix: the diagnosis is the unresolved scale `a = √(margin/u′)`; neither
  more nodes nor knot-aligned panels reach 3 cm cheaply, and a graded grid in `t` is the
  candidate (**proposed, not measured**).

## M5f — extinction and group optical path

The validation replays the 105,000 canonical photon geometries at 400 nm with the
primary atmosphere and the CHASM MODTRAN extinction table. Dispersion gives
`f_phase = 1` and `f_group = 1.0825` at this wavelength, so the M5b trajectories
also serve as the geometry control. The phase index determines bending. The
group index weights the 256-node timing integral. The 64-node extinction rule
integrates geometric distance separately in each 1 km extinction slab, where
the extinction coefficient is constant, and the atmosphere is transparent above
the table's last height at 50 km.

`scripts/m5f_extinction.py` compares the lookup with radial quadrature in
`sqrt(r − r_turn)`, with boundaries at both extinction slabs and spline knots.
The script spot-checks that reference with Cartesian `ExactTracer` and evaluates
the two pieces of each returning ray separately at the reference perigee. It
reports counts for the full record, the M5b plotting plane, and each ray branch.
The gates are 1% relative optical-depth error and 3 cm absolute group
optical-path error. The validation job is reproducible with
`sbatch Test_Backward_Ray/slurm/m5f_extinction.sbatch` from the repository root.
The per-photon NPZ stores `prediction` and `reference` in column order
`(s_m, L_group_m, tau)`.

**CHPC result, 2026-12-19.** Job `33342446` ran on `kp259`. Every ray
passed both gates, with zero refusals. The branch counts classify actual
trajectories, so the 5,001 perigee paths include one ray from the base sample.

| Sample | Photons | τ failures | Worst relative τ error | Group-path failures | Worst group-path error |
|---|---:|---:|---:|---:|---:|
| Full record | 105,000 | 0 | 3.96e-7 | 0 | 15.44 mm |
| M5b plotting plane | 103,499 | 0 | 3.96e-7 | 0 | 15.44 mm |
| Direct above the observer | 83,825 | 0 | 5.85e-9 | 0 | 1.636 mm |
| Returning through a perigee | 5,001 | 0 | 3.96e-7 | 0 | 15.44 mm |
| Downward to the source | 16,174 | 0 | 1.29e-8 | 0 | 0.0113 mm |

All 5,001 returning rays also passed when the two pieces were evaluated
separately and summed. The largest sum residuals were 8.26 mm in group path
and `1.79e-7` relative in τ. On 41 Cartesian RK spot checks, the independent
radial reference agreed within 0.0492 mm in group path and `5.82e-6` relative
in τ. The largest physical group-versus-phase path difference on the full
record was 9.27 m, or about 30.9 ns.

Sources are `results/M5f_extinction.csv` and the CHPC scratch files
`log/tbr_m5f_33342446.out` and `tbr/M5f_extinction_33342446_batch.npz`.
The same job finished with 152 tests passed and 5 skipped.

## M5e — telescope-plane impact replay

The calculation starts at the photon emission point with its propagation
direction. The telescope plane is specified by its center and normal in
Earth-centered coordinates. Regularized M5 quadrature follows the ray in
its propagation plane. It finds the first forward telescope intersection
before the ground or atmosphere top, then reports the impact, direction,
geometric path, and group optical path. The crossing search uses the
conserved phase-index invariant and includes both legs of a returning ray.
An analytic curvature bound certifies monotonic signed distance to the
plane. Cases outside that bound receive an explicit ambiguous status for
the general tracer.

The reference integrates the Cartesian ray equations with DOP853 and a
plane event. Both calculations use the primary spline atmosphere. The
15 m disk classification compares the full impact against the recorded
center on the same plane. The pre-existing group optical-path limit is
3 cm. Impact errors and coverage are reported alongside the aperture
comparison.

### Shifted-plane control

On CHPC `kp363`, Slurm steps `33341378.4` and `33341378.9` tested 768 photon geometries, 256
each on the inward, turning, and outward branches. The control planes were
tilted 25° and moved 100 m forward or backward along the arrival direction.
Their disks were centered to put the intended crossing 1 cm inside or
outside the aperture. The reference confirmed 384 inside and 384 outside.

| Quantity | M5e versus Cartesian reference |
|---|---:|
| Crossing disagreements | 0 / 768 |
| Aperture disagreements | 0 / 768 |
| Worst impact difference | 0.149 mm |
| Worst group optical-path difference | 0.0217 mm |
| Worst direction difference | 0.00284 µrad |

Orthogonally projecting the sphere endpoint onto these deliberately
shifted telescope planes misclassified 384 rays. The maximum separation
between the sphere endpoint and the curved-ray plane crossing was
100.0001 m. Straight propagation from emission misclassified 355 rays.
The results are in `results/M5e_control.csv`. The per-ray archive is
`$SCRATCH/tbr/M5e_control_33341378.npz`.

### Recorded shower replay

The existing `CHER_DUMP_RAYS` diagnostic recorded each accepted photon's
emission position, direction, wavelength, and telescope center and normal.
The capture used the installed CORSIKA 8 executable in exact curved-plane
mode with an 88° zenith, 270° azimuth, 2,944 m observation level, and the
15 m dish from the M4d run. Dispersion was enabled and the comparison uses
each ray's own wavelength. The recorder writes accepted bunches, so this
sample measures replay agreement for those bunches. The shifted-plane
control above exercises both sides of the aperture boundary.

The pilot capture, CHPC job `33342718` on `kp312`, used bunch size 100 and
wrote 321 paired hit and emission records. All 321 had matching crossing
and aperture decisions. The worst M5e difference was 2.59 µm in both
impact and group path. The Cartesian reference and the CORSIKA recorded
impacts differed by up to 37.5 µm. The summary is
`results/M5e_shower_pilot.csv`.

Two archived CORSIKA cases from `testCherenkovImpactController.cpp`,
`kProdRays` rows 676 and 677, extended this check to geometric paths of
120.65 km and 117.23 km. On `kp363`, the M5e impacts agreed with the
same-atmosphere Cartesian reference to 0.59 µm and 1.69 µm, respectively.

The full capture used bunch size 5. CORSIKA completed in 581.2 s and wrote
6,229 accepted bunches. CHPC replay step `33341378.10` on `kp363` found
zero crossing disagreements, zero aperture disagreements, zero ambiguous
rays, and zero group-path failures. The worst impact and group-path
differences were both 2.77 µm. The largest difference between the Cartesian
reference and the recorded CORSIKA impact was 35.5 µm. The straight-ray
calculation placed three of these recorded hits outside the disk.

The capture wrapper returned 127 after I edited it while it was running.
The post-capture shell command overwrote the text log. The CORSIKA completion
summary in `hits/summary.yaml` and CHPC audit step `33341378.11` verify
completion and confirm each emission row matches the corresponding recorded
position and wavelength in the hit CSV.

The summary is `results/M5e_shower.csv`. The full capture is in
`$SCRATCH/tbr/m5e_capture_33341378_2/` and the per-ray replay in
`$SCRATCH/tbr/M5e_shower_33341378.npz`. Run the capture with
`sbatch Test_Backward_Ray/slurm/m5e_capture.sbatch` from the repo root.
Submit the replay on CHPC with `slurm/m5e_replay.sbatch` and the
`--capture`, `--output`, and `--summary` paths. The regression suite
on `kp363` finished with 155 tests passed and 5 skipped.

## Fixed CORSIKA 8 telescope geometry benchmark

`tbr/geometry.py` reproduces the telescope center, basis, forward
straight-plane crossing, and circular aperture used by
`muon_cherenkov_3d.cpp` and `Cherenkov.inl`. The angular defaults inherit
the shower's pointing. The telescope Z offset is measured from the
observation level. Given a selected correction track, the center moves to
the track's forward intersection with the original plane. The aperture
accepts points on the rim. The C8 curved precheck and outward-ray cut are
recorded independently of the M5 and Cartesian crossing results.

`scripts/c8_telescope_benchmark.py` samples a single fixed disk and
randomizes launch range, wavelength, and direction within a cone around
the pointing axis. It traces backwards from targets in the two aperture
edge bands, inside the disk, and outside the disk. The fifth class points
away from the plane. This deliberately balanced record tests decisions
near the aperture and includes reference no-crossings. Each method receives
the same world-coordinate emission states and plane. The reference and M5
use the primary spline over the selected sea-level to 100 km test domain,
with dispersion enabled for the random 300–900 nm wavelength band.

In the first seed 517 run, two outside-aperture rays generated invalid M5
paths near a turning point. At the closest Gauss nodes, subtracting two
refractivity values could overwhelm the tiny radial rise and collapse
the quadrature denominator. Using the midpoint derivative at submillimetre
rises recovered the two reference impacts to 0.04 µm and 0.34 µm and added
a regression for both rays.

On CHPC `kp363`, step `33341378.16` reran the full benchmark and a
second, offset and re-centered telescope at 90° zenith and 35° azimuth.
Both disks had a 15 m radius. The nominal setup used the 2,944 m observation
level and 88°/270° pointing from the earlier shower replay.

| Random record | Rays | Plane crossings | Aperture hits | M5 crossing / aperture disagreements | Worst M5 impact error | Worst M5 group-path error |
|---|---:|---:|---:|---:|---:|---:|
| Nominal, seed 517 | 5,000 | 4,000 | 2,000 | 0 / 0 | 0.169 mm | 0.106 mm |
| Offset and re-centered, seed 518 | 1,000 | 800 | 400 | 0 / 0 | 0.0863 mm | 0.0278 mm |

The C8 pre-cuts rejected none of the reference hits in these samples.
Straight projection alone disagreed with the curved reference aperture
decision on 1,287 nominal rays and 249 offset rays. The randomized
near-rim cases make these counts a benchmark stress test.

Summaries are `results/C8_telescope_random.csv` and
`results/C8_telescope_offset.csv`. The shared per-photon inputs and
reference results are in the CHPC scratch archives
`tbr/C8_telescope_random_517.npz` and `tbr/C8_telescope_offset_518.npz`.
The regression suite on the same node finished with 161 tests passed and
5 skipped.

### M4 replay on the fixed C8 telescope records

`scripts/m4_telescope_replay.py` tests the same M4 table configuration as
the M5b comparison. The observer sphere is at the C8 observation level
of 2,944 m for both records. Each photon gets a table built at its exact
emission height and wavelength with 500 angular nodes per piece.
The upper direct and grazing pieces use `BackwardTable`. The lower
direct piece uses the Numba build of the legacy `DownwardTable`.
This isolates angular interpolation and gives M4 the exact height as a
stored node.

The impact parameter comes from the photon launch state. The adapter
rotates that state's propagation frame by the table's central angle and
reconstructs the observer-sphere position and direction. It chooses the
closest predicted sphere crossing by the absolute straight continuation
estimate, then uses the Cartesian tracer from that predicted state to
the telescope plane. The continuation is signed and uses the photon's
group index. An unavailable sphere or a below-observer ray emitted
toward its perigee is a coverage gap. The replay uses the same frozen
Cartesian reference and M5 predictions.

CHPC step `33341378.18` on `kp363` tested all 6,000 photons. M4
returned a plane impact for 4,652 of the reference's 4,800 crossings.
Both methods agreed on all 1,200 non-crossings.

| Record | Photons | M4 unserved crossings | M4 aperture disagreements on answered rays | M4 group-path errors over 3 cm | Worst M4 impact | Worst M4 group-path error |
|---|---:|---:|---:|---:|---:|---:|
| Nominal, seed 517 | 5,000 | 120 | 84 | 94 | 0.490 m | 8.57 cm |
| Offset, seed 518 | 1,000 | 28 | 5 | 16 | 0.409 m | 10.32 cm |

Of the 148 unserved crossings, 58 cannot intersect the observation sphere
in the forward direction and 90 start below it while heading inward. Those include 62
reference aperture hits. The 89 incorrect aperture decisions on answered
rays comprise 48 false hits and 41 false misses, all near the aperture
rim. All 89 and all 110 group-path failures came from the direct M4 piece.
The 67 grazing and 1,609 downward-piece answers matched every aperture
decision in these samples. The longest signed continuation in magnitude
was 18.06 km. The largest residual from the landed point to the plane was
`1.68e-11 m`. M5 answered all 4,800 reference crossings and matched every
crossing and aperture decision, with a maximum impact error of 0.169 mm.

The frozen records cover **11.45 m–63.21 km** in emission altitude and
**80.06°–97.79°** in plane arrival zenith, measured for the reversed
photon direction relative to the local outward vertical. The reverse
emission zenith spans **77.68°–101.55°**. These are random ranges around
the two selected telescope pointings. The older M4 sphere controls used a
separate 0°–92° zenith grid and ten tabulated source heights between
3.5 and 119.9 km.

Source: `results/M4_telescope_replay.csv` and
`$SCRATCH/tbr/m4_telescope_replay/`. Slurm step `33341378.20` audited
the frozen row IDs and the branch breakdown. The CHPC regression suite
finished with 164 tests passed and 5 skipped.

## Detector-plane scan for M4 / M5 routing

The scan rotates the C8 telescope plane to each of 202 nominal sight
zeniths from 0° to 100°. The full grid uses 1° increments. The horizon
grid uses 0.1° from 85° to 96° and adds 89.95° and 90.05°.
The 42 production heights run from 25 m to 119.9 km and include off-node
queries, M4 stored heights, and extra samples around the observation
sphere. Each view uses a 15 m disk at 2,944 m, three wavelengths
(400, 550, and 700 nm), and transverse offsets of 0, +14.99, and −15.01 m
along telescope Y. The sampled ray direction at the plane is along the
pointing axis. An atmosphere-limited view can have no crossing or two
distinct crossings at a production height.

The reference traces in Cartesian coordinates with DOP853 and locates
the production heights on each monotone radial leg. It integrates
optical depth by multiplying the length inside each extinction slab by
that slab's coefficient. The M4 path uses one shared 500-node table per
wavelength, the historical stored height grids, and signed continuation
from the predicted sphere state. M5 integrates group path and optical
depth through its own detector-plane impact. A smoke run exposed a
loss of radial margin precision just before the M5 turn at 90°.
Anchoring the inward margin at perigee stabilized that calculation and
was checked on a ray from 119.9 km at the lower edge of the aperture.

The eligibility test uses every reachable ray in a cell. It requires
matching the reference aperture decision and limits of 1 cm impact,
0.01° direction, 0.1 ns group arrival time, and 1% relative optical
depth. The absorption-probability map shows the absolute error in
`1 − exp(−τ)` in percentage points. Travel-path errors are diagnostic.
Timing uses the median of two warmed scalar CPU measurements per ray
and excludes construction. The routing map requires the entire M4
detector-plane calculation to be faster on every paired sample.
Only these sampled angles, heights, wavelengths, and aperture offsets
are qualified by the map.

### Completed scan on CHPC

Slurm step `33341378.28` on `kp363` traced **43,198 reachable rays**
across **4,857 reachable cells** of the 8,484-cell grid.

| Routing result | Cells | Sampled rays |
|---|---:|---:|
| M4 met all limits and was faster on every matched sample | 3,508 | 31,534 |
| M5 passed where M4 had a coverage gap | 1,258 | 10,845 |
| M5 passed where M4 failed an accuracy or aperture check | 91 | 819 |
| No reachable sample | 3,627 | 0 |

M5 matched every aperture decision and met all four error limits
on all 43,198 rays. Its maximum errors were **2.56 mm** in impact,
**5.59e-7°** in direction, **2.56 mm** in geometric travel path,
**0.00855 ns** in arrival time, **0.0000169%** in relative optical depth,
and **0.00000294 percentage points** in absorption probability.
Among the 33,737 rays M4 answered, 761 exceeded the impact limit,
99 exceeded the timing limit, and 40 changed the aperture decision.
All answered M4 rays met the direction and optical-depth limits.
These per-ray counts can overlap.

M4 qualified in **72.2% of reachable tested cells**. In those cells the
median of the per-cell median end-to-end speedups was **6.72×**.
The corresponding median cell times were 0.468 ms for the cached M4
sphere lookup, 4.64 ms for M4 through the plane, and 31.7 ms for M5
through the plane. These are warmed scalar Python CPU timings, and the
grid is deliberately denser at the horizon. Production throughput
requires a workload-weighted C++ benchmark.

The qualified band is broad at many heights. For example, at 50 km
M4 qualified at the sampled points from **7°–89.8°** and
**90.2°–91.6°**. The **89.9°–90.1°** samples at that height use M5
because M4 cannot serve every plane ray there. The tested heights
between the 2.9 km lower table edge and the 3.5 km upper table edge
also use M5. At 250 m and 2.9 km, M4 qualified at all sampled angles
from **91.7° to 100°**. At high production altitudes, the low-zenith
strip goes to M5 due to M4 accuracy failures.

The eight `hybrid_*.png` files are in `plot/`, with
`hybrid_routing.png` showing the combined rule. The cell summary is
`results/Telescope_hybrid_cells.csv` and the per-ray archive is
`$SCRATCH/tbr/Telescope_hybrid_scan.npz`. The scan and the 168-passed,
5-skipped regression run used CHPC compute nodes.

## M7 — M4 cull, C8 transport, and M5 fallback

**In progress as of 2026-12-20.** See
[M7 in Plan.md](Plan.md#m7--m4-cull-c8-transport-and-m5-fallback).
The C8-on-Trinity comparison, M4 upgrade, graded M5 layout,
cull-safety test, and end-to-end speed benchmark remain to be run.
The 2026-12-19 M4/M5 routing scan above is the historical comparison.

| Subtask | Results to record | Status |
|---|---|---|
| M7a | Fork header revision, standalone wrapper, synthetic 4.2 mm reproduction, and matched atmosphere inputs | In progress: synthetic reproduction and profile smoke checks complete; matched geometry validation pending |
| M7b | M4_old and M4_new worst errors by region from the N and 2N builds, with cull-margin evidence | Pending |
| M7c | Graded layouts against the 256-node M5 baseline on the 103,499-photon M5b gate sample | Pending |
| M7d | Plane accuracy and refusals for C8, M4_old, M4_new, and M5 on the canonical 105,000-photon record and the separate 98,499-photon exact cross-check | Pending |
| M7d | Realistic Trinity hit/miss cull confusion matrices, δ scan, and cull fractions by segment and photon | Pending |
| M7d | End-to-end runtime and M5 fallback share by zenith against pure 256-node M5, with language and build recorded | Pending |

The binding gate is **`|δL_opt| ≤ 3 cm` at every distance**. Acceptance
also requires **zero false cull rejections** and a **measured speedup at
every tested zenith**. Record dated run provenance, test-suite totals,
and repository status with the eventual results.


### M7a preliminary standalone C8, 2026-12-20

On CHPC compute node `kp375`, Slurm job `33401233`, GCC 8.5.0,
`-O3 -std=c++17`, the copied active fork header reproduced the independent
2 m RK4 reference test: **4.2472857 mm** worst sphere-impact error and
**0.0150668 ns** maximum time error. Of 400 seeded rays, 366 were hits and
34 were refused as grazing; there were no reference failures. The worst ray
had `h=81626.3159286102 m`, `mu=0.00021193692022695242`; the accepted input
hash was `afd1dfd1951587e9`. The [per-ray record](results/M7a_synthetic_20261220.csv)
includes the refusals. The C8 accuracy statement applies only to its answered
rays and is a sphere-impact result, not the M7d plane or optical-path gate.

The [standalone copy and driver](c8_standalone/README.md) record the fork
revision and header hashes, expose all C8 result fields and refusal statuses,
and use the bench's primary and production profiles. A fixed 3 km sphere
smoke check with the same 100 recorded launch vectors yielded 97 hits, one
grazing refusal and two beyond-critical refusals for each profile
([primary](results/M7a_primary_smoke_20261220.csv),
[production](results/M7a_production_smoke_20261220.csv)). The input records
have varying observation altitudes: these results establish connectivity only,
not matched-geometry accuracy. The primary spline is sampled to the C8 10 m
log-linear grid; its between-node values, derivatives, and above-grid policy
are not identical to the smooth primary reference. Exact geometry, profile
approximation error, plane continuation, and full-sample comparisons remain
open. M7b–M7d remain pending; no cull safety, strict 3 cm, or end-to-end
speed claim follows from this check.

The regression suite was rerun in this compute job after these changes:
`168 passed, 5 skipped` in 80.62 s. The two copied headers match the active
fork files byte for byte. Within `Test_Backward_Ray`, `Plan.md` and `Result.md`
were already modified at that handoff; the standalone sources, scripts, and
three CSV records were new and untracked at that time. They were subsequently
committed in `295b15a`. Changes elsewhere in the repository were already
present and were left untouched.

### M7a follow-up — provenance and preliminary profile diagnostics, 2026-12-20

Code base: `295b15a0e3e6fb8a82b0fb4f1aa6910c60cf54bc`. All new
measurements below were run on CHPC node `kp375` in job `33401233`.

**Record identity.** `scripts/m7_record_provenance.py` used
`random_photons_numba_with_returns.npz`, `random_photons_exact.npz`, and
`/scratch/general/vast/u1520754/tbr/M5b_table_vs_inversion_numawr.npz`;
[its output](results/M7_record_provenance_20261220.csv) confirms that the
105,000-row canonical record contains 103,499 rows in the plotted plane,
whose indices match the map exactly. The exact record contains 100,000 rows;
98,499 are inside the same plane. Those 98,499 indices match the canonical
base indices; the remaining 5,000 plane rows are the added canonical samples.
The cut is `1.6 <= end_h_km <= 119.9` and
`1 <= end_x_meridian_km <= 2000`. Both records' `reached` flags are true
for all their respective rows. The canonical record has 105,000 distinct
observation heights. The exact file is therefore not itself a 98,499-row
file, and the 98,499 count must not be used as its full-file size.

**Conflict with the new handoff.** It says the 256-node baseline on this
103,499-row subset had never been run. The existing M5b accounting above
records such a run. Reading the existing map's `leg_dL_m` and `leg_nodes`
in this session gave maximum absolute error `0.015387485327664763 m` and
zero errors above 0.03 m for that subset. This is an inspection of stored
results, not a new 256-node run. The new handoff's 1.5 cm graded-layout
acceptance is stricter than the existing 3 cm gate. The handoff also calls
ExactTracer DOPRI5: `tbr/exact_tracer.py` uses RK4, while
`ref/dp5_ref.cpp` is the separate Dormand–Prince reference. The current C8
header has an inward block for emission below the observer; nevertheless,
the requested M7 route excludes sight zeniths above 90 degrees. These
distinctions do not change the requested routing decision.

**Sampled refractivity comparison.** `scripts/m7a_profile_compare.py` used
`atmprof6.dat` (SHA-256
`a8dd36d0036bfd474bc271393d2b7710f015fd4ab9440463df2d17c547390f9e`)
and the bench primary model, comparing the smooth spline with the C8
10 m log-linear model through the bench's C++-matching RI implementation.
At 36,000 sampled heights, including cell sides and model endpoints,
the largest sampled `|Δn|` was `9.9999579516810827e-11` at 119,990 m;
the largest sampled `|Δ(dn/dh)|` was `2.7090341746026375e-08 /m` at
0 m, where the primary clamps its derivative and the C8 RI helper returns
the first-cell slope. These are sampled maxima, not rigorous full-domain
bounds. See [sample CSV](results/M7a_profile_sample_20261220.csv).

For six selected rows of `random_photons_numba_with_returns.npz`, the same
script traced each launch to its recorded arrival plane with SciPy RK45
(Dormand–Prince 5(4)) on each model. For row 41670, the landing difference
was 0.006364270520367721 m with `rtol=2e-12`, `atol=2e-10`, and maximum
step 1000 m; it was 0.0017357187778990145 m at `2e-13`, `2e-11`, 500 m,
and 0.0003442210746451164 m at `2.3e-14`, `2e-12`, 250 m. The
[initial](results/M7a_profile_rays_20261220.csv),
[tight](results/M7a_profile_rays_tight_20261220.csv), and
[tighter](results/M7a_profile_rays_tighter_20261220.csv) CSVs include
all selected rows. The result is **not converged** and does not isolate the
physical resampling effect. No continuous-error bound is established.

**One matched-sphere diagnostic.** `scripts/m7a_one_ray.py` used the same
record's row 41670, the primary profile exported by
`scripts/m7a_export_profile.py`, the unmodified standalone C8 driver
compiled with GCC 8.5.0 `-O3 -std=c++17`, and a primary-model DOPRI5 plane
reference. The observation altitude is 3081.540456313826 m. C8 and the
reference both answered; the measured plane-impact difference was
0.0011116804770143693 m and the signed optical-path difference was
-0.000289104733383283 m. Straight continuation was 0.6360968593152365 m;
a separate DOPRI5 continuation from the C8 sphere state differed by
3.725297976795626e-09 m in landing position and
-3.3306690738754696e-16 m in optical path for this ray.
[Diagnostic CSV](results/M7a_one_ray_20261220.csv). This single answered
ray is below the 3 cm threshold; it does not establish gate A for either
record or bound the unconverged profile effect.

**Open questions and remaining work.** Full matched-geometry C8 runs,
pass/fail/refusal counts and gate A: **NOT RUN**. Every observation height
is distinct, while the shipped table is built for a single sphere, so the
existing wrapper would rebuild a table for each ray. Inside the sandbox,
`sinfo` reports `Invalid user for SlurmUser slurm` and scratch is read-only;
an escalated `sinfo` invocation successfully listed the CHPC partitions.
Converge the profile-only reference and implement a full-run harness and
a viable compute-node scheduling/build strategy before interpreting the
full comparison. M7c, the cull dataset, M7b and M7d: **NOT RUN**,
because M7a and gate A are unfinished and the requested stage order applies.

Further refinement of the same profile-only diagnostic, using the same
script and record on 2026-12-20, gave a row-41670 landing difference of
`2.0408102835725743e-05 m` with a 10 m maximum step and
`3.1394000647063245e-05 m` with a 5 m maximum step, both with
`rtol=2e-13` and `atol=2e-11`. See the
[10 m](results/M7a_profile_rays_step10_20261220.csv) and
[5 m](results/M7a_profile_rays_step5_20261220.csv) per-ray records.
Their difference remains visible; these are diagnostic estimates, not a
rigorous bound on the profile effect or a replacement for the full gate.

The regression suite was rerun on 2026-12-20 on `kp375` after the new
scripts were written: **168 passed, 5 skipped, 0 failed**. The new request
also permits M7c in parallel with M7a but requires stage order and stop gates;
this follow-up applies the conservative stage order and has not run M7c.

### M7c corrected-rule scan, 2026-12-20

The scan used commit `54f2d96728375561ac2618a8814839de25641a5d`,
`scripts/m7c_graded_gate.py`, the primary model, and the records
`random_photons_numba_with_returns.npz` and `random_photons_exact.npz`.
It selected each record's plotted-plane subset using the M5b cut and compared
raw optical path with the optical path recorded for that same row. All results
below were computed on CHPC node `kp311` in job `33402910`.

Both datasets were used to choose the breakpoints, so these are **in-sample**
results, not an independent validation. The schedule is 64 nodes for reference
path `s < 203.9782898936028 km`, 128 for
`203.9782898936028 <= s < 493.79694699397237 km`, and 256 otherwise. The
schedule was chosen so no lower-node candidate in either dataset exceeded
3 cm or 1.1 times that dataset's newly measured 256-node maximum. This uses
reference path length to select nodes; a practical predictor available before
transport and its effect on this gate remain **NOT RUN**.

| Record and subset | Rows | Answered | Fail > 3 cm | Refused | Ref-fail | 256-node max | Graded max | Mean nodes | Node-count ratio |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Canonical plotted-plane | 103,499 | 103,499 | 0 | 0 | 0 | 0.0021820738911628723 m | 0.0021820738911628723 m | 77.60090435656383 | 0.30312853264282746 |
| Exact plotted-plane | 98,499 | 98,499 | 0 | 0 | 0 | 0.001646480755880475 m | 0.0017406633123755455 m | 74.45972040325283 | 0.29085828282520637 |

The corrected numerical rule passes for both tested subsets: zero >3 cm and
worst error at most 1.1 times the freshly measured baseline of that subset.
The ratio is a node-count estimate only; wall-clock cost was **NOT RUN**.
[Gate CSV](results/M7c_graded_gate_20261220.csv). This does not establish a
speedup or the behavior of a deployable path-length selector.

**Baseline discrepancy audit.** The older saved canonical map reports a
256-node maximum of 0.015387485327664763 m, different from the new run.
`scripts/m7c_map_audit.py` used that map, the canonical record, and the
historical implementation from the parent of `36a2165`. At map row 103517,
the historical implementation reproduced the saved signed error
`0.015387485327664763 m`; the current implementation gave
`-2.936841337941587e-05 m` on the identical inputs. Commit `36a2165`
changed the implementation, including the near-turning-point `_u_rise`
calculation; the audit establishes the version dependence for this row, not
that a particular code change alone accounts for all differences. See
[audit CSV](results/M7c_saved_map_audit_20261220.csv).

Regression suite on 2026-12-20, before the M7c checkpoint commit:
`168 passed, 5 skipped, 0 failed` on `kp311`.

### M7a DOPRI5 reference convergence, 2026-12-20

On CHPC `kp311`, job `33402910`,
`scripts/m7a_profile_compare.py` traced the same six selected rows from
`random_photons_numba_with_returns.npz` using SciPy RK45 (DOPRI5) for both the
smooth primary atmosphere and its C8-style 10 m log-linear sampling. The
starting repository commit was `54f2d96728375561ac2618a8814839de25641a5d`;
the profile comparison script was extended in this run to save each model's
landing coordinates. `scripts/m7a_compare_convergence.py` compares coordinates
for the same row and model across the two levels, rather than comparing the
magnitudes of the profile differences.

The refinement sequence `(rtol, atol, max_step_m)` was `(1e-9, 1e-8, 1000)`,
`(1e-10, 1e-9, 100)`, `(1e-11, 1e-10, 10)`, then `(1e-12, 1e-11, 1)`.
The [100 m vs 10 m comparison](results/M7a_convergence_compare_1_2_20261220.csv)
failed the 0.1 mm criterion for the grid model of row 41670; its change was
0.00014427885098568038 m. The
[10 m vs 1 m comparison](results/M7a_convergence_compare_2_3_20261220.csv)
passed for all six rays in both models. Its largest change was
0.00002202581255458634 m, also row 41670 on the grid model. The selected
reference settings are **`rtol=1e-12`, `atol=1e-11`, `max_step=1 m`**.
This is a six-ray convergence check, not an error bound on every ray or a
C8 gate. The per-level CSVs are `results/M7a_convergence_level{0,1,2,3}_20261220.csv`,
with corresponding sampled-profile summaries.

Regression suite on 2026-12-20, before the reference-convergence checkpoint:
`168 passed, 5 skipped, 0 failed` on `kp311`.

### M7a height-bin study and gate harness, 2026-12-20

`scripts/m7a_height_bins.py` used the six canonical rows in
`results/M7a_convergence_level3_20261220.csv`, the unmodified standalone C8
table, the primary profile from `scripts/m7a_export_profile.py`, and the
converged DOPRI5 settings above. It ran on CHPC `kp311`, job `33402910`,
using the code base `bbfddb1` plus the new script. For each upper-edge bin,
it compared a straight continuation from C8's sphere state with a DOPRI5
continuation from that same state to the recorded arrival plane. It reports
both position and phase optical-path differences. These measurements isolate
the continuation for six sampled rays, not the total C8 error.

| Width | Sampled rays | C8 refusals | Continuation failures | Maximum landing difference | Maximum optical-path difference | Both < 1 mm for every sampled ray |
|---|---:|---:|---:|---:|---:|---|
| 100 m | 6 | 0 | 0 | 0.6924745557905324 m | 0.00010574211228231434 m | no |
| 10 m | 6 | 0 | 0 | 0.1856520673781124 m | 0.000014680719687021337 m | no |
| 1 m | 6 | 0 | 0 | 0.0007293188907505176 m | 0.0000000035329321690369397 m | yes |
| 0.1 m | 6 | 0 | 0 | 0.000012868103666628688 m | 0.000000000007325695605686633 m | yes |

The widest tested width that passes this sampled criterion is **1 m**. The
[per-ray CSV](results/M7a_height_bins_20261220.csv) and
[summary CSV](results/M7a_height_bins_summary_20261220.csv) retain all outcomes.
Six rays cannot establish a full-domain continuation bound; the full gate must
still be measured, and a >3 cm answered photon stops gate A.

`scripts/m7a_gate_batch.py`, `slurm/m7a_gate.sbatch`, and
`scripts/m7a_gate_collect.py` implement one upper-edge metre bin per record
and Slurm array task, converged forward DOPRI5 plane reference, separate
refusals/ref-failures, incremental per-bin output, and a shared STOP marker
for any answered >3 cm result. `tests/test_m7a_gate_batch.py` checks the
answer/refusal/reference-failure accounting. A canonical-row-41670 smoke run
using the 3082 m bin on `kp311` in job `33402910` returned a C8 hit and
reference hit, with landing error `0.0007094574751607724 m`, signed optical
error `-0.00015200788038782775 m`, and straight extension
`261.1325018747823 m`; see [smoke CSV](results/M7a_gate_smoke_20261220.csv).
This one-ray pass is **not** the full-record gate.

Regression suite on 2026-12-20 before the gate-harness checkpoint:
`170 passed, 5 skipped, 0 failed` on `kp311`. Gate A for the full canonical
and exact plotted-plane subsets: **NOT RUN** at this checkpoint.

**Gate-A submission, 2026-12-20 17:31 MST.** CHPC Slurm array `33403197`
was submitted using `slurm/m7a_gate.sbatch`, gate-code commit
`46a90c6fcb7a9a0a0f8079f452263b665b943a94`, the 1 m bins, and the two
plotted-plane records above. At the first `squeue` check, tasks `0–199` were
pending for resources. The run writes resumable per-bin files and a shared
failure marker under `/scratch/general/vast/u1520754/tbr/m7a_gate/`. Full
counts, accuracy percentiles and gate A are **NOT RUN / pending** until those
jobs finish and `scripts/m7a_gate_collect.py` verifies complete coverage.
The submission is not a pass.

A subsequent `squeue` check on 2026-12-20 showed array tasks 0 and 1 running
on `kp276` and `kp373`, with tasks 2–199 pending for resources. The two initial
job logs identify gate-code commit `46a90c6fcb7a9a0a0f8079f452263b665b943a94`
and the primary atmosphere export. This is execution status, not a gate result.

A later `squeue` check on 2026-12-20 showed tasks 0–10 running and
11–199 pending for resources; the shared STOP marker was absent. The
collector has been extended to produce the requested per-record worst-ray
CSVs, percentile summary, and error-versus-distance/zenith figure after exact
coverage is verified, or a failure CSV if a STOP marker is present. These
full-record outputs are **NOT RUN / pending**.

Regression suite on 2026-12-20 before this documentation checkpoint:
`170 passed, 5 skipped, 0 failed` on `kp311`.

### M7a gate A stopped — 2026-12-23 review

**Gate A FAILED.** Review of CHPC array `33403197` on 2026-12-23 found its
shared STOP marker. The job used gate-code commit
`46a90c6fcb7a9a0a0f8079f452263b665b943a94`,
`scripts/m7a_gate_batch.py`, the 1 m upper-edge bins, and the primary-model
DOPRI5 reference described above. The
[recorded failure](results/M7a_gate_failure_20261220.csv) is canonical
`random_photons_numba_with_returns.npz` row 29457. C8 and the reference both
answered; the signed optical-path difference was `-0.03561439981785952 m`,
above the strict 0.03 m limit. The landing difference was
`0.007247211999527637 m`; the straight continuation from the bin sphere was
`815.2418976158706 m`.

Reading the canonical record on 2026-12-23 gives this row an observation
height of `3.0016265149005528 km`, emission height of `3.0184859358319702 km`,
sight zenith of `89.97692106562455 deg`, azimuth of `105.19130790455218 deg`,
and recorded path length of `13.084911379010965 km`. It is not marked as an
added returning sample. One observed failure is insufficient to determine a
failure cluster. Whether the error comes from the C8 table, the atmosphere
resampling, the sphere-to-plane continuation, or reference error has **not**
been established.

`scripts/m7a_partial_summary.py`, run on 2026-12-23 against the array's
scratch CSVs, generated [the partial accounting](results/M7a_gate_partial_20261223.csv).
Of 2,485 processed canonical rows in 14 partial bin files, 2,121 passed,
one failed, 363 were refused by the sight-zenith routing rule, and zero were
reference failures. These are **partial, stop-conditioned counts**, not the
result for the 103,499-row canonical subset. The exact subset has no output
rows because the stop marker prevented those jobs from running. The array's
Slurm `COMPLETED` statuses do not indicate a gate pass: tasks that encountered
the marker exited normally without completing their bins. No M7b or M7d work
has been started after the gate failure.

Slurm accounting on 2026-12-23 lists all 200 array tasks as `COMPLETED`;
the per-bin logs and STOP marker establish that completion includes early
exits after the gate failure. The regression suite rerun on `kp325` on
2026-12-23 reported `170 passed, 5 skipped, 0 failed`.

### M7a greater-than-90-degree exploratory lookup — 2026-12-23

At the user's request, `scripts/m7a_gt90_diagnostic.py` bypassed the M7
pre-routing refusal for sight zeniths above 90 degrees and directly queried
the unchanged standalone C8 table. This is an exploratory diagnostic, not a
reopening or pass of the failed gate A. The run used code base `b897b43` plus
the new diagnostic script, the primary-atmosphere 10 m grid from
`scripts/m7a_export_profile.py`, the 1 m observation-height bins, and the
plotted-plane rows of `random_photons_numba_with_returns.npz` and
`random_photons_exact.npz`. It ran on CHPC `kp325`, job `33483443`, with
GCC 8.5.0 `-O3 -std=c++17` for the C8 driver and six worker processes.
For sources below the observer it used the lower bin sphere, and for sources
above it used the upper bin sphere, followed by straight continuation to the
recorded observation plane. It did not alter the gate-A STOP marker.

| Record | >90° rows | C8 hits | C8 grazing refusals | C8 upgoing refusals | Plane continuations | Saved-record optical differences >3 cm |
|---|---:|---:|---:|---:|---:|---:|
| Canonical plotted-plane | 19,697 | 17,194 | 2,499 | 4 | 17,194 | 4,113 |
| Exact plotted-plane | 14,697 | 12,199 | 2,494 | 4 | 12,199 | 0 |

The optical-path differences in this table compare against the saved
backward-traced records, **not newly computed forward DOPRI5 references**;
they are not a strict gate-A result. In the canonical subset, all 4,113
>3 cm differences occurred among the 5,001 source-above-observer geometries;
the maximum among the scored canonical rows was `5.538664093473926 m`.
The source-below-observer group had 14,696 rows, 12,199 C8 hits, and no
saved-record optical differences above 3 cm; its maximum was
`0.0025062108325073496 m`. The exact subset's maximum among answered rows was
also `0.0025062108325073496 m`. These records are conditioned on detector
arrival and do not measure realistic cull efficiency or hit rates. See the
[summary](results/M7a_gt90_summary_20261223.csv),
[canonical rows](results/M7a_gt90_canonical_20261223.csv), and
[exact rows](results/M7a_gt90_exact_20261223.csv).

The earlier upper-edge-only exploratory run is retained in the files with
`_upper_20261223` in their names. Its rising, source-below-observer rays were
mostly assigned a sphere beyond their plane, so 12,196 continuations in each
record would have required a backward continuation. The branch-aware results
above supersede that geometry check; the two sets of counts must not be added.

`scripts/m7a_gt90_reference.py` and `slurm/m7a_gt90_reference.sbatch` provide
an independent follow-up using the converged forward DOPRI5 settings for all
selected rows, including C8 refusals. A one-row smoke test on canonical row
48059 returned a C8 hit and reference hit with signed optical difference
`3.413555589304451e-05 m`; see
[smoke CSV](results/M7a_gt90_dopri_smoke_20261223.csv). For that follow-up,
the lookup's predicted optical path is reconstructed from the saved-record
optical path plus the diagnostic's stored difference. The fresh DOPRI5 result
compares optical paths; the field named `reference_vs_record_position_m`
checks the reference plane point against the recorded point and is not the C8
landing error. Until its per-bin outputs are complete, the fresh DOPRI5
comparison is **NOT COMPLETE**, and no new gate-A claim follows.
A second smoke test, canonical row 31234, had a C8 `grazing` refusal and a
successful fresh DOPRI5 reference; it remained classified as refused. See the
[refusal smoke CSV](results/M7a_gt90_dopri_refusal_smoke_20261223.csv).
The regression suite on `kp325` on 2026-12-23 reported
`170 passed, 5 skipped, 0 failed` before the exploratory checkpoint commit.

**Fresh-reference submission, 2026-12-23.** CHPC Slurm array `33483480`
was submitted with `slurm/m7a_gt90_reference.sbatch`, diagnostic-code commit
`5dd2e6c34031e403fef6ba9a0a29b04fb0c9d003`, and the two branch-aware
lookup CSVs above. The initial `squeue` check showed tasks 0–5 running and
tasks 6–199 pending for resources. The run uses the converged DOPRI5 settings,
per-bin resumable files under `/scratch/general/vast/u1520754/tbr/m7a_gt90/`,
and no copy of the original gate-A STOP marker. The exploratory run is
explicitly requested for the >90-degree cases and does not reopen gate A.
Full fresh-reference counts are **NOT COMPLETE**. After all bins finish,
`scripts/m7a_gt90_collect.py` checks exact row coverage before reporting them.

The regression suite rerun on `kp325` on 2026-12-23 after the reference-job
submission reported `170 passed, 5 skipped, 0 failed`.

### M7a C8 versus M4 regional comparison, 2026-12-23

The two plot families have separate samples and reference states.
`scripts/m5b_plot_map.py` and its notebook supplied the canonical
distance/Cartesian-height axes. The input was the exact ordered list of
103,499 indices in `M5b_table_vs_inversion_numawr.npz`, verified against
`random_photons_numba_with_returns.npz`. The reference is the saved
optical and geometric path and saved arrival state for each of those
indices. The new direction and position panels use actual forward
plane outputs. The earlier M5b panels used a radial-path projection
and an invariant-based direction proxy.

`scripts/telescope_hybrid_scan.py` supplied the original detector-plane
reference views for the second plot family.
`scripts/m7_c8_m4_hybrid.py` regenerated the view geometry and checked
the emission-height indices against `Telescope_hybrid_scan.npz` for
every view. Accuracy uses the historical M4 outputs and the same
DOP853 sphere-to-plane continuation convention for C8. The C8 table
does not output optical depth, so the two absorption maps retain the
historical M4 measurements and mark the C8 panels unavailable.

`scripts/m7_c8_m4_replay.py` ran the canonical case. It used the
unchanged C8 table with 1 m observation bins and selected the edge by
source side of the observer. M4 used the original 500-node,
single-emission-height configuration and exact observation height.
Each method used the same signed straight projection to the record's
plane. The table may answer a photon from a different branch, especially
above 90°. The accuracy figures include such answers and separate
lookup refusals.

The warm-runtime curves use `c8_standalone/map_lookup.cpp`. Both
methods enter compiled C++ and perform the same straight projection.
The compiler was GCC 8.5.0 with `-O3 -std=c++17 -fPIC -shared` on
CHPC node `kp325`, Intel Xeon E5-2680 v4, Slurm job `33483443`.
Each measurement used one thread and repeated the lookup 96 times
after a warm-up. Workers processed independent height bins or views.
The timer excludes Python dispatch, table construction, I/O, and any
backward root search. M4 receives the sight angle or branch selected
by the original benchmark. The hybrid timing uses stored-height
M4 queries only, excluding between-height correction and the DOP853
continuation that supplies the accuracy figures.

For the canonical build, `scripts/m7_c8_m4_stencil.py` materializes
the original nodes that the 4-point interpolation reads and preserves
the full coordinates for the timed search. A 90-query comparison across
the three M4 branches returned identical original lookup values.
A 351-ray end-to-end smoke comparison with the full M4 build also
returned identical predictions and statuses. This optimization affects
benchmark preparation outside the timed lookup.

The [plot gallery](plot/m7_c8_m4/README.md) gives the panels and
corresponding cell tables. The all-answered optical rule is
`|δL_opt| ≤ 0.03 m` per ray. The detector-plane routing map also requires
the historical aperture hit label to agree. These are diagnostic maps
against the original plot references. The independent fresh-DOPRI5
Gate A verdict above governs route qualification.

The replay began at repository commit `15a8496e8aae4d84e9e53ae34eda58c2b89d53fa`
using the benchmark sources added in this checkpoint. On 2026-12-23 the
SHA-256 values were `184a83764929ae8fe3201fcdb51004713ba1394edede2725746c08cb2e75db53`
for the canonical record,
`efa83b91a2e8b2f7b6cbb469ee8d14c1d30e6da2a926a877810c4751bcb3a4e2`
for its M4 map archive, and
`b8f1cc53c1284ec7f814d87ae9f98e00b841846b9292982d7d66a2a1099d3a82`
for the detector-plane archive. The benchmark and plotting commands
are bundled in `slurm/m7_c8_m4_maps.sbatch`.

The canonical native M4 audit checked 918 completed rows against the
original Python lookup. The maximum native discrepancy was
3.15e-9 m for geometric path and 3.18e-9 m for optical path.
Across all canonical rows its raw optical path agreed with the
historical M4 archive to 3.56e-9 m, with no validity changes. C8 used
the 10 m sampling of the bench primary profile. M4 used its original
smooth-profile setup.

| Sample | Method | Answered | Refused | Optical error >3 cm | Worst optical error | Warm paired median |
|---|---|---:|---:|---:|---:|---:|
| Canonical, 103,499 photons | C8 | 100,989 | 2,510 | 4,153 | 5.539 m | 0.450 µs |
| Canonical, 103,499 photons | M4 | 103,499 | 0 | 1,871 | 3.281 m | 0.397 µs |
| Detector-plane scan, 43,198 rays | C8 | 40,359 | 2,839 | 19 | 0.145 m | 0.474 µs |
| Detector-plane scan, 43,198 rays | M4 | 33,737 | 9,461 | 99 | 0.247 m | 0.351 µs |

The canonical counts use the full record selection. The original
Cartesian plotting window contains 99,888 of those rows. Among the
65,115 source-above-observer photons with sight zenith below 85°,
C8 answered all within 3 cm and M4 exceeded 3 cm on 1,871. M4 still
had lower error on 42,324 of those paired rows. From 85° to below 89°,
both answered all 12,651 source-above-observer photons within 3 cm.
C8 exceeded 3 cm on 40 of its answers from 89° through 90° and on
4,113 of its answers on the source-above-observer returning branch.
For the longest continuation C8's bin sphere was over 308 km from
the plane along the straight projection. These returning-ray errors
include the effect of that projection, so the numbers measure the
tested route through the plane.

On the detector-plane grid, C8 had lower paired maximum optical
error in 178 of 190 comparable cells from 0° to below 10°. Overall,
C8 alone cleared the optical and aperture checks in 802 tested
cells, and M4 alone cleared them in 133. M4 had lower absolute
optical error on 28,796 of 33,361 shared answers. The median paired
C8/M4 runtime ratios were 1.137 on the canonical sample and 1.353
on the detector-plane sample. No cell with paired timing had a
median ratio below one in either sample. These timings cover the
specified lookup and common projection.

See the [method totals](results/M7_C8_M4_map_summary.csv),
[refusal counts](results/M7_C8_M4_map_status.csv),
[canonical regions](results/M7_C8_M4_canonical_regions.csv), and
[detector-plane regions](results/M7_C8_M4_hybrid_regions.csv).
Raw replays are at
`/scratch/general/vast/u1520754/tbr/m7_c8_m4_20261223/`.
The regression suite run on CHPC on 2026-12-23 reported
170 passed, 5 skipped, and zero failures.

### M7 production comparison: C8, launch-only M4 (500/800 nodes), and M5 — 2026-12-23

**Scope.** This is the launch-only transport comparison. C8 and M4 receive only
the emission position, unit direction, wavelength and the exact detector
geometry (plane centre, normal, basis and 15 m aperture at 2944 m). M4 solves
the arrival angle from the ray invariant and selects the branch itself; it is
not the historical "M4 lookup with known arrival angle" result, which is
retained and relabelled in `plot/m7_c8_m4` and below. M5 is the 256-node
`forward_to_plane` transport with extinction. The timed production route is the
compiled straight sphere-to-plane projection with M5 fallback; the certified
DOP853 sphere-to-plane continuation is the accuracy diagnostic. Gate A remains
failed; M7b and M7d remain open; no production routing recommendation is made
beyond the measured regional evidence.

**Inputs and provenance.** 43,198 detector-plane rays regenerated in 200 small
CHPC tasks (job `33483863`); row IDs are the `Telescope_hybrid_scan.npz` archive
indices (SHA-256 `b8f1cc53c1284ec7f814d87ae9f98e00b841846b9292982d7d66a2a1099d3a82`),
and the union of the shards covers rows 0–43,197 exactly once. The reference is
the converged backward DOP853 target already carried by the archive (position,
arrival direction, path, group optical path, optical depth, aperture outcome,
recorded branch); the replay check gives 43,198/43,198 reference-hit matches
and a maximum M5-versus-archive difference of 2.76e-7 m in impact, 9.19e-7 ns in
time and 4.93e-13 in relative optical depth. Code base: `b9dc8f9` plus the new
production scripts, C++ route, DOPRI5 reference and tests in this checkpoint.
Setup job `33483862` (kp377, GCC 8.5.0) built `m4_route.so`, `dp5_plane_ref`,
the 1 m and 10 m C8 profiles and the C8 table caches. Bench array `33484235`
(200 shards) and collect job `33484236` (kp380) produced the totals. The first
bench submission `33484069` was cancelled after a selector radial guard was
found to reject valid near-horizon direct crossings; the guard was removed and
a regression test added before the reported run. Per-photon results with row
IDs are on scratch at `/scratch/general/vast/u1520754/tbr/m7_prod/bench/`; only
totals and plots are committed.

**Atmosphere and detector height.** M4, M5 and the reference use the smooth
primary model. C8 uses the same smooth primary exported at 1 m (120,000 nodes)
to C8's uniform grid. The 10 m versus 1 m convergence on all 43,198 rays gave
no status changes, 3,110 versus 3,111 answers above 3 cm, maximum changes of
1.27 cm in impact and 3.99 mm in optical path, and median changes of 4.1e-5 m
and 4.2e-7 m. Both methods use the exact 2944 m detector level; no height
binning is used.

**M4 configuration.** Production stored heights (10 upper + 8 lower) at 500 and
800 angular nodes, with the between-height correction implemented in C++ and
checked against the Python lookup (maximum difference 2.6e-9 m on stored rows
and 1.7e-7 m on between-height rows over a validation grid). The selector
enumerates direct, returning, rising-from-below and below-returning candidates
from the invariant, checks forward path order against the table's own turn and
ground path lengths, rejects straight continuations whose curvature sagitta
exceeds 1 cm, and routes near-turn/edge, parallel, behind-plane, no-crossing
and table-gap cases to M5.

**Totals, all 43,198 photons** (answered counts exclude fallback; `complete`
includes M5 fallback; optical error is group optical path; wrong crossing is
impact > 1 m):

| Method | Answered | Refused | Wrong crossings | Aperture disagreements | >3 cm | Median optical (m) | Max optical (m) | Median impact (m) | Max impact (m) | Median kernel | Median / mean complete | Fallback share |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| C8 straight | 40,359 | 2,839 | 3,624 | 3,440 | 3,111 | 3.60e-5 | 15.66 | 4.29e-4 | 2258 | 560 ns | 25.4 µs / 2.38 ms | 6.57% |
| C8 certified | 40,359 | 2,839 | 0 | 421 | 19 | 3.35e-5 | 0.145 | 1.42e-4 | 0.022 | 3.22 ms | 3.22 ms / 5.77 ms | — |
| M4 500 straight | 31,713 | 11,485 | 101 | 46 | 99 | 1.85e-6 | 0.247 | 1.06e-4 | 14.15 | 5.29 µs | 31.3 µs / 47.5 µs | 26.59% |
| M4 800 straight | 31,713 | 11,485 | 0 | 40 | 0 | 3.13e-7 | 0.0138 | 2.80e-5 | 0.93 | 5.28 µs | 30.8 µs / 46.4 µs | 26.59% |
| M5 256-node | 43,198 | 0 | 0 | 0 | 0 | 1.53e-7 | 0.00256 | 6.64e-7 | 0.00256 | 30.75 ms | 30.75 ms / 36.36 ms | 0% |
| C8 complete | 43,198 | 0 | 3,624 | 3,440 | 3,111 | 3.05e-5 | 15.66 | 3.34e-4 | 2258 | 565 ns | 25.4 µs / 2.38 ms | 6.57% |
| M4 500 complete | 43,198 | 0 | 101 | 46 | 99 | 9.96e-7 | 0.247 | 1.82e-5 | 14.15 | 9.97 µs | 37.4 µs / 9.46 ms | 26.59% |
| M4 800 complete | 43,198 | 0 | 0 | 40 | 0 | 2.86e-7 | 0.0138 | 7.33e-6 | 0.93 | 9.67 µs | 36.9 µs / 9.46 ms | 26.59% |

The `M4 500/800` median complete times in this table are route-only (no
fallback); the `complete` rows include the 256-node M5 fallback for every
refused or ambiguous photon. Mean complete-route speedups over pure 256-node M5
on the same photons are 15.3× for C8 complete and 3.84× for both M4 complete
routes; the C8 complete route is faster but carries its 3,624 wrong crossings
on returning rays. The compiled kernel median is 0.56 µs for C8 and 5.28 µs for
M4 800 (5.27 µs on stored-height rows and 9.79 µs on between-height rows); the
Python-harness dispatch adds about 25 µs per answered photon.

**Refusals.** C8: 1,643 upgoing, 809 grazing, 387 beyond-critical. M4 800:
table 8,075 (the production table gaps `(2900, 2944)` and `(2944, 3500)` plus
branch coverage), curvature-budget 1,836, turn-ground-top 971,
no-sphere-crossing 575, near-turn-edge 28. M4 500 differs only by 34 versus 28
near-turn-edge refusals. M5 refused none. The 1,088 below-returning rays and
the 432 cells where neither table clears are routed to M5.

**By geometry.** Returning rays (3,621): C8 straight answers 3,480 with 3,480
wrong crossings, 3,101 above 3 cm and 2,304 aperture disagreements (maximum
15.7 m); C8 certified has 9 above 3 cm (maximum 0.145 m) and 400 near-rim
aperture disagreements; M4 800 answers 1,843 with 0 above 3 cm, 0 wrong
crossings and maximum 2.4e-7 m; M5 answers all 3,621. Direct rays (29,421): C8
straight has 144 wrong crossings, 10 above 3 cm and 1,054 aperture
disagreements; C8 certified has 0 wrong crossings and 10 above 3 cm; M4 500 has
99 above 3 cm, 101 wrong crossings and maximum 0.247 m; M4 800 has 0 above
3 cm, 0 wrong crossings and 39 aperture disagreements (maximum 0.0138 m). Down
(rising-from-below) rays (9,068): C8 has 82 aperture disagreements (maximum
0.008 m); M4 800 has 1 (maximum 9.2e-5 m). Below-returning (1,088): neither C8
nor M4 answers; M5 supplies all. By zenith bin: in 90–101° C8 straight has
3,102 above 3 cm and 3,552 wrong crossings, C8 certified 10 and 0, M4 800 0 and
0 (1 aperture disagreement), M5 0 and 0; in 85–90° C8 complete has 9 above
3 cm, 72 wrong crossings and 982 aperture disagreements, M4 800 has none; in
0–10° M4 500 has 99 above 3 cm and 101 wrong crossings while M4 800 has none.
Aperture disagreements concentrate on the near-rim offsets: C8 certified has
221 at +14.99 m and 200 at −15.01 m (0 at the centre); M4 800 has 0 at
+14.99 m, 40 at −15.01 m and 0 at the centre; M5 has none. The reference
offsets are 0.01 m from the 15 m rim, so sub-centimetre errors flip them.

**Cell map.** Of 4,857 reachable cells, C8 complete clears 4,218, M4 500
complete 4,827, M4 800 complete 4,843 and M5 4,857. The fastest clearing method
per cell is C8 in 3,600 cells, M4 800 in 671, M5 in 432 and M4 500 in 154. The
[production plot gallery](plot/m7_production/README.md) shows the error,
coverage, runtime, fallback and best-method maps, and per-zenith curves.

**Forward-DOPRI5 cross-check.** 240 stratified rays (including 9 with more than
one observation-sphere crossing) were traced with the converged forward
DOPRI5 reference (`rtol=1e-12`, `atol=1e-11`, 1 m maximum step). All 240 hit;
there were no reference refusals. DOPRI5 versus the backward reference: maximum
impact difference 5.73e-5 m, optical 9.81e-6 m, direction 5.69e-8 deg, sight
zenith 5.70e-8 deg, zero aperture mismatches. Against DOPRI5, C8 straight had
15/151 above 3 cm (maximum 11.78 m, impact 1,875 m), C8 certified 0/151
(maximum 0.81 mm), M4 500 1/109 (0.244 m), M4 800 0/109 (0.0138 m) and M5
0/240 (2.53 mm). See
[summary](results/M7_production_dopri_summary.csv); the per-ray rows with row
IDs are on scratch at
`/scratch/general/vast/u1520754/tbr/m7_prod/M7_production_dopri.csv`.

**Tests.** The regression suite on CHPC reported **180 passed, 5 skipped,
0 failed** in the collect job, including 10 new tests for the profile export,
C++ versus Python lookup, branch/rim labels, the wrong-crossing and near-turn
fixtures, near-rim hits and misses, the near-horizon direct fix, and the DOPRI5
plane reference.

**Artifacts.** [Totals](results/M7_production_summary.csv),
[paired comparisons](results/M7_production_paired.csv),
[regions](results/M7_production_regions.csv),
[cells](results/M7_production_cells.csv),
[refusals](results/M7_production_refusals.csv),
[C8 10 m/1 m convergence](results/M7_production_convergence.csv) and
[replay check](results/M7_production_replay.csv).

**Relabelled historical result.** The earlier M7a C8-versus-M4 maps are the
"M4 lookup with known arrival angle" result: M4 was given the recorded sight
angle or selected branch there, and those maps are not a full C8-versus-M4
production comparison. Their numbers are unchanged; the plot titles and
[gallery README](plot/m7_c8_m4/README.md) now say so and point to the production
gallery.

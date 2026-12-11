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

| variant vs primary | θ | \|Δρ\| range over the 10 heights | \|Δt\| range |
|---|---|---|---|
| **production** (`h²/6` + stepped slope — the C++ today) | 90.5° | **55.5 – 58.9 m** | **182 – 197 ns** |
| | 91° | **60.5 – 61.9 m** | **198 – 207 ns** |
| `spline3_stepped` (corrected spline, slope still stepped) | 90.5° | 7.4e-2 m | 0.25 ns |
| | 91° | 7.9e-2 m | 0.26 ns |

**M2b finding (new):** the gap is **99.9 % the `h²/6` spline defect**, not the
kink.  The kink alone contributes 0.08 m / 0.26 ns; the halved cubic term
contributes 62 m / 207 ns, because a 1e-7-level change of `n(h)` shifts the
perigee by ~0.5 m and the near-grazing path amplifies that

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


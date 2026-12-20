# Plan.md — Test_Backward_Ray

Living plan for the standalone backward-ray-table test.  `Result.md` holds the
measured numbers per milestone; this file holds the design, the decisions and
the status.  Both are written for the reviewer and for the GitHub-side agent.

**Revision 2026-12-20.** [M7](#m7--m4-cull-c8-transport-and-m5-fallback)
supersedes the M5-only transport proposal. M4 returns as the conservative
cull, the fork's C8 curved-ray table is the default precise transport, and
M5 is the final fallback. The earlier M4 and M5 plans and measurements
remain in this file as history. [Q5](#reviewer-questions-and-q5-decision)
is closed with a strict 3 cm optical-path error limit at every distance.

## 0. Ground rules

* Never link against CORSIKA 8. The standalone bench uses read-only source
  inspection and text diagnostics from the installed `muon_cherenkov_3d`.
  The M7a standalone-copy exception is described below.
* Until M2: Python 3 + numpy/scipy/numba.  If speed forces it, port only the
  tracer to a single-file `g++ -O3` program — still no CORSIKA build.
* Nothing under `corsika/` is modified.
* M7a may copy the active curved-ray header from the fork into this
  standalone bench and adapt the copy to the bench atmosphere interface.
  The copied table runs without linking to or building the CORSIKA framework.
* Commit after each milestone, tag `TBR-M<n>`, and put the headline numbers in
  the commit message.  Large arrays go to `$SCRATCH`, never to git.

## 1. Decisions taken (defaults chosen where the brief left them open)

| question | decision | note |
|---|---|---|
| absorption reference | the repo's own `modules/data/CHERENKOV/atmosphere/abstable_MODTRAN_new.dat` | CHASM format the C++ reader expects; the C7 `atmrun/atmabs.dat` is a different format and was not used |
| observation level | 2944 m (Trinity) | from the production `metadata.txt`; configurable |
| `Plan.md` / `Result.md` location | `Muon_Trinity/Test_Backward_Ray/` | repo root not used |
| `τ` when no table is given | `α = 0` | matches the production runs, which ran with absorption off |

## 2. The contract (verified against the C++, anchors in README.md)

`atmprof6.dat` → ln-spline → 0.01 km grid (12 000 nodes, top **119.99** km) →
linear-in-ln lookup with clamp below and exponential extrapolation above
(floor 1e-10 → 0); `R_E = 6 371 000 m`; `N/A/dNdz` mirroring
`RefractiveIndexTable.hpp`; extinction from the CHASM table with
`α = dτ/dh ≥ 0`.  Full table of anchors in `README.md`.

**Above-grid policy (reviewer item 2).**  The 0.01 km grid's top node is at
119.99 km, and anything at or above it takes the C++'s extrapolation branch,
which is where the runtime lookup and the RI table disagree (Result.md M1
finding 3).  Decision:

* the **top production height is 119.9 km**, so every control ray and every
  table lookup stays strictly inside the grid, where Python ≡ C++ bit-identically;
* for anything that nevertheless goes above 119.99 km both the control and the
  table use **`n-1 = 0` and `α = 0`** (vacuum), documented in
  `tbr/exact_tracer.py` and asserted by a test;
* the size of that choice: a photon emitted at 120.0 km differs from the in-grid
  value by `|Δn| ≤ 1e-10` over ≤ 90 m ⇒ **≤ 1e-8 m of optical path ≈ 30 fs**,
  i.e. 3e-4 of the 0.1 ns table budget.  It is therefore immaterial, and is
  recorded rather than argued about.

**Two model variants, and which one is the reference (reviewer item 3, M2b).**
The smooth model is now the **primary reference**:

* **primary** — `N(h) = exp(S(h))`, `S` the natural cubic spline of `ln(n-1)` over
  the **50 file nodes** evaluated with the **corrected denominator 3.0** (a true
  natural cubic), and `dN/dh = N · S′(h)` with `S′` analytic from the same
  coefficients.  C¹ in `N`, **no 10 m grid at all**, domain exactly 0–120 km
  (`tbr/model.py::AtmosphereModel`).  This is what the table must match to 0.1 ns.
* **secondary (production)** — the C++ **as built**: the same coefficients
  evaluated with the NR `h²/6` factor on the 0.01 km grid, then a linear-in-`ln`
  lookup whose slope is constant inside each 10 m cell (`AtmFast`).  Run only to
  measure how far the current C++ is from the primary reference.

Every output file and every summary records the variant
(`tbr.model.model_label`).  The M1 gate keeps comparing the **production**
variant (its dump is the C++'s own table) — do not "fix" it; the two models
differ between nodes by up to 0.036 in `ln N` *on purpose*.

The C++ fix itself (`h²/3` + a continuous derivative) is a **separate pending
commit, M2c** — see the milestone table; `corsika/` is not touched by this bench,
and not before M3 is done.

**Reviewer-approved deviation: integrate along the path `s`, not the radius `r`.**
The tracer's independent variable is the geometric path `s`, where the perigee is
smooth and needs **no** regularisation; the `v = √(r−r_t)` substitution required
by the `r`-parameterised quadrature is kept for the **table** (M4), where `r` is
the natural variable.  Approved at the M2 review.

## 3. Test geometry (the control set)

| quantity | value |
|---|---|
| zenith θ | **100 nodes, 0°→92°**: 60 uniform in `cos θ` over 0°–85° (uniform sky solid angle), plus **40 uniform in θ over 85°–92°** (denser at the horizon, where the paths change fastest).  Exact list: `config/theta.txt` |
| azimuth φ | **100 nodes, 0°→180°** uniformly, endpoints inclusive.  Exact list: `config/phi.txt` |
| production heights | **10 nodes**, log-spaced: 3 500, 5 000, 7 000, 10 000, 15 000, 20 000, 30 000, 50 000, 80 000, **119 900** m a.s.l. (`config/heights.txt`; the top is 119.9 km per the above-grid policy, and 3 500 m is "just above" the 2 944 m observation level) |
| observer | (θ_obs = 0°, φ_obs = 0°) at **2 944 m**, ground at **0 m a.s.l.** (rays whose perigee falls below the ground are flagged invalid) |
| total | 100 × 100 × 10 = **10⁵ ray–height pairs** |

Generation (per pair, backward from the observer, so every emission point really
connects to it): trace backward along `−û(θ,φ)`; record the crossing of each
production height (E, local direction, L, L_opt, τ); for θ > 90° record the
crossings on the outgoing branch after the perigee and flag any ray whose
perigee falls below the ground; then **forward-trace from E with the reversed
direction** and require `|Δρ| < 1 mm`, `|Δt| < 1 ps`.

At 2 944 m the geometric horizon is `θ ≈ 91.7°` (`sin θ = R_E/r_obs`), so part of
the 91.7°–92° range is ground-blocked by construction; that is why the θ grid is
dense there, and M3's deliverable is the valid / ground-blocked count against θ.

## 4. Metric targets

| metric | definition | target | milestone |
|---|---|---|---|
| position | \|Δρ\| = \|E_table − E_control\| at the **same (θ, φ, h)** | **≤ 1 cm for every θ ∈ [0°, 92°]** — no relaxed band (the control's own position error is 1e-4 m, so this measures the table); per-θ residuals reported, 85°–92° broken out separately | M4 |
| **time (table)** | Δt = t_table − t_control at the same (θ, φ, h), **reported both raw and with the `n·Δρ_∥/c` term removed** (a 1 cm position error contributes ≤ 33 ps) | **< 0.1 ns** for every θ ∈ [0°, 92°], **on the RAW value** — the `n·Δρ_∥/c`-removed number is a diagnostic only and can never pass a cell; 85°–92° reported separately with the *same* limit | M4 |
| direction | angle between `u_req` and the control direction | < 1 µrad | M5 |
| **time (tracer)** | Δt vs the C++ reference | **< 0.01 ns** (identity test, not the table) | **M2** |
| **time (model)** | Δt between two *models* at **fixed endpoints** (Fermat projection `n û·Δx/c`, or `∫Δn ds/c`) | report only — and the raw same-(θ,h) Δt must **never** be quoted as a timing error: it is geometry (`n·û·Δx/c`).  Measured 13–38 ps for production-vs-primary, against a raw 182–207 ns | **M3b** |
| absorption | τ_table/τ_control, and the same on `e^−τ` | **0.99–1.01** | M4 |
| refusals | fraction of valid control rays the table rejects | 0 | M4 |
| false accepts | table accepts a ray the control says misses or hits ground | 0 | M4 |
| Newton | iterations, failures | ≤ 20, 0 failures | M5 |
| Jacobian | `|δ_pred − δ_exact| / |δ_exact|` near ρ ≈ R_ap | < 1 % | M5 |
| speed | µs/lookup vs µs/exact trace | report only | M6 |

**Pass/fail uses the raw |Δt| < 0.1 ns.  The value with n·Δρ∥/c removed is a
diagnostic only and cannot be used to pass a cell.**

The position gate is likewise on the raw \|Δρ\|: no band is relaxed for 85°–92°,
and a cell that fails is reported with its numbers, never dropped from the
denominator.

## 5. CHPC / Slurm

Two job arrays of **100 tasks** plus one serial merge job; `slurm/submit_all.sh`
chains them with `sbatch --parsable` and `--dependency=afterok:<ctrl>`.  A
`--local N` mode runs the same 200 tasks with `N` parallel local workers, which
is what was used to repair the tasks that lost their compute node (see
Result.md M3).

| job | script | layout |
|---|---|---|
| control | `slurm/control_array.sbatch` | `--array=0-99`, one θ per task, all 100 φ × 10 heights in it, 1 h, 4 G, `owner-guest`/`kingspeak-guest` |
| merge | `slurm/submit_all.sh` (`--wrap`) | `scripts/merge_results.py --model both`, after both arrays |
| table | `slurm/table.sbatch` | no array; builds and caches 500 / 1000 / 2000 / 4000 nodes |
| compare | `slurm/compare_array.sbatch` | `--array=0-99`, same layout as control, depends on both |

**Every task exits immediately (status 0) if its output file already exists**, so
a preempted guest job can be resubmitted without redoing work.  Large products
(Parquet/`.npz`) go to `$SCRATCH/tbr/`; only summaries and plots are committed.

## 6. Modules

| file | content | status |
|---|---|---|
| `tbr/atmosphere.py` | `AtmProfile`, `RefractiveIndexTable`, `Extinction`, `dispersion_factors` | **M1 done** |
| `tbr/geometry.py` | Earth frame, telescope basis, central azimuth | **M1 done** |
| `tbr/model.py` | `AtmosphereModel` (**primary**: corrected spline + analytic `dN/dh`), `make_model(kind)`, `model_label`, `spline_coefficients`, `spline_S_and_dS` | **M2b done** |
| `tbr/exact_tracer.py` | RK4 in Cartesian `(x, û)` on `d/ds(n û) = ∇n` with `L`, `L_opt`, `τ` carried in the stages; step doubling for the error estimate; crossing located by re-landing on the target radius; takes an `AtmProfile` (= production) **or any model object** | **M2 done** |
| `tbr/backward_table.py` | builder + Ground lookup + Telescope inversion (Newton on `φ(θ_obs; r_e) = φ_E`) | M4/M5 |
| `tbr/compare.py` | the metric table of §4 | M4 |
| `scripts/gen_control.py`, `scripts/merge_results.py`, `slurm/*` | control generation (one θ per task), the completeness + azimuth-flatness checks, the per-θ and per-(θ,h) tables, plots | **M3 done** |
| `ref/dp5_ref.cpp` | standalone C++ reference: includes the C++'s own `Dopri5.hpp` + `RefractiveIndexTable.hpp` (header-only, no framework dependencies); `--model spline` (primary, reads `ref/spline50.txt`) or `--model production` (the C++ as built, reads the CHER_DUMP_TABLE dump); **no CORSIKA build, no link** | **M2b done** |

## 7. Milestones

| tag | deliverable | gate | status |
|---|---|---|---|
| **M1** | atmosphere/geometry + tests + C++ dump comparison | interpolation & R_E match the C++ | **DONE — 34 tests pass; 12000 nodes and 32 probes agree bit-identically** |
| **M1b** | `Plan.md` spec, heights top 119.9 km, grids, above-grid policy, spline decision | reviewer conditions 1 + 2 | **DONE** |
| **M2** | `exact_tracer.py` + `ref/dp5_ref.cpp`: `p` conservation through the perigee, reciprocity, step convergence, ~20 rays vs the C++ | 1 cm / **0.01 ns**; `p` drift < 1e-9 | **DONE for θ ≤ 85° (5.7e-4 m / 1.1e-3 ns at 30°). The grazing residual was the table's kinked dN/dh, attributed; the same 20 rays now meet the gate at *every* θ on the smooth model (M2b).** |
| **M2b** | `tbr/model.py` primary/secondary switch, the C++ reference on the same smooth model (`--model spline`, reads `ref/spline50.txt`), 90.5°/91° convergence, perigee `p`, production-vs-primary gap. | 1 cm / 0.01 ns on the **primary** model; `p` < 1e-9 | **DONE — 20 rays × 10 heights: max 4.9e-4 m / 1.4e-3 ns (grazing 90.5°: 375× / 356× better than the production model); p through the perigee 1.4e-13; the production model is 55–62 m of *landing-point* offset from the primary at grazing angles (99.9 % of it the `h²/6` spline) — see M3b for the corrected timing reading** |
| **M3b** | fixed-endpoint comparison (`scripts/m3b_fixed_endpoints.py`): Fermat projection + `∫Δn ds/c` along the primary ray, direction offset from the optical invariant | the raw same-θ Δt is geometry, not a delay | **DONE — the raw 182–207 ns is 99.97 % `n·û·Δx/c`; at fixed endpoints **13–38 ps** (two independent methods agreeing to 0.175 ps worst), 5000× smaller and consistent with M1's 10–30 ps; direction offset **4.85–7.56 µrad** (arrival), not the 0.43–0.54 mrad a two-point comparison suggests** |
| **M2c** | **PENDING — separate task, do NOT start before M3:** fix the C++ (`corsika/`) — spline `h²/3` + a continuous (non-stepped) derivative, one commit, then re-run the 20-ray comparison; expected ≈1 cm / 0.01 ns at 90.5° | the M2b comparison, re-run against the fixed C++ | pending |
| **M3** | 10⁵ control pairs on CHPC (one θ per task, 100 φ × 10 h), completeness + azimuth-flatness checks, per-θ and per-(θ,h) tables, secondary-model controls | θ>90° perigee handling; metrics flat in φ | **DONE — exactly 100 000 (θ,φ,h) rows per model, `97 000 valid + 3 000 ground-blocked + 0 failed`; primary azimuth spreads at the tolerance floor (ρ 9.2e-5 m, L 1.5e-4 m, t 0.51 ps, τ 1.5e-3, p 2.8e-9 m) = PASS; production FAILS the same check at 3.2e-2 m / 107 ps (the kink, M2b again); 2.6 s median per task, no C++ port needed** |
| **M4** | `tbr/backward_table.py` — the table on the **primary** model with the `√(r−r_t)` perigee substitution + Ground lookup; 500/1000/2000/4000 nodes; compared against **both** control sets at the same (θ,φ,h) | §4 targets, per θ; 85°–92° reported separately; zero refusals; memory and build time reported | **PARTIAL (M4a) — the Step-1 tight control is DONE (41 000 rows, `38 000 + 3 000 + 0`, τ spread 2.7e-5 abs / 3.0e-11 rel at τ = 26.7); the table is built with the quadrature exact to 1e-9 at its nodes and ZERO refusals/false accepts, but the interpolation converges as Δp^−0.9 (the former pole diagnosis is withdrawn) and misses the gate by 5.4× / 1.8× in the 91.4–91.62° band, more above.  See Result.md M4a for the failures and the fix** |
| **M4b** | **PENDING:** test an endpoint-inclusive Chebyshev layout in a cos θ-type coordinate on both branches, then the production repeat + fixed endpoints + the direction table | the full §4 gate on both models | pending |
| **M5** | Telescope inversion + Jacobian, several pointings | Newton ≤20 iters, 0 failures; `|δ_pred−δ_meas|/|δ_meas| < 1 %` | |
| **M6** | node convergence, timings, `results/REPORT.md` | production grid chosen; C++ port yes/no (the C++ fix of M2c is presumed in) | |

**M4 spec (the reviewer's wording, restated at M3b).**  Build the backward table
on the **primary** model, with the `√(r−r_t)` substitution near the perigee.
Report residuals for each θ, with **85°–92° given separately**, plus the table's
**memory use and build time**; then repeat the whole comparison on the
**production** control set (same-model comparisons at the same (θ,φ,h); for the
secondary set also give the fixed-endpoint numbers of §4).  If any cell in
**91.4°–91.62°** fails — the band where the perigee is 0–450 m a.s.l. and the
table is hardest — report it explicitly.  Do not mask it and do not drop it from
the denominator.

## 8. Risks and mitigations


1. **`φ(θ_obs)` is non-monotonic near the horizon** → bracket first, detect
   multiple roots, refuse instead of returning the wrong one (also the
   mechanism for the optional temperature-inversion stress test).
2. **`arcsin` domain** in `θ_obs = arcsin(p/(n_obs r_obs))`: clamp at 1 and
   count the clamp; never let round-off become a NaN.
3. **Auxiliaries**: `L_opt` and `τ` must be integrated *inside* the RK4 stages;
   a post-hoc `Σ n Δs` will not reach 0.1 ns at grazing incidence.
4. **Speed**: grazing rays dominate; the smooth model removed the kink-driven
   step-size floor (8824 → 755 steps at 90.5°), so pure Python stays affordable
   for the control set; the C++ port decision is deferred to M6 as planned.
5. **Preemption** (guest partition): every task exits early if its output
   exists, so resubmission is safe.
6. **The C++ spline defect** (Result.md M1, finding 1): the bench reproduces it
   as the *secondary* variant; the primary model is the corrected one.  The
   reviewer decision taken at M2b is: fix the C++ in one commit (M2c), run in
   parallel with M3, and re-run the 20-ray comparison afterwards.
7. **`α` is piecewise constant per 1 km slab** → the `τ` azimuth spread is ~5e-6
   relative (M2b), 200× inside its target; M3 reports the measured spreads per
   quantity instead of one global "flatness" number.

## 9. Note for the GitHub-side agent

`~/corsika` is rsync'd to `~/Muon_Trinity/corsika/` (excluding `.git`, `build*/`,
`graphify-out/`, `modules/data/`, the two QGSJet tab trees) before a push, so
the test-bench sources and the C++ copy travel together.  Headline numbers for
each milestone are in `Result.md` and in the tag's commit message.


`~/corsika` is rsync'd to `~/Muon_Trinity/corsika/` (excluding `.git`, `build*/`,
`graphify-out/`, `modules/data/`, the two QGSJet tab trees) before a push, so
the test-bench sources and the C++ copy travel together.  Headline numbers for
each milestone are in `Result.md` and in the tag's commit message.


## M4b update — interpolation and branch selection

**Historical route.** See the 2026-12-20 revision above for M4's role in M7.

**Revision note (M5 — see the M5 section at the end of this file).**  Everything from
here to `### M4f` is retained as the accuracy reference for the *table* formulation.
The implementation route for CORSIKA 8 is now the forward inversion in `## M5`; the
node-convergence ladder, the Chebyshev join rules and the split-candidate gates below
are no longer on the critical path.  No measurement in these sections is withdrawn.

The earlier 1/cos θ pole explanation is withdrawn: paths to a fixed height
remain finite at 90°. The endpoint-inclusive Chebyshev layout has been tested on the primary
upward grazing grid: the 4000→8000 order is 2.84 and the 8000-entry table
misses the position gate; the stop rule applies (Result.md M4b). Do not use vacuum subtraction,
log-graded θ nodes, or Airy layers. Require at least third-order convergence
where measurable above the tracer noise floor, and never silently extrapolate.

For the planned downward branch, use the source height to select the branch:
θ ≤ 90° uses upward; between 90° and the height-dependent θ_c, a source above
the observer uses upward and one below uses downward; beyond θ_c only downward
is eligible. Ground is the sea-level sphere. This selection now has an experimental implementation; the sea-level gate
fails and interpolation between heights must be tested before claiming a pass.


### M4b-2 result

The split direct/grazing upward layout is implemented. At 500 nodes per piece
per height, the worst primary-model cell is 89.025°/3500 m, with 2.87 cm
position error; the initial decision to stop there misread the join rule. The broad-angle control's loose τ tolerance also needs
tightening before a full-gate verdict. See Result.md M4b-2. Downward and M2c
remain pending.


### M4b-2 continuation

The reviewer corrected the stop condition: the worst cell must be within
three actual node intervals of the 90° join. The earlier 89.025° stop was
incorrect. The tightened φ=0 broad-angle control and 1000-node trial meet
the sampled absolute gates with 3.80 position order; the 2000-node trial
also passes with order 4.06. The remaining M4 gates are pending. See Result.md.


### M4b-2 continuation: downward failure

The 1000- and 2000-node upward φ=0 trials pass their sampled absolute gates
with orders 3.80 and 4.06 respectively. The newly implemented downward table
fails at sea level: 0.379 m and 1.264 ns at 91.604°. Direct quadrature at
that query isolates the 8-point Gauss rule as a limiter. The requested stop
rule applies; height interpolation, production and M2c remain pending.


### M4b-2b: convergence stop

The independent RK4 controls do not use Gauss quadrature. Sixteen-point
downward quadrature meets the requested node-stability thresholds and the
500/1000/2000 sampled absolute gates, but the 1000→2000 position orders
are 0.496 and 0.391 at 2500 and 2900 m, well above their measured tracer
floors. Stop per the review; upward azimuth checks, height interpolation and
production are pending. See Result.md.


### M4b-2c: node instability and critical-angle test

All-node checks show 16–64 and 32–64 Gauss differences up to 188 m and
74 m at sea-level nodes near ξ=0, and ~1–2 µm at 2500/2900 m. Rebuilding
with 32 or 64 points, or with θ_c recomputed to high precision (change
≤3.25e-15 rad), does not restore third-order 1000→2000 convergence at the
two diagnostic heights. Stop per the review. Earlier absolute-gate results
are only on the finite angular grid and do not establish endpoint-node
accuracy. See Result.md.


### M4b-2d: adaptive node acceptance failed

The user confirmed that a descending ray is valid if it reaches its source
before ground contact, even when its formal perigee is below ground. The
primary-model downward builder now splits at spline and extinction knots and
uses adaptive Gauss–Kronrod without changing ξ. The old sea-level integrand
had an artificial v=1 jump caused by applying the below-ground derivative
above ground. The 500/1000-node tolerance-pair checks pass, but the 2000-node
sea-level index 1 differs by 0.0237903 m / 79.3784 ps / 1.56299e-6 in τ.
Stop per the node-acceptance rule; the order gate and later milestones remain
pending. `Result.md` records the measured floors and their limitations.


### M4b-2e: endpoint fixed, per-cell order stop

The sea-level starting gap is now evaluated analytically from ξ² and the
first v panel is treated separately; 500/1000/2000 node comparisons and
eleven 50-digit references meet the requested node tolerances. With the
reviewer's tolerance-pair F_h, however, 1086 sampled 500→1000 cells are
below order three (1013 also lie within 5× the independently measured
tracer difference). Stop per the per-cell order rule; do not claim that a
zero tolerance-pair difference proves zero numerical error. Upward φ,
height interpolation, production and M2c remain pending. See Result.md.


### M4b-2f: revised floor stop

The worst 500- and 1000-node cells are different, so the special same-cell
near-first-order stop does not apply. The 73 previously flagged cells and
then the full downward grid were retraced with tighter, consistent tracer
settings. Per-height floors now combine tolerance-pair, tracer-retrace and
sampled high-precision reference differences. Under those floors the
500→1000 comparison has 39 failures, 52 passes and 2406 at floor. Stop per
the order rule; 1000→2000 and later M4 stages remain pending. See Result.md.


### M4b-2g: multi-angle floor diagnosis

The 39 previous failures span 2500/2900 m away from ξ=0. High-precision
checks at all 39 angles raise the sampled reference floors; all 39, and all
2497 cells in the two cached-grid order comparisons, are at floor rather
than pass or fail. For one 2500 m mpmath-worst cell, accurate nodes and raw
~2nd-order interpolation-only error indicate interpolation or ξ-map
evaluation, not the tracer. No fix was applied. The order gate is
unmeasured, and the later M4 stages remain pending. See Result.md.


### M4b-2h: order and tracer-floor diagnosis

The 60-digit calculation reproduces the low 500→1000 raw orders; float64
ξ/weight arithmetic and atmospheric boundaries do not explain them. The
Lagrange nodal-product phase tracks the observed scaling. A high-precision
replay of the tracer's same accepted steps and crossing method is accurate to
~0.0013 µm even with the float launch, versus 0.915–1.748 µm in the float
tracer; float state/event arithmetic in grazing geometry is implicated.
No fix was applied and the gates and later M4 stages remain pending. See
Result.md for the evidence and targeted proposals.

### M4b-2i: decision with an independent higher-precision control

The existing downward table fails the unchanged 500→1000 order gate for
both tested worst cells. At 2500 m and 90.98997493734336°, the official
lookup errors are 4.402831 and 1.094409 µm, order 2.00828, with a revised
floor of 4.59604e-10 m. Stop; the remaining control sweep and later M4
stages are pending. The table, upward branch and thresholds are unchanged.
See Result.md for independent-control validation and the stencil comparison.

### M4b-2j: centered-stencil early exit

The centered stencil differs from the existing one at every checked
resolution for both rays. The first centered lookup fails the unchanged
500→1000 order gate at 2500 m, 90.98997493734336°: errors 1.556428 and
0.633520 µm, floor 0.000459604 µm, order 1.29678. The experiment stops
there; the production lookup and remaining stages are unchanged. See
Result.md.

### M4b-2k: remaining checks on the original table

The user authorized continuing past, but not erasing, the original-table
500→1000 order failures: 2.00828 at 2500 m and 2.45948 at 2900 m. M4
therefore remains partial. Upward azimuths and the full frozen-table bit
comparison pass; the sampled direction check passes. Between-height lookup
fails because neither branch implements it. The production-model repeat
fails the position and raw-time limits on the sampled controls. See Result.md for all check
verdicts, production results and case-by-case CSVs.

### M4b-2l: between-height lookup and production isolation

Between-height lookup now anchors to an existing stored-height angular result
and integrates the intervening physical ray segment. Exact-height lookup and
arrays are unchanged; sampled midpoints satisfy all absolute gates. At the
worst production cell the independent high-precision reference shows that the
existing table contributes about 0.164 m, while the RK control contributes
about 0.00359 m. Direct quadrature at the query is much closer to the reference;
the specific source within the stored-node/angular evaluation remains unresolved.
No production angular change or blind grid rerun was made. M4 remains partial;
the recorded downward order failures stand. See Result.md.

### M4b-2m: production lookup decomposition

The 91.125° / 119900 m lookup uses production grazing nodes 528–531. The
same lookup with independent high-precision values at those nodes still misses
the gates by 0.173264 m / 0.567542 ns; independent evaluation of the same
four-point formula agrees to sub-nanometre scale. Stored-node errors partially
cancel that approximation error. The standing frozen-array and angular-lookup
constraints leave no in-scope correction established. A production-specific
angular representation or resolution strategy must be chosen and assessed
against the unchanged gates. M4 remains partial. See Result.md.

### M4b-2n: bounded production-resolution experiment

The production grazing branch used 1000 nodes per piece in 2m. The 2000-node
candidate passes the named 91.125° / 119900 m cell but fails position at
79.630976314° / 80000 m. The 4000-node candidate also fails position at the
same case (0.0140777 m versus 0.01 m). The bounded experiment stops; the
original arrays and order record remain unchanged.
See Result.md for the final decision.

### M4b-2o: one-plane spherical correction design

For each observer height, wavelength band and atmosphere, the proposed table
would trace each zenith once in a single vertical plane, keep inward and
outward shell crossings distinct, reuse the trace at every crossed production
height, and rotate position and direction to compass azimuth. At a known
height, it would interpolate the angular displacement on the shell and the
geometric and optical path differences from a same-branch straight ray, using
the existing four-point angular grid. Direction follows the refracted optical
invariant and branch sign; absorption and derivative outputs are retained,
and the time gate uses the full raw optical path. A missing matching straight
crossing at the query or any stencil node falls back to the existing refracted
lookup; physical reachability and ground/out-of-range decisions remain those
of that lookup. The candidate stays separate from frozen data.

The required inexpensive two-cell test failed at the first grazing cell, so
no full correction-table build or one-plane trace production was authorized by
the stop rule. The experimental adapter implements the outward stored-height
case used in that test; other branches and between-height correction use the
refracted fallback and remain unvalidated. The 2n production resolution
candidates are closed. M4 remains partial; see Result.md.

### M4b-2p: full 2000-node production comparison

The 2o correction executed at the 91.125° query and its four selected nodes;
the straight-ray interpolation remainder is only tens of nanometres and
2.67e-7 ns. The 2n table arrays were not retained, so the identical
2000-node-per-piece configuration was rebuilt and exactly reproduced the two
2n saved scores. The full grid has 66 official position and six raw-time
failures; independent-reference classifications are in Result.md. The original downward order failures remain.

### M4b-2q: full independent production grid

The retained 2000-node production arrays and configuration are recorded with
SHA-256 in the 2q artifacts. Independent references now cover all 990 valid
cells. Relative to those references, the direct branch has no table position
or time failures; the grazing branch has 52 position and 10 raw-time failures
across 3500–119900 m. At 91° / 3500 m, replacing stored nodes with independent
values still fails the original formula's gates. The worst-cell decomposition
and final decision are in Result.md; the recorded downward order failures remain.

### M4b-2r: query-angle dip plus outward ray

The dipping segment is evaluated at the actual grazing angle with production
knot splits, then combined with the direct lookup at the complementary angle.
Both 91° cells pass against independent references, but the 119900 m cell
fails the unchanged official position gate (0.019260 m versus 0.01 m). The
prescribed stop therefore applies before the 110-cell grazing sweep; M4 stays
partial and the recorded downward order failures remain. See Result.md.

### M4b-2s: full split-candidate validation

The split candidate was swept across the original production grid despite
official failures. Independent quadrature passes position, raw time, τ and
direction for all valid cells; the original RK reports 20 position failures.
The changed grazing calculation has unmeasurable floor-aware convergence, and
the historical downward order failures remain. Multiprecision RK control validation and
corrected-control scoring are recorded in Result.md.

### M4c: pre-registered grazing convergence floor and classification

This stage does not alter the frozen arrays or `tbr/grazing_split.py`.  It
measures the missing candidate term in the existing height-dependent
convergence floor before rescoring the 500/1000/2000 split experiment.  For
each production height `h`, define

`F_h = max(F_ref,h, F_candidate,h)`,

where `F_ref,h` is the already-measured maximum of MP-RK-versus-independent
quadrature and quadrature-rule variation, and `F_candidate,h` is the maximum
*endpoint position* change caused by the following independently repeated
evaluation of the dipping segment for every one of the 11 grazing zeniths:
the candidate's accepted 50-decimal-point quadrature is compared with a
64-decimal, 32-point-per-panel evaluation using the same production and
extinction knot splitting.  The direct complement is held fixed.  This is a
precision/quadrature variation of the changed calculation, rather than an
assumed epsilon.  It is intentionally a floor estimate, not an accuracy gate.

For each 500->1000 and 1000->2000 pair, use the standing `5 F_h` eligibility
rule.  If either absolute position error is at or below `5 F_h`, report
`floor-limited` and no order.  Otherwise report
`p = log2(error_old/error_new)`: `converged` for `p >= 3`, `not converged` for
`p < 3`.  The position, raw-time, tau, direction, reachability, and original
convergence criteria are unchanged; this protocol only makes explicit the
previously missing measured floor component.  The run writes new M4c CSVs and
does not overwrite M4b-2s artifacts.

The existing 20 original-RK position mismatches will be recorded cell by cell.
Their classification requires both the original-control-versus-validated-MP
position difference and the split-candidate-versus-validated-MP score.  A
cell is called an original-integrator error only when the latter passes the
unchanged 1 cm gate and the former fails it; otherwise it remains unresolved
unless a separately recorded resolution experiment supplies evidence.  No
failure is reclassified from a numerical hunch.

The performance run will time the same cached production arrays and the 110
grazing inputs, separating first use of a zenith from a cached reuse.  It will
record median and p95 wall-clock time and calls/s.  It will report—not
adopt—a proposed acceptance limit.  Runtime extrapolation may use only
photon-bunch counts measured from a named `muon_cherenkov_3d` output; if none
is available, it will explicitly be reported as unavailable rather than
invented.

### M4d: requirements, skip audit and cache workload

Pin mpmath 1.3.0, the version used for the existing MP controls, and check the
focused multiprecision tests in a clean virtual environment. Run the full
suite with `pytest -rs` and the CHPC extinction data; enumerate skips and
compare the skipped tests with the baseline at `43faa5c`. If the C++ dump is
absent, preserve the skip and identify the missing external prerequisite.

Inspect the production call and the split adapter's actual LRU key and replay
available measured shower directions through an instrumented equivalent of the
cache. Record provenance, coordinate assumptions, valid branch eligibility,
counts and limitations. Use the already measured M4c times: 276.8 ms cold and
0.3708 ms cached (medians), and 1.188 s cold and 0.3864 ms cached (p95).
The sum of individual p95 times is a workload scenario, not a measured shower
p95. State whether directions are true observer-launch angles; never infer
that detector-frame directions are interchangeable with them. No new pass or
fail threshold is introduced. Propose a performance budget based on the
measured workload, subject to reviewer approval.

M4d follow-up: the dump-only 100 GeV run used a 9e6 GeV muon cutoff, so it
cannot represent a shower. Repeat with a 1e7 GeV primary and explicit CSV
output; report recorded bunches and actual production lookup counts separately.

### M4e: recorded-hit direction and cache diagnostics, pre-run protocol

The 15 m run wrote CSV, not eventio. Its `dir_x,dir_y` are telescope-plane
components (application recorder's eventio writer explicitly calls them
shower/projection coordinates), not ground-horizontal cosines. Consequently
`acos(sqrt(1-cx²-cy²))` measures angle relative to the telescope axis and
must not be labeled observer zenith. As a checked diagnostic, compute that
formula separately. For the observer launch direction reverse the recorded
ground-frame arrival vector: `u=(-dir_ground_x,-dir_ground_y,-dir_ground_z)`.
Use the local outward radial unit vector at the recorded telescope-plane hit,
reconstructing hit position from `x_m,y_m` and the 88°/270° telescope basis;
observer zenith is `acos(clamp(u dot rhat / |u|))`. Values are recorded
decimal-rounded CSV, so the zenith is a hit-position approximation to the
observer and is not a full-precision attempted-lookup key.

**Recorder correction before replay:** inspection of `Cherenkov.inl` shows
the recorder receives the sampled emission `dx,dy,dz` in its ground columns,
and projects those same components into its telescope columns. Thus neither
is a refracted arrival vector. The calculation above is only an
emission-direction proxy projected against the hit radial; it cannot establish
the observer-launch angles or cache hit rates. Keep both numerical diagnostics
explicitly labeled as proxies.

Replay angles in recorded order in a 512-entry LRU. First cast the reconstructed
zenith in radians to float32 to study quantized recorded-hit keys; these are
not actual production keys (the adapter takes float64 degrees). Also use
nearest-integer bins `floor(theta / width + 0.5)` for widths 1e-7, 1e-6,
1e-5, 1e-4 rad. Report both distinct keys and cache misses/hits, and cold plus
cached sums `0.2768*miss + 0.0003708*hit` seconds and
`1.188*miss + 0.0003864*hit` seconds, respectively. The second sum is not a
shower p95. These represent hypothetical cache access for every recorded hit,
not actual split calls; actual `GrazingSplit` only invokes its dip cache for
eligible theta >90°. Bin widths are diagnostics, not accuracy criteria; no
quantization accuracy claim or new pass threshold is made.

**Proposed external instrumentation, not implemented:** at each actual
backward lookup after an observer direction has been reconstructed, log its
full-precision zenith, validity/branch and sequence number per shower; a
binary float64 stream or a separate CSV with a versioned header is suitable.
An optional in-memory histogram/LRU counter could reduce output size but must
retain all bin definitions and event boundaries. Buffered per-thread output
avoids per-attempt file I/O; measure overhead with instrumentation on/off and
report wall time and bytes, as it is presently unknown. Compile it only behind
an off-by-default diagnostic build flag and leave production behavior intact.
The existing forward table call does not itself supply an observer-launch
direction for every attempted photon, so instrumenting it alone is insufficient.

### M4f: straight-line geometric proxy availability

The 15 m recorded-hit CSV has telescope-plane hit coordinates and emission
altitude but no emission x/y position. Therefore a hit-to-emission chord and
its straight-line observer zenith cannot be reconstructed from these fields.
Per the review instruction, stop without inventing missing coordinates or
running a binning replay. The instrumentation proposal remains unapproved.

## M5 — forward inversion, and the revised route to CORSIKA 8

**Historical route.** This section records the M5-only proposal and its
validation. The 2026-12-20 M7 revision governs transport selection.

Status: method validated (`Result.md M5`).  The C++ port is **proposed, not
approved**; no code under `corsika/` has been touched.

### Decision (proposed)

The production implementation of the curved-ray lookup moves from *“build a
(zenith, h_obs) table and interpolate along stored paths”* to *“invert the
regularized quadrature per photon”*.  The table is demoted to an optional
**predictor**: its only job is to place a bracket within ≈1°, and the result must be
shown to be independent of it.

### Why

* no node grid, so the M4b-2 convergence ladder and its per-cell order gates
  disappear as a class of failure;
* no between-height interpolation, so the M4b-2l … 2n discrepancy analysis is
  superseded as an implementation concern;
* the control is `ExactTracer` photon by photon, not another table (M4a–M4e);
* accuracy and speed are measured on the same 20 000-photon record: θ ≤ 2.3 µrad,
  `|δs|` ≤ 8.7 mm, 318 µs/photon = 20× the tracer, 0 refused.

### Reviewer decisions, 2026-12-17 (taken before the M5b run)

The four questions below were answered by the reviewer on 2026-12-17.  They are recorded
as decisions with the original wording kept, and they change what M5b is evidence *for*.

1. **The arrival zenith θ is not required.**  The production per-photon call is
   `traceCurvedGround(x0,y0,z0, dx,dy,dz, λ)` (`Cherenkov.inl:2719`) — the photon's own
   direction is an input, so `sin θ = p / u(h_obs)` is arithmetic, not a solve.  `theta_obs`
   is read only as `|sin θ|` (the absorption-table axis, `Cherenkov.inl:3109`, `:3450`) and as
   diagnostic CSV columns; it is *set* algebraically at `CurvedRayTable.hpp:1320`.
   `cherenkov_hits.csv` stores the photon direction explicitly (`dir_ground_*`, the emission
   direction in the root frame) and carries no θ column.  **Decision: skip the
   position → θ root find on the production path**; `forward_state` (the inverse) is retained
   as the M5 validation stress test and as the harder, more general query.
2. **Tolerances.**  `L_opt ≤ 3 cm` (0.1 ns) **at every photon**; geometric `s` to 1 cm up to
   ≈200 km and unconstrained beyond; the old "position ≤ 1 cm" gate is **dropped**, because in
   the production shape the emission position is an input, not a reconstruction.  The
   previously recorded lever ("cm up to 200 km relaxes δθ 7× and saves ≈6 sweeps") is
   **withdrawn**: with the root find gone there are no sweeps to save, so this is a validation
   tolerance and not a cost knob.
3. **τ to 1 %** (the existing M4 gate).  The extinction-on record is deferred to a new
   milestone **M5f**; M5b stays extinction-off (`USE_EXTINCTION = False` in the record), so
   τ is not validated by M5b.
4. **No compiled port yet.**  M5b must first show the inversion is at least as accurate as the
   table on identical photons; compile only if it wins.  The M5c gate is **re-based**: its
   "beat the table's cached 170 µs" was a *Python* measurement, whereas the C++ yardstick is
   `traceCurvedGround` at **0.449 µs/photon** (bare lookup 0.32 µs, telescope-plane table
   2.5 µs, build 29.5 s / 214 MB once and cached on disk — `corsika/applications/
   README_CHERENKOV.md` §13.2).  A compiled leg is expected at *parity* (0.2–0.5 µs), so the
   case for the inversion is memory/build/robustness, not speed.

### Decision block: inversion versus the table (for review)

**Measured inputs updated 2026-12-17 by M5b (`Result.md` §M5b).**  The cost model below was
written against *Python* timings; the production yardstick is the C++ `traceCurvedGround` at
**0.449 µs/photon** with a 29.5 s / 214 MB build cached on disk.  Measured on identical photons:
the inversion leg is 18.3 µs (24 nodes), 52.7 µs (64), 110.9 µs (128), 201 µs (256); the table's
warm lookup is 196–252 µs at a stored height and 2.1–3.3 ms between heights, with a
**10.0–18.1 s median cold build per observer altitude** (95th 27–47 s) — one build per photon on
this record.  Accuracy trades places with the sample, and **the whole record settles it in the leg's favour at 256
nodes only**: per photon on all 98 499, the 3 cm `L_opt` gate is failed by **495 photons** for the
table (max 0.736 m, all at `s ≤ 37 km`) and by **6** for the 128-node leg (max 45.8 mm, all at
`s > 1 100 km`) — disjoint regimes — while the **256-node leg fails none** (max 1.65 mm).  Stage H
shows the table's 495 are a node budget rather than a limit (736 mm at `n_p=500` → 53 µm at
`n_p=4000`, at 8× the build cost).  The table's production advantage is the compiled constant factor
plus amortisation across photons that share a direction.


The choice between the two routes is not "which is more accurate" but a cost model
plus two open requirements.  Let `N` be photons and `D` distinct (θ, h_obs)
directions:

```text
table      :  D × cold  +  N × cached
inversion  :  N × 318 µs          (uniform, no cold case)

original table  (207 µs cold / 170 µs cached)  -> table wins iff  N/D > 1.4
split candidate (277 ms cold / 371 µs cached)  -> inversion wins for every N, D
compiled inversion (~30–60 µs projected)       -> inversion wins for every N, D
```

Measured inputs to that model (`Result.md` M4c and M5): 170.1 µs / 207.3 µs (original
table, cached / new zenith), 370.8 µs / 276.8 ms (split candidate), 318 µs (inversion,
20 000 photons, `brent` cap 30).

**Where the table still wins**

1. cached throughput — 170 µs vs 318 µs — for workloads with strong direction reuse
   (`N/D > 1.4`);
2. interpolated direction at footprint nodes, 2.5e-4 µrad; but that figure is against
   the MP control *at grid nodes*, so it excludes zenith interpolation and carries the
   same model-versus-tracer difference as the stored values;
3. a one-call-per-photon-bunch shape inside the C++, until the sweeps are compiled.

**Where the inversion is the better engineering answer**

1. no rebuild per geometry, no node grid, no convergence gate: the M4b-2 / M4c class
   of failure cannot occur;
2. accuracy is a chosen tolerance per photon, not an emergent property of a node
   budget;
3. clean path length and timing (8.7 mm worst, no position crosstalk) and a position
   that is exact by construction;
4. uniform cost — no cold case that is 10³× a warm one;
5. the control is `ExactTracer`, photon by photon, not another table.

**Acceptance criteria added to the gates below**

* **M5b** must run the three-way head-to-head on identical photons and the same
  atmosphere model — table lookup, `ExactTracer`, inversion — reporting per-photon
  wall time with the table's cold/warm split kept separate and the build excluded,
  plus position, direction and path length against the tracer.  The comparison is
  like-for-like or it is not evidence.
* **M5c** must beat the table's *cached* per-photon cost (170 µs) in addition to its
  accuracy gate; a compiled inversion that is only as fast as the numpy version does
  not change the decision.
* Neither gate may be closed by mixing samples: the table's control grid and the photon
  record are different footprints (990 cells, production model, versus 20 000 photons,
  primary model), and removing that difference is the first task of the head-to-head.

### What survives from M4, what is retired

| keep | retire (implementation route) |
|---|---|
| the contract: `u = n r`, `p` invariant, primary vs production model, above-grid policy, extinction handling | the M4b-2 node-convergence ladder and its gates |
| the control set and the metric targets | the Chebyshev join rules and the split-candidate machinery |
| the regularized `t = √(d + a²) − a` substitution | the table as the source of truth |
| the M4f instrumentation proposal (still unapproved) | — it stays proposed, but leaves the critical path |

### C8 telescope geometry before the port

Use a fixed CORSIKA 8 telescope plane in `Test_Backward_Ray`. Reproduce the
observation-level and telescope offsets, the pointing basis with its vertical
fallback, the 2-D aperture cut, and the geometry of applying a selected
re-centering track. Evaluate C8's straight crossing and curved-ray pre-cuts
alongside the curved reference so false rejections can be counted.

Use `scripts/c8_telescope_benchmark.py` to generate a seeded record with
random wavelengths, ranges, and directions. Sample inside and outside the
aperture, on both sides of the rim, and away from the plane. Save each launch
state and the plane frame so every candidate can receive the same input.
Measure crossing and aperture agreement against the Cartesian tracer on the
same atmosphere and report impact and group-path errors. Include an offset
or re-centered telescope as a second geometry.

M5 uses the frame directly. The completed M4 replay uses a signed
sphere-to-plane continuation from its predicted state. At 500 angular nodes
with the exact height stored, M4 left 148 reference crossings unserved and
misclassified 89 aperture decisions among answered rays. M5 passed all
6,000 paired decisions. See Result.md for coverage and error details.
This shared geometry check comes before integrating a replacement in C8.

### M4 and M5 detector-plane routing scan

Rotate the 15 m telescope at 2,944 m to each arrival sight zenith from
0° to 100°. Use 1° increments across the full span and 0.1° from 85° to
96°, with explicit 89.95° and 90.05° rows. Cover sea-level-adjacent heights
through 119.9 km, with extra heights around the observation sphere and
between M4 stored heights. For each cell, trace the reachable radial
branches at 400, 550, and 700 nm through the disk center and two points
near its rim. Use the primary atmosphere, group timing, and the MODTRAN
extinction slabs for the independent Cartesian reference.

An M4 candidate cell requires every reachable sample to produce a plane
crossing and the correct aperture decision within 1 cm impact error,
0.01° direction error, 0.1 ns timing error, and 1% relative optical-depth
error. Report geometric path and absolute absorption-probability errors
as separate quantities. Measure warmed scalar CPU time for M4 sphere
lookup, M4 with the signed plane continuation, and M5 through the plane
with extinction. A speed-qualified cell requires M4's full plane route
to be faster on each matched sample. An M5 fallback is qualified only
where its sampled rays pass the same limits. The cells provide evidence
for a subsequent routing rule using the tested detector pointings,
production heights, wavelengths, and aperture offsets.

### C++ implementation plan (proposal)

1. port `_leg_quadrature`, `_u_rise` (the stable Δu) and the 50-node primary spline
   as one allocation-free scalar function;
2. the three branches, with the perigee depth as the branch-2 variable;
3. Brent/Dekker root find with the inner-half safeguard and a per-entry freeze; the
   sweep cap follows from the tolerance budget, not from a fixed constant;
4. one photon per thread — the natural parallel unit, unlike the table's grid build;
5. caching: the only reusable object is the (h_obs, h_p, q) predictor grid, keyed by
   model + tolerance.  The per-photon inversion has no cache key, which replaces the
   M4d LRU discussion for the production path;
6. gates: the same three-way comparison against `ExactTracer` on the same 10⁵ control
   set, plus a timing gate (≥10× the C++ tracer at centimetre accuracy).

### Budget derivation (for review)

* `δs ≈ s·δθ`; centimetres at `s` = 1.4e6 m ⇒ `δθ` ≤ 4e-7 deg;
* sweeps = log₂(bracket / δθ) ≈ 20–28 from a ±2° chord bracket;
* measured per-sweep cost ≈ 10.5 µs at 20 000 photons in numpy, ≈90 % of it array
  overhead; compiled scalar projections 5–10× single-thread, 30–100× threaded;
* the numpy floor at centimetre accuracy is ≈230 µs/photon, so the 10–100 µs target
  **requires the compiled port**, not a setting.

### Milestones and gates (pre-registered)

| id | content | gate |
|---|---|---|
| M5a | photon record (generator) — done | reciprocity ≤ 1e-4 m, radius landing ≤ 1e-4 m, drift ≤ 1e-9 |
| M5b | forward lookup vs `ExactTracer` on 10⁵ photons **plus the three-way head-to-head** — **run 2026-12-17**, `Result.md` §M5b | inverse (the stress test): δθ ≤ 1e-2 deg **pass** (2.33 µrad), `\|δs\|` ≤ 1 cm **pass** (8.05 mm), 0 refusals **pass**.  Production leg (decision 1): `\|δs\|` **16.79 m at 24 nodes** (fail); at 128 nodes 45.8 mm worst = **6 fails of 98 499, all at `s` > 1 100 km** (pass or fail depends on Q5); at **256 nodes 1.65 mm worst, 0 fails — pass**.  On the whole record the table **fails too**: 495 photons over 3 cm, max 0.736 m, all at `s` ≤ 37 km (stage H: a node budget, not a limit).  Per-photon wall time with the table's cold/warm split separate: reported |
| M5c | compiled implementation | **re-based by decision 4**: same accuracy on the same set, and measured against the **C++ yardstick 0.449 µs/photon** (`traceCurvedGround`), not the Python 170 µs.  Deferred until M5b's accuracy case is closed |
| M5d | predictor independence | bracket placed within 1° for ≥99 % of photons; results inside the M5b gate with the predictor disabled.  **Not applicable to the production shape** (no root find, no bracket); it applies only to the retained inverse |
| M5e | shower-level telescope-plane crossing | **Passed standalone replay.** All 6,229 recorded CORSIKA bunches and 768 shifted-plane controls agreed with the Cartesian reference on crossings and 15 m aperture decisions. Worst impact differences were 2.77 µm and 0.149 mm, respectively. See Result.md §M5e for coverage and the near-parallel guard. |
| M5f | extinction on: τ to 1 %, the group optical path, the perigee sum rule | **Passed at 400 nm** on all 105,000 canonical geometries. Zero τ or group-path failures. Worst relative τ error 3.96e-7 and worst group-path error 15.44 mm. The sum check passed on all 5,001 returning trajectories. See Result.md §M5f. |

### Reviewer questions and Q5 decision

The Q5 contingency in the historical M5b milestone row is resolved by
the dated decision below.

**All four were answered on 2026-12-17.** Their answers and consequences are
under *Reviewer decisions* above. The four original questions are kept for provenance:

1. Does the production C++ need the sight zenith θ at all, or only `s`, `L_opt` and
   the arrival time?  Only θ is expensive.
2. Does the grazing tail need centimetres, or is centimetre up to ≈200 km with metres
   beyond acceptable?  A 7× tolerance relaxation saves ≈6 sweeps.
3. Is `L_opt` needed at centimetre level, or only `τ` to ≈1 %?
4. Approve the compiled port (numba first; C++ only if it must live in the C++ side)?

**Q5, decided 2026-12-20. Strict reading.** The absolute optical-path error
`|δL_opt| ≤ 3 cm` applies to every transported photon at every distance,
including `s > 200 km`. Passing only up to 200 km fails this gate. The
200 km qualifier belongs to the separate geometric-path criterion in Q2.
The historical 128-node result on the 98,499-photon exact subset had
zero failures inside 200 km and six beyond it, with a maximum of 45.8 mm.
Under Q5 that configuration fails. M7c may try 128 nodes for
`s ≤ 200 km` purely to save runtime, subject to the same 3 cm limit at
every photon.

### Revision note on the M4 sections

`## M4b update` … `### M4f` are retained as the **accuracy reference** for the table
formulation.  They are no longer the implementation route; that is M5.  Nothing in
the M4 sections is withdrawn as a measurement.

## M7 — M4 cull, C8 transport, and M5 fallback

**Planned on 2026-12-20.** M7a is in progress; M7b–M7d are pending.
The [result section](Result.md#m7--m4-cull-c8-transport-and-m5-fallback)
records the preliminary synthetic reproduction and profile smoke checks.

### M7 scope and method roles

**C8** means the active `corsika/corsika/modules/cherenkov/CurvedRayTable.hpp`
in the [Muon_Trinity fork](https://github.com/Teikiet/Muon_Trinity), used
by the Cherenkov tracing path in `corsika/applications/muon_cherenkov_3d.cpp`.
Only this fork table is in scope for the standalone copy. The standalone
bench uses its own atmosphere interface and requires no CORSIKA
framework build or upstream KIT source.

- **C8 forward lookup.** The photon emission position and launch
  direction determine the refracted impact on the observation sphere and
  the path and timing to it. The previously reported integrated C++
  `traceCurvedGround` table route took **0.449 µs per photon** in its
  benchmark. This is a historical sphere-route measurement. M7d measures
  the complete route to the telescope plane.
- **C8 representation.** It stores residuals relative to an analytic
  straight reference and interpolates them with bicubic Hermite using
  derivatives. The roughly ninefold theoretical error-bound comparison
  with four-point cubic Lagrange is a motivation under the assumptions
  of the comparison, rather than an expected numerical result for these
  photons. The table supports opt-in caching and reports refusals,
  including `Upgoing`, `BeyondCritical`, and `Grazing`. M7 sends
  returning and sight-zenith `> 90°` cases outside its admitted route
  to M5.
- **M4 backward lookup.** M4 stores full values using the ray invariant
  `p`, Chebyshev nodes in `cos θ`, a
  `√(cos θ − cos_limit)` grazing transform, and four-point Lagrange
  interpolation. Connecting an emitter and telescope requires solving
  for the launch direction and checking all physical roots. The
  estimate of 10–50 lookups per solve is unbenchmarked. M4's branch and
  reachability work belongs in the cull. A forward C8 lookup supplies the
  transport for a given launch and does not by itself solve the
  emitter-to-telescope reachability problem.
- **Validation baseline.** The C8 documentation reports **4.2 mm**
  worst impact error for the strict synthetic exponential-atmosphere
  grid against an independent RK4 reference
  (`corsika/applications/README_CHERENKOV.md`, §13.2, and
  `tests/modules/testCherenkovCurvedRayTable.cpp`). The matched
  C8-on-Trinity, two-profile, M2-validated ExactTracer/DOPRI5 comparison
  under the strict 3 cm gate is pending in M7d.

Evaluate forward landing and timing at the same telescope plane against
the same reference. Backward root error and forward landing error are
different observables. Record C8 refusals by reason and route them to M5.
A C8 transport failure means it answered with `|δL_opt| > 3 cm`.
Refusals consume fallback time and enter the coverage counts. An
out-of-tolerance answer enters the accuracy failure count.

### M7 target pipeline

1. **M4 cull.** First test whether an entire track segment's Cherenkov
   cone can reach the telescope, then test individual photons in
   surviving segments. Account for all physically possible branches,
   including returning rays and both roots where they exist. Reject a
   segment or photon only if no physical path exists, or if every
   possible approach is farther than the aperture radius plus
   `δ`. Pass on out-of-domain or uncertain inputs, including grazing
   cases and rays near a fold.
2. **C8 default transport.** Every cull survivor enters the C8 routing
   decision first. Use C8's returned plane result as the final answer
   on an admitted, successful query. Handle the sphere-to-plane
   continuation as part of the transport route. A fold flag from M4
   or a sight zenith outside the admitted range is a routing refusal
   before the C8 lookup. Preserve C8's own refusal statuses separately.
3. **M5 final fallback.** Transport C8 refusals, including preclassified
   folds, grazing/returning cases outside the C8 route and the
   `> 90°` cases specified above. Choose the node layout by distance
   and geometry under the strict Q5 limit (M7c).

The cull is **one-sided**. A false rejection loses a reference aperture
hit. A false accept sends a reference miss onward and costs runtime.
The cull set must show zero false rejections. Measure and report false
accepts, plus cull fractions per segment and per photon. The margin
`δ` is the extra distance added to the aperture radius for the cull.
It must cover at least the measured worst M4 interpolation error in
each culled region and is separate from the 3 cm transport limit.
Use a bound that accounts for launches within the segment cone, all roots,
and the uncertainty in the closest approach. Pass on cases where that
bound is unavailable. A smaller `δ` is acceptable only with zero
false rejections on the test set.

A **fold** is where the landing point reverses its trend as the launch
angle varies and two launch angles can connect the endpoints. Small
table errors can strongly perturb the solved angle there. **Grazing**
rays pass near a horizontal direction at their lowest point or near a
critical angle. **Returning** rays descend, pass a turning point, and
rise. M4 must account for them when culling, and M5 handles their
transport in this route.

### M7 subtasks in order

#### M7a — standalone C8 copy

- Copy the current `CurvedRayTable.hpp` into `Test_Backward_Ray`.
  Use the active header, leaving the `.preD_*`, `.preVarB_*`, and
  `.snap_*` snapshots as historical references.
- Provide a minimal standalone wrapper, using pybind11 or a small C++
  driver. Expose the lookup outputs and refusal status for every query.
  Use the same photon inputs and refractive indices as M4 and M5, with
  separate runs for the primary smooth and production atmosphere models.
- First reproduce the synthetic exponential RK4 benchmark's **4.2 mm**
  worst impact as a copy-and-wrapper check. Then connect the copied
  table to the bench profiles. Trinity validation is the M7d gate.
- Keep all implementation changes under `Test_Backward_Ray`.

#### M7b — M4 cull-table upgrade

- Preserve the original table as `M4_old`. Build `M4_new` with
  residual storage relative to the analytic straight path, bicubic
  Hermite interpolation with exact derivatives, explicit refusal
  reasons for low-confidence regions, and tables that can be cached
  and reused across events.
- Retain backward root finding and returning-ray coverage. Include
  both physical roots in the safety assessment.
- Measure worst errors for both versions by ordinary, near-fold,
  and grazing region, with `N` and `2N` builds for the error estimate.
  Use these measurements to guide a tighter `δ` and validate the
  cull in M7d. Report the near-fold region separately because solving
  for launch angle amplifies errors there. Report an accuracy gain
  only after measuring it. Earlier improvement projections, including
  the 0.736 m to mm–cm projection, are withdrawn.

#### M7c — distance-dependent M5 node layout

- Try a graded node layout such as 64/128 → 128 → 256 by path length,
  with an extra band for grazing or returning rays.
- Rerun the strict 3 cm gate on the **103,499** photons in the prior
  M5b plotted-plane gate sample. The measured baseline is 256 nodes
  everywhere, with zero optical-path gate failures on that sample.
  If any photon in a region fails under the graded layout, use
  256 nodes there and verify the revised layout. A 128-node band
  for `s ≤ 200 km` is eligible only as a runtime saving under Q5.

#### M7d — compare C8, M4_old, M4_new, and M5

**Accuracy.** Run identical inputs and matched atmospheres against the
M2-validated ExactTracer/DOPRI5 reference. Use the canonical
**105,000-photon numba record** `random_photons_numba_with_returns.npz`
for headline figures and counts. Report the **98,499-photon exact
subset** from `random_photons_exact.npz` as the independent cross-check.
Keep those counts separate from each other and from the **103,499**
canonical photons in the earlier M5b plotted-plane gate sample used
by M7c. For all four variants report worst landing and optical-path
errors at the telescope plane, count failures of the strict 3 cm
optical-path gate, group refusals by reason, and report the fraction
answered. Where M4 is evaluated for transport accuracy, score the
resulting plane impact against the same forward reference.

**Cull safety.** The canonical back-traced accuracy records are
conditioned on arrival. They can expose false rejections of reachable
rays and lack the representative miss population needed to measure
realistic cull efficiency and false accepts. Build a separate test set
for both `M4_old` and `M4_new`:

- Use real Trinity track segments and photons sampled uniformly in
  azimuth on each Cherenkov cone.
- Label hits and misses with forward ExactTracer tracing through the
  real telescope plane, aperture radius, and acceptance.
- Oversample photons within a few `δ` of the aperture edge and near
  folds or grazing. Cover several shower zeniths, telescope distances,
  and returning geometries.
- Report the confusion matrix, segment and photon cull fractions,
  and a `δ` scan. Require **zero false rejections** and report
  false accepts as a runtime cost.

**Speed.** Measure end-to-end µs per photon by zenith, including the
cull, C8 transport, telescope-plane continuation, and the M5 fallback
share. Report the share routed to M5 at each zenith. Compare with
**pure M5 at 256 nodes** on the same photons and machine. Compile where
possible and label every timing with its language and build. Keep
Python/Numba and C++ benchmarks in separate comparisons.

The [2026-12-19 M4/M5 routing scan](Result.md#detector-plane-scan-for-m4--m5-routing)
is historical evidence. It found 3,508 cells where M4 qualified and
was faster, 1,258 M4 coverage gaps, and 91 M4 accuracy or aperture
failure cells. M7d replaces it as the pipeline qualification because it
adds C8 and tests cull safety on a realistic hit/miss set.

### M7 acceptance

- **Zero false rejections** on the cull test set.
- **`|δL_opt| ≤ 3 cm` for every transported photon**, regardless of
  distance or whether C8 or M5 supplied the transport.
- **Measured end-to-end speedup at every tested zenith** over pure
  256-node M5 on the same inputs and machine.

Claim combined speed and accuracy across the tested zeniths only
after M7d meets all three criteria. Commit benchmark scripts and CSVs
with dated results. Keep temporary files and large arrays on scratch.
Rerun `git status` and the test suite and report their results.

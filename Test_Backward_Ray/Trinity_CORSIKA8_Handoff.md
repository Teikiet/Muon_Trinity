# Trinity_CORSIKA8_Handoff.md — session handoff: M5, the forward inversion

**M4 / M5 hybrid scan.** The fixed C8 aperture scan covered 202
pointings from 0° to 100°, 42 emission heights from 25 m to 119.9 km,
three wavelengths, and three aperture offsets. Of 4,857 reachable
cells, 3,508 met all four M4 accuracy limits and were faster through
the plane in warm scalar Python timing. M5 met the limits and matched
the aperture decisions on all 43,198 reachable samples. See
`plot/hybrid_routing.png`, `results/Telescope_hybrid_cells.csv`, and
`Result.md` for the sampled routing ranges and timing scope.

**Fixed C8 telescope benchmark.** `scripts/c8_telescope_benchmark.py`
generates a shared random record on a configured telescope plane,
including near-rim hits and misses and rays that never cross the plane.
CHPC testing found zero M5 crossing or aperture disagreements in 5,000
nominal and 1,000 re-centered cases after stabilizing submillimetre radial
increments near a turn. The M4 replay on the same rays used 500 angular
nodes with exact emission heights and signed continuation from the
observer sphere. It left 148 crossings unserved and misclassified 89
aperture decisions. The test covered plane arrival zeniths 80.06°–97.79°
and emission altitudes 11.45 m–63.21 km. See `Result.md` for the saved
records and branch details.

**M5e update (2026-12-19).** The standalone crossing calculation passed
replay on all 6,229 recorded CORSIKA bunches and 768 shifted-plane controls
on CHPC. The impact location agreed with the Cartesian reference to
2.77 µm on captured shower rays and 0.149 mm on controls, with identical
15 m aperture decisions. See `Result.md` §M5e for scope and artifacts.

**M5f update (2026-12-19).** The extinction and group-timing validation passed
on all 105,000 canonical geometries at 400 nm, including the sum check on all
5,001 returning trajectories. Worst relative optical-depth error was 3.96e-7.
Worst group optical-path error was 15.44 mm. CHPC job `33342446` ran on
`kp259`. See `Result.md` §M5f for the method and artifacts.

Written 2026-12-17 by the assistant session that produced it, for the next AI session
(and the human reviewer) to continue.  Companion documents, all in this directory:

* `Plan.md` — design, decisions, pre-registered gates.  **Read `## M5` (line ≈586) and
  its `### Decision block: inversion versus the table` (line ≈609) first.**
* `Result.md` — measured numbers per milestone.  **Read `## M5` (line ≈2252), especially
  `### Three-way comparison: table lookup, exact tracer, forward inversion` (line ≈2431).**
* `README.md` — index level: `## Forward lookup (M5)`, the pinned inputs table, and an
  `### M5 status` blurb at the end.

This handoff exists because the session changed the *implementation route* for the
curved-ray table in CORSIKA 8: from “build a (zenith, h_obs) table and interpolate
along stored paths” (M4) to “invert the regularized spherical quadrature per photon”
(M5).  The M4 route is retained as the accuracy reference; nothing measured there was
withdrawn.

---

## 0. Read this first — 30-second orientation

* **What M5 is.**  Given where a photon *is* in the atmosphere (emission altitude
  `h_p`, horizontal coordinate from the detector `x_p = (R_E + h_p) sin φ`) and the
  detector altitude `h_obs`, return the arrival state: sight zenith at the detector,
  local zenith at the emission point, geometric path length `s`, optical path
  `L_opt`.  No table, no interpolation nodes, no ODE integration — one regularized
  Gauss–Legendre leg per photon plus a 1-D root find.
* **Status (2026-12-19).**  M5b is run.  The **256-node leg is the usable setting**: on the canonical
  105 000-photon record it passes `L_opt ≤ 3 cm` at every photon (0 of 103 499, worst 0.01539 m —
  only **1.9× margin**), fails `|δs| ≤ 1 cm` on 2 photons (worst 0.01538 m), and beats the table on
  84.6 % of photons by that measure.  The **curve table fails 495** photons on `L_opt` (worst 0.736 m)
  and 2 434 on `|δs|`, every one of them inside 200 km.  See **§0c** for the figures and **§0b** for
  the decisions.
* **The strongest single result — the two methods fail in DISJOINT regimes.**  The table's failures
  are all *base* photons: short, near-horizontal legs with the emission 0-0.7 km above a 3.0-3.1 km
  detector (`h_p` 3.00-3.09 km, θ 89.9-90.0°, `s` 1.1-3.5 km), where its error is ~5e-4 relative and
  purely geometric.  The leg's failures are all *returning* (turned/perigee) rays: `h_p` 107-119 km,
  θ 90.4-91.1°, `s` 1 296-1 405 km.  Neither sample ever contained both, which is why the earlier
  samples disagreed about who wins — and it is the physics basis for a hybrid.  Source:
  `results/M5b_gate_worst.csv`.
* **The cost verdict depends on the protocol, not the method.**  `_table_worker` times the FIRST
  lookup on a freshly built table (**262 µs**), not a reused table (**154.8 µs**,
  `results/M5b_lookup_bench.csv`), and the between-height branch of the production shape is
  **2 968 µs**.  The leg's 225.5 µs is a *batch* number; one photon per call it is **1 127 µs**.  So
  the table wins on reuse (1.4× batched, 7.3× per call) and loses when charged a build; against the
  compiled C++ table (0.449 µs/photon) everything here is 345-55 000× away.
* **Open work.** The table predictor and the proposed graded grid in `t` remain open.
  Decision Q4 defers the compiled port. **Q5 is open** (see §0b).
* **The one relationship to remember.**  `δs ≈ δpos ≈ s·δθ`.  Everything about
  tolerances follows from it; see §4 and §5.
* **Do not** run bare `python`/`python3` for scripts: `/usr/bin/python3` is 3.6.8 with
  numpy 1.14 and no numba.  Use
  `/uufs/chpc.utah.edu/common/home/u1520754/miniconda3/bin/python` (3.13.2, numpy 2.3.4,
  numba 0.62.1, scipy 1.16.3).  The notebook kernel is the conda env `jupyter_env`.

---

## 0b. M5b has since been run (2026-12-17) — read this before §1

Four reviewer decisions were taken and the like-for-like head-to-head was executed.  The state
is now:

* **Q1 — the arrival zenith θ is not needed on the production path.**  `traceCurvedGround(x0,y0,z0, dx,dy,dz, λ)`
  (`Cherenkov.inl:2719`) takes the photon's own direction as an input, so `sin θ = p/u(h_obs)`
  is arithmetic; `cherenkov_hits.csv` stores the direction explicitly and carries no θ column.
  The position→θ root find is skipped on the production path and retained only as the M5
  validation stress test (`forward_state`).  Consequence for the figures: the direction row is flat
  at the floor **by construction** — `theta_emit = atan2(p, sqrt(du (2p+du)))` is algebraic and
  bit-identical at 24 / 128 / 256 nodes while `s` moves 16.86 m over the same ladder — so the
  direction and position panels now carry an in-panel box explaining it instead of looking like a
  plotting bug.  The figures are now **six standalone files** (`plot/m5b_{direction,position,timing,
  path,optical_path,lookup_steady}.png`, one 3-panel row each, leg = 256 nodes throughout, colour bar
  spanning the data with no tolerance marker/contour, titles 11 pt / notes 9 pt), drawn from
  `random_photons_numba_with_returns.npz` (105 000 = 100 000 base + 5 000 returning, 103 499 in the
  plane); the cost figure uses the **reused** table (154.8 us, `scripts/m5b_lookup_bench.py`) because
  the per-photon build is a benchmark protocol, not usage.  Rendered on CHPC via
  `slurm/m5b_plots.sbatch`.
* **The M5 "8.7 mm" was an artifact of the inverse.**  Given the same θ — the production shape,
  which is what the C++ asks — the M5 default of 24 quadrature nodes is **16.79 m** off at the
  worst photon; 128 nodes give 45.8 mm; **256 nodes give 1.65 mm and are the only setting that
  clears `L_opt ≤ 3 cm` at every photon (0 failures of 98 499)**.  Mechanism: the integrand's
  scale `a = √(margin/u′)` is centimetres near the horizon while the leg spans 10⁴–10⁶ m, so the
  Gauss nodes never resolve `t ≲ a`.  Splitting at the spline knots does not help (worse, in fact).
  **Q5 (open)**: whether `L_opt ≤ 3 cm` carries the `s ≤ 200 km` qualifier decides the 128-node
  leg — 0 failures inside 200 km versus 6 failures beyond it (max 45.8 mm, all at
  `s` = 1 160–1 213 km).  M5c decides.
* **Q3 — τ to 1 % is deferred to M5f.**  Every record used here has `use_extinction = False`, so no
  number in this handoff validates `τ`; the extinction-on record (τ to 1 %, the group index, the
  perigee sum rule) is M5f.
* **Accuracy trades places with the sample — and the whole record (98 499 photons) settles it as a
  per-photon count, not a percentile.**  The table **fails the 3 cm gate on 495 photons** (0.50 %,
  max **0.736 m**), every one of them at `s ≤ 37 km`: short, near-horizontal legs with the emission
  0–0.7 km above a 3.0–3.1 km detector (θ 88.9–90.0°, 488 of 495 above 89°), where `δL_opt ≈ δs`
  to five digits.  The 128-node leg's 6 failures are the far grazing tail (`s` 1 160–1 213 km,
  `h_p` 104–118 km) — **a disjoint regime**, which is why no earlier sample showed both.  Stage H
  (`scripts/m5b_stage_h.py`) shows the table's 495 are a **node budget, not a limit**: 736 mm at
  `n_p=500` → 26.8 mm at 1000 → 2.98 mm at 2000 → **53 µm at 4000**, with controls from the same
  corner converging on the same ladder — fixable at ~8× the build cost.  On the leg's own worst
  photons the table is still 12× better (3.9 mm vs 46 mm at 128 nodes), and at 256 nodes the leg is
  better than the table on every photon measured.  The table also
  reconstructs the position and is up to 281 m off where the leg takes it as an input (the position
  gate is dropped by Q2, so that row is a diagnostic, not a gate).
  Its costs: a **cold build per observer altitude** (10.0 s median on kp064, 18.1 s on kp108;
  95th 27–47 s — 100 000 builds for this record), 196–252 µs per stored-height lookup and
  2.1–3.3 ms between heights.  Its production advantage is the compiled constant factor
  (0.449 µs with the build cached) and amortisation across photons sharing a direction.
* **Q4 — no compiled port yet; the yardstick is 0.449 µs/photon, not 170 µs.**  The C++ table + integration costs 0.449 µs
  with a 29.5 s / 214 MB build cached on disk (`corsika/applications/README_CHERENKOV.md`
  §13.2), so an 18 µs numpy leg is ~40× *slower* than the table it would replace.  The
  inversion's case is memory, no build, no refusal classes, no grid floor, tolerance-driven
  accuracy — not speed.  No compiled port yet (decision 4).
* **New artifacts**: `tbr/forward_inversion.py` (the M5 code, importable, notebook-equivalent
  and guarded by a test), `tbr/backward_table_numba.py` (the compiled per-node quadrature for both
  branches, 1366× measured, machine-epsilon against the Python build), `scripts/m5b_headtohead.py`,
  `scripts/m5b_table_map.py` + `scripts/m5b_plot_map.py` (the two figures, drawn by the notebook's
  own error-map cell), `scripts/m5b_stage_h.py`, `scripts/m5b_lookup_bench.py`,
  `slurm/m5b_{headtohead,table_map}.sbatch`,
  `results/{M5b_headtohead.csv,M5b_stage_h.csv,M5b_lookup_bench.csv}`, `plot/m5b_*.png`,
  `tests/test_m5b_*.py`.
  Suite: **142 passed, 5 skipped** (the pre-existing C++-dump skips).  The 13.6 MB per-photon npz
  and the 12 MB map npz live on scratch (`$SCRATCH/tbr/M5b_{headtohead,table_vs_inversion}.npz`),
  not in git.
* **Note for the human**: the notebook's cell 3 currently holds the *pre-brent*
  `illinois`/`secant` polish (`solve_sight` accepts no `"brent"`), while `tbr/forward_inversion.py`
  and every M5 number in these documents are the `brent` variant (Result.md M5's solver history:
  fallbacks 77 → 1 per 400 photons, `|δs|` max 0.023 → 0.0065 m).  The notebook is the
  development surface and the module is the frozen extraction, so they are allowed to differ;
  the anti-drift test compares the *quadrature* exactly and skips the solver-dependent check
  while the variants differ.  Re-paste the brent cell if the notebook is meant to match the
  record that produced `forward_lookup_check.npz`.
* **Next**: Q5 (does `L_opt ≤ 3 cm` carry the `s ≤ 200 km` qualifier — it decides the 128-node
  leg), M5f (extinction on: τ to 1 %, the group index, the perigee sum rule), the downward
  branch's adaptive (`scipy.integrate.quad`) mode and between-height correction, and the leg's
  convergence fix (a graded grid in `t` — proposed, not measured).  The compiled *inversion* port
  is still deferred by decision 4, but the accuracy condition for it now reads as met at 256 nodes
  (0 fails versus the table's 495), at 204.9 µs/photon — parity with the Python table and 456× the
  compiled C++ one, so the port would have to close a constant factor, not a method gap.

---

## 0c. The current state (2026-12-19) — the figures, the records, and the one open task

**Two records, two roles.**
* **Canonical for the figures and for every count: `random_photons_numba_with_returns.npz`** —
  105 000 photons = 100 000 base + 5 000 *returning* (`is_returning_sample`), `trace_backend="numba"`,
  primary model, extinction off.  **103 499** lie in the plotted plane: 88 803 above the detector,
  14 696 below, θ 0.50-144.88°, 0 refusals.  Its table data is
  `$SCRATCH/tbr/M5b_table_vs_inversion_numawr.npz` (103 499 dedicated builds, **542.9 s** wall on 8
  workers, `$SCRATCH/log/map_kp257.log`).
* **Validation reference: `random_photons_exact.npz`** — 100 000 photons from the M2-validated Python
  `ExactTracer`, and the only record carrying `p_drift` / landing-radius diagnostics.  Its first
  100 000 rows ARE the numba record's base sample, and the two agree to **0.16 mm** in path length and
  **2.2e-6 µrad** in direction (200× below the gate), so the numba record is sound as the reference;
  it simply cannot re-report those diagnostics.

**The six figures** (`scripts/m5b_plot_map.py`; one 3-panel row each; leg = **256 nodes** throughout,
the only setting that passes the gate; drawn from the notebook's own error-map primitives with a
colour scale **per panel**):

| file | quantity | photons | leg better on | median leg / table | max leg / table |
|---|---|---|---|---|---|
| `m5b_direction.png` | arrival zenith, each method's own direction output | 84 572 | 18.7 % | 5.0e-10 / 9.9e-10 urad | 9.0e-6 / 44.1 urad |
| `m5b_position.png` | arrival position, `\|ds\| sin θ_obs` | 98 072 | 94.2 % | 9.5e-11 / 2.0e-5 m | 0.0154 / 0.736 m |
| `m5b_timing.png` | arrival time, `\|dL_opt\| / c` | 98 852 | 83.9 % | 7.9e-9 / 7.0e-5 ns | 0.0513 / 2.45 ns |
| `m5b_path.png` | geometric path `\|ds\|` | 98 072 | 94.2 % | 2.2e-10 / 2.2e-5 m | 0.0154 / 0.736 m |
| `m5b_optical_path.png` | optical path `\|dL_opt\|` | 98 852 | 83.9 % | 2.4e-9 / 2.1e-5 m | 0.0154 / 0.736 m |
| `m5b_lookup_steady.png` | lookup cost, table **reused** | 103 499 | 0.0 % | 225.5 / 154.8 us | — |

Source: `$SCRATCH/log/plots4_kp363.log`; the same table is in `Result.md` §M5b ("The six figures").

**The gate accounting on the canonical record** (task #1, `scripts/m5b_gate.py`):

| config | `L_opt` > 3 cm | inside 200 km | max | `\|ds\|` > 1 cm | inside 200 km | max |
|---|---|---|---|---|---|---|
| curve table | 495 (0.478 %) | 495 | 0.736 m | 2 434 (2.35 %) | 2 434 | 0.7358 m |
| leg 24 | 8 969 (8.67 %) | 389 | 19.66 m | 12 008 (11.6 %) | 1 814 | 19.71 m |
| leg 128 | 86 (0.083 %) | **0** | 0.0559 m | 274 (0.265 %) | **0** | 0.0560 m |
| **leg 256** | **0** | 0 | **0.01539 m** | **2** | 1 | 0.01538 m |

Sources: `$SCRATCH/log/gate_kp363.log`, `results/M5b_gate.csv`, `results/M5b_gate_worst.csv`.
**The table's 495 / 2 434 are identical to the 98 499-photon record** — its failures belong to the
base sample, so the 5 000 returning rays add none; the leg's counts grow because they are new hard
cases for it.  **The margin at 256 nodes is 1.9×**, not the 18× of the smaller record, and the photons
that eat it are the returning rays (§0 bullet 2).  (The 14 840-photon with-returns record is also
accounted, for provenance: table 54 / 236, leg 256 zero `L_opt` and 2 `|δs|` —
`results/M5b_gate_wr.csv`, `$SCRATCH/log/gate_wr_kp363.log`.)

**Q5 (open) — default reading set by the reviewer on 2026-12-19: STRICT.**  `L_opt ≤ 3 cm` everywhere,
with no 200 km qualifier.  The 256-node leg already meets it; the cheaper *"128 nodes + `s ≤ 200 km`"*
variant (86 `L_opt` failures, **0 of them inside 200 km**) is recorded as an option for **M5c** to
decide against Trinity's real geometry.

**Test state.**  **150 passed, 5 skipped** (2026-12-19T12:08:26-07:00, `$SCRATCH/log/suite4_kp363.log`).
Six of the tests pin the figure labelling (`tests/test_m5b_plot_labels.py`), one the stage-H index
round-trip, the rest the M5b protocol, module-vs-notebook, numba-build and photon-record checks.
**`scripts/m5b_gate.py` has no unit test** — its numbers are checkable through `results/M5b_gate.csv`.

**Execution rule.**  Heavy work runs on CHPC, never as a multi-worker pool on a login node: `sbatch`
(the three sbatch files, `--export` lines in §9), or `ssh kp<node>` into an interactive allocation
when the guest partition shows 0 idle.  Login-node load inflates the leg timings ~1.4× (251.7 µs
against 204.9 µs at 256 nodes), so quote timings only from a batch run.

---

## 1. Where the work stands

The bench (`tbr/`) was built to test whether a curved-ray table can replace the
straight-line geometric lookup the C++ uses today.  M1–M3 established the atmosphere
chain, the exact tracer and the 10⁵ control set.  M4 built the table and then spent
M4a…M4f discovering that its accuracy is *grid-limited*: node-count convergence never
cleared its floor (M4c: every 500→1000 and 1000→2000 cell floor-limited, no observed
order), the historical downward order failures (2.008, 2.459) remain, the split
candidate costs 276.8 ms cold per new zenith, and the recorded-hit replay is blocked
because the CSV carries no emission x/y coordinates (M4f).

This session added **M5**: instead of tabulating the ray, invert it.  The formulation
reuses the table's own mathematics — the `t = √(d + a²) − a` regularisation of the
integrable `1/√(r − r_turn)` singularity — generalised from the reference cell's toy
exponential atmosphere to the **primary spline** model, and adds a root find for the
sight zenith.

**Milestone state (2026-12-19).**

| | state |
|---|---|
| M1 atmosphere · M2 `ExactTracer` vs the C++ DOPRI5 · M3 control set | **done** (M2: 20 rays, worst 5.7e-4 m / 1.1e-3 ns at 30°, 17×/9× margin) |
| M4 backward table | **partial by design** — retired as the implementation route, retained as the accuracy reference (§6) |
| M5a photon record · **M5b head-to-head** | **done except Q5** (§0b, §0c) |
| M5c compiled inversion | **deferred** (decision Q4).  Its accuracy condition reads *met at 256 nodes*; its cost gate is the C++ 0.449 µs/photon |
| M5d predictor independence | **not applicable** to the production shape — no root find, no bracket |
| M5e shower-level / telescope plane | **passed standalone replay** — see `Result.md` §M5e |
| M5f extinction / τ | **passed at 400 nm** — see `Result.md` §M5f |

Deliverables produced this session (all inside this directory unless noted):

| artifact | what it is |
|---|---|
| `SphericalRayTracingRegularizedQuandrature.ipynb` | the working notebook (cells pasted and run during the session; 2.5 MB) |
| `random_photons_exact.npz` | the photon record: start + end state of each backward ray, from `ExactTracer` |
| `forward_lookup_check.npz` | the M5 validation output: per-photon exact vs inversion vs straight chord |
| `TestCurveTable.ipynb`, `TestCurveTableExact.ipynb` | the earlier M4-era notebooks, kept for reference (see §5 trap 15) |
| `Plan.md`, `Result.md`, `README.md` | updated with the M5 sections, the decision block and the three-way comparison |

The five notebook cells, in the order they were written (they are the operational
content of M5, so a continuation should read them before changing anything):

1. **Generator** — random photons, three sampling modes, exact backward trace,
   stores start/end + target + timings → `random_photons_exact.npz`.
2. **Path-density heat map** — bins the *traced paths* (needs a re-trace, see §5 trap 1).
3. **Production-point heat map** — bins only the stored end points; no tracing at all.
4. **Forward lookup** — the M5 core, `SOLVER ∈ {brent, bisect, table}`, writes
   `forward_lookup_check.npz`.
5. **Error maps + timing plots** — the reference cell's layout applied to the
   inversion (3-panel comparison rows, coverage hatching, tolerance contour,
   time-vs-distance with 16–84 % bands, speed-up and accuracy panels).

---

## 2. What this session did, in order

**2.1 Generator cell (exact tracer photon record).**  Photons start at the detector on
the +x axis, `(R_E + h_obs, 0, 0)`, and are traced **backward** out of it with
`tbr.exact_tracer.ExactTracer`.  Termination: for `SAMPLING_MODE="angular"` the ray
stops at `H_TOP = 120 km` or at `H_GROUND = 1.5 km`, decided by the turning radius of
the Bouguer invariant (`turning_radius(..., r_lo=R_E+ground, r_hi=R_E+h_obs)`: if it
returns the ground radius, the ray hits the ground).  For `"log"`/`"linear"` the ray
stops at the sampled production altitude instead.  Validation printed by the cell:
reciprocity ≤ 1.9e-4 m, `|r_end − target|` ≤ 4.8e-5 m, drift ≤ 1.6e-9 (see §4).
Settings: `H_OBS 3.0–3.1 km`, zenith 0–100°, azimuth 0–360°, `R_E = 6371 km`,
`MAX_STEPS = 200 000`, `MAX_PATH_KM = 3000`.

**2.2 “Do the photons use the real refractive-index table?”**  Yes and no, and this
matters for any comparison: the tracer evaluates `n(h) = 1 + N(h)` from the **primary
spline** of the real `atmprof6.dat` (50 nodes, 0–120 km, cubic term with denominator 3,
analytic `dN/dh`), not from a lookup grid and not from the exponential.  The numba
table cells in `TestCurveTable.ipynb` use the **toy exponential**
(`N0 = 315e-6`, `H_SC = 7.35 km`), which differs from the real profile by up to
**3.27e-5 in (n−1), i.e. 11.6 % relative**, and by a factor 3.4 at 119 km.  Any
table-versus-photon comparison built on the exponential is therefore measuring a
profile mismatch as well as a curvature error.  `make_model("production")` is the
third variant (the C++ as built: 0.01 km grid, `h²/6` factor, 10 m piecewise-constant
slope); it differs from the primary by ≤ 1.25e-7 in N (3.7 % relative worst).

**2.3 Added `SAMPLING_MODE = "angular" | "log" | "linear"`.**  The positional modes
draw the production point and invert the *straight chord* for the launch zenith
(`straight_x_reach_x`, `zenith_from_target_x` — the same convention as the reference
sampling cell), then trace exactly.  Because refraction bends more than the chord, the
exact landing moves from the request by median 9 m / 95th 9.9 km / max 34.4 km in log
mode (3.6 km / 29 km / 38.7 km in linear mode) — the stored point is always the exact
landing, the target is only a predictor.

**2.4 Heat maps.**  Path-density maps need the trajectory, which the record does not
store, so the cell re-traces with `h_targets = linspace(ho, end_h, 64)`.  Measured cost
of that: ~30 ms/photon (vs ~6–12 ms for the base trace), dominated by `trace()`'s
per-step scan over all pending targets plus one bisection per landing at
`tol_radius_m = 1e-4 m`.  Recorded for reuse: the production-point map needs no tracing
at all (2 rows in angular mode — degenerate; a real distribution in log/linear mode).

**2.5 The forward lookup (the M5 core).**  Built from the reference cell's method,
generalised to the primary spline:

* the stable `Δu` (`_u_rise`) is the one new piece: `rise + f·[(N_hi − N_low)·r_hi +
  N_low·rise]`, so no two Earth-sized numbers are subtracted (the reference cell's
  `expm1` form is exponential-specific);
* three monotone branches, one root-find variable each (§3);
* a vectorized bracketed root find with per-entry freezing.

**2.6 Solver history — this is where most of the session went.**  In order:

1. `bisect` from the full `[0, x_max]` bracket (90°): correct, 471 µs, 0 fallbacks.
2. Illinois/secant from the same full bracket: **unusable** — 95th 4 600 µrad, max
   47 mrad, bias +565 µrad.  Bisection is optimal per sweep in θ, and a residual-based
   convergence test certifies θ values degrees away from the root where `dφ/dθ → 0`.
3. `secant` = straight-chord predictor (±2°) + Illinois polish + full-bracket
   bisection fallback: accurate (θ ≤ 1.19 µrad, `|δs|` ≤ 0.023 m at 400 photons) and
   faster (222–297 µs) but ~19 % of photons fell back to a 30-sweep bisection.
4. `brent` = the same predictor + the Brent/Dekker safeguard (accept an interpolation
   step only if it lands in the inner half of the bracket): fallbacks 77 → **1** per
   400, `|δs|` max 0.023 → 0.0065 m, 452 µs at 400 photons / 318 µs at 20 000.
5. `table` = cached θ(h_obs, h_p, q) predictor (6×24×21 nodes, built vectorized in
   ~0.4 s) + the same polish: **correct but not yet profitable** (347/400 fall back,
   8 781 µs) until the grid is finer.

**2.7 Tuning sweeps, and the finding that governs the cost.**  The tolerance is *not*
the cost driver (x_tol 9e-8 → 1e-3 deg: 472 → 485 µs, while `|δs|` max went 6.5 mm →
37.9 m); the sweep **cap** is.  Lowering the cap backfires below ~22 because the
residual net fires and re-solves on the full bracket (cap 16 → 587 µs, 237 fallbacks;
cap 12 → 664 µs, 393).  `QUAD_NODES` 24 → 16 is free; 12 costs 3.8 µrad; ≤ 8 is
bisection-limited.

**2.8 Documentation.**  `Plan.md` gained `## M5` (decision, why, keep/retire, C++ plan,
budget derivation, M5a–M5e gates, four reviewer questions, a revision note at the M4b
heading), a **decision block** with the cost model and the M5b/M5c acceptance criteria;
`Result.md` gained `## M5` (build, control, gate, accuracy, speed, conditioning law,
solver variants, the walls the table never had to face, what is not done) and the
**three-way comparison table**; `README.md` gained `## Forward lookup (M5)`, two pinned
inputs rows and an `### M5 status` blurb.

---

**2.9 The 2026-12-18/19 session — the figures, the canonical record, and task #1.**  What changed
after §2.1-2.8 was written:

1. **The figure set was rebuilt as six standalone files** — `plot/m5b_{direction,position,timing,path,
   optical_path,lookup_steady}.png`, one 3-panel row each, leg = 256 nodes throughout.  The composite
   figures (`m5b_inversion_vs_table.png`, `m5b_arrival_state.png`, `m5b_time_vs_table.png`) and the
   per-row `m5b_row_*.png` files were **deleted**.
2. **The colour scale became per panel, and the floor explicit.**  The notebook's
   `make_comparison_row` shares one log norm between the two map panels; on this data the leg's
   low-error half of the plane sits ~1e4 below the table's worst case (measured: 377 of 660 occupied
   bins below the shared floor), so the clamped bins rendered as one flat plateau whose edge followed
   the bin grid — a "carpet" that reads as an artifact.  `scripts/m5b_plot_map.py` now assembles the
   row from the notebook's own primitives with a norm and a bar per panel.  In the same pass: the
   notebook's tolerance marker and magenta contour were switched off (the bars span the data), titles
   went to 11 pt (wrapped at 56 characters) and the in-panel notes to 9 pt (44).
3. **A statistics bug was found and fixed**: the printed win fractions were being computed on the
   *floored* arrays, which with a per-panel floor lets the floors decide the comparison (the win
   fractions jumped to 95-100 %).  They now use the raw values.
4. **The lookup cost was measured properly** (`scripts/m5b_lookup_bench.py` →
   `results/M5b_lookup_bench.csv`): stored-height lookup **154.8 µs** steady state, **262.0 µs** on
   its first call on a fresh table (what `_table_worker` times), **2 968 µs** between stored heights,
   and the leg both batched (**21.6 / 58.2 / 113.7 / 225.5 µs** at 24/64/128/256 nodes) and one photon
   per call (**981 / 1 037 / 1 127 µs**).  This flips the earlier "the table is slower" reading: the
   table wins on reuse, the leg wins when the build is charged.
5. **The canonical record changed** to `random_photons_numba_with_returns.npz` (105 000 = 100 000 base
   + 5 000 returning; 103 499 in plane) and its table data was rebuilt: 103 499 builds, **542.9 s** on
   8 workers.  The numba backend was verified equivalent to the M2-validated `ExactTracer` on the
   100 000 shared photons (0.16 mm / 2.2e-6 µrad).
6. **Stage H** (`scripts/m5b_stage_h.py`): the table's short-near-horizontal failures are a **node
   budget, not a limit** — 0.736 m at `n_p=500` → 0.0268 → 0.00298 → **5.3e-5 m at `n_p=4000`**, with
   three controls from the same corner converging on the same ladder.
7. **Task #1, the gate accounting on the canonical record** (`scripts/m5b_gate.py`, created because the
   numbers had only ever lived in a scratch script): table 495 / 2 434, leg 24 8 969 / 12 008, leg 128
   86 / 274 (0 inside 200 km), **leg 256 0 / 2**.  It also names the worst photons, which is how the
   1.9× margin at 256 nodes was traced to the **returning rays** (§0 bullet 2).
8. **A labelling bug was fixed**: `scripts/m5b_stage_h.py` wrote the photon's *position in the map
   sample* as `idx` (~900 rows low) and took the azimuth from the wrong record row; it now uses
   `d["idx"]` and asserts the round-trip `rec["end_h_km"][idx] == h_p` before running.
9. **The execution rule was set**: heavy work on CHPC (`sbatch`, or `ssh kp<node>` into an interactive
   allocation), never a multi-worker pool on a login node.  The first attempt at the 103 499-build run
   was a login-node job and was killed for exactly that reason.

---

## 3. The M5 contract, the code, and every setting

### 3.1 Public API

```python
theta, theta_emit, s, L_opt, ok, phi = forward_state(h_obs_km, h_p_km, x_p_km)
```

* `h_p_km` emission altitude ASL; `x_p_km` horizontal coordinate from the detector,
  `x = (R_E + h_p) sin φ` (the `sample_true_x` convention); `h_obs_km` detector altitude.
* returns `theta_sight_deg` (the line-of-sight zenith at the detector — what a table
  needs), `theta_emit_deg` (local zenith at the emission point), `s_m`, `L_opt_m`,
  `ok` (reachable), `phi_rad` (the input central angle, returned for checking).
* Vectorized over photons; `ok=False` entries return NaN in the angle/path columns.
  Asking for a *position* returns the input exactly — the emission point is an input,
  not a reconstruction.  That asymmetry with the table is the single most important
  thing to keep in mind when comparing the two (see §6).

### 3.2 Internals (names to search for)

`_N_and_dNdh`, `_u_and_uprime`, `_u_rise`, `_leg_quadrature`, `prepare_query`,
`_slice_query`, `forward_from_theta`, `_turned_legs`, `_solve_bracketed`,
`_solve_iterative`, `_solve_from_guess`, `_solve_from_chord`, `_solve_from_table`,
`_sight_table`, `_interp3`, `solve_sight`, `forward_state`.

### 3.3 The three branches (φ increases with `x` in each)

| # | case | variable `x` | bracket | limit |
|---|---|---|---|---|
| 1 | emission above the detector, direct sight line | `θ` | `[0, 90]` | horizontal sight line |
| 2 | emission above the detector reached **after a perigee** | perigee depth below the detector | `[0, h_obs − H_GROUND]` | perigee on the ground |
| 3 | emission below the detector | `180 − θ` | `[0, asin(u_p/u_obs)]` | chord tangent to `r_p` |

Branch 2 is not optional: 5 of 300 angular-mode photons launched below the horizon
turned above the ground and reached 120 km (the ground/turn boundary at `h_obs ≈ 3 km`
is ≈91.2–91.5°, so “below the horizon” ≠ “hits the ground”).  On branch 2 the root-find
variable is the perigee depth, so `u` at the perigee **is** the invariant `p` and no
inner solve is needed.

### 3.4 Stability devices (do not “simplify” these away)

* `Δu` exactly as written above (never `u(r) − u(r_low)`).
* `margin = 2·u·sin²((θ − 90)/2)` (never `u − p` directly).
* `t = √(d + a²) − a` computed as `d / (√(d + a²) + a)`, then `d = t(t + 2a)`.
* `u = p + delta` exactly, with `delta = margin + Δu`.
* the spline lookup clips `h` to `[0, 120]` and returns `N = dN/dh = 0` at/above 120 km
  (the tracer's above-top policy), so the two sides agree bit-for-bit there.

### 3.5 Settings block (defaults and what each one does)

| setting | default | meaning |
|---|---|---|
| `SOLVER` | `"brent"` | `brent` (aliases `secant` / `illinois`), `bisect`, `table` |
| `SOLVE_STEPS` | 30 | sweep cap (`bisect`: fixed; polish: cap) |
| `SOLVE_XTOL_DEG` | 9e-8 | resolved θ bracket [deg]; **4e-7 is the centimetre-consistent value** |
| `SOLVE_XTOL_KM` | 1.4e-9 | same, for the perigee-depth branch |
| `SOLVE_PHI_RTOL` | 1e-12 | residual alternative to the width test |
| `QUAD_NODES` | 24 (16 measured equal) | Gauss–Legendre nodes per leg |
| `MARGIN_TOL_M` | 1e-6 | margin below zero still counted reachable |
| `SECANT_BRACKET_DEG` | 2.0 | half-width around the chord prediction |
| `SECANT_BRACKET_KM` | 0.2 | same, for the perigee depth |
| `TABLE_POLISH_STEPS` | 30 | polish cap for `brent` / `table` (0 = pure table) |
| `TABLE_RESID_RTOL` | 1e-6 | safety-net threshold for the full-bracket re-solve |
| `TABLE_N_OBS` / `PROD` / `Q`, `TABLE_Q_POWER` | 6 / 24 / 21 / 2.0 | predictor grid; `q` is clustered toward the tangent |
| `TABLE_BRACKET_DEG` / `KM` | 1.0 / 0.05 | bracket around the interpolated predictor |
| `H_GROUND_KM` | 1.5 | must match the photon record (asserted at load) |
| `CHUNK` | 2000 | photons per timing chunk |

### 3.6 Output file `forward_lookup_check.npz`

Keeps every key the earlier cells read — `h_obs_km`, `h_p_km`, `x_p_km`,
`theta_exact_deg`, `theta_fast_deg`, `theta_straight_deg`, `theta_emit_exact_deg`,
`theta_emit_fast_deg`, `s_exact_m`, `s_fast_m`, `L_exact_m`, `L_fast_m`, `ok_exact`,
`ok_fast`, `fast_runtime_s`, `exact_runtime_s`, `quad_nodes`, `bisect_steps`, `mode` —
and adds `solver`, `table_polish_steps`, `table_nodes`.  The error-map cell and the
timing cell therefore run unmodified; the timing cell prints `solver=…` in its header
line.  **Set `SAVE = True` in the forward-lookup cell to regenerate it**; several
downstream cells read it from disk.

### 3.7 The validation print, and how to read it

The forward-lookup cell prints, for the same photons:

```text
=== Sight zenith at the detector |error| (urad), median / 95th / max ===
  regularized quadrature : <the M5 numbers>          <- what you are judging
  straight chord         : <114 / 1997 / 5882 urad>  <- the no-refraction scale
  bias (quadrature)      : <±0.002 urad>
=== Local zenith at the emission point |error| (urad) ===
=== Path length |error| (m) ===        geometric s and optical L_opt
=== Equivalent position error at the emission point, s * dtheta (m) ===
=== Is curving worth it? (straight / quadrature) ===
=== Timings ===                        us/photon, tracer ms/photon, speed-up
  <SOLVER>: N entries re-solved on the full bracket   <- the safety net; ~0 with brent
```

Read the **path-length** line as the accuracy of the physical output, the
**equivalent position** line as `s·δθ` (a direction diagnostic, not a position), and the
**fallback count** as a health check: with `brent` it should be a handful per 20 000,
not 19 %.

---

## 4. Every measured number from this session (copy-ready)

**4.1-4.6 below are the ORIGINAL 100 000-photon exact record.**  The numbers the figures and
counts now rest on - the six figures, the canonical gate accounting, the lookup bench, stage H
and the numba-vs-exact equivalence - are in **section 0c**, each with the log or CSV behind it.


### 4.1 Photon record — generator vs its own physics (`random_photons_exact.npz`)

| check | value |
|---|---|
| photons | 2 000 (subsets 300 / 400 / 20 000 used) |
| reciprocity: forward re-trace back to the detector | median 2.06e-5 m, **max 1.9e-4 m** |
| `|r_end − (R_E + h_target)|` | **≤ 4.8e-5 m** |
| Bouguer-invariant drift | relative ≤ 1.6e-9; absolute ≤ 2.0e-3 m |
| `ExactTracer` cost | 6.32–6.37 ms/photon |
| termination statuses seen | `ok`, `ground` only |
| turned (perigee) rays, angular mode | 5 of 300 |
| ground/turn boundary at `h_obs ≈ 3 km` | ≈91.2–91.5° |
| log-mode `|x_end − x_target|` | median 9 m, 95th 9.9 km, max 34.4 km |
| linear-mode `|x_end − x_target|` | 3.6 km / 29 km / 38.7 km |

### 4.2 Forward lookup accuracy — 20 000 photons, `SOLVER="brent"`, cap 30

| quantity | 50th | 95th | max |
|---|---|---|---|
| sight zenith at the detector `|δθ|` (µrad) | 0.00058 | 0.073 | 2.29 |
| local zenith at the emission point (µrad) | 0.00057 | 0.048 | 0.247 |
| geometric path length `|δs|` (m) | 8.4e-6 | 4.5e-4 | **8.7e-3** |
| optical path `|δL_opt|` (m) | 2.7e-5 | 3.5e-3 | 0.041 |
| equivalent position `s·δθ` (m) | 1.0e-5 | 0.022 | 2.60 |
| straight chord `|δθ|` (µrad) | 114.3 | 1997 | 5882 |
| straight chord `s·δθ` (m) | 2.78 | 661.8 | 6750 |

Split: 16 742 photons emitted above the detector (θ 95th 0.095 µrad, `s` 95th
3.7e-4 m), 3 258 below it (θ 95th 0.005 µrad, `s` 95th 1.1e-3 m).  The quadrature beats
the chord for **100 %** of photons, by ≈5.7e3 (median ratio) to ≈1e10 (max ratio).
**Refused: 0.**

### 4.3 Forward lookup accuracy — 400-photon record (the tuning sample)

| configuration | µs/photon | `|δs|` 50/95/max (m) | fallbacks /400 |
|---|---|---|---|
| `bisect`, 30 sweeps, full bracket | 471 | 2.6e-5 / 0.0026 / 0.0083 | 0 |
| `brent`, cap 30, `x_tol` 9e-8 | 452 | 2.3e-5 / 0.0016 / 0.0065 | **1** |
| `secant` (pre-brent), cap 8 | 297 | 1.4e-5 / 0.0028 / 0.0226 | 77 |
| `table`, 6×24×21, cap 8 | 8 781 | 1.6e-5 / 0.021 / 0.175 | 347 |
| Illinois from the full bracket | — | unusable | — |

θ for `brent`/`bisect`/`secant` at 400 photons: 0.0006–0.0008 / 0.062 / 1.19 µrad.
Illinois from the full bracket: 95th 4 600 µrad, max 47 mrad, **bias +565 µrad**.

### 4.4 Timing — 20 000 photons

| method | µs/photon | note |
|---|---|---|
| forward inversion, `brent` cap 30 | **318** | θ max 2.29 µrad, `|δs|` max 8.7 mm |
| forward inversion, `secant` cap 8 | 222 | `|δs|` max 0.836 m, ≈3 700 fallbacks |
| straight chord | 0.066 | 114–5882 µrad off |
| `ExactTracer` | 6 373 | the reference |

Speed-up: 20× (brent) to 29× (secant) over the tracer.

### 4.5 The tuning sweeps that produced the defaults

| knob | values → µs/photon (400 photons) | accuracy response |
|---|---|---|
| `SOLVE_XTOL_DEG` | 9e-8 → 472; 1e-4 → 485; 1e-3 → 484 | `|δs|` max 6.5e-3 → 7.7 → 37.9 m |
| `TABLE_POLISH_STEPS` (cap) | 30 → 472; 22 → 426; 16 → 587; 12 → 664 | `|δs|` max 0.0065 / 0.05 / 0.53 / 0.27 m; fallbacks 1 / 1 / 237 / 393 |
| `QUAD_NODES` | 24 → 441; 16 → 327; 12/25 steps → 223; 8/10 → 89; 4/10 → 64 | θ 95th 0.06 / 0.21 / 0.50 / 730 / 730 µrad — bisection-limited below 8 nodes |

Reading: the tolerance is **not** the cost driver; the sweep **cap** is; 16 nodes is
free; and lowering the cap below ~22 costs more than it saves because the residual
safety net then fires.

### 4.6 The M4 table's own numbers (for the comparison; all from `Result.md` M4a/M4b-2s/M4c)

| item | value |
|---|---|
| original table lookup, cached zenith | 170.1 µs median, 183.2 µs p95 (5 880 calls/s) |
| original table lookup, new zenith (cold) | 207.3 µs median, 224.6 µs p95 |
| split candidate, cached | 370.8 µs median, 386.4 µs p95 |
| split candidate, cold / new zenith | **276.8 ms median, 1.1877 s p95** |
| worst position, original (M4a) | 5.3 cm at the hardest cells (×5.4 the gate) |
| worst raw Δt, original (M4a) | 0.178 ns — **this is the `n·Δρ∥/c` crosstalk of the 5.3 cm** |
| worst independent position (M4b-2s) | 0.00162649 m at 90.075° / 119 900 m (grazing); 0.0192599 m at 91° (table); 0.0267116 m at 86.225° (direct) |
| worst independent direction (M4b-2s) | 0.000250581 µrad (grazing); both branches pass |
| worst accepted over the 990-cell set | 0.996993 mm position, Δt 5.3e-3 ns (2q) |
| measured convergence floors | 0.323–0.997 mm combined; candidate-only term 1.57–1.88 nm |
| M4c convergence verdict | all 110 + 110 cells floor-limited, **no observed order**; not a pass |
| M4c original-RK position failures | 20 (10.507–22.934 mm from MP); the split candidate is 0.041–0.863 mm and passes the 10 mm gate |
| proposed (not adopted) performance limit | p95 ≤ 1 ms per lookup, no cold integration in a per-photon path; the candidate fails the cold limit by ≈3 orders |

---

## 5. Traps found — read before touching the code

1. **`ExactTracer.trace()` gives crossings, not a trajectory.**  It returns the state at
   the *highest* requested crossing and only the heights you ask for.  Sampling a path
   means passing many `h_targets` (which is why the path-density cell costs ~30 ms per
   photon), and `record_all=True` only means “record every crossing of a requested
   height”, not “record the path”.
2. **A turned ray crosses the detector radius twice.**  A reciprocity check that uses
   the first crossing is wrong by 85–293 km on grazing rays; use
   `record_all=True` + `crossing_nearest(h, detector)`.
3. **Bisection is optimal per sweep in θ.**  Any interpolation-based solver started
   from the full 90° bracket is *worse* than bisection near the horizon (measured:
   4 600 µrad 95th, +565 µrad bias).  Predictor first, interpolation second.
4. **A convergence test on the φ residual is not safe.**  Where `dφ/dθ → 0` a residual
   of 1e-10 rad can sit 1.5° from the root.  State the tolerance in `x` (bracket
   width) and weight the residual test by the local bracket slope (the code uses a
   0.1 safety factor).
5. **Illinois must return the best evaluated point**, not the bracket midpoint — the
   midpoint after a few sweeps can be degrees from the root while the last evaluated
   point is fine.  (This bug produced 4 600 µrad errors that looked like a physics
   problem.)
6. **Illinois damping must live in the weights, not in the bracket values.**  Damping
   `f(a)`/`f(b)` themselves destroys the bracket invariant and makes the next step
   nonsense.
7. **The Brent safeguard shrinks the retained bracket by 0.75 per sweep, not 0.5** —
   the code comment originally claimed a factor two; corrected in `Result.md`.  This is
   why the sweep cap, not the tolerance, sets the cost.
8. **The fallback can cost more than continuing.**  Below cap ≈22 the residual net
   sends ~half the photons to a full-bracket 30-sweep bisection; cap 16 is *slower*
   than cap 30.  Do not “save time” by lowering the cap without loosening
   `TABLE_RESID_RTOL`.
9. **Loosening `SOLVE_XTOL_DEG` does not reduce the time** (472 → 485 µs from 9e-8 to
   1e-3 deg) but degrades `|δs|` linearly (6.5 mm → 37.9 m).
10. **`x` is not always `x`.**  `crossing.x[0]` is the Earth-centred Cartesian x, not
    the horizontal coordinate from the detector once the azimuth is non-zero.  Use
    `hypot(y, z) = (R_E + h) sin φ`.  The record stores both (`end_x_km` vs
    `end_x_meridian_km`); use the meridian one.
11. **The chord's reach exceeds the exact reach for below-horizon targets** (refraction
    bends more), so a chord-sampled target can land up to 34 km from the request.  The
    stored end point is the exact landing; the target is only a predictor.
12. **The reference cell's quadrature was for the toy exponential.**  Its `_u_rise` /
    `_angular_leg` use `REFRACTIVITY_AMPLITUDE` and `SCALE_HEIGHT_KM`; reusing them
    verbatim against the real profile silently mismatches by up to 11.6 % in `n−1`.
    The M5 cell uses the primary spline and the stable `Δu` instead.
13. **`H_GROUND_KM` must match the photon record** (the cell asserts it).  A mismatch
    silently changes the perigee branch's lower bound.
14. **`SAVE = True` is what writes `forward_lookup_check.npz`.**  Several downstream
    cells read it from disk; a validation run with `SAVE = False` leaves stale numbers
    for them.
15. **Self-inflicted bugs to not repeat:** a double `180 − θ` conversion of the table
    bracket; a perigee `target` array built only on the subset (IndexError); a
    `if n_fix and False:` edit that silently disabled the fallback and produced 1e6 µrad
    errors.  All three were caught only because the cell prints the three-way
    comparison — **always read that output, never trust a timing number alone**.
16. **Run scripts with the conda python** (see §0); `/usr/bin/python3` is 3.6.8 with
    numpy 1.14 and no numba, and `python` is sometimes not on `PATH` at all.

---

### Traps found on 2026-12-18/19

16. **A "carpet" of tiles in the low-error region of a map.**  *Symptom:* the leg's panel looks like
    a blocky plateau in the half of the plane where it is most accurate.  *Cause:* the notebook's
    `make_comparison_row` shares ONE log norm between both map panels, and the plotting floor clamps
    everything below it to one colour; on this data 377 of 660 occupied bins sit below the shared
    floor, so the plateau's edge follows the bin grid.  *Fix:* `scripts/m5b_plot_map.py::_make_row`
    assembles the row from the notebook's own primitives with a **norm per panel** and a per-panel
    floor (`panel max × 1e-6`), stated in each bar's label.

17. **Win fractions that jump to 95-100 %.**  *Symptom:* the printed "inversion better on" changes by
    tens of percent after a plotting change.  *Cause:* the statistics were computed on the *floored*
    arrays; with a floor per panel, the lower floor wins the comparison.  *Fix:* compute every printed
    statistic on the **raw** values (`raw_inv`, `raw_tab` in `_make_row`).

18. **"The table is slower than the leg."**  *Symptom:* the cost figure shows the table losing by
    1.4×.  *Cause:* `_table_worker` times the **first** lookup on a freshly built table (262 µs), not a
    reused table (154.8 µs), and the leg's number is a *batch* figure (225.5 µs) that becomes 1 127 µs
    one photon per call.  *Fix:* quote the protocol with the number; `scripts/m5b_lookup_bench.py` and
    `results/M5b_lookup_bench.csv` are the reference.

19. **Indices in `results/M5b_stage_h.csv` naming the wrong photon.**  *Symptom:* looking up a row
    index in `random_photons_exact.npz` gives a different altitude.  *Cause:* the map sample's `idx`
    was written as a **position** in the npz (~900 rows low, since the sample drops ground-blocked
    photons) and the azimuth was read from the wrong record row.  *Fix:* use `d["idx"]`; the script
    now asserts `rec["end_h_km"][idx] == h_p` before running.

20. **`tol=None` crashes the notebook's row builder.**  *Symptom:* `TypeError: unsupported format
    string passed to NoneType.__format__`.  *Cause:* `make_comparison_row` formats `tol` unconditionally
    in its colour-bar label.  *Fix:* we no longer call it — `_make_row` assembles the row and passes
    `tol=None` straight to `_make_log_colorbar` (which handles it).

21. **A 154 km discrepancy between the cloud and the guide lines.**  *Symptom:* the photon cloud does
    not line up with the straight-chord zenith lines.  *Cause:* the notebook draws those lines in the
    **Cartesian** plane (`h_obs + s cos θ`), while `h_p` is a radial altitude.  *Fix:* plot
    `z = r_p cos φ − R_E`, which is what `main()` does (and `_relabel_axes` says so on the axis).

## 6. The table-versus-inversion decision (the state of the argument)

The question asked at the end of the session was: *is the forward inversion better than
the current table — almost as fast, no table rebuild per geometry, and more accurate?*
The recorded answer, which the next session should treat as the current position:

**Yes on architecture and on the physical outputs; not a clean sweep.**

**Cost model** (N photons, D distinct `(θ, h_obs)` directions):

```text
table      :  D × cold  +  N × cached
inversion  :  N × 318 µs            (uniform, no cold case)

original table  (207 µs cold / 170 µs cached)  -> table wins iff  N/D > 1.4
split candidate (277 ms cold / 371 µs cached)  -> inversion wins for every N, D
compiled inversion (~30–60 µs projected)       -> inversion wins for every N, D
```

**Where the table still wins:** cached throughput (170 µs vs 318 µs) under strong
direction reuse (`N/D > 1.4`); interpolated direction at footprint nodes
(2.5e-4 µrad — but that figure is against the MP control *at grid nodes*, so it excludes
zenith interpolation and carries the same model-versus-tracer difference as the stored
values); and a one-call-per-photon-bunch shape inside the C++, until the sweeps are
compiled.

**Where the inversion is the better engineering answer:** no rebuild per geometry, no
node grid, no convergence gate (the M4b-2 / M4c class of failure cannot occur); accuracy
is a chosen tolerance per photon rather than an emergent node budget; clean path length
and timing (8.7 mm worst, no position crosstalk) with a position that is exact by
construction; uniform cost with no 10³× cold case; and the control is `ExactTracer`
per photon instead of another table.

**The asymmetry that must not be forgotten:** the table *reconstructs* the emission
position, so its position error is real; the inversion *takes* the position as input, so
its `s·δθ` column is a direction diagnostic.  A “position comparison” between the two is
meaningless unless that is stated.

**Not yet settled by data:** the direction requirement and whether the compiled port is
approved.  Both are now open reviewer questions with pre-registered acceptance criteria
(`Plan.md` §M5, *Decision block*).

---

## 7. Open questions for the human reviewer

1. **Does the production C++ need the sight zenith θ at all**, or only `s`, `L_opt` and
   the arrival time?  Only θ is expensive (it is the root find); `s` and the position
   follow from the same solve but do not need the ill-conditioned near-horizon θ.
2. **Does the grazing tail need centimetres?**  Centimetre at every photon (including
   `s ≈ 1.4e6 m`) forces `δθ ≤ 4e-7 deg`; centimetre up to ≈200 km with metres beyond
   relaxes that 7× and saves ≈6 sweeps.
3. **Is `L_opt` needed at centimetre level, or only `τ` to ≈1 %?**  Nothing in this
   session validated τ with extinction on (`USE_EXTINCTION = False`).
4. **Approve the compiled port?**  numba `njit` + `prange` first (the repo already uses
   both for the table build); C++ only if the lookup must live inside the C++ side.
   Projections: 5–10× single-thread, 30–100× threaded — estimates from the measured
   per-sweep overhead, not benchmarks.

---

**Answered since this list was written (2026-12-19).**  Question 1 is **Q1** (answered: theta is
not needed on the production path), question 2 is **Q2** (tolerances, with the 200 km qualifier
on s), question 3 is **Q3** (tau deferred to M5f), question 4 is **Q4** (no compiled port yet).
**Q5 is new and still open**: does L_opt <= 3 cm carry the same s <= 200 km qualifier?  The
reviewer default reading is **strict** (no qualifier); the 256-node leg meets it either way, and
the cheaper 128-node + 200 km variant (0 failures inside 200 km) is for **M5c** to decide against
Trinity real geometry.  Also settled: the **105 000-photon numba record is canonical** for the
figures and counts, with the 100 000-photon exact record kept as the validation reference because
it carries the p_drift / radius diagnostics (section 0c).

## 8. Next steps, with acceptance criteria

| id | task | acceptance |
|---|---|---|
| **task #1** | **DONE 2026-12-19** - per-photon gate accounting on the canonical record, as a repo script | scripts/m5b_gate.py + results/M5b_gate.csv; numbers in section 0c |
| **M5f** | **DONE 2026-12-19** — extinction, group timing, and the perigee sum | 0 failures on 105,000 rays at 400 nm. See `Result.md` §M5f. |
| **M5e** | **DONE 2026-12-19** — standalone impact and aperture replay | 0 disagreements on 6,229 captured bunches and 768 shifted-plane controls. See `Result.md` §M5e. |
| **M5c** | compiled inversion port - only if the accuracy case closes | same accuracy on the same photons, measured against the C++ 0.449 us/photon, not the Python 170 us |
| **leg fix** | a graded grid in t for the far grazing tail | the 86 L_opt failures at 128 nodes (all beyond 200 km) cleared below 256 nodes |
| **Q5** | decide the binding reading | one reading recorded in Plan.md, both costs in section 0c |

Cheap, non-blocking follow-ups the session identified:

* the **cm-consistent settings block** (`SOLVE_XTOL_DEG = 4e-7`, `SOLVE_STEPS = 24`,
  `QUAD_NODES = 16`, `CHUNK = 20000`) — expected ≈25 % faster at the same centimetre
  accuracy;
* the **coarse-iteration trick**: run the root find with 6–8 quadrature nodes and
  evaluate `s`/`L_opt`/`θ_emit` once at the converged `x` with 24 nodes.  Projected
  2–3× (318 → 120–150 µs), centimetre preserved, ~15 lines, no contract change;
* **`table` predictor tuning**: raise `TABLE_N_PROD`/`TABLE_N_Q` (e.g. 40/41) and/or
  `TABLE_BRACKET_DEG` to 3–4° so the fallback rate drops.

---

## 9. Files, paths, commands, environment

### 9.1 Layout (all under `/uufs/chpc.utah.edu/common/home/u1520754/Muon_Trinity/Test_Backward_Ray`)

| path | what |
|---|---|
| `tbr/` | the package: `atmosphere.py`, `model.py`, `exact_tracer.py`, `backward_table.py`, `geometry.py`, `grazing_split.py`, `paths.py`, `spherical_correction.py` |
| `SphericalRayTracingRegularizedQuandrature.ipynb` | the M5 working notebook (the five cells of §1) |
| `TestCurveTable.ipynb`, `TestCurveTableExact.ipynb` | M4-era notebooks (numba table build, exact-table build, error maps, timing plots) |
| `random_photons_exact.npz` | photon record (3.7 MB) |
| `forward_lookup_check.npz` | M5 validation output (1.9 MB) |
| `backward_ray_table_exact.npz` | the M4 dense exact table (6.0 MB) |
| `photon_timing_cache.npz`, `test_photons.npz`, `test_photons_rk4.npz` | earlier caches and records |
| `Plan.md`, `Result.md`, `README.md`, `Trinity_CORSIKA8_Handoff.md` | the documents |
| `scripts/m4c_*.py` | the M4c convergence / classification / benchmark scripts (reproducible from the retained 2000-node array) |
| `tests/`, `ref/`, `config/`, `results/` | the test suite (128 tests passed at M4), reference dumps, node/angle configs, retained CSVs |

### 9.2 Environment

```bash
PY=/uufs/chpc.utah.edu/common/home/u1520754/miniconda3/bin/python   # 3.13.2, numpy 2.3.4, numba 0.62.1, scipy 1.16.3
# notebook kernel: conda env "jupyter_env"   (also present: corsika, landau310)
# headless plotting: MPLBACKEND=Agg PYTHONDONTWRITEBYTECODE=1 $PY script.py
```

`/usr/bin/python3` (3.6.8, numpy 1.14.3, scipy 1.0.0, **no numba**) cannot run the M5
code or the notebooks.  `python` is sometimes absent from `PATH` entirely.

### 9.3 Pinned inputs and constants (also in `README.md`)

* atmosphere file `atmprof6.dat` (50 nodes, 0–120 km); extinction table
  `abstable_MODTRAN_new.dat` (105 λ × 51 h, used only when `USE_EXTINCTION = True`);
  `tbr.paths.ATM_FILE` / `ABS_FILE` hold the absolute paths.
* `R_E = 6 371 000 m`; Trinity observation level 2944 m; `H_GROUND = 1.5 km`,
  `H_TOP = 120 km`, detector band 3.0–3.1 km.
* model variants: `make_model("primary")` (the reference: corrected spline, analytic
  `dN/dh`) and `make_model("production")` (the C++ as built).  The M5 cell uses the
  **primary** everywhere, matching `ExactTracer`.

### 9.4 Reproducing the session's results

```bash
cd /uufs/chpc.utah.edu/common/home/u1520754/Muon_Trinity/Test_Backward_Ray
# in the notebook (kernel jupyter_env) run the five cells of §1 in order; cell 4 prints
# the three-way validation and (SAVE=True) writes forward_lookup_check.npz, which
# cells 5 (error maps) and 6 (timing) then read.
# M4 scripts (unchanged this session):
$PY scripts/m4c_convergence.py && $PY scripts/m4c_failure_classification.py && $PY scripts/m4c_benchmark.py
$PY -m pytest -rs -q          # 128 tests
```

### 9.5 Git state to be aware of

The repo working tree is **dirty well beyond this work** (338 files changed, mostly
outside `Test_Backward_Ray/`, including deleted videos and notebooks elsewhere).  This
session changed only three files:

```text
Test_Backward_Ray/Plan.md    | +139
Test_Backward_Ray/README.md  |  +39 / -1
Test_Backward_Ray/Result.md  | +246
```

`SphericalRayTracingRegularizedQuandrature.ipynb` shows as modified because the human is
pasting the cells into it.  Commit per document with the headline numbers in the message
(`Plan.md` §0 convention); tag `TBR-M5` only if the human wants the milestone frozen.

---

**Scratch inventory (2026-12-19).**  `$SCRATCH/tbr/` holds the map data the figures are drawn from:
`M5b_table_vs_inversion_numawr.npz` (11.4 MB, **the canonical record**, 103 499 photons),
`M5b_table_vs_inversion.npz` (11.8 MB, the 98 499-photon exact record),
`M5b_table_vs_inversion_wr_local.npz` (1.8 MB, the 14 840-photon with-returns record, kept for
provenance), `M5b_headtohead.npz` (13.6 MB).  Two leftovers may be deleted:
`M5b_headtohead_local_killed.npz` and any `*_killed` map npz.  Logs worth keeping:
`$SCRATCH/log/{map_kp257,gate_kp363,gate_wr_kp363,plots4_kp363,suite4_kp363}.log`.

**Running it.**  Heavy work goes to CHPC; the exports matter because every script takes its inputs
from the environment:

    sbatch --export=ALL,M5B_MAP_ALL=1,\
      TBR_M5B_PHOTONS=$PWD/random_photons_numba_with_returns.npz,\
      TBR_M5B_MAP_NPZ=$SCRATCH/tbr/M5b_table_vs_inversion_numawr.npz slurm/m5b_table_map.sbatch
    sbatch --dependency=afterok:<map job> --export=ALL,\
      TBR_M5B_PHOTONS=$PWD/random_photons_numba_with_returns.npz,\
      TBR_M5B_MAP_NPZ=$SCRATCH/tbr/M5b_table_vs_inversion_numawr.npz slurm/m5b_plots.sbatch
    TBR_M5B_PHOTONS=... TBR_M5B_MAP_NPZ=... $PY scripts/m5b_gate.py      # ~2 min, single process

When `sinfo -s` shows the guest partition at 0 idle, `ssh kp<node>` into an interactive allocation and
run there - that is how the 103 499-build run, the six figures and the gate accounting were produced.
Do **not** start a multi-worker pool on a login node (trap 22).

## 10. What NOT to do

1. **Never link against CORSIKA 8** and never modify anything under `corsika/` — the C++
   is read and transcribed; the only contact is running the installed binary and reading
   text it writes (`Plan.md` §0).
2. **Do not compare the photons to a table built on the toy exponential.**  The M5
   photons carry the real profile (11.6 % difference in `n−1`).  Use
   `make_model("primary")` on both sides, or state the mismatch explicitly.
3. **Do not use the bare `python` / `python3`** for scripts (§9.2).
4. **Do not “simplify” the stability devices** in §3.4 — each one exists because the
   naive form loses precision or validity.
5. **Do not lower `TABLE_POLISH_STEPS` below ≈22** without also loosening
   `TABLE_RESID_RTOL`; the residual net then costs more than it saves.
6. **Do not quote a number without a source.**  Every figure in this handoff traces to a
   printed cell output or a named section of `Result.md`; keep that property.
7. **Do not close a gate by mixing samples.**  The M4 control grid (990 cells, production
   model) and the M5 photon record (primary model) are different footprints.
8. **Do not rewrite M4's measurements** as passes or failures.  The floor-limited
   convergence verdict and the 20 historical RK position failures stay as recorded.
9. **Do not introduce a new pass/fail threshold** without flagging it as *proposed* (the
   M4d/M4e/M4f precedent, and `Plan.md` §M5 question 4).
10. **Do not trust a timing number without reading the accuracy output.**  Three separate
    bugs this session produced plausible timings with wrong physics; the three-way print
    caught all three.

---

22. Do not run a multi-worker job (`M5B_N_PROC` above 2) on a login node - use `sbatch` or an
    interactive allocation.  The first 103 499-build attempt was killed for exactly this reason.
23. Do not compare a first-lookup table time with a batched leg time (trap 18), or a steady-state
    table time with a per-call leg time.  Always name the protocol next to the number.
24. Do not compute a win fraction or a median on floored arrays (trap 17) - the floor then decides the
    comparison.
25. Do not treat `idx` in any M5b CSV as a row of the photon record without checking it round-trips to
    `rec["end_h_km"]` (trap 19).

## 11. Glossary of the session's symbols and terms

| term | meaning |
|---|---|
| `u` | `n(r)·r`, monotone increasing in the domain; the quantity the quadrature is built on |
| `p` | Bouguer invariant, `p = u sin θ = n r sin ψ`; constant along a ray |
| `φ` | central angle from the detector's radial direction to the emission point (the `x` of the record) |
| `θ` | sight zenith at the detector (the line-of-sight zenith, what the table stores); `θ_emit` is the local zenith at the emission point |
| `h_obs`, `h_p` | detector and emission altitudes ASL [km] |
| `x_p` | horizontal coordinate of the emission point from the detector, `x = (R_E + h_p) sin φ` |
| `margin` | `u(h_low) − p ≥ 0`; the regularisation anchor of a leg |
| branches 1 / 2 / 3 | direct sight line / perigee (turned) path / emission below the detector |
| sweep | one vectorized evaluation of φ for the whole live subset of photons |
| fallback / safety net | an entry whose polish residual is still gross is re-solved on the full bracket with bisection; the count is printed |
| predictor vs polish | the predictor places the bracket (chord or table); the polish (Brent/Illinois) resolves `x` inside it |
| cold / cached | a table lookup at a zenith not previously queried (cold) versus a cached one (M4c wording) |
| `N/D` | photons per distinct direction; the ratio that decides table-versus-inversion speed |
| `s·δθ` | the “equivalent position” diagnostic — not a reconstruction error |
| `F_h` | the M4 per-height convergence floor, `max(F_ref,h, F_candidate,h)` |
| MP RK | the multiprecision adaptive RK control M4 used to bound its own floors |
| `2q` | the two-quadrature (split production/extinction) candidate of M4b-2s |
| `ATM_FILE` / `ABS_FILE` | the pinned atmosphere and extinction files (`tbr/paths.py`) |

---

> **Superseded.**  The appendix below is the previous handoff (git HEAD, 2026-12-14), retained
> verbatim for provenance.  Where it disagrees with §0 / §0b / §0c - for instance on whether the
> table meets `L_opt <= 3 cm`, or on which record is canonical - **§0b and §0c are correct**.

* **leg** - one pass of the regularized quadrature along the ray (`forward_state_leg`), with the sight
  zenith GIVEN; "leg 256" means 256 Gauss-Legendre nodes.  This is the production shape, as opposed to
  the **inverse** (position -> theta, ~20-30 sweeps, `forward_state`).
* **arrival framing** - indexing the figures by the emission point while measuring the state at the
  DETECTOR: position across the detector plane, arrival time, arrival direction.
* **steady state (lookup)** - the table built once and reused.  Opposed to the **first** lookup on a
  fresh table, which is what the one-build-per-photon protocol times (262 vs 154.8 us).
* **per-panel norm** - a colour scale and colour bar per map panel, replacing the notebook's shared
  norm (trap 16).
* **returning rays** - the `is_returning_sample` photons: turned/perigee paths that arrive from above
  the horizon.  They are the leg's hardest cases and the source of its 0.01539 m worst case.

## Appendix A — previous handoff, retained verbatim (git HEAD, 2026-12-14)

The handoff file was empty when this session began (0 bytes at 15:06).  The earlier
handoff — roles and where to work, the public fork and commit context, the Trinity One
timing study, and the Frisco Peak atmosphere question — is reproduced verbatim below so
no context is lost.  It is archival: the current state of the work is sections 0–11
above.  Recover the raw file any time with
`git show HEAD:./Trinity_CORSIKA8_Handoff.md`.

```text
# Handoff for a new AI session
## CORSIKA 8 backward ray table, Trinity One timing, and Frisco Peak atmosphere

This handoff covers two related efforts for Kiet Tran. The first is a numerical review of a proposed replacement for the Cherenkov ray tables in his CORSIKA 8 fork. The second is a physics study of what atmospheric refraction and dispersion matter for at Trinity. **M4 is still partial. The split candidate passed production absolute accuracy against two validated references, but convergence and practical lookup cost remain open. At Trinity distances, wavelength-dependent group speed matters for timing. The net acceptance effect at the real Frisco Peak site is still unmeasured.**

## 1. Who does what and where to work

- Kiet develops the Cherenkov module in his fork. A separate coding Agent implements changes, runs tests, commits, tags, and reports back. The AI receiving this handoff normally acts as the **reviewer**. Interpret reports, verify the public fork when asked or when a result needs checking, judge the gates, and write an actionable request Kiet can relay. Do not edit or push the repository in the reviewer role. Offline physics calculations and clearly labeled study artifacts are in scope when Kiet requests them.
- The public fork is [Teikiet/Muon_Trinity](https://github.com/Teikiet/Muon_Trinity), using [main](https://github.com/Teikiet/Muon_Trinity/tree/main). The stale branch is master. The work directory is [Test_Backward_Ray](https://github.com/Teikiet/Muon_Trinity/tree/main/Test_Backward_Ray). Use [Plan.md](https://github.com/Teikiet/Muon_Trinity/blob/main/Test_Backward_Ray/Plan.md) and [Result.md](https://github.com/Teikiet/Muon_Trinity/blob/main/Test_Backward_Ray/Result.md) for current definitions and evidence. The application is [muon_cherenkov_3d.cpp](https://github.com/Teikiet/Muon_Trinity/blob/main/corsika/applications/muon_cherenkov_3d.cpp). [Upstream CORSIKA 8](https://gitlab.iap.kit.edu/AirShowerPhysics/corsika) is a separate project.
- **Latest repo stage reported in this conversation** was commit [43faa5c](https://github.com/Teikiet/Muon_Trinity/commit/43faa5c), annotated tag **TBR-M4b-2s**. A later state may exist. Check main and the relevant tag before calling a report current. The milestone history below summarizes the Agent's supplied reports.
- Only stage files under Test_Backward_Ray/. Update Plan.md and Result.md together. Track new result CSVs and reread and parse all written files. Run the full test suite and add tests for new behavior. Record skips and why. Put key numbers in the commit message. Preserve historical tags and failures. Use an annotated partial-stage tag and end the report with the exact push line, for example:
  ~~~bash
  git push origin main && git push origin TBR-M4b-2s
  ~~~
- Kiet wants decisive experiments. State the competing explanations, the cases that distinguish them, what each outcome means, and the stop condition. Carry prior results forward. A small diagnostic that rules out a proposed fix is more valuable than a long rerun of the same cases. Explain the physical cause in plain language, then show the numbers or equations.

## 2. What the table is meant to do

Replace **CurvedRayTable**, **PlaneRayTable**, and **CurvedAbsorptionTable** with a unified **BackwardRayTable**. Launch rays backward from the telescope through a curved, refracting atmosphere. For each observation altitude and wavelength band, retain the angle \(\varphi(r)\) about Earth's center, local direction \(\psi(r)\), geometric length \(L(r)\), optical length \(L_{\rm opt}(r)\), optical depth \(\tau(r)\), and the derivatives \(\partial\varphi/\partial\theta_{\rm obs}\) and \(\partial L/\partial\theta_{\rm obs}\). Keep the optical-depth convention distinct from timing. The reported M4 timing gate uses raw time.

For a spherically symmetric phase refractive index \(n(r,\lambda)\), the ray stays in a plane through Earth's center, the observer, and the launch direction. One ray solution at each zenith can be rotated to any telescope azimuth. The angle \(\varphi(r)\) used for progress *around Earth in the ray plane* and the telescope sky azimuth are different angles. Some control reports call the sky azimuth \(\phi\) as well. Label which one is meant when writing a request or plotting. Azimuth reuse requires spherical symmetry. A real atmosphere with horizontal gradients, azimuth-dependent terrain, or azimuth-dependent extinction needs separate handling.

If \(\psi\) is measured from the local outward radial direction, the spherical Snell invariant is
\[
p=n(r)r\sin\psi=n_{\rm obs}r_{\rm obs}\sin\theta_{\rm obs}.
\]
On a monotone radial segment,
\[
\left|\frac{ds}{dr}\right|=\frac{n(r)r}{\sqrt{[n(r)r]^2-p^2}},\qquad
\left|\frac{d\varphi}{dr}\right|=\frac{p}{r\sqrt{[n(r)r]^2-p^2}}.
\]
Geometric length integrates \(ds\). Phase optical path length integrates \(n\,ds\). Optical depth integrates the extinction coefficient, \(\tau=\int\alpha_{\rm ext}\,ds\), and transmission is \(e^{-\tau}\). For dispersive pulse timing, integrate \(n_g\,ds/c\), where \(n_g=n-\lambda\,\partial n/\partial\lambda\) at fixed local atmospheric state and \(\lambda\) is vacuum wavelength. Use the phase index for the trajectory.

At a radial turning point \(r_t\), \(n(r_t)r_t=p\). Split the ray into monotone branches and regularize near \(r_t\) with \(u=\sqrt{r-r_t}\). Keep visibility tied to the path segment actually traveled. A below-observer source on the descending leg can be reached before a formal below-ground perigee. A returning branch that must cross the ground first is blocked. This below-observer distinction was checked explicitly in 2s. Reject physically impossible \(p>n_{\rm obs}r_{\rm obs}\) and out-of-range queries under the table's documented behavior.

### Phase and milestone map

- Phase 0 is the baseline against exact tracing, CurvedRayTable, and PlaneRayTable. Phase 1 is the builder. Its original targets were 1 cm position, 0.01 ns time against fresh exact tracing, and invariant \(p\) constant to \(10^{-9}\). Phases 2 and 3 are ground-mode and telescope-mode lookup. Phase 4 merges absorption with a 0.99–1.01 \(\tau\) ratio. Phase 5 covers validation and performance.
- M2 and M2b are complete. M2c is the C++ spline and derivative fix, deliberately outside the M4 scope. M3 and M3b are complete. **M3b is the production model** for M4 comparison. M4 covers downward accuracy and convergence, upward azimuth spot checks, between-height lookup, direction, and production-model comparison.
- The main control grid has 100 zenith nodes, 60 spanning 0°–85° uniformly in \(\cos\theta\) and 40 spanning 85°–92° with 0.175° spacing in the near-horizon section. There are 100 azimuth nodes across 0°–180° inclusive and ten stored altitudes in meters, 3,500, 5,000, 7,000, 10,000, 15,000, 20,000, 30,000, 50,000, 80,000, and 119,900. Some downward checks use lower heights including 1,500, 2,500, and 2,900 m. Production accuracy comparisons in the recent reports scored 990 valid cases and 30 refusals. They are bounded control samples.

### Standing M4 gates and prohibitions

| Item | Gate |
|---|---|
| Position | \(|\Delta\rho|\le 1\) cm |
| Raw arrival time | \(|\Delta t|<0.1\) ns. The diagnostic with \(n\,\Delta\rho_\parallel/c\) removed cannot pass a cell |
| Optical depth | \(\tau\) ratio within 0.99–1.01 |
| Convergence | Measured order at least 3 for eligible cells above \(5F_h\). Report per-cell comparisons and distinguish them from orders formed from global maxima |
| Reachability | Zero false accepts and zero wrong refusals. Honor table node bounds and ground intersection along the required branch |
| Node agreement at 500, 1,000, and 2,000 nodes per height | Below \(1\,\mu\mathrm m\), \(0.01\) ps, and \(10^{-9}\) in \(\tau\) |
| Upward table | Bit-identical to TBR-M4b-2c |

The height-dependent noise floor is \(F_h=\max(\text{tolerance-pair difference},\text{independent-tracer difference},\text{mpmath reference error})\). A zero tolerance-pair difference cannot set the floor. Report cells within \(5F_h\) as at floor. **Zero eligible comparisons leaves convergence unmeasured.** The original interpolation is four-point Lagrange on \(\xi\)-Chebyshev nodes. The M4 constraints prohibit grading, extra layers, changing \(\xi\), relaxing gates, and starting M2c without an explicit design decision by Kiet. Keep candidates separate from frozen arrays. Tag **TBR-M4** only when every gate passes under the agreed controls. Keep original official RK mismatches on record if an independently validated control is introduced.

## 3. Review history and how the diagnosis changed

### Downward convergence and tracer precision

- M4a introduced the raw-time wording rule. Early M4b stages added out-of-range refusals, measured direction in \(\mu\)rad, regenerated the C++ dump, and made the upward arrays reproducible. TBR-M4b-2c froze the upward table. The sea-level quadrature investigation near \(\xi\approx3\times10^{-4}\) split integrals at refractivity knots, extinction boundaries, endpoints, ground, and perigee. A stop at 2e prevented later checks.
- **2f and 2g.** Improving the floor estimate first reduced 1,086 order failures to 39. Checking all 39 angles with 50-digit mpmath then raised the floors to 0.9152 and 1.7482 \(\mu\)m at 2,500 and 2,900 m. All 2,497 comparisons in each resolution pair were classified at floor, so order was unmeasurable. The 2,500 m counterexample at \(\theta=90.98997494^\circ\) had stored node errors below \(0.043\,\mu\)m but interpolation-only errors of 4.4054 and \(1.1035\,\mu\)m at 500 and 1,000 nodes.
- **2h, 81c821b.** Using 60-digit map, weights, and independent node values barely changed the interpolation. No boundary crossing was identified for the checked cases and the cubic-exactness test passed. The apparent low two-grid order followed the query's position within successive stencils. Replaying the same accepted RK steps in high precision, including the RK4 crossing landing, reduced the two tracer errors from about 0.915 and 1.748 \(\mu\)m to 0.000681 and 0.001289 \(\mu\)m. This localized the tracer problem to floating-point state evolution or crossing evaluation. A single responsible operation was never identified. 111 tests passed.
- **2i, be62e3b.** Independent adaptive multiprecision RK agreed with high-precision quadrature within \(7.55\times10^{-15}\) m at the two validation angles. With the revised floor, the official 2,500 m cell errors were 4.402831, 1.094409, and \(0.039341\,\mu\)m at 500, 1,000, and 2,000 nodes. The first-pair order was **2.008** with \(F_h=0.000460\,\mu\)m. The second counterexample, at 2,900 m, gave **2.459**. Both fail order and pass absolute accuracy. Nodal products predicted observed error ratios closely, which supports the stencil-phase explanation. A smooth function can have fourth-order interpolation asymptotically while specific grid pairs give a lower apparent order because the query falls at a different relative position between nodes. The existing gate still applies. 115 tests passed.
- **2j, c58f08d.** A centered stencil gave 1.556428 and \(0.633520\,\mu\)m at 500 and 1,000 nodes on the first ray. Order **1.29678** failed. The second ray was unscored under the early stop. Keep both failed experiments on record. The user then asked to stop iterating on that problem and run the remaining checks on the original table. This stage had 113 passed and four skips because the C++ dump was unavailable.

### Production accuracy, height lookup, and split grazing candidate

| Stage | Result |
|---|---|
| **2k / 3047135** | Original table passed upward azimuth spot checks at 90°, 180°, and 270° and upward bit-identity. Worst upward error 2.059 mm and 0.006868 ns. Direction passed, worst \(0.02610\,\mu\)rad. All 16 between-height tests were unsupported. Production repeat yielded 84 position and 45 raw-time failures among 990 valid cells. Its worst official discrepancy was 0.167109 m and 0.547385 ns at 91.125°, 119,900 m. Separate M3b comparisons found up to 61.90 m between same-angle endpoints and up to 37.54 ps at fixed endpoints. The raw same-angle timing includes the endpoint shift. C++ dump regenerated and 117 tests passed. |
| **2l / 569ab19** | Between-height lookup used the nearest reachable stored node plus integration over the intervening segment. All 16 reachability decisions and all 15 reachable midpoint accuracy cases passed. Worst 0.294 mm and 0.000981 ns. Exact-height output was bit-identical for 4,200 cases. At the 91.125° worst cell, independent quadrature put the table error at 0.163518 m and 0.535620 ns, official RK at 0.003592 m and 0.011765 ns, and builder direct quadrature at 0.003793 m and 0.012421 ns. 120 tests passed. |
| **2m / 1ca34c8** | At that grazing cell, replacing nodes 528–531 with independent values made the formula's error 0.173264 m and 0.567542 ns. Independent evaluation reproduced the result within about \(2.2\times10^{-10}\) m in position. Higher-precision mapping changed it by less than 0.5 nm. Stored errors partly canceled interpolation error. The interpolation formula itself failed. |
| **2n / b32d071** | At 2,000 and 4,000 nodes per piece the named grazing cell improved to 6.59 and 1.51 mm, then both builds failed the same direct-ray check near 79.631°, 80,000 m against official RK at about 14.08 mm. Build costs were 456 and 918 s and sizes were 1.344 and 2.688 MB. The bounded trial stopped before the full grid. |
| **2o / 7def2d3** | Kiet proposed one meridional table and interpolation of a correction to a straight chord. The builder already reused azimuth by rotation. The old control generator traced 100 zeniths × 100 azimuths and could theoretically trace 100 times in one plane instead of 10,000. The builder did 20,000 separate node-height quadratures at the tested resolution. Correction interpolation left the grazing error effectively unchanged. At the direct cell the correction was 0.0636 mm from independent quadrature, whereas official RK was 14.022 mm away. |
| **2p / b3e714d** | Full 2,000-node production run reduced official counts to 66 position and 6 raw-time failures. Worst official errors were 0.043414 m and 0.144808 ns at 91°, 3,500 m. The straight baseline was already reproduced by the four-node interpolant at nanometer scale at the earlier grazing query. Subtracting and adding it back could scarcely change the large error. |
| **2q / 2afa355** | Independent full-grid attribution found **0 position and 0 time failures** for the table's 880 direct cells, versus **52 position and 10 time failures** for its 110 grazing cells. Original RK itself had 13 direct and 7 grazing position failures against the independent reference. At 91° and 3,500 or 119,900 m, independent stencil values still left about 44 mm and 0.146 ns of interpolation error. At those two cells the builder's own direct evaluation had about 28 mm of position error. Retained 2,000-node arrays were recorded in M4b2q_production_2000.npz. |
| **2r / 9bcf4c4** | The shared interpolated dip contributed about \(-6.86\) nrad and \(-0.146\) ns at both 91° cases. Integrating the dip at the actual query zenith and using the outward table brought errors versus independent quadrature to **0.126 mm and 0.000421 ns** at 3,500 m and **0.0723 mm and 0.000235 ns** at 119,900 m. The high case still disagreed with original RK by 19.260 mm because RK itself differed from quadrature by 19.332 mm. |
| **2s / 43faa5c** | See current status below. |

The decisive physics of the split is that the below-observer **dip** of a grazing ray contributes nearly the same angle and time to every endpoint on its returning outward branch. Its strong zenith dependence was behind the height-coherent errors. Evaluating this piece at query angle avoids interpolating the difficult contribution and allows reuse across heights. A finer grid helped some grazing cells but could never remove a bias in the RK control. A straight-chord correction only helps if it removes structure that matters to interpolation. Here the straight chord was already almost exactly reproduced by the stencil.

### Status at 2s and what it permits

- Across **990 valid production cells**, zero position, raw-time, \(\tau\), or direction failures for the split candidate against **both independent quadrature and validated multiprecision RK**. All 30 refusals agreed. All 880 direct table lookups were bit-identical to the original. The split preserved below-observer rays that reach the source before a formal below-ground perigee.
- Worst grazing disagreement with quadrature was **1.626 mm and 0.00533 ns** at **90.075°, 119,900 m**. The validated multiprecision RK control's largest disagreement with quadrature across all 990 crossings was **0.997 mm and 0.00331 ns**.
- Against the original official RK, **13 direct and 7 grazing position failures** remain recorded. There were zero raw-time failures in that comparison. Preserve the provenance of each reference and its failure counts.
- For the changed grazing calculation, worst position errors at 500, 1,000, and 2,000 nodes were **21.57, 1.93, and 1.63 mm**. Orders formed from those successive worst magnitudes were **3.485** and **0.245**. Individual comparisons fell at the measured floor. The candidate's tolerance-pair term remained unmeasured. The historical downward orders of 2.008 and 2.459 remain official failures.
- Median lookup for a new zenith was **307 ms** for the split versus **0.307 ms** original, about **1,000×** slower. With the dip reused at a different height, the medians were **0.439 ms** versus **0.242 ms**. No performance acceptance limit had been set. Real throughput depends heavily on the number of distinct queried zeniths and reuse across heights.
- **128 tests passed. M4 remained partial.** Any new algorithm requires an explicit scope decision. If Kiet resumes the engineering work, the open questions are whether a faster evaluation or representation of the dip is accurate over the entire grazing domain, how to measure convergence above the floor, and what throughput the application needs. Historical gates stay in place until explicitly revised.

## 4. Trinity physics studies outside the fork

### Geometry and illustrations

The illustrative atmosphere used a spherical Earth with \(R=6371\) km and
\[
n(h)=1+2.90\times10^{-4}\exp[-h/(8\,{\rm km})].
\]
The default ground and source altitude was 1.5 km, the mirror was at 3.0 km, and the illustrative mirror focal length was 1.5 m. Distances called “50 km” and “100 km” are distances along the sea-level sphere. For the smooth continuous ground, the straight horizon was **138.219946 km** and the refracted horizon about **153.18 km**. A ground emitter at 300 km is beyond both horizons in this toy geometry. Elevated parts of a shower can have different visibility. Hold the endpoints fixed when comparing travel lengths or arrival times. Rays launched at the same angle can land at different endpoints, as the separate M3b comparison illustrates.

Kiet asked for five rays from a common source near grazing, including downward, upward, and a ray that descends and turns upward, with refractive-index contours behind them. He also explored images of a vertical arrow with and without bending, including a case with the arrow at 1.5 km. For a tau-shower illustration he modeled a continuous luminous line whose angular emission peaks along the shower axis. The first line was 100 m long and pointed at the mirror. He then used a 5 km line, four offsets of 0°, 1°, 5°, and 10°, and three distances of 50 km, 100 km, and the farthest visible emergence in the continuous-ground model. These are illustrative line sources. A real image or trigger efficiency also depends on shower development, emission angles and spectrum, extinction, optics, and the camera response. An image shift of order one pixel was the qualitative takeaway in individual grazing examples. It is not a universal displacement.

### Why the extra geometric length was only 8.79 cm

For the straight-horizon case, \(r_s=R+1.5\) km and \(r_m=R+3.0\) km. The straight chord is tangent at the source. The surface arc is \(R\arccos(r_s/r_m)=138.219946\) km. The chord is \(D=\sqrt{r_m^2-r_s^2}=138{,}274.18414\) m, and the bent length is \(138{,}274.27201\) m. The difference is **0.0878675 m**. The curve rises **67.57 m above the chord** around 68.07 km along it and launches **0.11478° above the source's local horizontal**. The 67.57 m is the perpendicular separation from the chord. The photon altitude increases from source to mirror in this geometry.

Two independent calculations agreed. One solved the spherical invariant at 50-digit precision, adjusting the launch angle until the angular integral reached the mirror, then integrated \(n(r)r/\sqrt{[n(r)r]^2-p^2}\). The second solved a boundary-value problem in chord coordinates with \(y(0)=y(D)=0\) and accumulated extra length stably:
\[
\Delta L=\int_0^D\left(\sqrt{1+y'^2}-1\right)dx
=\int_0^D\frac{y'^2}{\sqrt{1+y'^2}+1}\,dx.
\]
The squared slope is the reason a large displacement over a long baseline adds little length. A parabolic approximation with maximum rise \(H\) gives \(\Delta L\approx 8H^2/(3D)=8.81\) cm, within 0.2 mm of the full calculation. Reference implementation and plot are listed below.

### Arrival time with and without bending in the nondispersive atmosphere

The straight calculation retains altitude-dependent refractive speed along the chord. Its geometric path is straight. Both paths use the identical smooth index profile and \(t=L/c+\int(n-1)\,ds/c\). At 138.22 km the straight path has **104.331 ns** of air delay over its vacuum time and the curved path has **103.743 ns** of air delay relative to its own geometric distance. Curvature adds **+0.293 ns** from length and changes the air-delay term by **−0.588 ns**, giving **−0.295 ns** net relative to the straight path through air. The same comparison was about **−0.013 ns at 50 km** and **−0.108 ns at 100 km**. The ray bends downward but bows above the chord between fixed endpoints, spending its time at slightly higher altitude. Comparing a bent ray in air with a straight ray in vacuum answers a different question and gives a large positive atmospheric delay.

### Wavelength dispersion

Use the group index for timing and the phase index for bending. The estimate used Ciddor's dry-air dispersion curve, normalized to the earlier sea-level phase refractivity of \(2.90\times10^{-4}\) at **550 nm**, with the same 8 km vertical scale height. All entries assume photons emitted together at the same point and reaching the same mirror.

| Source distance | 400 nm later than 700 nm | 500 nm later than 700 nm | 600 nm later than 700 nm |
|---|---:|---:|---:|
| 50 km | 2.91 ns | 1.30 ns | 0.48 ns |
| 100 km | 5.87 ns | 2.63 ns | 0.97 ns |
| 138.22 km | 8.21 ns | 3.68 ns | 1.36 ns |

The 550 nm group delay at 138.22 km is **108.050 ns** relative to the vacuum chord. That is a dispersive calculation and has a different definition from the 103.743 ns refractivity-only term above. Sharing the curved **550 nm trajectory** while separately integrating the correct group index for each wavelength changed the computed 400–700 nm spread by **about 0.001 ns** at 138.22 km. This is a promising timing shortcut for tested fixed endpoints. Test it separately where a ray grazes terrain, where angles determine visibility, or where strong layers change the available path. In the example the two color arrival directions differed by roughly 0.0027°, even though their timing difference was insensitive to tracing them on distinct curves.

The 8.21 ns is a two-color separation. It does not specify the width of a detected waveform. Distant air showers are spectrally reddened by atmospheric transmission. A detector waveform needs the wavelength-dependent emission, transmission, mirror response, and SiPM photon-detection efficiency, plus geometry and the shower's emission-time profile. Dispersion exceeds the 0.1 ns ray timing target even for the 600–700 nm example. Its effect on a trigger or on effective area has not been quantified. [Ciddor phase-index paper](https://doi.org/10.1364/AO.35.001566). [Ciddor and Hill group-index paper](https://pubmed.ncbi.nlm.nih.gov/18305787/). [Trinity ICRC study showing spectral reddening](https://pos.sissa.it/395/1179/pdf).

### Extinction and the effective-area proxy

Curvature can change optical depth by keeping a ray above dense air or ground-level aerosols. In the illustrative 138 km case, the nominal extinction parameters gave transmitted fractions roughly **4.46% straight** and **4.71% curved**. This is a few-percent relative transmission difference and about a quarter of a percentage point in absolute transmission. It depends on wavelength, aerosol structure, range, and ray altitude. It is not a site measurement. In the acceptance model the smooth extinction proxy used molecular and aerosol scale heights of 8 km and 1.5 km and illustrative ground-level coefficients of 0.012 and \(0.015\,{\rm km}^{-1}\).

The saved reduced acceptance calculation used shared events for the bent and straight comparisons. For the nominal **5 km shower**, smooth ground, and an **isotropic \(E^{-2}\)** spectrum from **10 to 1,000 PeV**, the estimated relative acceptance change was **+0.270%**. Newly accepted events added **0.958%** of the straight-ray weight and lost events removed **0.688%**. The Monte Carlo standard error was about **0.029 percentage points**. That uncertainty is numerical and excludes model and weather systematics. At individual energies the central estimate moved from about +0.4 to +0.5% at 10–56 PeV to about −0.21% at 1,000 PeV. This is why horizon extension alone cannot be turned into an effective-area gain by comparing areas of circles.

The proxy used a 60° by 5° camera, a 0.3° image-length threshold, simplified tau emergence, and an empirical attenuated photon-density model with differential transmission and ray spreading. The primary light-yield range was 25–195 km and the calculation probed alternatives. It did not model real site terrain, run-by-run conditions, or a time-resolved trigger or reconstruction. It reported a direction-averaged quantity proportional to diffuse aperture, with an energy-weighted ratio for the cited number. A source-specific effective area requires directional event weights. Trinity Demonstrator hardware and Trinity One's assumed acceptance geometry must not be conflated. Read the ZIP's README before reusing a number or changing a setting.

## 5. Frisco Peak and what a real atmosphere could change

The Trinity Demonstrator is at **about 2,930 m** on Frisco Peak and its optical axis points at **280° azimuth**, roughly west. Its weather station reports local pressure, temperature, humidity and wind, logging once per second according to the commissioning paper. Its horizon camera saves snapshots every five minutes. Summit records anchor local conditions and horizon images can test apparent skyline stability if camera astrometry and stability are controlled. The summit weather describes one location, while a grazing ray can spend tens of kilometers over the basins. [Trinity Demonstrator commissioning paper](https://arxiv.org/html/2503.11864v1).

In dry air, refractivity \(n-1\) approximately follows molecular density, proportional to \(P/T\) for a fixed composition. Ciddor also accounts for humidity and composition. On clear nights, cold dense air can collect on basin floors with warmer air on top. The inversion can sharpen the vertical refractivity gradient and enhance downward bending. Strength and layer depth can differ by basin, time and azimuth. Western Utah's MATERHORN campaign documented different nocturnal inversion structures in neighboring desert basins. That is regional evidence for the mechanism. This conversation established no Frisco Peak inversion climatology or along-sightline refractive-index measurements. [MATERHORN field campaign](https://journals.ametsoc.org/view/journals/bams/96/11/bams-d-13-00131.1.xml). [NIST air refractive index model](https://www.nist.gov/publications/index-refraction-air).

### Sensitivity calculation already completed

I reran the 138.22 km fixed-endpoint geometry with the same 1.5 km source and 3.0 km mirror. The perturbation multiplied the smooth density profile by \(1+0.02\exp[-(h-1.5\,{\rm km})/(0.2\,{\rm km})]\), with the layer extending across the modeled basin. This is a scenario, with a 2% density excess at the valley floor tapering over 200 m. It supplies no measured site profile or weather frequency.

| Observable | Smooth | With the modeled cold layer |
|---|---:|---:|
| Apparent arrival elevation shift relative to the chord at 550 nm | 0.108° | 0.117° |
| Extra geometric length at 550 nm | 8.79 cm | 12.18 cm |
| 400–700 nm timing separation | 8.21 ns | 8.24 ns |
| 600–700 nm timing separation | 1.36 ns | 1.37 ns |
| 550 nm arrival time above vacuum chord | 108.050 ns | 108.642 ns |

The changes were **0.009°** in image location, **3.4 cm** in extra geometric length, about **0.04 ns** in the 400–700 nm timing separation, and about **0.59 ns** in absolute 550 nm arrival time. The layer changes the refractivity gradient sampled by the ray and adds a similar delay to both colors. This is why chromatic spread stayed relatively stable in this scenario while absolute travel time moved. Real terrain can turn a small angular or height change into a binary visibility change. The earlier +0.27% effective-area estimate is provisional for the real site, including its sign. The layer sensitivity calculation does not determine how much site acceptance changes.

### First site-specific check if Kiet asks to continue the physics

Use the Demonstrator's **280°** direction and field width as a concrete test sightline. Choose a short set of representative observing nights with timestamps and sky conditions. Obtain a terrain cross-section along the sightline and NOAA hourly HRRR native-level pressure, temperature, humidity, and geopotential heights along it. Convert those to phase and group refractive indices, cross-check summit values against Trinity's station and available valley surface observations, and trace the same near-horizon sightlines through the smooth model and the measured or modeled atmospheric fields. HRRR provides 3 km horizontal grid spacing and is useful for the broader structure. Thin inversion layers and their lateral extent need an observational check or a sensitivity envelope.

Report apparent positions of recognizable ridges, clearance against the actual terrain, changes in the absolute delay and color separation, and any visibility changes. Compare predicted ridge shifts with astrometrically calibrated horizon-camera frames if the frames and pointing history are available. If weather logs or frames are unavailable, label the limit and perform the terrain and atmospheric-model analysis independently. Only rerun production acceptance after resolving which sightlines or timing-dependent cuts are affected. A dedicated dispersion study can parallel this by combining the detected wavelength distribution with Trinity's waveform and trigger model. [NOAA HRRR overview](https://rapidrefresh.noaa.gov/hrrr/). [NOAA native-level products](https://www.nco.ncep.noaa.gov/pmb/products/hrrr/).

## 6. Files to carry into the new chat

Attach the files relevant to the question or open the saved items by exact filename. Temporary /tmp paths and HPC paths quoted in old reports may be inaccessible. The fork and archived results are preferable sources for M4.

| Saved file | What it contains |
|---|---|
| trinity_one_refraction_estimate.zip | Reduced paired-acceptance model with README, source, batch results, and CSV |
| verify_138km_ray_length.py | Independent spherical and chord-coordinate length check. Run with Python, NumPy, SciPy, and mpmath. Use --plot with Matplotlib to regenerate the figure |
| trinity_138km_chord_check.png | Plot of height above the straight chord for the fixed-endpoint 138.22 km ray |
| trinity_five_near_horizon_rays.pdf and .png | Five example ray trajectories with a smooth index background |
| trinity_ray_table_design.png and trinity_grazing_ray.png | Table geometry and grazing-ray diagrams |
| trinity_mirror_arrow_refraction.pdf and trinity_mirror_arrow_1500m.pdf | Vertical-arrow imaging examples |
| trinity_tau_end_on.pdf, trinity_tau_four_tilts.pdf, trinity_tau_5km_images.pdf | Continuous line-source images, including the 5 km cases at different offsets |
| Test_Backward_Ray/Plan.md, Result.md, and results/ in the fork | Milestone definitions, experiment provenance, tracked numerical results, and frozen-array checks |

## 7. Keep the decisions distinct

- **Numerical accuracy** asks whether a lookup represents the chosen atmosphere and endpoints. M4 measures this. A high numerical precision target can be useful even when real atmospheric profiles are uncertain by more.
- **Computational suitability** asks whether the accurate lookup is fast enough for production. Query-angle evaluation of the dip is accurate in the reported grid and expensive for a new zenith. The timing shortcut of sharing one trajectory across colors addresses a separate cost.
- **Detector significance** asks how much geometry, transmission, or timing changes images, triggers, and effective area for real showers. The smooth model gave a small net acceptance difference and nanosecond chromatic differences. Frisco Peak terrain and weather, the detected spectrum, and trigger logic remain necessary for a site-specific answer.

When Kiet asks “how close are we,” the answer depends on which question he means. The split candidate met sampled absolute accuracy against validated controls, M4 remains unclosed, and the Frisco Peak detector impact still needs data. When he asks for an Agent request, make it paste-ready and give the specific observations that will let him decide whether to proceed.
```

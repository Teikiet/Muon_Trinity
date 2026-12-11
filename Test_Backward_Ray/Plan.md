# Plan.md — Test_Backward_Ray

Living plan for the standalone backward-ray-table test.  `Result.md` holds the
measured numbers per milestone; this file holds the design, the decisions and
the status.  Both are written for the reviewer and for the GitHub-side agent.

## 0. Ground rules

* Never link against CORSIKA 8.  The C++ is read and transcribed; the only
  contact is running the installed `muon_cherenkov_3d` and reading text it
  writes (e.g. `CHER_DUMP_TABLE`).
* Until M2: Python 3 + numpy/scipy/numba.  If speed forces it, port only the
  tracer to a single-file `g++ -O3` program — still no CORSIKA build.
* Nothing under `corsika/` is modified.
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

## 3. Modules

| file | content | status |
|---|---|---|
| `tbr/atmosphere.py` | `AtmProfile`, `RefractiveIndexTable`, `Extinction`, `dispersion_factors` | **M1 done** |
| `tbr/geometry.py` | Earth frame, telescope basis, central azimuth | **M1 done** |
| `tbr/exact_tracer.py` | RK4 on `d/ds(n û) = ∇n`, `u = √(r−r_t)` at the perigee, `L/L_opt/τ` inside the stages; independent adaptive-quadrature cross-check | M2 |
| `tbr/backward_table.py` | builder + Ground lookup + Telescope inversion (Newton on `φ(θ_obs; r_e) = φ_E`) | M4/M5 |
| `tbr/compare.py` | the metric table of the brief | M4 |
| `scripts/*`, `slurm/*` | control generation, table build, comparison, merge, plots | M3+ |

Control set: 100 θ (denser near 90°), 100 φ, 10 heights → 10⁵ pairs; generated
by tracing **backward** from the observer and recording the crossings at each
production height, with the forward reciprocity check per pair.

## 4. Milestones

| tag | deliverable | gate | status |
|---|---|---|---|
| **M1** | atmosphere/geometry + tests + C++ dump comparison | interpolation & R_E match the C++ | **DONE — 34 tests pass; 12000 nodes and 32 probes agree bit-identically** |
| **M2** | `exact_tracer.py`: `p` conservation, reciprocity, step convergence, ~20 rays vs the C++ tracer | 1 cm / 0.01 ns; `p` drift < 1e-9 | next |
| **M3** | 10⁵ control pairs on CHPC + validity/branch summary | θ>90° perigee handling; metrics flat in φ | |
| **M4** | table + Ground lookup, 500/1000/2000/4000 nodes | targets met; zero refusals 85°–92° | |
| **M5** | Telescope inversion + Jacobian, several pointings | Newton ≤20 iters, 0 failures; `|δ_pred−δ_meas|/|δ_meas| < 1 %` | |
| **M6** | node convergence, timings, `results/REPORT.md` | production grid chosen; C++ port yes/no | |

## 5. Risks and mitigations

1. **`φ(θ_obs)` is non-monotonic near the horizon** → bracket first, detect
   multiple roots, refuse instead of returning the wrong one (also the
   mechanism for the optional temperature-inversion stress test).
2. **`arcsin` domain** in `θ_obs = arcsin(p/(n_obs r_obs))`: clamp at 1 and
   count the clamp; never let round-off become a NaN.
3. **Auxiliaries**: `L_opt` and `τ` must be integrated *inside* the RK4 stages;
   a post-hoc `Σ n Δs` will not reach 0.1 ns at grazing incidence.
4. **Speed**: grazing rays dominate; Numba first, and report µs/trace at M2 so
   the C++ decision is data-driven.
5. **Preemption** (guest partition): every task exits early if its output
   exists, so resubmission is safe.
6. **The C++ spline defect** (Result.md M1, finding 1): the bench reproduces it
   by default so comparisons are apples-to-apples; the correct evaluation is
   one keyword away.  A reviewer decision is pending on whether the C++ should
   be fixed.

## 6. Note for the GitHub-side agent

`~/corsika` is rsync'd to `~/Muon_Trinity/corsika/` (excluding `.git`, `build*/`,
`graphify-out/`, `modules/data/`, the two QGSJet tab trees) before a push, so
the test-bench sources and the C++ copy travel together.  Headline numbers for
each milestone are in `Result.md` and in the tag's commit message.

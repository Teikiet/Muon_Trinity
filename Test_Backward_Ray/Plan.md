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

**Spline variant (reviewer item 3).**  The bench's default reference is the C++
**as built** (`spline_denominator = 6.0`, the halved cubic term), so M2's 20-ray
comparison against that binary is a true identity test.  From **M4** on, every
comparison is run twice, with 6.0 and with 3.0 (the correct evaluation of the
same coefficients), and the table must meet its targets with both.  The C++ fix
itself is a separate commit after M2 (one line; it shifts production timings by
1 ps vertically and 10–30 ps for grazing rays), noted in the changelog;
campaigns are re-run only if an analysis is sensitive at that level.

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
| position | \|Δρ\| of the landing point on the observation sphere (Ground) or at the dish (Telescope) | < 1 cm (θ ≤ 85°), < 10 cm (85°–92°) | M4 |
| direction | angle between `u_req` and the control direction | < 1 µrad | M5 |
| **time (table)** | Δt = t_table − t_exact | **< 0.1 ns (θ ≤ 85°), < 0.5 ns (85°–92°)** | M4 |
| **time (tracer)** | Δt vs the C++ reference | **< 0.01 ns** (stricter by design; this is the identity test, not the table) | **M2** |
| absorption | τ_table/τ_exact, and the same on `e^−τ` | **0.99–1.01** | M4 |
| refusals | fraction of valid control rays the table rejects | 0 | M4 |
| false accepts | table accepts a ray the control says misses or hits ground | 0 | M4 |
| Newton | iterations, failures | ≤ 20, 0 failures | M5 |
| Jacobian | `|δ_pred − δ_exact| / |δ_exact|` near ρ ≈ R_ap | < 1 % | M5 |
| speed | µs/lookup vs µs/exact trace | report only | M6 |

## 5. CHPC / Slurm

Two job arrays of **100 tasks** plus one serial job; `slurm/submit_all.sh`
chains them with `sbatch --parsable` and `--dependency=afterok:<ctrl>:<table>`.

| job | script | layout |
|---|---|---|
| control | `slurm/control_array.sbatch` | `--array=0-99`, one θ per task, all 100 φ × 10 heights in it, 1 h, 6 G, `owner-guest`/`kingspeak-guest` |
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
| `tbr/exact_tracer.py` | RK4 in Cartesian `(x, û)` on `d/ds(n û) = ∇n` with `L`, `L_opt`, `τ` carried in the stages; step doubling for the error estimate; crossing located by re-landing on the target radius | M2 |
| `tbr/backward_table.py` | builder + Ground lookup + Telescope inversion (Newton on `φ(θ_obs; r_e) = φ_E`) | M4/M5 |
| `tbr/compare.py` | the metric table of §4 | M4 |
| `scripts/*`, `slurm/*` | control generation, table build, comparison, merge, plots | M3+ |
| `ref/dp5_ref.cpp` | ~60-line standalone C++ reference: includes the C++'s own `Dopri5.hpp` + `RefractiveIndexTable.hpp` (both header-only, no framework dependencies) and integrates the same equations; **no CORSIKA build, no link** | M2 |

## 7. Milestones

| tag | deliverable | gate | status |
|---|---|---|---|
| **M1** | atmosphere/geometry + tests + C++ dump comparison | interpolation & R_E match the C++ | **DONE — 34 tests pass; 12000 nodes and 32 probes agree bit-identically** |
| **M1b** | `Plan.md` spec, heights top 119.9 km, grids, above-grid policy, spline decision | reviewer conditions 1 + 2 | **DONE (this commit)** |
| **M2** | `exact_tracer.py` + `ref/dp5_ref.cpp`: `p` conservation through the perigee, reciprocity, step convergence, ~20 rays vs the C++ | 1 cm / **0.01 ns**; `p` drift < 1e-9 | **DONE — θ ≤ 85° meets the target (5.7e-4 m / 1.1e-3 ns at 30°); grazing limited by the table's kinked dN/dh and attributed (38× better with a continuous derivative)** |
| **M3** | 10⁵ control pairs on CHPC + validity/branch summary | θ>90° perigee handling; metrics flat in φ | |
| **M4** | table + Ground lookup, 500/1000/2000/4000 nodes, both spline variants | §4 targets; zero refusals 85°–92° | |
| **M5** | Telescope inversion + Jacobian, several pointings | Newton ≤20 iters, 0 failures; `|δ_pred−δ_meas|/|δ_meas| < 1 %` | |
| **M6** | node convergence, timings, `results/REPORT.md` | production grid chosen; C++ port yes/no | |

## 8. Risks and mitigations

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

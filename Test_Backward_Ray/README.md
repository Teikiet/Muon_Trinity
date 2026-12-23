# Test_Backward_Ray

A standalone test bench for a **backward ray table** in a curved, refracting
atmosphere.  It never links against CORSIKA 8: the C++ is *read* and
*transcribed*, and the only contact with it is running the installed
`muon_cherenkov_3d` binary and reading text it writes.

The Python bench uses numpy/scipy/numba. The M7 standalone C8 lookup and
reference tools also use small C++ programs; no CORSIKA framework build is needed.

```
tbr/atmosphere.py   atmprof -> n(h) chain, refractive-index table, extinction
tbr/model.py        the two atmosphere models: primary (corrected spline +
                    analytic dN/dh) and production (the C++ as built)
tbr/geometry.py     Earth frame, telescope basis, azimuth bookkeeping
tbr/exact_tracer.py the RK4 control tracer (takes either model)
tbr/paths.py        the pinned input files (env-overridable) + OUT_ROOT
tests/              pytest; the C++ gate is tests/test_atmosphere_vs_cpp.py
scripts/            dump_cpp_table.sh, dump_spline.py, plot_atmosphere.py,
                    m2_compare.py, m2b_primary.py, m2_plot.py
ref/                dp5_ref.cpp (standalone C++ DP5 reference) + spline50.txt
results/            committed summaries and plots
```

## M7 status (2026-12-23)

Gate-A benchmark-code checkpoint: `46a90c6`. The >90-degree exploratory
lookup and reference harness are in `5dd2e6c`.
See [M7 in Result.md](Result.md#m7--m4-cull-c8-transport-and-m5-fallback)
for measurements, data sets, and run provenance.

- **M7a — C8 transport: gate failed.** Six-ray DOPRI5 convergence and a
  height-bin sample are complete. Gate-A array `33403197` stopped after an
  answered canonical photon exceeded the 3 cm optical-path limit. Full-record
  accuracy and refusal counts are unavailable. The >90-degree direct lookup
  is complete; fresh DOPRI5 comparison array `33483480` is pending. See the
  dated M7a results.
- **M7b — M4 cull upgrade: not run.** Preserve M4_old while building M4_new.
- **M7c — graded M5 nodes: partial.** The recorded-path schedule passes the
  corrected numerical rule on both subsets. A selector usable before transport
  and measured runtime remain open.
- **M7d — pipeline qualification: not run.** Cull safety, strict optical-path
  accuracy, and end-to-end speed still require full testing.
- **M7 production comparison (2026-12-23).** C8, launch-only M4 (500 and 800
  nodes, solving the arrival angle) and M5 on the 43,198 detector-plane rays,
  scored against the converged reference with a 240-ray forward-DOPRI5
  cross-check. Both C8 and M4 received only emission position, direction,
  wavelength and exact detector geometry. M4 800 answered 31,713 rays with no
  wrong crossings and no optical error above 3 cm; C8's straight production
  route was wrong on returning rays and near the horizon (3,624 wrong
  crossings), while its certified continuation recovered the historical 19
  answers above 3 cm. Complete-route mean times were 2.38 ms (C8), 9.46 ms
  (M4 800) and 36.36 ms (M5), with 26.6% of photons routed to M5 by M4. See the
  dated Result.md section and the [production gallery](plot/m7_production/README.md).

The gate array stopped at its first recorded failure. The collector writes the
failure record when a stop marker is present and refuses to report complete
counts when bins are missing.

The [C8 versus M4 lookup with known arrival angle gallery](plot/m7_c8_m4/README.md)
retains the historical comparison (M4 was given the sight angle or selected
branch there; it is not the launch-only production comparison). The production
comparison is in [plot/m7_production](plot/m7_production/README.md).

## Running it

```bash
python3 -m pip install --user -r env/requirements.txt
python3 -m pytest tests -q                      # ~25 s, all green
scripts/dump_cpp_table.sh                       # ~16 s, writes /tmp/tbr/ri_dump.txt
python3 -m pytest tests/test_atmosphere_vs_cpp.py -q   # the M1 gate
python3 scripts/plot_atmosphere.py               # results/M1_atmosphere.png
python3 scripts/dump_spline.py                   # ref/spline50.txt (primary model)
g++ -O3 -std=c++17 -I ~/corsika -o ref/dp5_ref ref/dp5_ref.cpp
python3 scripts/m2_compare.py                    # both models, 20 rays x 10 heights
python3 scripts/m2b_primary.py                   # the M2b grazing measurements
python3 scripts/m2_plot.py                       # results/M2_convergence.png
python3 scripts/gen_control.py --list-tasks      # task index -> theta
python3 scripts/gen_control.py --model primary --task 0    # one task = one theta
slurm/submit_all.sh                              # the 2 x 100-task arrays + merge
slurm/submit_all.sh --local 16                   # same, without Slurm
python3 scripts/merge_results.py --model both    # tables + completeness/flatness
python3 scripts/m3b_fixed_endpoints.py           # fixed-endpoint comparison (~10 min)
python3 scripts/gen_control.py --model primary --tag TIGHT --atol-tau 1e-6 \
        --tol-radius 1e-5 --theta-range 85 92 --task 96     # M4 tight band
slurm/submit_all.sh --tight                      # the same, as a Slurm array
python3 scripts/m4_table.py --model primary --nodes 4000 --convergence
```

## The backward table (M4 — accuracy reference; implementation route superseded by M5)

The table work below is kept as the accuracy reference for the *table*
formulation.  The production implementation route is now the forward inversion —
see “Forward lookup (M5)” below and `Result.md M5`.

`tbr/backward_table.py` builds the table on the `√(r−r_t)` regularisation
(`B(v) = (q(r_t+v²)² − p²)/v²`, the C++'s own substitution), stores the exact
quadrature from the observer to each production height for the *direct*
(`θ < 90°`) and *grazing* (`θ > 90°`) combinations, and decides validity
analytically (`θ < 90°`, or the perigee above the ground → the refracted horizon
at 91.602°).  `scripts/m4_table.py` compares it against the control at the same
(θ, φ, h) and writes the per-θ, per-cell, band and convergence CSVs.

**Status:** the quadrature is exact to ~1e-9 at the table's own nodes and the
validity rule has zero refusals and zero false accepts, but the interpolation
across p near native θ = 90° converges only as Δp^−0.9 (the 1/cos θ boundary
layer), so the 1 cm / 0.1 ns gate is missed above ~89°.  Do not use it as a
table yet.

Environment overrides: `TBR_ATM`, `TBR_ABS`, `TBR_DUMP`, `TBR_BIN`, `TBR_OUT`.

## Geometry is not timing (M3b)

Two models traced from the **same zenith angle** cross a given height at
*different* points — 55–62 m apart at 90.5°–91°, which is 182–207 ns of extra
path.  That is geometry, not a delay.  At **fixed endpoints** the
production-vs-primary difference is **13–38 ps** (`results/M3b_*.csv`), measured
twice: by the Fermat projection `n û·Δx/c` (the gradient of the travel time with
respect to the emission point is the slowness vector) and by
`∫(n_B − n_A) ds / c` along the primary ray.  Never quote a raw same-angle Δt as
a timing error, and never read the time off a forward trace near the perigee
(its near-tangential crossing absorbs the transverse miss into `L_opt`).

## The control set (M3)

10⁵ pairs = 100 θ × 100 φ × 10 heights, generated one θ per Slurm task into
`$OUT_ROOT/control/<model>/theta_<idx>.npz` (scratch, never git).  Per pair: the
emission point `E`, the local direction there, `L`, `L_opt`, `τ`, and `θ`, `φ`,
`h`, `p`, `r_t`, `status`; the model variant is in the file header.  `status` is
`valid`, `ground-blocked` (θ ≳ 91.62°, the refracted horizon at 2944 m) or
`failed` — a blocked ray is a row with a status, never a missing row, so
`valid + ground-blocked + failed = 100 000` exactly.

`scripts/merge_results.py` writes `results/M3_control_summary.csv` (per θ),
`results/M3_control_bands.csv` (per θ,h medians — what M4 compares against),
`results/M3_azimuth_flatness.csv` and `results/M3_checks.txt` (the completeness
verdict, the largest azimuth spreads, the runtime per task).

## Model variants (M2b)

| variant | definition | role |
|---|---|---|
| **primary** | `N = exp(S)`, `S` the natural cubic spline of `ln(n-1)` over the 50 file nodes with the **corrected** denominator 3, `dN/dh = N·S′(h)` analytic.  C¹, no 10 m grid. | the reference the table must match to 0.1 ns |
| **production** | the same coefficients with the NR `h²/6` factor on the 0.01 km grid, then a linear-in-`ln` lookup with a slope constant per 10 m cell | the C++ **as built**; measurement only |

`tbr.model.make_model(kind)` builds either, `model_label()` is stamped into every
output file.  `ref/dp5_ref.cpp --model spline|production` integrates the same
function as the python side, so a comparison is *one model, two integrators*.

## Forward lookup (M5)

`forward_state(h_obs_km, h_p_km, x_p_km)` answers the inverse of the table: given
where a photon *is* in the atmosphere (emission altitude and horizontal coordinate
from the detector) and the detector altitude, it returns the sight zenith at the
detector, the local zenith at the emission point, and the geometric and optical path
lengths — from the same regularized spherical quadrature the table is built on, with
no table, no interpolation nodes and no ODE integration.  Three monotone branches
cover emission above the detector, emission reached after a perigee, and emission
below it.

Measured against `ExactTracer` on 20 000 photons: sight zenith within 2.3 µrad
(95th 0.073), geometric path within 8.7 mm (95th 0.45 mm), 0 refused, at
318 µs/photon — 20× the tracer.  The straight chord from the same points is
110–5900 µrad and 3 m – 6.7 km off.  `SOLVER` selects the root find (`brent`
default, `bisect`, `table`); `Result.md M5` holds the sweep/tolerance tables and the
`δs ≈ s·δθ` conditioning law that sets every tolerance, plus a three-way comparison
(old table lookup / exact tracer / forward inversion) with speed per photon and the
position, direction and path-length accuracy of each.

## Pinned inputs (what this bench was validated against)

| item | value |
|---|---|
| atmosphere file | `/uufs/…/soldin-group1/software/corsika-78010/bernlohr/atmprof6.dat`, 50 nodes, 0–120 km |
| extinction table | `corsika/modules/data/CHERENKOV/atmosphere/abstable_MODTRAN_new.dat`, 105 λ × 51 h |
| C++ source | `/uufs/…/u1520754/corsika` at `ba97a3c1b` (**working tree dirty**: `Cherenkov.{hpp,inl}`, `PlaneRayTable.hpp`, `applications/muon_cherenkov_3d.cpp`, … modified but uncommitted) |
| binary | `corsika-install/bin/muon_cherenkov_3d`, built 2025-12-10 (matches the dirty tree) |
| observation level | 2944 m (Trinity, from the production `metadata.txt`) |
| Earth radius | `constants::EarthRadius::Mean = 6 371 000 m`, absolute `z = R_E + h` |
| forward-lookup solver | `SOLVER="brent"`, `SECANT_BRACKET_DEG=2.0`, `SOLVE_XTOL_DEG=9e-8` deg (4e-7 is the centimetre-consistent value), `SOLVE_STEPS=30`, `QUAD_NODES=16` (24 measured equal), `TABLE_POLISH_STEPS=30`, `CHUNK=20000` |
| photon record | `random_photons_exact.npz` (generator) and `forward_lookup_check.npz` (lookup vs `ExactTracer`) |

The rsync'd copy under `Muon_Trinity/corsika/` has no `.git`; the commit hash
above is the authority.

## Conventions and equations

Bouguer's invariant for a spherically symmetric index `n(r)` is conserved along
every ray,

```
p = n(r) * r * sin(psi)        psi = angle between the ray and the radial direction
```

and it makes the whole trajectory a quadrature (this is what both the tracer
and the table evaluate, by different means):

```
phi(r) = INT p / (r sqrt(n^2 r^2 - p^2)) dr      L     = INT n r / sqrt(n^2 r^2 - p^2) dr
L_opt  = INT n^2 r / sqrt(n^2 r^2 - p^2) dr      tau   = INT alpha n r / sqrt(n^2 r^2 - p^2) dr
t = L_opt / c
```

The perigee (`n r = p`) is handled with `u = sqrt(r - r_t)`.

Positions use `+cos(theta)`; the telescope pointing vector uses `-cos(theta)`
(`muon_cherenkov_3d.cpp:1892`).  Mixing them up rotates every landing point by
180° in the meridian plane, so `tests/test_geometry.py` asserts both.

## The C++ chain this reproduces (`muon_cherenkov_3d.cpp`)

| step | anchor |
|---|---|
| read `(alt_km, rho, thick, n-1)`, sort by altitude | :1904-1935 |
| `y = ln(max(n-1, 1e-10))` — the 1e-10 floor | :1912-1927 |
| natural cubic spline of `y` (NR/Burden-Faires tridiagonal recurrence) | :1930-1966 |
| resample on a uniform 0.01 km grid, `alt_min .. alt_max` | :1968-2024 |
| lookup: linear in `y` in a cell; clamp below; exponential extrapolation above with the last-two-node scale height and the `ln 1e-10` floor | :2066-2110 |
| `n_phase = 1 + N f_phase`, `n_group = 1 + N f_group`; `f_phase = 0.967+0.033(400/λ)^2.5`, `f_group = 0.967+0.1155(400/λ)^2.5` | :2131-2137 |

`RefractiveIndexTable` (`corsika/modules/cherenkov/RefractiveIndexTable.hpp`) is
the same function written as `N(z) = N_i exp(b_i (z-z_i))`, plus the vertical
column integral `A(z) = INT N dz'` and `dNdz = b_i N`.

See `Result.md` (M1) for the five C++ quirks this uncovered, including a
genuine defect in the spline evaluation.


### M4b partial status

The earlier single-grid upward trial failed its position and time gates. Its
layout has since been replaced by the split described below. It refuses lookups outside
the node domain. The initial downward implementation and height interpolation have not met
the gates; see `Result.md` for convergence, the noise floor and limitations.


### M4b-2 partial status

The upward table now has separate direct and grazing pieces joined at 90°.
The 500-node-per-piece trial had a 2.87 cm worst position error near
90° and was stopped under a mistaken reading of the join rule. See `Result.md` for the control
tolerance limitation and per-height results.


### M4b-2 continuation

The split upward table passes the sampled φ=0 gates at 1000 nodes per piece.
The original 8-point downward quadrature failed near sea level; a subsequent
16-point trial passes sampled absolute gates but fails the convergence-order
rule. Height interpolation and the full M4 gate remain pending;
see `Result.md` for controls, convergence, and the failing cell.


### M4b-2b partial status

Downward 16-point quadrature passes the sampled absolute gates, but the
1000→2000 order falls below three at two heights. The requested stop rule
applies; see `Result.md` for the node study and control floors.


### M4b-2c partial status

The all-node quadrature check exposes large sea-level node instability near
ξ=0; 32/64-point and tightened critical-angle rebuilds do not restore the
required downward convergence order. The finite angular-grid absolute-gate
results do not establish node accuracy at the endpoint. See `Result.md`.


### M4b-2d partial status

The downward quadrature now splits at primary spline and extinction knots,
but the tolerance-pair check fails at one 2000-node sea-level point. The
downward gate and the later M4 stages remain pending. See `Result.md`.


### M4b-2e partial status

The analytic sea-level gap and first-panel calculation pass all requested
node comparisons, but the sampled 500→1000 per-cell order gate does not
pass under the specified tolerance-pair floors. See `Result.md` for the
independent-control limitation and remaining work.


### M4b-2f partial status

A revised per-height floor and tighter controls reduce the 500→1000
classification to 39 order failures, 52 passes and 2406 at floor; the
stop rule applies. See `Result.md` for floor components and limitations.


### M4b-2g partial status

Multi-angle high-precision references put the 39 earlier failures at the
revised floor. Both sampled order comparisons are entirely at floor, so
convergence is not established and the full M4 gate remains incomplete.
No table fix was applied; see `Result.md`.


### M4b-2h diagnosis

High-precision interpolation reproduces the observed low two-grid orders,
which follow the query's phase within the Lagrange stencil. A high-precision
replay of the tracer's same steps removes the micrometre discrepancy. No fix
or gate change was applied; see `Result.md`.


### M5 status

The forward inversion (emission point → detector state) is validated against `ExactTracer`
on the **100 000**-photon record: 0 refused, sight zenith ≤ 2.33 µrad, geometric path
≤ 8.05 mm, 303 µs/photon = 21× the tracer (numpy, `brent` cap 30, 24 nodes).

That number is the *inverse* (position → θ).  On 2026-12-17 the reviewer decided production
does not need θ at all — the C++ per-photon call takes the photon's own direction as an
input, so `sin θ = p/u(h_obs)` is arithmetic, and `cherenkov_hits.csv` stores the direction
explicitly — so M5b measures the production shape (one leg, no root find) on the same
photons.  M5b also found that the M5 default of **24 quadrature nodes is not converged** at
grazing incidence: given the same θ, `|δs|` reaches **16.8 m** (the inverse had hidden this
by absorbing the error into θ) and 128 nodes are needed to reach 4.6 cm.  The reviewer's
`L_opt ≤ 3 cm` target is therefore **not yet met** by any measured configuration.

No table and no interpolation are used in the inversion.  The table rows are measured on the
same photons (`Result.md` §M5b).  The whole-record verdict is now a **per-photon count**, because the
gate is "at every photon": the 3 cm `L_opt` gate is failed by **495 of 98 499 photons for the table**
(max 0.736 m, every one at `s ≤ 37 km` - short near-horizontal legs 0-0.7 km above the detector) and
by 6 for the 128-node leg (max 45.8 mm, all at `s > 1 100 km`), while the **256-node leg fails none**
(max 1.65 mm).  The two failure regimes are disjoint, so no single sample ever showed both; stage H
(`scripts/m5b_stage_h.py`) shows the table's 495 are a node budget rather than a limit (736 mm at
`n_p=500` → 53 µm at 4000, at 8× the build cost).

**The figures are drawn from the with-returns record** (`random_photons_numba_with_returns.npz`:
105 000 photons = 100 000 base + 5 000 *returning*, **103 499** in the plotted plane — 88 803 above
and 14 696 below the detector, 0 refusals).  Its `numba` backend agrees with the M2-validated Python
`ExactTracer` on the 100 000 shared photons to **0.16 mm** in path length and **2.2e-6 µrad** in
direction, so it is a sound reference.  The returning (turned/perigee) rays are the hard cases.
The error maps for that comparison are now **six standalone figures** (`plot/m5b_{direction,position,
timing,path,optical_path,lookup_steady}.png`) — one 3-panel row `[forward inversion | curve table |
which wins]` per quantity, drawn with the notebook error-map cell's own code via
`scripts/m5b_plot_map.py`, from the data built by `scripts/m5b_table_map.py` with `M5B_MAP_ALL=1`:
**103 499 photons** (every photon in the plotted plane of the 105 000-photon with-returns record),
30 x 25 log cells, **both branches** — 88 803 above the detector and 14 696 below it, sight zenith
0.50-144.88 deg, **0 refused**.  The middle panel is the curve table, the right panel is which method
wins; the colour bar spans the data (no tolerance marker or contour) and the leg is the 256-node
setting throughout — the only one that passes the gate.  Each photon gets a
dedicated table at its own `(theta, h_obs, h_p)`, which is
what `tbr/backward_table_numba.py` makes affordable: it compiles the per-node quadrature for both
branches (1366x measured, 11.70 s -> 0.009 s at `n_p=500, n_h=2`, machine-epsilon agreement with
the Python build).  `m5b_lookup_steady.png` is the **cost** figure: the lookup with the table
**reused** (154.8 us, `results/M5b_lookup_bench.csv`) against the same leg, because that is how a
table is used — the answer to "which is faster" flips with the protocol (a per-photon build costs
24.7 ms, the first lookup on a fresh table 262.0 us), and against the compiled C++ table
(0.449 us/photon with its build cached) every Python number here is 345-41 103x away.
The **forward** question is `m5b_direction.png` + `m5b_position.png` + `m5b_timing.png`: given the
photon's emission state, the state it arrives with at the detector — where the arrival direction is
**arithmetic and method-independent** (`sin theta_obs = p / u(h_obs)`), the position error is the
`|ds| x sin(theta_obs)` part of the path error, and the timing error is `|dL_opt| / c`.  Those
figures must not be
read as "the table is slow": the per-photon-build protocol charges the table a dedicated build per
photon (a benchmark protocol - production builds once, 29.5 s / 214.3 MB, cached), and the warm
lookups are the
*Python* table against the compiled C++ **0.449 us/photon**, i.e. the table is 42x / 230x / 456x
faster than the 24 / 128 / 256-node numpy legs.  That 217 us is also the **first** lookup on a
*freshly built* table; with the table **reused** (`scripts/m5b_lookup_bench.py`) it is **155 us**, so
like-for-like the Python table lookup is 1.4x faster than the 256-node leg batched (215.9 us) and
7.3x faster per call (1 127 us) - while the *between-height* lookup of the production shape
(10 stored heights) is 2 968 us, 14x slower than that leg.  So the inversion is clearly faster than the Python
table only at node counts that fail the accuracy gate, and the compiled port of the
*inversion* is still deferred: M5b must first show the inversion is at least as accurate as the
table, whose C++ yardstick is 0.449 µs/photon plus a 29.5 s / 214 MB build
(`corsika/applications/README_CHERENKOV.md` §13.2) — which, at 256 nodes (0 fails versus 495), it
now does.  See `Plan.md` §M5 (*Reviewer decisions*, Q5, *Decision block*) and `Result.md` §M5 / §M5b.

### CORSIKA 8 telescope-plane geometry benchmark

From the repository root, run the fixed telescope benchmark on CHPC:

```bash
sbatch Test_Backward_Ray/slurm/c8_telescope_benchmark.sbatch \
  --output "${SCRATCH:-/scratch/general/vast/u1520754}/tbr/C8_telescope_random_517.npz" \
  --summary results/C8_telescope_random.csv
```

The default test configuration uses the earlier 15 m dish at 2,944 m,
with telescope pointing inherited from the 88°/270° shower. Override
`--observation-level`, `--telescope-x/y/z`, `--telescope-radius`,
`--telescope-zenith`, and `--telescope-azimuth` as in C8. The
`--recenter-track` option accepts an Earth-centered position in metres
and a direction to move the center within the same plane.

The archive stores the shared emission position, launch direction, wavelength,
plane center, basis, radius, and reference results. In the `reference` and
`prediction` arrays, columns are world impact `x,y,z`, arrival direction
`dx,dy,dz`, geometric path in metres, and group optical path in metres.
The CSV reports separate counts for aperture hits, edge cases, outside
crossings and rays launched away from the plane. It also reports how often the
C8 geometry pre-cuts would reject a reference hit.

### M4 replay on the shared telescope photons

Run the M4 table against the frozen C8 benchmark records:

```bash
scratch=${SCRATCH:-/scratch/general/vast/u1520754}
sbatch Test_Backward_Ray/slurm/m4_telescope_replay.sbatch \
  "$scratch/tbr/C8_telescope_random_517.npz" \
  "$scratch/tbr/C8_telescope_offset_518.npz" \
  --output "$scratch/tbr/m4_telescope_replay" \
  --summary results/M4_telescope_replay.csv
```

This reuses the M5b benchmark table with 500 angular nodes per piece
and builds at the exact emission height and wavelength. It reconstructs
the world-coordinate observer-sphere state from the table's central angle,
then integrates from that state to the telescope plane. If two physical
sphere intersections exist, it chooses the one with the shorter estimated
plane continuation. The geometric and group path corrections are signed
so a plane crossing upstream of the sphere shortens the total path.
The CSV reports unserved rays separately from aperture errors.

### Full telescope scan for an M4 / M5 hybrid

Run the scan and then render the maps on CHPC from the test directory:

```bash
scratch=${SCRATCH:-/scratch/general/vast/u1520754}
sbatch slurm/telescope_hybrid_scan.sbatch --output "$scratch/tbr/Telescope_hybrid_scan.npz"
# After the scan finishes:
MPLBACKEND=Agg /uufs/chpc.utah.edu/common/home/u1520754/miniconda3/bin/python \
  scripts/telescope_hybrid_maps.py "$scratch/tbr/Telescope_hybrid_scan.npz" \
  --plots plot --cells results/Telescope_hybrid_cells.csv
```

The plots share the M5b heat-map drawing code and show the measured grid
without smoothing. Error maps use the worst answered sample per cell.
The runtime map reports medians over paired, warmed scalar calls with
construction excluded. The routing map applies the four agreed error
limits and aperture classification to every reachable sampled ray in
each cell, with a separate requirement for a measured M4 speedup.

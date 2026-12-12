# Test_Backward_Ray

A standalone test bench for a **backward ray table** in a curved, refracting
atmosphere.  It never links against CORSIKA 8: the C++ is *read* and
*transcribed*, and the only contact with it is running the installed
`muon_cherenkov_3d` binary and reading text it writes.

Python 3 + numpy/scipy/numba.  Nothing is compiled.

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

## The backward table (M4, partial — see Result.md M4a)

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

## Pinned inputs (what this bench was validated against)

| item | value |
|---|---|
| atmosphere file | `/uufs/…/soldin-group1/software/corsika-78010/bernlohr/atmprof6.dat`, 50 nodes, 0–120 km |
| extinction table | `corsika/modules/data/CHERENKOV/atmosphere/abstable_MODTRAN_new.dat`, 105 λ × 51 h |
| C++ source | `/uufs/…/u1520754/corsika` at `ba97a3c1b` (**working tree dirty**: `Cherenkov.{hpp,inl}`, `PlaneRayTable.hpp`, `applications/muon_cherenkov_3d.cpp`, … modified but uncommitted) |
| binary | `corsika-install/bin/muon_cherenkov_3d`, built 2025-12-10 (matches the dirty tree) |
| observation level | 2944 m (Trinity, from the production `metadata.txt`) |
| Earth radius | `constants::EarthRadius::Mean = 6 371 000 m`, absolute `z = R_E + h` |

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

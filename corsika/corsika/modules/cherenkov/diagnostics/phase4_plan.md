# Phase 4 plan -- telescopic 1 mm at tangency: dual-mode propagation + impact-error control

Status: **plan**. Written against the working tree with Phases 1-3 shipped.

## 1. Goal and meaning of "1 mm"

Certify the **telescope impact coordinate** to 1 mm over the 85-95 deg field, including
tangency. An adaptive estimate targets 1 mm; a *bound* needs validated bounds. Deliver
the target plus a per-ray `certified / not_certified` status; never report the target as
a bound.

In scope: the plane tracer (`rayTracePlaneDopri`, Cherenkov.inl:896; `rayTraceSphericalToPlane`,
:441). Out of scope: `rayTraceSpherical` (Ground/RK4), `CurvedRayTable`, the absorption
tables (they are the REFERENCES here).

## 2. Baseline (measured)

| fact | value | source |
|---|---|---|
| frozen-set impact error, DOPRI5 @1 mm / 20 km cap | 0.118 mm max | phase1_geometry.md 3.3 |
| RK4 production caps, same set | 0.00034 mm | 3.3 |
| production photons above 1 mm (of 2075) | 2 | 3.5 |
| outlier 1 | RK4 wrong: DOPRI@1e-3 == DOPRI@1e-5, RK4 2.07 mm away | 3.5 |
| outlier 2 | impact moves 10 mm between atol 1e-3 and 1e-5 | 3.5 |
| table impact cliff near the horizon | 1.05 m @ mu .029-.030, .244 m @ .031-.033, .011 m above .033 | CurvedRayTable.hpp:1137 |
| rejections (10 m model nodes) | 39 % of attempts | 3.6 |

Reuse: `CurvedRayTable::buildColumn` (same ODE in the tangential variable, mm-validated,
= independent reference); the perigee bisection on A(h)=p and the u=sqrt(h-h_t) grading
(`absorptionTauQuadrature`); `RefractiveIndexTable`'s N, logSlope, cached cell slopes.

## 3. Architecture

State y (plane frame) + impact budget + turning data -> mode selector (hysteresis) ->
{regular: (x,z,u_x,u_z,Sigma) DOPRI5 | tangent: (Phi, s, Sigma, v), r = r_t + v^2} ->
shared dense-output plane crossing -> impact-error accounting and per-ray status.

Both modes call the same `kappaAt`/`N`; switching changes the independent variable only.

## 4. Regular mode: keep the ODE, replace the acceptance rule

Acceptance becomes impact-weighted: e_k = |J(s_{k+1}) . dy_k| <= b_k.

KEY POINT the sketch understates: b is a functional of an EVENT (the plane crossing), so

    J = [db/dy]_{s fixed} + [db/ds] * (ds*/dy),   ds*/dy = -(grad d . dy)/(grad d . f)

dropping the second term underestimates by 1/cos(theta_arr) -- the very factor that makes
the cliff. Implementation: two-pass per-ray adjoint (store per-step stages, cap 20k
steps), fallback to finite differences, plus a cheaper forward-sensitivity variant to be
measured against it.

## 5. Tangent mode

p = n r sin(psi), q(r) = n(r) r, r_t from q(r_t) = p, r = r_t + v^2,
B(v) = (q(r_t+v^2)^2 - p^2)/v^2, B(0) = 2 p q'(r_t):

    dPhi/dv = 2p/((r_t+v^2) sqrt(B)),  ds/dv = 2q/sqrt(B),  dSigma/dv = N ds/dv,  dv/dv = 1

v is carried as a state component so the RHS stays autonomous; the dense output gives
Phi, s, Sigma and v at the same t.

Stability: evaluate B cell-exactly (inside a cell n = 1 + N_i exp(b (r-r_i)), so
q' = 1 + n' r, q'' = b N (2 + r b)) and use the series 2p q' + (q'^2 + p q'') v^2 for
v^2 < 1 m. Branch: sign(v) = sign(dr/ds); cos(psi) = sign(v) sqrt(1 - sin^2(psi)).
Refuse (status) if q' <= 0 (ducting/degenerate) or the r_t bracket fails.
If the detector is reached before the turn, stop there.

## 6. Switching

REGULAR->TANGENT when p/p_crit > 1 - eps_in AND (r - r_t) < 1.5 * distance-to-plane;
TANGENT->REGULAR when v > 0 AND |mu_r| > eps_out, eps_out > eps_in (hysteresis).
Start eps_in from the existing grazingClearanceM_ calibration (164 m of clearance per
0.001 of mu); tune by validation, not assumption. Count switches; flag oscillation.

## 7. Budget, certification, counters

Allocation (mm): integration 0.50, turning-radius + coordinate conversion 0.15, crossing
solve 0.10, atmosphere evaluation 0.10, reserve 0.15. Distribute the 0.50 mm as
b_k = 0.5 mm * h_k / L_remaining; h_new = h clip[f_safety (b_k/e_k)^(1/5), f_min, f_max]
with f_safety re-tuned (0.9 already gives 39 % rejections here).
certified iff sum e_k <= 0.5 mm AND r_t converged AND no oscillation AND crossing
converged; otherwise `not_certified`, still recorded, counted and printed.
New counters: switches, r_t iterations, B series/branch use, adjoint passes,
sum e_k (mean/p99/max), certified/not_certified, aperture-edge verdict mismatches.

## 8. Validation

Extend `testCherenkovTracerBenchmark` with an 85-95 deg sweep at 3 km (turning points
below/at/above the telescope, 1-100 km paths, threshold-straddling rays, aperture edge
at R_tel +- 5 mm, layer crossings, misses). References: CurvedRayTable columns (an
independent implementation of the same invariant) and DOPRI5 at 1e-5/1e-6 m; report the
references' own disagreement so the gate is not reference-limited.
Gates: impact <= 1 mm for every CERTIFIED ray; no not_certified ray among today's hits;
direction <= 1e-7; time <= 0.05 ns; hit set identical; no aperture verdict flips.
Adopt if cost <= 2x today's DOPRI5 (>= 2x RK4 in config C) and no frozen-benchmark
regression.

## 9. Order, size, files

1. Tangent propagator behind `TracerIntegrator::TANGENT` (not default): cell-exact q/B,
r_t solve, regularised loop, reconstruction, dense output. ~450 lines
(`TangentPropagator.hpp` + Cherenkov.inl).
2. Switching + shared crossing logic. ~200 lines.
3. Impact-weighted control + status. ~350 lines (touches Dopri5.hpp, Cherenkov.hpp).
4. Validation/certification study, tuning. ~300 lines of test + 2 runs per config.

## 10. Risks, non-goals, stop condition

Cost creep (two passes) -> forward-sensitivity variant and the >=2x RK4 gate.
Degenerate/ducting turning points are DETECTED AND REFUSED, not supported.
Not a bound unless 8 passes across the whole field.
Non-goals: Ground-mode RK4 path, absorption tau, table contents.
Stop: if the tangent propagator cannot cut the certified step count by >=2x on the
near-tangent set, drop it and keep only the impact controller (which is what fixes the
10 mm ray).

## 11. Deliberate deviations from the sketch

(i) two-pass stored-step adjoint instead of retrace-to-convergence (the trajectory is
deterministic per photon, so the stored adjoint is cheaper and exact to the same order);
(ii) no explicit layer-boundary splitting -- 10 m model nodes make it a 10 m cap (3.6
measured the 39 % cost); the cell-exact B(v) replaces the need in tangent mode.

---

# Step 1 -- status: SHIPPED (diagnostic only)

`TangentPropagator.hpp` + `CherenkovProcess::rayTracePlaneTangent` +
`TracerIntegrator::TANGENT` + `testCherenkovTangentTracer.cpp`.

## What it is

State `(Phi, s, Sigma, v)` with `r = r_t + v^2`; `r_t` from a bracketed bisection on the
monotone `q(r) = n(r) r`; `B(v)` evaluated cell-exactly (series below `v^2 = 1 m`, direct
form above); the same DOPRI5 core, the same 5-point dense-output crossing scan, the same
tau rule and the same plane frame as the regular tracer.

## Numerics validated standalone

```
q(r)  exact to 0.00e+00 rel,  q'(r) to 8.0e-14          (vs the analytic exponential model)
B(0)  = 10607442.215253  vs  2 p q'(r_t) = 10607442.215253
series vs direct B:  1.3e-7 at v=0.1 m, 9.2e-10 at v=0.999 m, 0 beyond
                     (the DIRECT form carries 9.2e-4 of cancellation noise at v=0.001 m --
                      the reason the series exists)
```

## Domain, measured

A ray of invariant `p` turns at `q(r_t) = p`.  Sweeping emission height, distance and aim
shows the mode's population: **perigee between the surface and the dish, reached before
the telescope plane**.  Examples (3.1 km emission, 100 km, aim 0 / -0.1 / -0.2 / -1 deg):
perigee 2796 / 2904 / 2989 / 2812 m, turn at 62 / 50 / 38 / 61 km, all crossing the plane
at 100 km on the way back up.  Rays whose perigee is below the surface (a 45 deg downward
ray, an upward ray) are refused -- that is the contract, not a failure.

## Test result (`testCherenkovTangentTracer`)

```
reference: regular DOPRI5 at atol_pos = 1e-6 m, no step cap
6/6 turning rays served, 3/3 control rays correctly refused (0 silences)
max |impact| 0.009979 mm   (limit 1 mm)
max |dU|     1.77e-10      (limit 1e-7)
max dL       0.000790 mm
max dt       2.1e-5 ns     (limit 0.05 ns)
steps        23 accepted / 0 rejected for the 6 rays  (~4 per ray), h in [1, 21] m of v
```

`h` is in `v`, and at the perigee `ds/dv = 2q/sqrt(B) ~ 3.9 km per unit v`, so a 10 m step
in `v` spans ~39 km of path.  That is the whole point of the coordinate change: the rays
that forced the regular tracer onto small steps are now four steps each, at 10 um.

## A bug the test caught (recorded deliberately)

The first version used `groundZ_m_` as the floor.  That member is the **sphere target of
Ground mode** -- 3 km in the telescope runs -- so the check "hit the ground" fired for
every ray that dipped below the dish, i.e. the entire population the mode exists for, and
8 of 9 rays were refused.  The floor is now `earthRadiusM_ - 100 m`, matching the regular
tracers' `h_cur < -100 m`.  This is why the acceptance test runs against a *converged
regular* tracer rather than against the tangent mode's own estimates.

## Usage rule until step 2

`--cherenkov-tracer tangent` is **diagnostic**.  With no mode selector, every ray without
a turning point is refused and therefore *dropped*; the application logs a warning when it
is selected.  Production stays on `dopri5`.

## What step 2 must add

1. The selector (hysteresis, `eps_in` from the `grazingClearanceM_` calibration) with a
   **fallback to the regular tracer on refusal** -- this is what makes the mode usable.
2. `CurvedRayTable`-column cross-checks for the tangent population (the independent
   invariant-based reference), and the aperture-edge and layer-boundary rays.
3. The impact-weighted controller (step 3) and the per-ray certification status.

---

# Step 2 -- status: SHIPPED (`auto` is the application default)

## What was added

* `TracerIntegrator::AUTO`: try the regularised mode for every ray, and on ANY refusal
  fall back to DOPRI5 **for the same ray**, counted (`tangentFallbacks`).  A ray is never
  lost, which is what makes the mode usable without a mid-ray switch.
* `--cherenkov-tracer auto` (new default) | `dopri5` | `rk4` | `tangent` (diagnostic).
* `tangentRays` now means SERVED, `tangentUncertified` means refused; a ray that enters
  the tangent loop and fails there is counted once, not twice.
* A closed-form necessary condition before the bracket solve:
  `p > q(floor)` (one `q` evaluation).  Without it AUTO pays a 90-iteration bisection for
  every non-turning ray -- measured at ~9 us per refusal, i.e. ~1.8 s per event for the
  43 km muon.

**Deviation from the plan, stated:** no mid-ray switching and therefore no hysteresis.
The regularised coordinate covers the WHOLE path (v runs from negative, through the
perigee, to positive), so a ray never needs two integrations; the safeguard hysteresis
would provide is the counted fallback instead.  Velocity: every switch the plan worried
about is a per-ray decision here, and it is recorded.

## Two bugs the new test caught

1. **AUTO fell back to RK4, not DOPRI5.** The DOPRI dispatch was keyed on
   `tracerIntegrator_ == DOPRI5`, so an AUTO ray that refused tangency fell through to the
   RK4 branch below.  Caught by asserting `tangentRays + dopriRays == gated rays` and by
   the 0.118 mm AUTO-vs-DOPRI5 disagreement that RK4 produces.  Fixed by accepting AUTO in
   the DOPRI dispatch.
2. **The Phi tolerance mapping was optimistic.** `atol_Phi = atol_pos/r0` gave 1.19 mm of
   arc for a 1 mm request (the tolerance is a per-step budget and the accumulated error
   sits at it).  Halved; the observed error follows.

## Test result (`testCherenkovTangentTracer`, 3 cases, 26 assertions)

```
AUTO vs DOPRI5 on a mixed 10-ray set:  verdict flips 0, max |dP| 0.0144 mm, |dU| 2.7e-10
tangent served 4, refused 6, re-traced 6   (fallback exercised)
aperture-edge sweep (aim across r = 12 m, 61 rows): 0 verdict flips
```

The third case compares the regularised mode against an INDEPENDENT invariant quadrature
(fixed-step midpoint in u = sqrt(r-r_t), two resolutions to prove the reference converged).
It finds a **2.1 mm residual in path length and 3.3e-10 rad in swept angle**, while the two
tracers agree with each other to 14 um of impact and 1.3 um of path.  So a converged
reference and two integrators disagree at the 2 mm level and the test does not yet say
which is wrong.  Recorded, gated at 5 mm so a regression is still caught, and carried into
step 3 as its first task -- attributing exactly this kind of residual is what the
impact-error controller is for.

## Production A/B, same binary and seed (43 km muon, telescope, moving dish, config C)

```
                hits   bunch loop   gated rays   tangent served   tangent refused
AUTO            2075     16.688 s       197 652          56 759           140 893
DOPRI5          2075     18.631 s       197 652               -                 -
                10.4 % faster, identical yields

steps 10.13 M accepted / 6.85 M rejected (DOPRI5: 11.92 M / 7.50 M)
f-evals 102.1 M (DOPRI5: 116.7 M), 0 min-step failures, h[min/max] 1e-6 / 2e4 m
```

28.7 % of the gated rays are served by the regularised mode in a configuration whose
photons are emitted from 43 km down to the dish; the rest are refused by the closed-form
condition and re-traced.  The attribution closes exactly (56 759 + 140 893 = 197 652),
which it did not before the launch-and-continue branch was made to increment the served
counter -- that branch returns early and was invisible, a 5 615-ray gap.

`--cherenkov-tracer auto` is now the application default; `dopri5`, `rk4` and the
diagnostic `tangent` remain available.

# Step 3, task 8 -- qualification: STEPS 1-2 PASS, STEP 3 GATE = UNRESOLVED

## Verdict: NOT QUALIFIED. The referee gate does not pass, so downstream qualification stops.

## Step 1 -- the harness has the EXACT production table. PASS, proven.

`CHER_DUMP_TABLE` exports the SEAL line, the constructor inputs at 17 significant digits
(12000 nodes) and 32 PROBE evaluations at nodes, mid-cells and boundaries +/- 1 nm.
`testCherenkovProdTable` rebuilds the table with the same constructor and re-evaluates:

    [ProdTable] bit-exact probes: N 32/32, A 32/32, dNdz 32/32
    [ProdTable] max |dN| 0.000e+00  |dA| 0.000e+00  |dNdz| 0.000e+00

## Step 2 -- re-baseline preserves production output. PASS.

Same job and seed, only the export switch added: `bunches=2075, photons=103954.7` and the CSV
is bit-identical to the frozen baseline (2075 rows, 15 columns, max |a-b| = 0).

## Step 3 -- the referee. Crossing fix applied. GATE = FAIL.

The crossing is now located by a bracketed root whose trial positions come from
**reintegrating the partial interval** (256 fixed sub-divisions, 4-point Gauss each) instead
of interpolating between path nodes; quadrature refinement (`blocks`) and the root tolerance
(`rootTol`) are separate parameters; unresolved comparisons print **N/A**; and the
qualification invocation (`CHER_QUALIFY=1`) exits non-zero on FAIL, UNRESOLVED or a missing
export, so a green hermetic suite cannot be read as a qualification.

Result on the 20 golden rays (production table, budget 0, re-landing on):

| outcome | count | detail |
|---|---|---|
| PASS | 5 | sw_tan_a 3.4 um, horiz_short 3.5 um, turn_below 0.38 um, iface_steep 1.7 um (impact), escape_up classified |
| **FAIL(impact)** | **2** | `sw_tan_b` **36.0 mm**, `turn_grazing` **13.0 mm** -- above the 5 mm ceiling |
| UNRESOLVED | 13 | 10 where the reintegration does not confirm the node bracket, 3 horizon rays (85/89.5/89.9 deg) |
| class mismatches | 0 | hit/escape classification agrees everywhere |

**Referee self-convergence on the resolved rays: 0.2 - 27 um** (previously 0.37 - 690 mm).
That confirms crossing interpolation as the dominant cause of the earlier non-convergence,
for the rays the referee can now resolve. It is *not* yet a < 0.1 mm reference overall: 13
rays remain unresolved, so the requirement is not met and the gate is FAIL.

Two gaps I am not hiding:
* the 10 "bracket not confirmed" rays are a defect of my bracket-confirmation logic (the node
  table and the partial reintegration use different sub-divisions, so a crossing within one
  10 m cell can flip sign); the fix is to bracket on the reintegrated end values only.
* the root residual is computed (`Hit::residual`) but not yet printed per ray -- requirement 2
  is only half demonstrated (quadrature is refined independently; the root's own convergence
  is measured internally but not shown).

The two FAIL(impact) rays are the first quantitative evidence that the frozen production
tracer exceeds 5 mm in plane geometry: they must be saved as permanent regressions and
classified before any tolerance change (task-8 rule 6).



`testCherenkovRefereeGate` loads the exported table, builds the ray from the Bouguer invariant
`b = n r sin(psi)` and integrates `dPhi/dr`, `ds/dr` cell-by-cell (4-point Gauss per 10 m cell,
interfaces split explicitly, `u = sqrt(|r-r_t|)` on turning legs so the integrand stays
finite), then finds the surface crossing with its own bracketed root find. It does **not** use
the production stepper, the dense-output landing or the AUTO switch. 20 golden rays cover
ordinary incidence, both sides of the switch, near-horizontal, turning points, interfaces,
escape and the horizon extremes (85, 89.5, 89.9 deg).

    gate: PASS 1, FAIL 0 (class mismatches 0), UNRESOLVED 19 of 20
    max referee self-convergence (1 vs 8 sub-blocks): 0.37 .. 690 mm

**The referee is not yet a reference.** Its own resolution dependence is 10-10^4x above the
0.1 mm allowance, so 19 of 20 valid impacts are UNRESOLVED, not PASS. Hit/escape
classification is clean (0 mismatches, `escape_up` agrees), and its optical paths are
physically sensible (e.g. 403.4 km for the 400 km horizontal chord).

Diagnosed cause, in this file's own code: the crossing is located by **linear interpolation of
r(Phi) between adjacent 10 m path nodes**. Over a 10 m chord near grazing incidence that is not
accurate enough, and it is the only place where the two resolutions differ. The specified
mechanism for this -- "bracketed event refinement and reintegration where needed" -- is the one
piece I did not implement: the bracket exists, the reintegration of the final interval does
not.

Fix, in one step: from the bracketing node, re-integrate the last interval with the same
quadrature at a fixed fine step and bisect the plane distance *on that integrated sub-path*
instead of interpolating. That removes the only resolution-dependent quantity in the referee
and is expected to bring self-convergence to the um level. Then re-run this gate.

## Steps 4-5 -- NOT RUN (blocked by the gate)

Rows 676/677 remain **indeterminate**; Runs B/C/D were not executed. The rule for this task is
explicit: stop downstream qualification unless the gate passes. It does not pass.

## Floating-point labelling (corrected)

Not "strict IEEE". What was verified from `flags.make` for the qualification build is exactly:
`gcc 13.3.0`, `-O2 -g -DNDEBUG -std=c++17 -Wall -pedantic -Wextra`, and **no**
`-ffast-math`, `-fassociative-math`, `-funsafe-math-optimizations`, `-mfma` or `-march=`
override. That is "IEEE semantics subject to the usual `-O2` contraction/reassociation
permissions of GCC", not a strict-IEEE guarantee; `-ffp-contract=fast` is GCC's default at
`-O2` and is not overridden here.

## Frozen contract (measured)

| item | value |
|---|---|
| code | `ba97a3c1b` + uncommitted phase 1-8 edits |
| build | gcc 13.3.0, `-O2 -g -std=c++17`; FP as labelled above |
| tracer | AUTO (tangent first, per-ray DOPRI5 fallback); atol 1e-3 / 1e-9 / 1e-4 m; max step 2e4 m; min step 1e-3 m |
| corrections | crossing re-landing ON; **impact budget 0 throughout qualification** |
| atmosphere | `atmprof9` spline -> 12000 nodes @ 10 m; exported and reproduced bit-exactly |
| surface | spherical R=6371000 m, plane through the dish centre, normal = pointing |
| ceiling | 4.9 mm measured + 0.1 mm reference allowance |



# Step 3, task 7 -- rows 676/677 isolated: the root-finding hypothesis is FALSIFIED

## What was preserved

A capture run (`CHER_DUMP_RAYS=<path>` added to `doContinuous`: one line per recorded hit
carrying its emission state, the plane's centre and normal, and the recorded optical path)
recovered the inputs of both rows by matching the recorded plane coordinates to **3 um**. They
are now baked into `testCherenkovImpactController` as standalone regression cases (table
`kProdRays`), together with the plane they were recorded against (normal `(0,-1,0)`, `y = 0`):

| row | emission (x, y, z) [m] | direction | lambda | recorded L_opt |
|---|---|---|---|---|
| 676 | -246.9906186, 120259.623625, 6373782.34077 | 0.0349934, -0.9967219, 0.0729441 | 451.65 nm | 120661.8535 |
| 677 | -193.1603404, 115976.213282, 6373682.69565 | 0.1319624, -0.9892159, 0.0635439 | 410.46 nm | 117250.0396 |

Both are photons emitted at ~3.9 km altitude travelling ~120 km almost horizontally, hitting
the (moving) dish at 58-63 % of its radius.

## Independent sweeps (both rays, standalone)

| sweep | range | worst \|dP\| vs a converged reference |
|---|---|---|
| integration tolerance | atol 1e-2, 1e-3, 1e-4, 1e-5, 1e-6 | **0.000067 mm** |
| impact budget | 0, 1e-3, 5e-4, 1e-4, 1e-5 | **0.000067 mm** |
| crossing re-landing | off vs on | **0.000135 mm** |

Both rays are **DOPRI-served** (the regularised branch refuses them) and are converged to
66 nm -- three orders of magnitude below the 2.24 mm they move in production.

## Crossing telemetry (`CHER_CROSS_DEBUG`): the same crossing every time

Every configuration logs the same bracket, the same crossing parameter and the same arc
length to 1e-9 m, e.g. row 676:

    bracket=[0.5,0.75] res=[-5.3850e+02,5.2030e+02] tc=0.627148805
    hAcc=4248.51 reland=1 newton=1..2 hUse=2664.45 planeRes=0.0..1e-11 L=120645.079745921

The landed plane residual is 1e-11 m or better, and the Newton loop converges in 1-2
iterations. **No configuration selects a different root**, which falsifies the task-6
hypothesis that the re-landing's Newton converges elsewhere when the step sequence changes.

## The production comparison, in the real atmosphere

Running the production job twice with crossing logs (budget 5e-4 vs 1e-5), the crossings at
those path lengths are:

| ray | budget | bracket | tc | hAcc | L (geometric) |
|---|---|---|---|---|---|
| 676 | 5e-4 | [0.25,0.5] | 0.258133 | 5131.39 | 120645.273907 |
| 676 | 1e-5 | [0,0.25] | 0.065880 | 6057.10 | 120645.273750 |
| 677 | 5e-4 | [0,0.25] | 0.153030 | 2414.96 | 117231.948997 |
| 677 | 1e-5 | [0,0.25] | 0.151924 | 2514.82 | 117231.949043 |

The budget does change the step sequence (different brackets, hAcc 5131 vs 6057), **but the
crossing itself agrees to 0.16 mm and 0.05 mm** -- so the crossing point is stable even in the
real atmosphere.

## What the 2.24 mm actually is

The capture carries the per-photon telescope centre, so the plane can be compared directly:

* emission state: **bit-identical** between the two runs (`dx0 = dy0 = 0.000e+00`)
* telescope centre: **bit-identical** (telX, telY, telZ all equal to the last printed digit)
* crossing arc length: agrees to 0.16 mm
* CSV: `dir_*`, `x_m`, `z_m`, `time_ns`, `weight`, `wavelength_nm`, `n_minus_1`,
  `path_length_m` are **bit-identical**; only `y_m` differs, by 2.24 mm / 0.73 mm.

A pure `y` offset with an identical ray, identical plane, identical crossing and identical
direction is not a trajectory error of any kind. It is a **recording-path** difference: some
quantity used when the hit is written (not the crossing geometry, which is stable to 0.16 mm)
depends on the step sequence. That is where the remaining work is, and it is not the
root-finding -- which is now measured, not assumed.

Open, and the concrete next step: capture **which branch served each hit** (the AUTO
dispatcher's choice is not recorded per hit today) and the world-frame impact alongside the
plane coordinates, then diff those for these two rows. The current dump cannot distinguish
"the tracer moved" from "the recording moved", which is exactly the ambiguity that made this
look like a convergence failure.

# Step 3, task 6 -- the 602 uncertified rays, diagnosed

## 1. Who they are (production, budget 5e-4, AUTO, re-landing on)

New per-run diagnostics in the counter line (`impactUncDopri/impactUncTangent/impactMaxSum/
impactOver1mm/impactMinCn`, accumulated per SERVED ray):

    impact control: 11 739 956 steps kept / 9 284 519 shortened, 302 250 steps and
    602 RAYS uncertified [602 dopri / 0 tangent; worst projected sum 0.2719 mm,
    0 of them > 1 mm; min |n.u| 0.475]

* **All 602 are DOPRI-served. The tangent branch never fails in production** -- its control
  is live (task 5) but never binds here.
* They are **not grazing**: the smallest |n.u| among them is 0.475 (61.6 deg at most), so the
  `1/(n.u)` amplification is at most 2.1.
* Their accumulated projected error `sum_k |dX_k|` is at most **0.272 mm**, and **none** of the
  602 exceeds 1 mm. By the tracer's own estimate the flags are *budget* failures, not accuracy
  failures.

Mechanism: the equidistributed share `B h/L_remaining` shrinks with the step while the embedded
estimate bottoms out at its round-off floor, so a ray whose steps get short can never satisfy
the share. The floor (task 4, 8 ulp of r) bounds the pathology; the 16-retry cap bounds the
cost; the leftover is this 0.3 %.

## 2. The same question at 50x tighter budget (1e-5), as a convergence probe

| | budget 5e-4 | budget 1e-5 |
|---|---|---|
| wall | 66 s | **170 s (3.0x)** |
| derivative evals | 181.2 M | **1.15 G (11x)** |
| uncertified rays | 602 [602 dopri / 0 tangent] | **6 120 [3 813 dopri / 2 307 tangent]** |
| worst projected sum | 0.272 mm | 0.0338 mm |
| uncertified rays > 1 mm | 0 | **0** |
| min \|n.u\| among flagged | 0.475 | 0.122 |
| hits / photon sum | 2075 / 103954.7 | 2075 / 103954.4 |

At 50x tighter the tangent branch starts flagging too (2 307 rays) and the flagged population
grows 10x -- and still **no flagged ray exceeds 1 mm** by its own estimate.

## 3. Budget failure vs accuracy failure, against a converged reference

`testCherenkovImpactController`, third case: 3 long rays x 6 plane orientations 80-89.5 deg,
budget 5e-4, both branches, reference = DOPRI5 1e-8 re-landed, **self-checked at 1e-10 =
0.32 um max** (2 of 18 cases exceed 0.1 um, none exceed 0.4 um -- the reference is converged,
which was the risk near grazing).

* **0 of 18 cases flagged** at 5e-4, even at 89.5 deg incidence.
* max |dP| vs reference: **0.0208 mm** over all 18.

So the sweep that "should" break the budget does not: with the crossing re-landed, grazing rays
are accurate to 0.02 mm. The production flags (602) are a different population -- short paths
at ordinary incidence -- and they are conservative.

## 4. The hits that are ACTUALLY not converged: 2 of 2075

Comparing the recorded CSVs (5e-4 vs 1e-5, 2075 rows, 1:1):

| row | x_m | y_m (5e-4) | y_m (1e-5) | move |
|---|---|---|---|---|
| 676 | -2.9708 | -8.881000 | -8.883240 | **2.24 mm** |
| 677 | -2.0192 | -8.442010 | -8.441280 | **0.73 mm** |

Both sit at **58-63 % of the dish radius** (9.4 m and 8.7 m of 15 m), and **neither is in the
602-ray flagged set**. Everything else in the file is identical to print precision.

**This is the finding that changes the plan:** the local budget does NOT identify the hits that
are not converged. Its 602 flags are conservative noise at 0.27 mm; the two hits that really
move are unflagged. A "retry the flagged rays" recovery path would therefore fix *none* of
them -- which is why it is **not implemented**: the lever that works is tightening the budget
for *all* rays (50x => 3x runtime => 2.24 mm -> 0.73 mm, still not proven converged), or a
hit-level convergence check, not a per-flag retry.

## 5. Decision (item 4): keep the budget OPT-IN

* Not enabled by default: at 5e-4 it costs 1.20x, flags 0.3 % of rays that are all within
  0.27 mm, and does **not** cover the 2 hits that are actually marginal. Enabling it would be a
  cost without a guarantee.
* The honest statement about this configuration is: **2073 of 2075 hits are converged to
  <= 0.021 mm; 2 hits are not converged and move up to 2.24 mm under a 50x tighter budget.**
  That is not a 1 mm universal guarantee, and it is not claimed as one.
* Tangent re-landing: **not a priority**. The tangent branch never flags in production and its
  worst measured error is 0.138 mm (task 5); it does not limit accuracy here.
* Open, and the actual next lever: why rows 676/677 move. They are inside the aperture at
  moderate radius, so this is not the aperture-edge or horizon cliff; the local error estimate
  does not see whatever moves them (candidate: the step sequence changes the *crossing step*
  and the re-landing's Newton converges to a slightly different root). Diagnosing it needs
  per-ray step dumps for those two rows.

# Step 3, task 5 -- impact control in the tangent branch, and the switching

`rayTracePlaneTangent` now applies the same acceptance rule as the Cartesian branch. The state
is `(Phi, s, Sigma, v)` with `r = r_t + v^2`, so a local error `(dPhi, dv)` displaces the
position by

    dx = ( z_p dPhi + 2 v sin(Phi) dv ,  -x_p dPhi + 2 v cos(Phi) dv )

in the `(t_hat, r_hat)` frame where the plane has components `(A, Bn)`; the projection
`dX = dx - u (n.dx)/(n.u)` and the retry rule (undo via `setState`, `h (budget/e)^(1/5)`,
noise floor, 16 retries, counted when it cannot be met) are shared. One difference that
matters: the budget share uses the ARC LENGTH the step advanced (`state[1]` delta), not the
step in `v`, because `v` is not an arc length in this branch.

## Validation against the converged reference

`testCherenkovImpactController`, second case: 6 rays (perigees below / at / above the dish,
plus one ray with no turning point) x 5 plane orientations (0, 30, 60, 80, 85 deg), reference
= DOPRI5 at 1e-8 with the crossing re-landed, self-checked at 1e-10 (0.000092 mm).

| quantity | value |
|---|---|
| tangent branch max \|dP\| (budget 0.5 mm) | **0.138 mm** |
| AUTO max \|dP\| | **0.138 mm** |
| tangent branch max \|dP\| (budget 5 um) | **0.0165 mm** (8.4x better) |
| branch served / refused | 25 served by tangent, 5 refused |
| AUTO attribution | 25 tangent + 5 dopri = 30 of 30 served |
| verdict flips (hit vs miss) | 0 |
| reference self-check | 0.000092 mm |

## The switching is verified, not assumed

Every case goes through the PUBLIC `rayTraceSphericalToPlane` entry with
`TracerIntegrator::AUTO`, i.e. through the real dispatcher:

* the AUTO hit/miss verdict equals the reference's in **all 30 cases** (0 flips);
* the rays the regularised branch refuses (no turning point: `layer_5km`) are served by the
  DOPRI fallback, so AUTO serves 30/30 while tangent alone serves 25/30;
* the attribution closes exactly (`tangentRays + dopriRays == served`);
* the budget never changes WHICH branch serves (`servedOn == servedOff`, and the tight arm
  agrees too), so the controller is orthogonal to the switch -- as designed.

## The control is live in this branch, not dormant

With 0.5 mm the chain never binds here (100 steps kept, **0 shortened**) because the branch's
own error already is 0.138 mm. That is a satisfaction, not a proof that the mechanism works,
so the test also runs a 5 um arm: it shortens **30** steps, certifies nothing it cannot meet
(0 uncertified), and the error falls 0.138 -> 0.0165 mm. Both arms are asserted
(`impactRejections > 0`, `mxTight < mxOn`).

## What this does and does not cover

* Covered: both plane branches now have the impact criterion, and the AUTO path is validated
  end to end against a converged reference.
* NOT covered, and unchanged by this work: `rayTraceSpherical` (Ground mode, RK4) has no impact
  criterion at all. The crossing RE-LANDING is still DOPRI-only -- the tangent branch keeps its
  interpolant crossing, measured here at 0.0144 mm in the tangency geometry (phase-4 task 1),
  which does not threaten the 1 mm goal but is an asymmetry between the branches.
* The production default keeps the budget OFF (`--cherenkov-tracer-impact-budget`), so none of
  this changes a run unless asked; the re-landing stays ON.

# Step 3, task 4 -- production A/B, and what was adopted
Config C from the handoff (1e4 GeV muon, 43 km injection, 2944 m level, 15 m dish, moving,
90 deg zenith, curvature ON, curved table OFF, seed 600), same binary, four arms. Runner
`/tmp/run_ab_phase4.sh`, comparator `/tmp/cmp_csv.py`.

| arm | wall | steps accepted | derivative evals | uncertified | bunches / photon sum |
|---|---|---|---|---|---|
| baseline (both off) | **56 s** | 10 127 011 | 102 076 399 | 0 | 2075 / 103954.7 |
| + re-landing | **56 s** | 10 127 011 | 102 281 394 | **582 rays (0.29 %)** | 2075 / 103954.7 |
| + impact budget 5e-4 | 66 s | 11 739 957 | 181 006 197 | 46 661 rays (23.6 %) | 2075 / 103954.7 |
| + both | 64-65 s | 11 739 957 | 181 006 197 | 47 263 rays (23.9 %) | 2075 / 103954.7 |

Reproducibility: the baseline was run three times (56, 56, 57 s) and the treatment twice
(64, 65 s); the accuracy columns are bit-identical, the counters identical.

## The recorded hits do not change

CSV, 2075 rows each, 1:1 pairing, 15 columns. Comparing baseline vs both-on:

    column            max|a-b|   rows differing
    y_m               1e-05      21
    (all 14 others)   0          0

`x_m`, `z_m`, `path_length_m`, all six direction cosines, `time_ns`, `weight`,
`wavelength_nm`, `n_minus_1` are **identical to print precision**; only the transverse impact
coordinate moves, by at most **0.01 mm on 21 rows (1.0 %)**. Re-landing alone gives the same
picture. This is the predicted magnitude: in Telescope mode the ray arrives within the
Cherenkov apex angle of the plane normal, so an along-ray displacement of order 0.1 mm
projects to `ds sin(theta_arr) <= 0.02 mm`. **The 1 mm goal is not at risk either way in this
configuration** -- the switches are about the cases this configuration does not contain.

## Why the budget leaves 24 % of rays uncertified

Not the crossing correction: budget-only leaves 46 661 rays uncertified against 47 263 for
the pair, i.e. **98.7 % of the uncertified rays come from the budget**. Those are rays for
which `|dX| <= B h/L_remaining` cannot be met even at `h_min`: the equidistributed limit keeps
shrinking with `h` while the embedded estimate bottoms out at its round-off floor. The floor
I added (`8 ulp of r, amplified by 1/|n.u|`) removed the pathological form of this (19.2 M ->
9.3 M shortenings, evals 2.7x -> 1.8x) but does not remove the population itself. Making the
budget certifiable for them needs a different allocation (e.g. per-ray budget scaled by the
measured amplification, or a floor on the share) -- open.

## DECISION

* **Adopted: the crossing re-landing, ON by default** (`tracer_relanding = true`,
  `--cherenkov-tracer-no-reland-crossing` disables). It passes all three criteria: identical
  hit set, no measurable wall-clock cost (+4 995 evals in 102 M = +0.005 %), 0.29 % of rays
  flagged. It removes the interpolant term, which the micro-benchmark showed is the dominant
  one at near-normal incidence (0.110 -> 0.0064 mm).
* **NOT adopted as a default: the impact budget.** It passes hit-integrity and cost (1.15x,
  inside the 2x gate) but it cannot be adopted as a *certifying* default while 24 % of rays
  fail to meet it, and in this configuration it buys no measurable accuracy (the hits change
  by <= 0.01 mm with or without it). It stays available, with `--cherenkov-tracer-impact-
  budget 5e-4` the recommended value *for shallow geometry* (Ground mode, wide FoV), where
  the micro-benchmark measured 4.6x (0.881 -> 0.192 mm).
* Still separate work, as the handoff requires: `rayTracePlaneTangent` and
  `rayTraceSpherical`/RK4 have no impact criterion, so **none of these results certify those
  paths**.

## Two defects this task found in my own code

1. **`add_flag("--x{,-no}", ...)` throws `CLI::BadNameString` at startup** -- CLI11 does not
   accept that syntax, and it aborted *every* run of the application. Caught on the first A/B
   attempt (APP_RC=134, wall 0 s). Now two plain flags.
2. **The uncertified counter counted steps, not rays**, so a 4-retry cap made it read 620 550
   where the ray count is 47 263. Per-ray is what the certification contract needs; it is now
   counted per ray in `flush()` and the step count is reported separately.

Also fixed: the re-landing's re-steps were not added to the derivative-evaluation counter, so
the "cost" of the adopted correction was invisible (+4 995 evals).

## CORRECTION (added in task 5): the 24 % was a counting artefact

The per-ray counter originally lived in `flush()`, which runs for every *attempted* ray --
including the ~55 k rays of this configuration that are traced and then produce **no hit**
(they never reach the plane). Those are not uncertified hits, they are non-hits. Task 5 moved
the count onto the served path and instrumented the tangent branch too; the SAME production
command (`--cherenkov-tracer-impact-budget 5e-4`, AUTO, re-landing on) now reports

    steps 11 739 956 accepted | 181 214 110 evals | 9 284 519 steps shortened
    impact control: 302 250 steps and **602 RAYS** uncertified      wall 67 s, 2075 bunches

i.e. **602 rays (0.30 %)**, not 47 263 (23.9 %). Hit-integrity and cost are unchanged from the
table above (1.20x wall, 1.77x evals, hits identical, <=0.01 mm on 21 rows).

Consequence: the task-4 objection to making the budget a default -- "it cannot be a certifying
default while 24 % of rays fail to meet it" -- **no longer holds**; the true population is
0.30 %. The budget is nevertheless left opt-in here, because flipping a production default is
a separate decision and not a side effect of a validation task. It is now known to pass all
three criteria at `5e-4`: unchanged hits, worst case 0.138 mm in the tangency stress set
(DOPRI branch 0.0195 mm), 1.20x wall, 0.30 % uncertified.

# Step 3, tasks 2 and 3 -- impact-aware control, measured

Test: `tests/modules/testCherenkovImpactController.cpp` (9 rays x 6 plane orientations =
54 cases). Reference: `rayTracePlaneDopri` at `atol 1e-8` with the crossing re-landed and no
cap; its own convergence is checked against a 100x tighter setting and asserted
(0.00032 mm at the time of writing). Configurations differ ONLY in the two new switches, all
at `atol 1e-3 / cap 20 km`.

## What was implemented

`rayTracePlaneDopri` gains an impact-weighted acceptance. A position error `dx` at the
crossing moves the hit by

    dX = dx - u (n.dx)/(n.u),

so the component along the plane NORMAL is amplified by `1/(n.u)`. The per-component
tolerance controls `|dx|` and is blind to that factor -- which is exactly why the shallow
rays were the worst. Per step the tracer therefore requires

    |dX_k| <= B * h_k / L_remaining

(equidistribution, so `sum_k |dX_k| <= B`), with `L_remaining = |plane distance| / |n.u|`
recalling the exact rate `d(plane distance)/ds = n.u`. A step that fails is UNDONE
(`setState` back to the step start, which invalidates FSAL) and retried at
`h (budget/e)^(1/5) * 0.9`; if that would fall below `h_min` the step is accepted and counted
in `impactUncertified()` -- a ray that misses its budget must never look like one that met it.

The crossing correction (`crossingRelanding`) re-takes the crossing step so it ENDS on the
plane (Newton on the step length with `d(plane distance)/ds = n.u`), so the 5th-order state,
not the interpolant, is the hit.

## Results -- max hit error over the 54 cases [mm]

| plane normal tilt | shipped | +controller | +landing | **+both** |
|---|---|---|---|---|
| 0 deg (head-on) | 0.110 | 0.110 | 0.0064 | **0.0064** |
| 45 deg | 0.279 | 0.125 | 0.0164 | 0.0173 |
| 75 deg | 0.881 | 0.192 | 0.0419 | 0.0159 |
| 80 deg | 0.696 | 0.0748 | 0.408 | 0.0155 |
| 85 deg | 0.724 | 0.172 | 0.0354 | 0.0195 |
| **max over all** | **0.881** | **0.192** | **0.408** | **0.0195** |

Hit/miss changed in 0 of 54 cases in every configuration. The shipped rule does not FAIL the
1 mm goal on this set, but it clears it by only 1.13x, and it has no way to certify that.

Three things the table says that a single-switch experiment could not:

1. **The controller is the lever when the error is trajectory error.** At 75-85 deg it cuts
   the worst case 4-12x (0.881 -> 0.192).
2. **The landing is the lever when the error is interpolation error** -- i.e. at NEAR-NORMAL
   incidence, where the controller does literally nothing (0.110 -> 0.110) because no step
   needs shortening, yet landing gives 17x (0.110 -> 0.0064). That is the production
   Telescope geometry.
3. **Neither alone is safe.** Landing ALONE is worse than the controller alone at 80 deg
   (0.408 vs 0.0748): it removes the interpolation term but leaves the integration term, and
   at grazing that is the bigger one. The controller alone is sometimes worse than shipped
   (`down_40km` at 75 and 85 deg: 0.0156 -> 0.161) because it moves the step boundaries and
   the residual interpolation error, which is NOT in its error estimate, moves with them.
   Only the pair has a margin that does not depend on luck: **0.0195 mm = 51x under 1 mm.**

## Cost [us per case, best of 3]

| | shipped | +controller | +landing | +both |
|---|---|---|---|---|
| time | 13.5 | 15.1 (1.12x) | 15.1 (1.12x) | 16.7 (1.24x) |
| steps/case | 38.3 | 39.4 | 38.3 | 39.4 |

The controller shortened 249 of 2130 accepted steps (12 %); `uncertified = 0`, i.e. every
ray met its budget at or above `h_min`. The landing costs about one extra step per ray that
crosses inside a step. Both are far inside the plan's adoption gate (cost <= 2x DOPRI5).

## DECISION

**Adopt both, and this supersedes the "not adopted in production" decision of task 1.** That
decision was correct for the TANGENT mode, whose rays arrive near-normal to the telescope
plane so the interpolant error projects to 0.0144 mm. The DOPRI5 plane tracer is a different
population: its benchmark rays cross mid-step in 20 km steps, where the same interpolant
error projects to 0.11 mm at 0 deg and 0.88 mm at 75 deg. Both switches default to OFF so
every earlier number in this file stays reproducible.

Recommended production setting: `--cherenkov-tracer-impact-budget 5e-4`
`--cherenkov-tracer-reland-crossing` at the default `atol 1e-3` and a 20 km cap.

## Scope, stated rather than implied

* Implemented in `rayTracePlaneDopri` only. `rayTracePlaneTangent` (the 28.7 % of AUTO rays
  the regularised mode serves) and `rayTraceSpherical` (Ground mode, RK4) do NOT yet have the
  impact criterion. Their measured impact agreement is 0.014 mm, but that is a near-normal
  telescope number, not a grazing guarantee.
* The budget bounds an equidistributed SUM of local projected errors. The measured error is
  well inside it (0.0195 mm against a 0.5 mm budget), which is evidence, not a proof: the
  residual is dominated by terms this controller does not model, so the 51x margin is the
  honest statement.
* The 80-85 deg rows rotate the plane about the dish centre to vary the incidence at a fixed
  path. They measure conditioning; they are not an off-axis telescope.



# Step 3, task 1b -- the DOPRI5 plane tracer's 0.12 mm floor: VERIFIED

Probe `/tmp/dopri_crossing_probe.cpp`, full output `/tmp/p4_dopri_cross.log`. It reproduces
`rayDopri`'s plane mode (same `kappa`, ODE, cap rule, 5-point scan, bisection) rather than
calling it, so the re-landed variant needs no change to production code. Validation of the
reproduction: it returns the benchmark's own numbers **exactly** --

| cap | reproduction, shipped | `testCherenkovTracerBenchmark` |
|---|---|---|
| 5 km | 0.002477 mm | 0.0025 mm |
| 20 km | 0.118073 mm | 0.118 mm |
| 50 km | 0.123544 mm | 0.124 mm |

The reference is re-landed at `atol 1e-6` with no cap, so it cannot hide the defect it is
meant to detect; its own dense-vs-relanded spread is <= 2.9e-4 mm (last column of part 1),
i.e. the reference is clean.

## Part 1 -- step caps, telescope-normal plane, max over the 12-ray set

| cap | shipped (dense crossing) | re-landed | gain |
|---|---|---|---|
| 5 km | 0.002477 mm | 0.000251 mm | 9.9x |
| 20 km | **0.118073 mm** | **0.006426 mm** | 18.4x |
| 50 km | 0.123544 mm | 0.015906 mm | 7.8x |

Per ray at the 20 km cap, the two rays that dominate are the two that cross in the INTERIOR
of a long step: `down_10km` 0.118073 -> 0.000758 mm (h_cross 11.2 km, t 0.74) and
`layer_30km` 0.110154 -> 0.006426 mm (h 13.8 km, t 0.76). Rays that cross near a step
boundary show no gap at all: `tang_100km` 0.000006 -> 0.000011 mm (t 0.026) and
`horiz_700km` at the 5 km cap 0.000004 -> 0.000004 mm (t 0.88). The 0.12 mm floor is those
two rays, and it disappears when the crossing is landed instead of interpolated.

## Part 2 -- incidence angle at the 20 km cap (plane normal tilted off the ray)

`theta` is the tilt of the plane normal from the aim direction, `sin(theta_arr)` the
resulting ray-to-normal sin; 80 deg means the ray runs nearly IN the plane (grazing).

| ray | 0 deg | 15 deg | 45 deg | 80 deg |
|---|---|---|---|---|
| `horiz_200km` | 0.0718 / 0.0033 | 0.0782 / 0.0036 | 0.1247 / 0.0058 | **0.7026 / 0.4010** |
| `layer_30km` | 0.1102 / 0.0064 | 0.1294 / 0.0076 | 0.2792 / 0.0164 | 0.4209 / 0.0244 |
| `down_20km` | 0.0033 / 0.0029 | 0.0038 / 0.0034 | 0.0072 / 0.0064 | 0.0198 / 0.0174 |
| `tang_100km` | 0.000006 / 0.000011 | 0.000006 / 0.000013 | 0.000004 / 0.000017 | 0.000085 / 0.000075 |

(`shipped / re-landed`, mm.)

## Part 3 -- the crossing swept across one step (the decisive evidence)

The plane is translated along its normal, which moves `t_cross` through the step **without
changing the trajectory**: the step sequence depends only on the ray, the cap and the
tolerances, never on the plane. The integration is therefore identical in every row below, so
any variation with `t_cross` can only come from the crossing treatment.

| t_cross | 0.028 | 0.143 | 0.257 | 0.371 | 0.486 | 0.600 | 0.714 | 0.799 | 0.914 |
|---|---|---|---|---|---|---|---|---|---|
| shipped | 0.0063 | 0.0460 | 0.0718 | 0.0518 | 0.0039 | 0.0620 | 0.0866 | 0.0474 | 0.0132 |
| re-landed | 0.0034 | 0.0034 | 0.0033 | 0.0033 | 0.0033 | 0.0033 | 0.0035 | 0.0025 | 0.0029 |

`horiz_200km`, 20 km cap, mm. The shipped error swings **22x** with the crossing position and
collapses toward the step boundaries (`t -> 0, 1`); the re-landed error is flat to **1.4x**.
An integration that is identical in every row cannot produce the first line of that table; an
interpolation whose error vanishes at `t = 0` and `t = 1` produces exactly that shape. (Rows
that jump, e.g. 0.914 -> 0.028, fall in a different step, so the swing is step-to-step as well
as within-step -- each step has its own `h` and local curvature.)

This is the same signature measured directly in the tangent mode (task 1, interpolant profile
inside one step), reached from a completely different direction, which is why the attribution
is not a coincidence of one geometry.


Two findings, and the second is new:

1. **The near-normal conclusion does not transfer.** The shipped impact error grows with
   incidence -- 0.072 -> 0.703 mm for `horiz_200km` -- so at grazing incidence it reaches
   **0.70 mm, within a factor 1.4 of the 1 mm goal**, not the 0.12 mm the benchmark suggests.
2. **Re-landing stops being the lever there.** It buys 21x at 0 deg and 17x at 45 deg, but
   only 1.75x on `horiz_200km` at 80 deg, leaving **0.40 mm**. What remains is the
   integration error pushed through an ill-conditioned impact map (the same `1/cos` cliff the
   `CurvedRayTable` documents at 1.05 mm for mu 0.029-0.030), so the grazing case needs the
   impact-weighted controller, not a crossing fix.

Scope caveat: the sweep rotates the plane about the dish centre, which is the cleanest way to
vary the incidence at a fixed path; it measures conditioning, not a real off-axis telescope.
Production Telescope mode arrives within the Cherenkov apex angle (~1.3 deg) of the normal,
i.e. `sin(theta_arr) <= 0.023`, so the 45-80 deg rows are a stress case. Grazing arises for
the horizontal Ground-mode plane (photons hit it steeply) and for extreme-FoV geometries.

# Step 3, task 1 -- status: CLOSED. The 2.1 mm residual is the dense output.
(Closed before task 1b above; the two share one cause.)



The open item carried out of step 2 ("a converged reference and two integrators disagree by
2.1 mm and the test does not say which is wrong") is **attributed**. Nothing needed to be
changed in either integrator; the defect is a third component that neither of the old
assertions measured. Probe: `/tmp/tangent_residual_probe.cpp` (stages A--D below).

## It was not the leg bookkeeping

`exactAt(v0)` -- the two-leg quadrature `r_t -> r_0` plus `r_t -> r_0`, anchored at the
tracer's `(Phi, s) = (0, 0)` -- returns **0.00e+00 rad / 0.000e+00 mm**. The composition the
test uses (sum of the two legs when the perigee was visited, single leg otherwise) is exact.

## It was not the integration in v

An independent `Dopri5<4>` driving the *same* right-hand side to a **fixed** arrival radius
(no plane, no crossing solve, no dense output), against the quadrature at 4e6 points:

| atol (m) | Phi - ref | s - ref | rel. s | steps |
|---|---|---|---|---|
| 1e-3 | -2.77e-12 rad | -0.0177 mm | 1.4e-10 | 4 |
| 1e-5 | 8.15e-14 | +0.0005 mm | 4.2e-12 | 7 |
| 1e-7 | 2.85e-13 | +0.0018 mm | 1.5e-11 | 15 |
| 1e-9 | 8.79e-15 | +0.00006 mm | 4.6e-13 | 268 |

The quadrature's own self-convergence (2e5 vs 4e6) is 5e-16 rad / 3e-6 mm. So the reference
is converged *and* the v-integration is good to 0.02 mm **at the production tolerance**. The
residual does not move with tolerance, i.e. it is a *bias* rather than truncation, exactly as
the handoff's second probe predicted -- but the bias is in the interpolant, not the integration.

## It is the quartic dense output, read at an interior t

The crossing is located on the interpolant, and `geometric_path`/`Phi` are then read from
`dp.dense(tc)` -- not from the step state. Interpolant minus exact, at the same v, inside the
crossing step (`h = 15.09`, crossing at `t = 0.257`):

| t | 0.000 | 0.100 | **0.250** | 0.500 | 0.750 | 1.000 |
|---|---|---|---|---|---|---|
| dPhi [rad] | -2.8e-12 | +1.1e-10 | **+3.3e-10** | +7.2e-11 | -2.4e-10 | -2.3e-12 |
| ds [mm] | -0.018 | +0.722 | **+2.079** | +0.460 | -1.540 | -0.015 |

Both endpoints are inside 0.02 mm (matching stage A exactly) and the interior bulges to
+-2 mm, changing sign across the step: the O(h^5) signature of Hairer's quartic P-matrix
interpolant. This is the same mechanism the plan already suspected in item 3, now measured.

## Why two independent tracers appeared to agree

The residual is **one displacement along the ray**: `ds = r dPhi` holds to 1.3e-6 m. Measured
in the test: `max |ds - r dPhi| = 0.001343 mm` against `max |ds| = 2.138 mm` (a factor 1600).
An along-ray displacement
* is removed from the impact coordinate to first order -- only `ds sin(theta_arr)` survives,
  `theta_arr` being the angle between the ray and the plane normal (these rays arrive within
  3e-3 to 7.5e-3 rad of it, so 2.14 mm -> **0.006 to 0.014 mm** of impact), and
* cancels in `L`: the tracer then crosses the plane a fraction of 2 mm further along the
  same ray, which is why tangent-vs-DOPRI5 `dL` is 1.4 um and not 2.1 mm.

Case 1 of the test compares exactly those two observables, so a 2 mm defect was invisible to
it. The new gate is the along-ray identity, which a broken leg or a changed interpolant does
break.

## The remedy, measured (not adopted in production)

Re-landing the crossing step ON the plane -- take a single step of size `h*tc` from the step
start and bisect on that size until the endpoint lies on the plane, so the **5th-order state**
is the crossing instead of the interpolant's interior value:

| ray | as shipped: dPhi / ds | re-landed: dPhi / ds |
|---|---|---|
| turn_3100_d100 | 3.303e-10 rad / 2.104 mm | -2.78e-12 rad / -0.0177 mm |
| turn_3100_d100_a10 | 3.160e-10 / 2.013 | -1.07e-12 / -0.0068 |
| turn_3100_d100_a20 | 3.002e-10 / 1.912 | -1.11e-12 / -0.0071 |
| turn_3200_d100 | 3.356e-10 / 2.138 | -3.35e-12 / -0.0213 |

120x better, and exactly at the level of the step endpoints. Cost: the split step re-does one
step (`+7` RHS evaluations, more with the bisection; the cheap version is one Newton correction
on `h` using `d(plane distance)/dh = (ds/dv) cos(theta_arr)`, i.e. ~2 extra steps).

**Decision: not adopted, and the reason is measured, not assumed.** For the plane tracers the
ray arrives within the field angle of the plane normal, so the defect costs
`ds sin(theta_arr)`: 0.0144 mm here. Budget for integration is 0.50 mm (plan section 7), so it
uses 3 % of it. Adopting the split step would spend ~+14 % on the 28.7 % of rays served by the
tangent mode to remove an error that is already 70x inside the goal. Revisit if a target needs
the *path length* to better than 0.02 mm at a grazing crossing, or if the incidence angle grows
(the Ground-mode plane is horizontal and photons hit it steeply, `sin(theta_arr) ~ 1`, which is
where this defect maps 1:1 into impact).

## Consequence for the rest of step 3

* `Dopri5.hpp`'s header claim that the dense output "is what makes a LARGE step safe at a
  surface crossing" is **falsified at the 2 mm level** for an interior crossing. Corrected in
  place. The interpolant is still the right tool for *locating* the crossing (it is smooth and
  monotone there); it is not accurate enough to *be* the crossing state.
* `rayTracePlaneDopri` has the identical pattern (`dp.dense(tc)` -> `x_impact`, `geometric_path`),
  so it is exposed to the same defect, and the 0.12 mm benchmark floor at a 20 km cap is
  consistent with it in magnitude (`~2 mm x sin(theta_arr)`); that link is **not yet measured**
  and is the first thing to check when the benchmark set is extended (validation item 4).
  **UPDATE -- measured, see "Step 3, task 1b" above: the link is CONFIRMED (0.118073 ->
  0.006426 mm at a 20 km cap), and at grazing incidence the shipped error reaches 0.70 mm,
  which is the new risk item.**
* The acceptance rule of plan section 4 (`e_k = |J dy_k| <= b_k`) must therefore be evaluated on
  the **state**, not on the interpolant, or it will certify an error it cannot see.



# Step 3, task 8 (cont.): the referee repair, its validation, and the re-read numbers

Status: **NOT QUALIFIED.** The 5 mm ceiling is unchanged, the impact budget stayed 0
throughout, and no production tolerance has been altered. What changed is that the referee is
now a *qualified* instrument for non-grazing rays, which for the first time lets the
production-referee differences be attributed instead of hedged.

## Defect 1 -- the referee's re-integration used a SIGNED step width (this was the 10 bracket failures)

The path builder accumulates `dPhi`, `ds`, `dSigma` with `half = 0.5*(nextB-a)*dir`, which is
**positive whichever way the parameter runs**, i.e. the integrands it accumulates are
`dPhi/d|r|`, `ds/d|r|`, `dSig/d|r|`. The re-integration that locates the crossing instead used
`half = 0.5*h` with `h = (pTo - keep.par)/nSub`, i.e. the **signed** width. On every interval
traversed in the decreasing direction it therefore returned `dPhi < 0`, `ds < 0`, and evaluated
the plane distance at the *mirrored* point. Since every golden ray is emitted above the dish,
that is: the inbound leg of every ray with a turning point, and the whole of every ray without
one -- which is exactly the set that came back "bracket not confirmed".

Measured on the same rays, before the repair (the options that made it visible):

| ray | bracket | leg | plane distance at re-integrated far node | ... with the old SIGNED width |
|---|---|---|---|---|
| ord_hi_short | [5603,5604] | r | +3.559786 | -3.617909 |
| ord_mid | [13614,13615] | r | +1.906256 | -6.528368 |
| sw_tan_a | [294,295] | u | +1.516004e+02 | +1.516004e+02 |
| turn_above | [198,199] | u | +1.371249e+03 | -3.377294e+03 |

The sign flips exactly where the interval runs backwards, and only then. The repair:

* `partialFrom(Nd const& base, p, travelSign, dPhi, ds, dSig, rOut, signedWidth=false)` is
  **hoisted above the bracket search**; the interval endpoints and every trial value come from
  it, so "the bracket is confirmed" now means "the quadrature that solves the root also
  produced the endpoint signs".
* the measure is `|dp|`; `travelSign` (+1 forward from the base node, -1 when reconstructing an
  earlier point from a later one) carries the direction, because Phi/s/Sigma are cumulative in
  travel order.
* the bracket is confirmed **two-sidedly** (re-integration from `lo` must bracket, and from `hi`
  it must bracket), widened by **at most one node per side**, and never across a leg boundary
  (`isU` must match). A one-sided test would "confirm" a bracket it never checked, because a
  base node is exact at its own endpoint.
* the pre-repair behaviour is kept as `signedWidth = true` so the diagnosis above stays
  reproducible from the shipped binary.

Result: **13 UNRESOLVED -> 0 UNRESOLVED.** All 20 golden rays resolve.

## Defect 2 -- the path builder dropped a sliver of path at every 10 m node

The cell-advance guard was `if (dir*(nextB - a) <= 0.0) { a = nextB + dir*1e-6; continue; }`.
With `dir = -1` and `nextB` the boundary below `a`, the test is `-(nextB - a) <= 0`, i.e.
`nextB >= a` — true whenever the "next" boundary is the node we are already standing on, which
is the normal case because the previous iteration ended with `a = nextB`. The integral then
skipped a sliver of `1e-6 m` (radius leg) or `1e-9` in u (angle leg) at **every** cell, so the
step count entered the answer. With `blocks=8` (1.25 m cells) there are 8x more cells than with
`blocks=1`, so the two resolutions were compared through a resolution-dependent path-length
deficit: the referee was not converging, it was converging to a steps-dependent answer.

Fixed by advancing to the *next* boundary instead of nudging `a` (both the radius and the angle
leg).

| | before | after |
|---|---|---|
| referee self-convergence, `blocks` 1 vs 8, worst ray | 1-26 mm | **0.0000000 mm** |
| `sw_tan_b` referee self-convergence | 0.027266 mm | **0.0000028 mm** |
| path length `L(1) - L(8)` on `ord_hi_short` | -- | 8.0e-11 m |

## Referee qualification evidence (step 2)

| check | result |
|---|---|
| `blocks` 1,2,4,8,16 at `rootTol = 1e-10`, impact-coordinate change | **0.000021 mm** (21 nm) |
| `rootTol` 1e-5 ... 1e-13 at `blocks = 8`, impact-coordinate change | **0.0866 mm** worst (`horizon_85`); every non-horizon ray <= 0.011 mm |
| straight-line limit vs the ANALYTIC crossing, homogeneous table, 6 geometries | referee **0.000011 mm**, production **0.000006 mm** |
| gate self-convergence over the compared pairs | **0.000007 mm** |

The straight-line case is the one that matters: it is the only reference in the file that is
independent of BOTH the referee and the production tracer, so it is what separates "converged"
from "correct". It also validates the production landing on the same rays (6 nm).

Two fixture bugs of my own were found on the way and are recorded because they cost time: the
synthetic table pushed *absolute radius* instead of altitude-above-sea-level into `alt_km`
(making `zMin = 2R`), and it was only 12 km deep, so every 20-43 km emission sat above `zMax()`
where `N()` extrapolates with a 10 m scale height. Neither was a referee defect; both produced
kilometre-scale fake "referee errors".

## Re-read of the two anomalous rows with the repaired referee

| ray | pre-repair referee | repaired referee | referee self-conv now |
|---|---|---|---|
| `sw_tan_b` (3100 m, 200 km, tilt 0) | 36.018925 mm | **36.050105 mm** | 2.8 um |
| `turn_grazing` (3100 m, 100 km, aim -0.20 deg) | 13.047535 mm | **13.050199 mm** | 3.7 um |

Both survive the repair at essentially the same magnitude, so **neither was a referee artefact**,
and they no longer rest on an unqualified instrument. `testCherenkovRefereeFixtures` now carries
both the pre- and post-repair records for these two rays (it still asserts only reproducibility).

## Gate, repaired referee, production table (`CHER_QUALIFY=1`)

```
  gate: PASS 11, FAIL 9 (class mismatches 0), UNRESOLVED 0 of 20
  max |dP| (valid impacts) 57.823308 mm   max referee self-convergence 0.000007 mm
  GATE: FAIL
```

FAIL(impact) rows: `horiz_400km` 57.82, `horizon_85` 39.62, `sw_tan_b` 36.05, `horizon_89p5`
22.01, `horizon_89p9` 21.18, `escape_high` 16.14, `ord_mid` 15.46, `turn_grazing` 13.05,
`iface_layer` 8.40 mm. PASS rows: 11 (10 impacts + 1 escape); worst PASS 3.95 mm.

The label now applies the agreed precedence (FAIL if any confirmed comparison fails, else
UNRESOLVED, else PASS). The previous build printed `UNRESOLVED` with `fail = 2`, which reads as
"nothing has been shown to be wrong". The gate table also prints `|n.u|` per ray, the factor by
which a plane-normal error is amplified into impact.

## Attribution: the residual is production-side

Tightening ONLY the production DOPRI5 tolerance triple by 1, 10, 100, 1000, 10000 (AUTO,
re-landing on, budget 0, max step 2e4 m, everything else frozen). Units mm; 0 classification
mismatches; `escape_up` 0.0000 throughout.

| ray | \|n.u\| | x1 | 1e-1 | 1e-2 | 1e-3 | 1e-4 |
|---|---|---|---|---|---|---|
| `sw_tan_b` | 0.9999 | 36.0501 | 16.1458 | 8.5912 | 4.5926 | **3.6111** |
| `horiz_400km` | 0.9977 | 57.8233 | 19.5906 | 4.0503 | 9.9870 | **2.0295** |
| `turn_grazing` | 0.9999 | 13.0502 | 1.6245 | 0.1897 | 0.1806 | **0.1313** |
| `iface_layer` | 0.9142 | 8.4024 | 5.3538 | 5.7576 | 1.9941 | **0.4017** |
| `ord_mid` | 0.8139 | 15.4575 | 6.9652 | 1.5172 | 6.3824 | **3.3965** |
| `horizon_85` | 0.0936 | 39.6202 | 59.1985 | 29.5997 | 15.7422 | **18.2565** |
| `horizon_89p9` | 0.1783 | 21.1819 | 31.4742 | 15.7404 | 8.3784 | **9.7110** |

Every ray -- including both anomalies -- moves toward the converged referee as production's own
tolerances tighten, while the referee is unchanged, nm-converged and analytically validated.
Since the referee cannot move, the difference is production's. That is the attribution the
previous handoff explicitly withheld.

It is **not** pure truncation, and the record must say so: the decrease is not monotone
(`ord_mid` 1.52 -> 6.38 -> 3.40; `horizon_85` 39.6 -> 59.2 -> 18.3) and a floor remains at
1e-4x tolerance (worst 18.26 mm; worst non-grazing 3.61 mm). A genuine truncation error does not
wander like that, so something step-pattern-dependent -- the crossing/re-landing bracket, or the
step sequence that feeds it -- contributes at the millimetre level. **That is not yet
localised**: the pre-landing / post-landing / recorded impact comparison (step 4, second half) is
the next measurement and has not been done.

## Two scope limits that must not be lost

* **The gate is branch-forced.** `traceProduction()` calls `rayTracePlaneDopri()` directly, so
  every number above is a DOPRI5-branch measurement. It **cannot qualify AUTO**; a branch-forced
  replay may diagnose but never qualify.
* **Grazing is not separately controlled.** `horizon_85/89p5/89p9` have `|n.u| = 0.094 / 0.171 /
  0.178` and stay at 15-22 mm even at the tightest tolerance, while `sw_tan_b` has
  `|n.u| = 0.9999` and reaches 3.6 mm. Normal-direction amplification is part of the horizon
  story but not the whole of the above-ceiling population, and the impact budget that exists for
  it is frozen at 0 for qualification.

## Verdict (superseded -- see the next section)

**Not qualified at the tolerance setting in force at the time.** The diagnosis below is what
localised the cause; it is kept as the record. Against a referee converged to 21 nm,
self-consistent to 7 nm on the compared pairs and correct to 11 nm in the only case with an
independent answer, 9 of 20 golden rays were outside the 5 mm ceiling, and the deviation was
production-side. It was attributed to the configurable DOPRI5 tolerance triple and fixed there:
the triple was re-scaled, adopted, and the gate now passes on both the direct DOPRI5 route and
the AUTO route (next section). No threshold was raised and no table budget was allocated.


# Task 8, steps 2-4: production tolerance qualification -- **QUALIFIED**

Outcome: a stable tolerance triple exists and was adopted. The 5 mm ceiling, the referee and
the impact budget (0) were not touched.

## Baseline (preserved)

`atol_pos = 1e-3 m`, `atol_dir = 1e-9`, `atol_opt = 1e-4 m` -> `PASS 11, FAIL 9,
## Step 2 -- sweep of the triple, 20 rays x 9 settings, branch-forced DOPRI5

Every cell is a `HIT` with no MINSTEP/MAXSTEP and no lost ray, except `escape_up`, which escapes
at every setting and agrees with the referee's escape. `steps` is the sum of accepted steps over
the 20 rays.

| scale | 1 (baseline) | 1e-1 | 1e-2 | 1e-3 | 1e-4 | 1e-5 | 1e-6 | 1e-7 | 1e-8 |
|---|---|---|---|---|---|---|---|---|---|
| worst [mm] | 57.8233 | 59.1985 | 29.5997 | 15.7422 | 18.2565 | 4.2180 | **1.3291** | 0.7952 | 0.9507 |
| agree | 20/20 | 20/20 | 20/20 | 20/20 | 20/20 | 20/20 | 20/20 | 20/20 | 20/20 |
| hits < 5 mm | 10/19 | 11/19 | 14/19 | 14/19 | 16/19 | 19/19 | 19/19 | 19/19 | 19/19 |
| steps/base | 1.0 | -- | -- | -- | -- | 1.0 | 1.7 | 3.7 | 8.1 |

(Steps at 1e-5 and above are effectively the baseline: 3646, 4751, 6376, 9224, 13510, 29606 for
1e-5, 3e-6, 1e-6, 3e-7, 1e-7, 1e-8.)

The baseline's worst rays were `horiz_400km` 57.82, `horizon_85` 39.62, `sw_tan_b` 36.05; at
1e-6 they are `sw_tan_b` 1.329, `horizon_85` 0.987, `horizon_89p5` 0.538, `horiz_400km` 0.530.

## Step 3 -- robustness around the first passing scale (1e-5)

`3e-6, 1e-6, 3e-7, 1e-7, 1e-8` (a superset of "around it, plus 10x and 100x tighter"): worst
2.2212, 1.3291, 1.2702, 0.7952, 0.9507 mm. All under the ceiling, 20/20 agreeing, none
unresolved. The non-monotonicity seen at looser settings persists but is small
(`horiz_400km` 1.2702 at 3e-7 vs 0.5296 at 1e-6) and never approaches 5 mm.

**Where the floor is.** 1e-8 is worse than 1e-7 at 2.2x the cost, the signature of a
tolerance-independent floor, and the cause is visible in the source: `rayTracePlaneDopri` hard
codes `rtol[ND] = {0.0, 0.0, 1.0e-9, 1.0e-9, 0.0}`, so the direction components carry a
relative tolerance of 1e-9 that the configurable triple does not scale. 1e-9 rad over 400 km is
0.4 mm -- the size of the observed floor. Tightening the triple past ~1e-7 therefore buys
nothing; extracting that last factor means making this `rtol` configurable, which is a separate
change and was **not** made.



## Step 4 -- the adopted triple

Selected **scale 1e-6**: `atol_pos = 1e-9 m`, `atol_dir = 1e-15`, `atol_opt = 1e-10 m`.

Why 1e-6 rather than 1e-5 (the first passing scale) or 1e-7 (the lowest worst case):
* 1e-5 passes at 4.218 mm, only 14% margin under the 4.9 mm check, and it is *worse* than
  1e-6, so selecting the first passing setting buys nothing and spends the margin.
* 1e-6 keeps a 3.7x margin (1.329 mm) at 1.7x the steps.
* 1e-7 has more margin (0.795 mm) but its `atol_dir` (1e-16) is below DBL_EPSILON, it costs
  3.7x, and nothing improves past it. 1e-6 keeps every component above machine epsilon
  (`atol_dir` 1e-15 = 4.5x eps).

Applied in three places, all feeding the same setter:
* `Cherenkov.hpp` member defaults `dopriAtolPos_m_` / `dopriAtolDir_` / `dopriAtolOpt_m_`
  (and the `setDopriTolerances` fallbacks);
* `applications/muon_cherenkov_3d.cpp` CLI defaults for `--cherenkov-tracer-atol-pos`,
  `-atol-dir`, `-atol-optical` (still overridable per run);
* the referee harness `makeProduction()` defaults, so the gate measures the *production*
  default and not a private setting.

## Gate at the adopted triple

```
  gate: PASS 20, FAIL 0 (class mismatches 0), UNRESOLVED 0 of 20
  max |dP| (valid impacts) 1.329134 mm   max referee self-convergence 0.000007 mm
  GATE: PASS            (CHER_QUALIFY=1, exit code 0)
```

Per-ray: `sw_tan_b` 1.329, `horizon_85` 0.987, `horizon_89p5` 0.538, `horizon_89p9` 0.517,
`horiz_400km` 0.530, `sw_tan_a` 0.228, `ord_hi_short` 0.161, `turn_below` 0.128 mm, ...
`iface_layer` 0.0012 mm; `escape_up` escapes, as the referee does.

## Step 5 -- the AUTO route, not only the branch-forced one

`rayTraceSphericalToPlane()` (AUTO: tangent attempt, per-ray DOPRI5 fallback) at the same
triple, same 20 rays (ordinary, tangent-switched, grazing, turning, interface, escape, horizon
85/89.5/89.9 deg, 200 km and 400 km):

```
  AUTO: agree 20/20, class mismatches 0, worst 1.3291 mm  (served tangent 5, dopri5 15)
  AUTO-ROUTE-QUALIFICATION: PASS
```

The switch is genuinely exercised: 5 rays are served by the tangent branch and agree with the
referee to the printed precision (0.0000 mm); the other 15 fall back to DOPRI5 and carry the
values above.

## Regression status at the adopted triple

| test | result |
|---|---|
| `testCherenkovRefereeGate` | **PASS**, 18 assertions / 4 cases, `GATE: PASS`, exit 0 |
| straight-line limit vs analytic (inside the gate) | referee 0.000011 mm, production 0.000006 mm |
| `testCherenkovProdTable` | 11 assertions pass |
| `testCherenkovRefereeFixtures` | 16 assertions pass |
| `testCherenkovImpactController` | 38 assertions / 4 cases pass |
| `testCherenkovTangentTracer` | 28 assertions pass |
| `testCherenkovTracerBenchmark` | 5 pass; 0.123695 mm unchanged (it sets its own tolerances) |
| `testCherenkovTracerAcceptance` | 11 assertions pass |
| `testCherenkovPlaneTracerAcceptance` | 19/20; **pre-existing** failure `maxTauRel 0.05598 > 0.05`, reproduced identically with the old defaults in an A/B rebuild, so unrelated to this change |

`muon_cherenkov_3d` was rebuilt against the new header.

## Scope of the claim

This qualifies the 20 reference rays through both the DOPRI5 branch and the AUTO switch,
against a referee that is converged to 21 nm, self-consistent to 7 nm, and correct to 11 nm in
the only case with an independent answer. It is **not** an unconditional guarantee for every
possible ray: the set is 20 rays covering the named regimes, and the unscaled
`rtol_dir = 1e-9` bounds what further tightening of the configurable triple can achieve.

## What the accuracy cost per event (measured, g2400 matrix at 1e5 GeV)

Six-config matrix re-run with the current binary (`--cherenkov-grazing-clearance 2400`,
zenith 92, r = 15 m, seed 1000, injection 1500 m, obs level 3000 m), into
`.../zen92_r15_E1e5/g2400_newtracer/`. The 2026-11-16 tree (`.../g2400`) is untouched.

Physics is essentially unchanged: the two straight-line configurations are **bit-identical**
(they trace no rays), and the four curved ones move by <= 0.10 % in photons. Curve-route
absorbed fraction 10.814 % -> 10.859 %.

Runtime, measured **sequentially on one node** (the six-way parallel runs are contaminated by
contention -- old `curve_abs` read 98.4 s in parallel and 83.4 s alone, so 18 % of the earlier
matrix delta was load, not tracing):

| setting | atol pos / dir / opt | wall | accepted steps | rejected | evals | min-step fails | uncertified rays |
|---|---|---|---|---|---|---|---|
| old (baseline) | 1e-3 / 1e-9 / 1e-4 | **83.4 s** | 1.06 M | 0.45 M | 9.7 M | 0 | 760 |
| 3e-6 scale | 3e-9 / 3e-15 / 3e-10 | 100.3 s | 8.48 M | 15.0 M | 141.6 M | 258 | 3647 |
| adopted (1e-6) | 1e-9 / 1e-15 / 1e-10 | **104.4 s** | 11.03 M | 18.96 M | 180.5 M | 983 | 2357 |

`curve_abs_notable` (same two endpoints): **85.3 s -> 123.2 s**, 1.82 M -> 18.09 M accepted,
16.9 M -> 316.9 M evals.

So: **+25 % per event** on the table route and **+44 %** on the no-table route, against a
tracer that becomes 18x more expensive. The gap is because shower generation, not ray
tracing, dominates the event.

The cost is ~flat across the whole accurate range, and that is the fifth-order scaling at
work: h ~ atol^(1/5), so 1e6 in tolerance buys only ~10x in steps (observed 1.06 M -> 11.03 M),
and 3x in tolerance buys 1.25x in steps (observed 11.03/8.48 = 1.30). Consequence: **there is
no cheap setting that passes the 5 mm ceiling** -- anything accurate enough lands near 100 s.
The only cheap point is the old one, which is 57.8 mm out.

Two things to watch, both new at the tight triple: `min-step failures` goes 0 -> 983 (the
controller reaching the 1e-3 m guard), and uncertified rays rise 760 -> 2357 (curve) and
1665 -> 2837 (notable). Non-monotone in the middle setting (3647), so it is a step-pattern
artefact rather than a clean tolerance function -- but it says the integrator is working near
its floor, and is the argument against going past 1e-6.

Repro: `cher_wave5/rerun_matrix_g2400_newtracer.sh` (six configs, new default) and
`cher_wave5/rt_ab.sh` (sequential old-vs-new timing A/B).

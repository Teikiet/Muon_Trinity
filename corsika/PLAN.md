# DONE - 0.73 tilt-coordinate error in `CurvedRayTable::trace()`

**Status: root-caused, fixed, tested** (2026-12-08).

## What the defect actually was

Not the tilt reconstruction, not a Hermite derivative-scaling mismatch, not the
`mu < muBreak` branch -- the three hypotheses this plan started with, all refuted by
measurement (see Evidence). It was the table's **`f_phase` (dispersion) form**:

* the build traces five dispersion columns (`f = 1, 1+-eps, 1+-2eps`) and stores them as
  deltas from the `f = 1` base: `delta_k = (V_k - V_0) - (Ref_k - Ref_0)`;
* the vacuum reference `vacuumD(h, mu)` / `vacuumL(h, mu)` is **f-independent**, so
  `Ref_k = Ref_0` for every `k`;
* the **outward** block filled only `Dref[0]`/`Lref[0]`, leaving `Dref[1..4] = Lref[1..4] = 0`,
  so every stored delta came out shifted by the full reference;
* the lookup adds `sum_k w_k * delta_k` with the four off-centre Lagrange weights, which sum
  to `1 - L_0(t)` -- **not zero** -- so the shift survived as
  `d(f) += (1 - L_0(t)) * vacuumD(h, mu)` and `L(f) += (1 - L_0(t)) * vacuumL(h, mu)`,
  with `t = (f - 1)/f_eps`: zero at `f = 1`, growing with `|f - 1|`.

Because `vacuumD` is the ARC (proportional to the photon's off-axis distance) it appeared as
an anisotropic magnification of the telescope image -- `x` exact, tilt coordinate scaled by
0.73 -- and it is invisible to any set tracing with `f_phase = 1`, which was every acceptance
set. Only a production run with `--cherenkov-wavelength-range` (`f_phase` 0.975..1.035) could
see it.

## The fix

* `corsika/modules/cherenkov/CurvedRayTable.hpp`, `build()`: in the outward branch set
  `Lref[q] = Lvq; Dref[q] = Dvq;` for all five `q` (was index 0 only).
* Same file: on-disk cache format bumped **v4 -> v5** (`CRVRTB5`, `ver = 5`), so a table
  written before the fix is rejected (`wrong magic (older cache format?)`) and rebuilt, never
  silently reused.
* `tests/modules/testCherenkovPlaneTracerAcceptance.cpp`: the leftover debug case
  `"dbg near-vertical table vs legacy vs truth"` is replaced by the regression case
  `"curved-ray table dispersion: impact vs plane tracer at f_phase != 1"`.
* `Cherenkov.hpp` / `Cherenkov.inl`: the step-A A/B row now also carries `z_table, z_legacy,
  plane_res_table, plane_res_legacy, plane_res_sphere, hop_table, hop_legacy, x/y/z_emit,
  dx/dy/dz_emit, x/y/z_sphere, dx/dy/dz_sphere, theta_obs, table_geo_path, table_opt_path`.
  That is what identified the side that was wrong; it is kept as a permanent diagnostic.
* Docs: `diagnostics/b_table/README.md` 26.2 (pre-fix numbers marked, new 26.2a root cause,
  post-fix numbers, fix location, test) and `applications/README_CHERENKOV.md` 13.2
  (dispersion paragraph + the v5 cache note).

## Evidence (measured, in this order)

1. **Reproduced**: the Dec-7 production command
   (`/scratch/general/vast/u1520754/corsika8_array_results_E1e7_zen30_curve/task_1/command.txt`)
   re-run with `--cherenkov-trace-ab 4000`: 2974 table-served photons, `dy/y` p50 **-0.2527**,
   `dx` ~ 0, `|dimpact|` p50 7.3 m / p90 52 m / max 131 m, `dL_rel` p50 4.5e-3.
2. **Not the integrator**: `--cherenkov-tracer rk4` (fixed-step reference) gives *identical*
   statistics.
3. **Not the lookup in general**: a fresh table with the production parameters and the real
   atmprof6 profile matches an independent RK4 to <=1.3 mm and <=5.6e-8 rad over
   mu 0.855-0.878, h <= 116 km -- *at `f_phase = 1`*.
4. **The disagreement is the sphere->plane hop**: `dL/y = +0.52` and `dy/y = -0.25` in every
   `|y|` bin while `L^2/2R` varies 0.13->163 m over the same rows, so it tracks the off-axis
   distance, not the path length.
5. **Which side is off the plane**: with `z` in the A/B row, *both* routes are exactly on the
   plane (residual 0), so the difference is inside the plane, not a plane mismatch. An
   independent python RK4 of the curved ray matches the **plane tracer** to 1 mm and its path
   to 0.00 m and disagrees with the table by up to 38.8 m: the table side was wrong.
6. **The trigger is `f_phase`**: a probe replaying the production photons through a freshly
   built table gives `table - RK4 = 0.000 m` at `f_phase = 1` and **39.0 m** at the photon's
   own `f_phase = 1.00090`; the closed form `vacuumD*(1 - L_0(0.045)) = 15446*0.002525 =
   39.0 m` (78.0 m in the path) predicts both to three digits.
7. **The cached table is not a confounder**: a fresh cache directory gives identical numbers.

## Verification

| check | pre-fix | post-fix |
|---|---|---|
| production A/B `dy/y` p50 | -0.2525 | **+0.0000** |
| production A/B `|dimpact|` p50/p90/max | 7.30 / 52.3 / 131.4 m | **0.0000 / 0.0001 / 0.0004 m** |
| production A/B `dL/L` p50/max | 4.5e-3 / 1.16 | **0.0 / 9.7e-10** |
| new regression case | 28 rows served, max impact 747.7 m, dx = 0.0000 m, 3 CHECKs FAIL | **133 rows served, max impact 0.0 m, max |dL|/L 2.2e-10, all pass** |
| `testCherenkovPlaneTracerAcceptance` | passes except the documented `maxTauRel 5.598e-2 > 5e-2` | unchanged |
| `testCherenkovTable3km` (3 CHECKs at 698/699/702) | FAIL | **identical FAIL (pre-existing: the test does not use CurvedRayTable)** |
| `--disable-cherenkov-curved-table` photon output | - | **bit-for-bit identical (cmp + sha256)** |

Full validation set (post-fix, `~/corsika-build/tests/modules/`):

| test | result |
|---|---|
| testCherenkovPlaneTracerAcceptance | 3 cases: 2 pass, 1 fails only the documented `maxTauRel 5.598e-2 > 5e-2` (unchanged) |
| + the new dispersion case | **passes** (pre-fix: 3 CHECKs fail, max impact 747.7 m) |
| testCherenkovTangentTracer | all pass (28 assertions) |
| testCherenkovChordRoute | all pass (17 assertions) |
| testCherenkovAbsorptionChord | all pass (21 assertions) |
| testCherenkovCurvedTracerGrid | all pass (5 assertions) |
| testCherenkovProdTable | all pass (11 assertions) once given the `CHER_DUMP_TABLE`/`CHER_TABLE_FILE` export; self-skips without it |
| testCherenkovTable3km | 3 CHECKs (698/699/702) FAIL - **identical pre-fix**, and the test does not reference `CurvedRayTable` at all |
| `--disable-cherenkov-curved-table` photon output (old vs new binary, same seed) | `cmp` + sha256 **identical** |

The `kPlaneBackTolerance_m = 1 m` policy, the fallback and the counters are untouched, as
required. `--disable-cherenkov-curved-table` never touches the table code.

## Not done / open

* The pre-existing `maxTauRel 5.598e-2 > 5e-2` failure in `testCherenkovPlaneTracerAcceptance`
  is unrelated and deliberately untouched.
* `testCherenkovCurvedRayTable` lives in the heavy `testModules` target (QGSJet/Sibyll/Epos/
  Pythia), which was not rebuilt in this pass; every other table test is a separate target and
  was re-run.
* `testCherenkovTable3km`'s three failures are its own prototype-table acceptance criteria and
  pre-date this work (verified by rebuilding and re-running the pre-fix header).

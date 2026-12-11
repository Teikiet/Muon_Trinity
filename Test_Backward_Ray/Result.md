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

### Next (M2)

`exact_tracer.py`: RK4 on `d/ds(n û) = ∇n` with the `u = √(r−r_t)` substitution
at the perigee, `L/L_opt/τ` carried inside the RK4 stages, an independent
adaptive-quadrature evaluation of the closed form as cross-check, the `p`
conservation and reciprocity gates, and the 20-ray comparison against the C++
exact tracer (targets 1 cm / 0.01 ns).

# Test_Backward_Ray

A standalone test bench for a **backward ray table** in a curved, refracting
atmosphere.  It never links against CORSIKA 8: the C++ is *read* and
*transcribed*, and the only contact with it is running the installed
`muon_cherenkov_3d` binary and reading text it writes.

Python 3 + numpy/scipy/numba.  Nothing is compiled.

```
tbr/atmosphere.py   atmprof -> n(h) chain, refractive-index table, extinction
tbr/geometry.py     Earth frame, telescope basis, azimuth bookkeeping
tbr/paths.py        the pinned input files (env-overridable)
tests/              pytest; the C++ gate is tests/test_atmosphere_vs_cpp.py
scripts/            dump_cpp_table.sh, plot_atmosphere.py
results/            committed summaries and plots
```

## Running it

```bash
python3 -m pip install --user -r env/requirements.txt
python3 -m pytest tests -q                      # ~1 s, all green
scripts/dump_cpp_table.sh                       # ~16 s, writes /tmp/tbr/ri_dump.txt
python3 -m pytest tests/test_atmosphere_vs_cpp.py -q   # the M1 gate
python3 scripts/plot_atmosphere.py               # results/M1_atmosphere.png
```

Environment overrides: `TBR_ATM`, `TBR_ABS`, `TBR_DUMP`, `TBR_BIN`.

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

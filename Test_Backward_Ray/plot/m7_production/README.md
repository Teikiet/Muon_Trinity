# Production comparison plots

C8 and M4 receive only emission position, unit direction, wavelength and
the exact detector geometry. M4 solves the arrival angle and selects the
branch from the invariant; M5 is the 256-node plane transport. The timed
production route is the compiled straight sphere-to-plane projection with
M5 fallback; the certified DOP853 continuation is the accuracy diagnostic.
M4 uses 500 and 800 angular nodes at the production stored heights with the
between-height correction. C8 uses the smooth primary exported at 1 m.
The historical `plot/m7_c8_m4` maps are the M4 lookup with known arrival angle.

| Plot | What it shows |
|---|---|
| [production_optical_error.png](production_optical_error.png) | Maximum optical-path error per cell (straight route) |
| [production_optical_certified.png](production_optical_certified.png) | Same with the certified DOP853 continuation |
| [production_coverage.png](production_coverage.png) | Answered fraction without fallback |
| [production_over_3cm.png](production_over_3cm.png) | Fraction of answers above 3 cm |
| [production_wrong_crossings.png](production_wrong_crossings.png) | Fraction of answers landing >1 m from the reference |
| [production_runtime.png](production_runtime.png) | Median complete route time including fallback |
| [production_fallback.png](production_fallback.png) | Share routed to M5 |
| [production_best_method.png](production_best_method.png) | Best method per cell (clears gate and fastest) |
| [production_by_zenith.png](production_by_zenith.png) | Per-zenith error, runtime and fallback share |

## Three-panel heatmap comparisons (canonical emission-plane axes)

Same layout, axes and decoration as `plot/m7_c8_m4/canonical_impact_m.png`,
reusing `m5b_plot_map._namespace()` and `m7_c8_m4_maps.compare/image`:
x = horizontal distance `x = (R_E + h) sin(phi)` (km, log, 1–2000) and
y = Cartesian vertical height `z - R_E = (R_E + h) cos(phi) - R_E` (km, log,
1–130), with the ground/top arcs, the detector marker at 2.944 km and the
zenith dash lines (30, 60, 80, 85, 88, 89, 90, 91, 92, 95, 100°). Panels are
method A | method B | A/B ratio; cells show the mean absolute error over each
method's own answers (canonical reduction), and the ratio uses photons answered
by both, with ratio < 1 favoring the first-named method. Gray cells have no
answer. Photons outside x 1–2000 km or z 1–130 km are not binned, following the
canonical convention. The production photons are the 43,198 detector-plane rays
with the detector at (0, 0, R_E + 2944 m); M4 is the launch-only 800-node
production route, C8 the 1 m-export straight production route, M5 the 256-node
route. Direction error is in µrad (as in the canonical direction map); arrival
time error is the group optical-path error divided by c (ns), not runtime.

| Comparison | Impact position error (m) | Arrival direction error (µrad) | Optical-path error (m) | Arrival time error (ns) |
|---|---|---|---|---|
| M5 vs M4 | [Impact](M5_vs_M4_impact_m.png) | [Direction](M5_vs_M4_direction_urad.png) | [Optical](M5_vs_M4_optical_m.png) | [Time](M5_vs_M4_time_ns.png) |
| M4 vs C8 | [Impact](M4_vs_C8_impact_m.png) | [Direction](M4_vs_C8_direction_urad.png) | [Optical](M4_vs_C8_optical_m.png) | [Time](M4_vs_C8_time_ns.png) |

In the M5/M4 paired cells the median ratios are 0.037 (impact), 0.00069
(direction), 0.097 (optical) and 0.097 (time): M5 is better in 513/553/390/390
of 590 cells and M4 in 77/37/200/200. In the M4/C8 paired cells the median
ratios are 0.19 (impact), 1.0 (direction), 0.021 (optical) and 0.021 (time):
M4 is better in 423/424/531/531 of 583 cells and C8 in 160/159/52/52. The
optical and time panels differ only by the constant c; the 3 cm gate is marked
on the optical panel.

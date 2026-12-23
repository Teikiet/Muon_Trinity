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

## Three-panel heatmap comparisons

Same three-panel layout as `plot/m7_c8_m4/canonical_impact_m.png` (method A |
method B | paired ratio) on the production detector-plane photons (telescope
pointing zenith vs emission altitude). M4 is the production launch-only M4 at
800 nodes; C8 is the 1 m-export straight production route; M5 is the 256-node
route. Cells show the maximum absolute error over each method's own answers;
the ratio uses photons answered by both and ratio < 1 favors the first-named
method. Gray cells have no answer (M4 refusals are routed to M5). Arrival time
error is the group optical-path error divided by c (ns), not runtime; the
runtime maps are above. `_zoom` versions restrict the x-axis to 85–101°.

| Comparison | Impact position error (m) | Arrival direction error (deg) | Optical-path error (m) | Arrival time error (ns) |
|---|---|---|---|---|
| M5 vs M4 | [full](production_M5_vs_M4_impact_m.png), [zoom](production_M5_vs_M4_impact_m_zoom.png) | [full](production_M5_vs_M4_direction_deg.png), [zoom](production_M5_vs_M4_direction_deg_zoom.png) | [full](production_M5_vs_M4_optical_m.png), [zoom](production_M5_vs_M4_optical_m_zoom.png) | [full](production_M5_vs_M4_time_ns.png), [zoom](production_M5_vs_M4_time_ns_zoom.png) |
| M4 vs C8 | [full](production_M4_vs_C8_impact_m.png), [zoom](production_M4_vs_C8_impact_m_zoom.png) | [full](production_M4_vs_C8_direction_deg.png), [zoom](production_M4_vs_C8_direction_deg_zoom.png) | [full](production_M4_vs_C8_optical_m.png), [zoom](production_M4_vs_C8_optical_m_zoom.png) | [full](production_M4_vs_C8_time_ns.png), [zoom](production_M4_vs_C8_time_ns_zoom.png) |

In the M5/M4 ratio panel, 1,991 cells favor M5 and 1,779 favor M4 (median ratio
0.78); in the M4/C8 ratio panel, 3,581 cells favor M4 and 149 favor C8 (median
ratio 0.008). The optical-path and arrival-time error panels differ only by the
constant c; both mark the 3 cm gate (0.03 m / 0.1001 ns).

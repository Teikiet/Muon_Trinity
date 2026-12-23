# C8 vs M4 lookup with known arrival angle

**These maps are the historical "M4 lookup with known arrival angle" result.**
M4 was given the recorded sight angle or selected branch in the timed lookup;
it is not a full C8 versus M4 production comparison. The launch-only comparison
(C8, M4 solving the arrival angle at 500 and 800 nodes, and M5, all scored
against the converged reference) is in
[`plot/m7_production`](../m7_production/README.md) and
[`Result.md`](../../Result.md).

The emission-plane maps use the same canonical record and cells as
`m5b_plot_map.py`. The detector-plane maps use the original zenith, emission
height, wavelength, and aperture offset grid from `telescope_hybrid_maps.py`.
For each row the two methods are scored against the same reference. Cells
show the mean absolute error in the emission-plane maps and the maximum
absolute error in the detector-plane maps. The ratio panels aggregate the
same paired photons within each cell. A ratio below one favors C8.

| Measurement | Canonical emission plane | Detector-plane grid |
|---|---|---|
| Plane impact | [Impact](canonical_impact_m.png) | [Impact](hybrid_impact_m.png) |
| Arrival direction | [Direction](canonical_direction_urad.png) | [Direction](hybrid_direction_deg.png) |
| Geometric path | [Path](canonical_path_m.png) | [Path](hybrid_path_m.png) |
| Optical path | [Optical path](canonical_optical_m.png) | [Optical path](hybrid_optical_m.png) |
| Propagation time | [Time](canonical_time_ns.png) | [Time](hybrid_time_ns.png) |
| Warm C++ lookup and straight plane projection | [Runtime](canonical_runtime.png) | [Runtime](hybrid_runtime.png) |
| Fraction of queries answered | [Coverage](canonical_coverage.png) | [Coverage](hybrid_coverage.png) |
| Cells that clear the strict optical-path gate | [Routing](canonical_routing.png) | [Routing](hybrid_routing.png) |
| Absorption probability and optical depth | Extinction disabled in the canonical record | [Absorption](hybrid_absorption_pp.png), [optical depth](hybrid_tau_relative.png) |

In the coverage panels, gray cells have no tested rows. In the error and
timing panels, gray also marks missing answers or measurements. C8 does
not supply optical depth. The absorption plots preserve the historical M4
values and show the C8 field as unavailable.

The timed work is the scalar C++ lookup plus the same straight plane
projection for both methods. Timing excludes table construction. The
detector-plane runtime maps cover the paired, stored-height M4 queries.
The detector-plane accuracy maps use the original DOP853 continuation.

See [results and run details](../../Result.md) and the
[cell](../../results/M7_C8_M4_canonical_cells.csv)
[tables](../../results/M7_C8_M4_hybrid_cells.csv).

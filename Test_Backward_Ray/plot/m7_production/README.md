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

# Standalone fork C8 sphere lookup

The headers in `include/` are byte-for-byte copies from the local
`../corsika` fork, revision `ec8129264504d9607eb7fbf1fa0ea14189d587f4`.
They are distributed under the included BSD-3-Clause license. SHA-256:

- CurvedRayTable.hpp: `63ba9fe38c756e9a37837f2287fc007c5de1e73ed5e42bce9576465462b3b2f9`
- RefractiveIndexTable.hpp: `44b90f330dde08670b0468bcbd2caf5b245ad2ee15754af8e32b863ca9990865`

Build and run on a compute node from the bench root:

```sh
g++ -O3 -std=c++17 -I c8_standalone/include c8_standalone/synthetic.cpp -o /tmp/tbr_m7_synthetic
/tmp/tbr_m7_synthetic > /tmp/tbr_m7_synthetic.csv
g++ -O3 -std=c++17 -I c8_standalone/include c8_standalone/driver.cpp -o /tmp/tbr_m7_driver
python scripts/m7a_export_profile.py primary /tmp/tbr_primary.txt
/tmp/tbr_m7_driver /tmp/tbr_primary.txt 3000 < /tmp/queries.txt
```

The synthetic driver reproduces the fork's seeded strict reference section:
800 mu nodes; 10 m / 100 m height steps; 30 km break; 400 rays;
2 m RK4 steps. CSV lists each C8 status and, for reference hits, impact
and time errors. Its summary and acceptance checks are on stderr.

The general driver takes a uniform grid of altitude in km and ln(n-1), one
pair per line, and observation altitude above sea level in metres. Each input
line is `x y z dx dy dz f_phase f_group`, in Earth-centred metres and unit
vectors. It emits one CSV row per input with the C8 status, hit flag, impact,
direction, time, arrival zenith, geometric path, group optical path, and
integral of refractivity. Refused results are not valid transport answers.
The table is bound to the single observation sphere supplied at construction;
plane continuation and M5 fallback are not implemented here.

The exporter builds C8's 10 m log-linear grid from either bench model. The
production export is the bench's production fine grid. For primary it samples
the smooth cubic spline at those nodes; C8 interpolates log-linearly between
nodes, so it is an approximation to the smooth reference, with a different
derivative and above-grid policy. This distinction must be included in any
accuracy comparison. Both profiles use the configured `TBR_ATM` file.
`scripts/m7a_profile_smoke.py` exercises the same 100 recorded launch vectors
with both models at a fixed 3 km sphere; this is a connectivity check, because
the records have varying observation altitudes. It is not an accuracy gate.

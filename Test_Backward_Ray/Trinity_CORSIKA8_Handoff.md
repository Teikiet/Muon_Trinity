# Handoff for a new AI session
## CORSIKA 8 backward ray table, Trinity One timing, and Frisco Peak atmosphere

This handoff covers two related efforts for Kiet Tran. The first is a numerical review of a proposed replacement for the Cherenkov ray tables in his CORSIKA 8 fork. The second is a physics study of what atmospheric refraction and dispersion matter for at Trinity. **M4 is still partial. The split candidate passed production absolute accuracy against two validated references, but convergence and practical lookup cost remain open. At Trinity distances, wavelength-dependent group speed matters for timing. The net acceptance effect at the real Frisco Peak site is still unmeasured.**

## 1. Who does what and where to work

- Kiet develops the Cherenkov module in his fork. A separate coding Agent implements changes, runs tests, commits, tags, and reports back. The AI receiving this handoff normally acts as the **reviewer**. Interpret reports, verify the public fork when asked or when a result needs checking, judge the gates, and write an actionable request Kiet can relay. Do not edit or push the repository in the reviewer role. Offline physics calculations and clearly labeled study artifacts are in scope when Kiet requests them.
- The public fork is [Teikiet/Muon_Trinity](https://github.com/Teikiet/Muon_Trinity), using [main](https://github.com/Teikiet/Muon_Trinity/tree/main). The stale branch is master. The work directory is [Test_Backward_Ray](https://github.com/Teikiet/Muon_Trinity/tree/main/Test_Backward_Ray). Use [Plan.md](https://github.com/Teikiet/Muon_Trinity/blob/main/Test_Backward_Ray/Plan.md) and [Result.md](https://github.com/Teikiet/Muon_Trinity/blob/main/Test_Backward_Ray/Result.md) for current definitions and evidence. The application is [muon_cherenkov_3d.cpp](https://github.com/Teikiet/Muon_Trinity/blob/main/corsika/applications/muon_cherenkov_3d.cpp). [Upstream CORSIKA 8](https://gitlab.iap.kit.edu/AirShowerPhysics/corsika) is a separate project.
- **Latest repo stage reported in this conversation** was commit [43faa5c](https://github.com/Teikiet/Muon_Trinity/commit/43faa5c), annotated tag **TBR-M4b-2s**. A later state may exist. Check main and the relevant tag before calling a report current. The milestone history below summarizes the Agent's supplied reports.
- Only stage files under Test_Backward_Ray/. Update Plan.md and Result.md together. Track new result CSVs and reread and parse all written files. Run the full test suite and add tests for new behavior. Record skips and why. Put key numbers in the commit message. Preserve historical tags and failures. Use an annotated partial-stage tag and end the report with the exact push line, for example:
  ~~~bash
  git push origin main && git push origin TBR-M4b-2s
  ~~~
- Kiet wants decisive experiments. State the competing explanations, the cases that distinguish them, what each outcome means, and the stop condition. Carry prior results forward. A small diagnostic that rules out a proposed fix is more valuable than a long rerun of the same cases. Explain the physical cause in plain language, then show the numbers or equations.

## 2. What the table is meant to do

Replace **CurvedRayTable**, **PlaneRayTable**, and **CurvedAbsorptionTable** with a unified **BackwardRayTable**. Launch rays backward from the telescope through a curved, refracting atmosphere. For each observation altitude and wavelength band, retain the angle \(\varphi(r)\) about Earth's center, local direction \(\psi(r)\), geometric length \(L(r)\), optical length \(L_{\rm opt}(r)\), optical depth \(\tau(r)\), and the derivatives \(\partial\varphi/\partial\theta_{\rm obs}\) and \(\partial L/\partial\theta_{\rm obs}\). Keep the optical-depth convention distinct from timing. The reported M4 timing gate uses raw time.

For a spherically symmetric phase refractive index \(n(r,\lambda)\), the ray stays in a plane through Earth's center, the observer, and the launch direction. One ray solution at each zenith can be rotated to any telescope azimuth. The angle \(\varphi(r)\) used for progress *around Earth in the ray plane* and the telescope sky azimuth are different angles. Some control reports call the sky azimuth \(\phi\) as well. Label which one is meant when writing a request or plotting. Azimuth reuse requires spherical symmetry. A real atmosphere with horizontal gradients, azimuth-dependent terrain, or azimuth-dependent extinction needs separate handling.

If \(\psi\) is measured from the local outward radial direction, the spherical Snell invariant is
\[
p=n(r)r\sin\psi=n_{\rm obs}r_{\rm obs}\sin\theta_{\rm obs}.
\]
On a monotone radial segment,
\[
\left|\frac{ds}{dr}\right|=\frac{n(r)r}{\sqrt{[n(r)r]^2-p^2}},\qquad
\left|\frac{d\varphi}{dr}\right|=\frac{p}{r\sqrt{[n(r)r]^2-p^2}}.
\]
Geometric length integrates \(ds\). Phase optical path length integrates \(n\,ds\). Optical depth integrates the extinction coefficient, \(\tau=\int\alpha_{\rm ext}\,ds\), and transmission is \(e^{-\tau}\). For dispersive pulse timing, integrate \(n_g\,ds/c\), where \(n_g=n-\lambda\,\partial n/\partial\lambda\) at fixed local atmospheric state and \(\lambda\) is vacuum wavelength. Use the phase index for the trajectory.

At a radial turning point \(r_t\), \(n(r_t)r_t=p\). Split the ray into monotone branches and regularize near \(r_t\) with \(u=\sqrt{r-r_t}\). Keep visibility tied to the path segment actually traveled. A below-observer source on the descending leg can be reached before a formal below-ground perigee. A returning branch that must cross the ground first is blocked. This below-observer distinction was checked explicitly in 2s. Reject physically impossible \(p>n_{\rm obs}r_{\rm obs}\) and out-of-range queries under the table's documented behavior.

### Phase and milestone map

- Phase 0 is the baseline against exact tracing, CurvedRayTable, and PlaneRayTable. Phase 1 is the builder. Its original targets were 1 cm position, 0.01 ns time against fresh exact tracing, and invariant \(p\) constant to \(10^{-9}\). Phases 2 and 3 are ground-mode and telescope-mode lookup. Phase 4 merges absorption with a 0.99–1.01 \(\tau\) ratio. Phase 5 covers validation and performance.
- M2 and M2b are complete. M2c is the C++ spline and derivative fix, deliberately outside the M4 scope. M3 and M3b are complete. **M3b is the production model** for M4 comparison. M4 covers downward accuracy and convergence, upward azimuth spot checks, between-height lookup, direction, and production-model comparison.
- The main control grid has 100 zenith nodes, 60 spanning 0°–85° uniformly in \(\cos\theta\) and 40 spanning 85°–92° with 0.175° spacing in the near-horizon section. There are 100 azimuth nodes across 0°–180° inclusive and ten stored altitudes in meters, 3,500, 5,000, 7,000, 10,000, 15,000, 20,000, 30,000, 50,000, 80,000, and 119,900. Some downward checks use lower heights including 1,500, 2,500, and 2,900 m. Production accuracy comparisons in the recent reports scored 990 valid cases and 30 refusals. They are bounded control samples.

### Standing M4 gates and prohibitions

| Item | Gate |
|---|---|
| Position | \(|\Delta\rho|\le 1\) cm |
| Raw arrival time | \(|\Delta t|<0.1\) ns. The diagnostic with \(n\,\Delta\rho_\parallel/c\) removed cannot pass a cell |
| Optical depth | \(\tau\) ratio within 0.99–1.01 |
| Convergence | Measured order at least 3 for eligible cells above \(5F_h\). Report per-cell comparisons and distinguish them from orders formed from global maxima |
| Reachability | Zero false accepts and zero wrong refusals. Honor table node bounds and ground intersection along the required branch |
| Node agreement at 500, 1,000, and 2,000 nodes per height | Below \(1\,\mu\mathrm m\), \(0.01\) ps, and \(10^{-9}\) in \(\tau\) |
| Upward table | Bit-identical to TBR-M4b-2c |

The height-dependent noise floor is \(F_h=\max(\text{tolerance-pair difference},\text{independent-tracer difference},\text{mpmath reference error})\). A zero tolerance-pair difference cannot set the floor. Report cells within \(5F_h\) as at floor. **Zero eligible comparisons leaves convergence unmeasured.** The original interpolation is four-point Lagrange on \(\xi\)-Chebyshev nodes. The M4 constraints prohibit grading, extra layers, changing \(\xi\), relaxing gates, and starting M2c without an explicit design decision by Kiet. Keep candidates separate from frozen arrays. Tag **TBR-M4** only when every gate passes under the agreed controls. Keep original official RK mismatches on record if an independently validated control is introduced.

## 3. Review history and how the diagnosis changed

### Downward convergence and tracer precision

- M4a introduced the raw-time wording rule. Early M4b stages added out-of-range refusals, measured direction in \(\mu\)rad, regenerated the C++ dump, and made the upward arrays reproducible. TBR-M4b-2c froze the upward table. The sea-level quadrature investigation near \(\xi\approx3\times10^{-4}\) split integrals at refractivity knots, extinction boundaries, endpoints, ground, and perigee. A stop at 2e prevented later checks.
- **2f and 2g.** Improving the floor estimate first reduced 1,086 order failures to 39. Checking all 39 angles with 50-digit mpmath then raised the floors to 0.9152 and 1.7482 \(\mu\)m at 2,500 and 2,900 m. All 2,497 comparisons in each resolution pair were classified at floor, so order was unmeasurable. The 2,500 m counterexample at \(\theta=90.98997494^\circ\) had stored node errors below \(0.043\,\mu\)m but interpolation-only errors of 4.4054 and \(1.1035\,\mu\)m at 500 and 1,000 nodes.
- **2h, 81c821b.** Using 60-digit map, weights, and independent node values barely changed the interpolation. No boundary crossing was identified for the checked cases and the cubic-exactness test passed. The apparent low two-grid order followed the query's position within successive stencils. Replaying the same accepted RK steps in high precision, including the RK4 crossing landing, reduced the two tracer errors from about 0.915 and 1.748 \(\mu\)m to 0.000681 and 0.001289 \(\mu\)m. This localized the tracer problem to floating-point state evolution or crossing evaluation. A single responsible operation was never identified. 111 tests passed.
- **2i, be62e3b.** Independent adaptive multiprecision RK agreed with high-precision quadrature within \(7.55\times10^{-15}\) m at the two validation angles. With the revised floor, the official 2,500 m cell errors were 4.402831, 1.094409, and \(0.039341\,\mu\)m at 500, 1,000, and 2,000 nodes. The first-pair order was **2.008** with \(F_h=0.000460\,\mu\)m. The second counterexample, at 2,900 m, gave **2.459**. Both fail order and pass absolute accuracy. Nodal products predicted observed error ratios closely, which supports the stencil-phase explanation. A smooth function can have fourth-order interpolation asymptotically while specific grid pairs give a lower apparent order because the query falls at a different relative position between nodes. The existing gate still applies. 115 tests passed.
- **2j, c58f08d.** A centered stencil gave 1.556428 and \(0.633520\,\mu\)m at 500 and 1,000 nodes on the first ray. Order **1.29678** failed. The second ray was unscored under the early stop. Keep both failed experiments on record. The user then asked to stop iterating on that problem and run the remaining checks on the original table. This stage had 113 passed and four skips because the C++ dump was unavailable.

### Production accuracy, height lookup, and split grazing candidate

| Stage | Result |
|---|---|
| **2k / 3047135** | Original table passed upward azimuth spot checks at 90°, 180°, and 270° and upward bit-identity. Worst upward error 2.059 mm and 0.006868 ns. Direction passed, worst \(0.02610\,\mu\)rad. All 16 between-height tests were unsupported. Production repeat yielded 84 position and 45 raw-time failures among 990 valid cells. Its worst official discrepancy was 0.167109 m and 0.547385 ns at 91.125°, 119,900 m. Separate M3b comparisons found up to 61.90 m between same-angle endpoints and up to 37.54 ps at fixed endpoints. The raw same-angle timing includes the endpoint shift. C++ dump regenerated and 117 tests passed. |
| **2l / 569ab19** | Between-height lookup used the nearest reachable stored node plus integration over the intervening segment. All 16 reachability decisions and all 15 reachable midpoint accuracy cases passed. Worst 0.294 mm and 0.000981 ns. Exact-height output was bit-identical for 4,200 cases. At the 91.125° worst cell, independent quadrature put the table error at 0.163518 m and 0.535620 ns, official RK at 0.003592 m and 0.011765 ns, and builder direct quadrature at 0.003793 m and 0.012421 ns. 120 tests passed. |
| **2m / 1ca34c8** | At that grazing cell, replacing nodes 528–531 with independent values made the formula's error 0.173264 m and 0.567542 ns. Independent evaluation reproduced the result within about \(2.2\times10^{-10}\) m in position. Higher-precision mapping changed it by less than 0.5 nm. Stored errors partly canceled interpolation error. The interpolation formula itself failed. |
| **2n / b32d071** | At 2,000 and 4,000 nodes per piece the named grazing cell improved to 6.59 and 1.51 mm, then both builds failed the same direct-ray check near 79.631°, 80,000 m against official RK at about 14.08 mm. Build costs were 456 and 918 s and sizes were 1.344 and 2.688 MB. The bounded trial stopped before the full grid. |
| **2o / 7def2d3** | Kiet proposed one meridional table and interpolation of a correction to a straight chord. The builder already reused azimuth by rotation. The old control generator traced 100 zeniths × 100 azimuths and could theoretically trace 100 times in one plane instead of 10,000. The builder did 20,000 separate node-height quadratures at the tested resolution. Correction interpolation left the grazing error effectively unchanged. At the direct cell the correction was 0.0636 mm from independent quadrature, whereas official RK was 14.022 mm away. |
| **2p / b3e714d** | Full 2,000-node production run reduced official counts to 66 position and 6 raw-time failures. Worst official errors were 0.043414 m and 0.144808 ns at 91°, 3,500 m. The straight baseline was already reproduced by the four-node interpolant at nanometer scale at the earlier grazing query. Subtracting and adding it back could scarcely change the large error. |
| **2q / 2afa355** | Independent full-grid attribution found **0 position and 0 time failures** for the table's 880 direct cells, versus **52 position and 10 time failures** for its 110 grazing cells. Original RK itself had 13 direct and 7 grazing position failures against the independent reference. At 91° and 3,500 or 119,900 m, independent stencil values still left about 44 mm and 0.146 ns of interpolation error. At those two cells the builder's own direct evaluation had about 28 mm of position error. Retained 2,000-node arrays were recorded in M4b2q_production_2000.npz. |
| **2r / 9bcf4c4** | The shared interpolated dip contributed about \(-6.86\) nrad and \(-0.146\) ns at both 91° cases. Integrating the dip at the actual query zenith and using the outward table brought errors versus independent quadrature to **0.126 mm and 0.000421 ns** at 3,500 m and **0.0723 mm and 0.000235 ns** at 119,900 m. The high case still disagreed with original RK by 19.260 mm because RK itself differed from quadrature by 19.332 mm. |
| **2s / 43faa5c** | See current status below. |

The decisive physics of the split is that the below-observer **dip** of a grazing ray contributes nearly the same angle and time to every endpoint on its returning outward branch. Its strong zenith dependence was behind the height-coherent errors. Evaluating this piece at query angle avoids interpolating the difficult contribution and allows reuse across heights. A finer grid helped some grazing cells but could never remove a bias in the RK control. A straight-chord correction only helps if it removes structure that matters to interpolation. Here the straight chord was already almost exactly reproduced by the stencil.

### Status at 2s and what it permits

- Across **990 valid production cells**, zero position, raw-time, \(\tau\), or direction failures for the split candidate against **both independent quadrature and validated multiprecision RK**. All 30 refusals agreed. All 880 direct table lookups were bit-identical to the original. The split preserved below-observer rays that reach the source before a formal below-ground perigee.
- Worst grazing disagreement with quadrature was **1.626 mm and 0.00533 ns** at **90.075°, 119,900 m**. The validated multiprecision RK control's largest disagreement with quadrature across all 990 crossings was **0.997 mm and 0.00331 ns**.
- Against the original official RK, **13 direct and 7 grazing position failures** remain recorded. There were zero raw-time failures in that comparison. Preserve the provenance of each reference and its failure counts.
- For the changed grazing calculation, worst position errors at 500, 1,000, and 2,000 nodes were **21.57, 1.93, and 1.63 mm**. Orders formed from those successive worst magnitudes were **3.485** and **0.245**. Individual comparisons fell at the measured floor. The candidate's tolerance-pair term remained unmeasured. The historical downward orders of 2.008 and 2.459 remain official failures.
- Median lookup for a new zenith was **307 ms** for the split versus **0.307 ms** original, about **1,000×** slower. With the dip reused at a different height, the medians were **0.439 ms** versus **0.242 ms**. No performance acceptance limit had been set. Real throughput depends heavily on the number of distinct queried zeniths and reuse across heights.
- **128 tests passed. M4 remained partial.** Any new algorithm requires an explicit scope decision. If Kiet resumes the engineering work, the open questions are whether a faster evaluation or representation of the dip is accurate over the entire grazing domain, how to measure convergence above the floor, and what throughput the application needs. Historical gates stay in place until explicitly revised.

## 4. Trinity physics studies outside the fork

### Geometry and illustrations

The illustrative atmosphere used a spherical Earth with \(R=6371\) km and
\[
n(h)=1+2.90\times10^{-4}\exp[-h/(8\,{\rm km})].
\]
The default ground and source altitude was 1.5 km, the mirror was at 3.0 km, and the illustrative mirror focal length was 1.5 m. Distances called “50 km” and “100 km” are distances along the sea-level sphere. For the smooth continuous ground, the straight horizon was **138.219946 km** and the refracted horizon about **153.18 km**. A ground emitter at 300 km is beyond both horizons in this toy geometry. Elevated parts of a shower can have different visibility. Hold the endpoints fixed when comparing travel lengths or arrival times. Rays launched at the same angle can land at different endpoints, as the separate M3b comparison illustrates.

Kiet asked for five rays from a common source near grazing, including downward, upward, and a ray that descends and turns upward, with refractive-index contours behind them. He also explored images of a vertical arrow with and without bending, including a case with the arrow at 1.5 km. For a tau-shower illustration he modeled a continuous luminous line whose angular emission peaks along the shower axis. The first line was 100 m long and pointed at the mirror. He then used a 5 km line, four offsets of 0°, 1°, 5°, and 10°, and three distances of 50 km, 100 km, and the farthest visible emergence in the continuous-ground model. These are illustrative line sources. A real image or trigger efficiency also depends on shower development, emission angles and spectrum, extinction, optics, and the camera response. An image shift of order one pixel was the qualitative takeaway in individual grazing examples. It is not a universal displacement.

### Why the extra geometric length was only 8.79 cm

For the straight-horizon case, \(r_s=R+1.5\) km and \(r_m=R+3.0\) km. The straight chord is tangent at the source. The surface arc is \(R\arccos(r_s/r_m)=138.219946\) km. The chord is \(D=\sqrt{r_m^2-r_s^2}=138{,}274.18414\) m, and the bent length is \(138{,}274.27201\) m. The difference is **0.0878675 m**. The curve rises **67.57 m above the chord** around 68.07 km along it and launches **0.11478° above the source's local horizontal**. The 67.57 m is the perpendicular separation from the chord. The photon altitude increases from source to mirror in this geometry.

Two independent calculations agreed. One solved the spherical invariant at 50-digit precision, adjusting the launch angle until the angular integral reached the mirror, then integrated \(n(r)r/\sqrt{[n(r)r]^2-p^2}\). The second solved a boundary-value problem in chord coordinates with \(y(0)=y(D)=0\) and accumulated extra length stably:
\[
\Delta L=\int_0^D\left(\sqrt{1+y'^2}-1\right)dx
=\int_0^D\frac{y'^2}{\sqrt{1+y'^2}+1}\,dx.
\]
The squared slope is the reason a large displacement over a long baseline adds little length. A parabolic approximation with maximum rise \(H\) gives \(\Delta L\approx 8H^2/(3D)=8.81\) cm, within 0.2 mm of the full calculation. Reference implementation and plot are listed below.

### Arrival time with and without bending in the nondispersive atmosphere

The straight calculation retains altitude-dependent refractive speed along the chord. Its geometric path is straight. Both paths use the identical smooth index profile and \(t=L/c+\int(n-1)\,ds/c\). At 138.22 km the straight path has **104.331 ns** of air delay over its vacuum time and the curved path has **103.743 ns** of air delay relative to its own geometric distance. Curvature adds **+0.293 ns** from length and changes the air-delay term by **−0.588 ns**, giving **−0.295 ns** net relative to the straight path through air. The same comparison was about **−0.013 ns at 50 km** and **−0.108 ns at 100 km**. The ray bends downward but bows above the chord between fixed endpoints, spending its time at slightly higher altitude. Comparing a bent ray in air with a straight ray in vacuum answers a different question and gives a large positive atmospheric delay.

### Wavelength dispersion

Use the group index for timing and the phase index for bending. The estimate used Ciddor's dry-air dispersion curve, normalized to the earlier sea-level phase refractivity of \(2.90\times10^{-4}\) at **550 nm**, with the same 8 km vertical scale height. All entries assume photons emitted together at the same point and reaching the same mirror.

| Source distance | 400 nm later than 700 nm | 500 nm later than 700 nm | 600 nm later than 700 nm |
|---|---:|---:|---:|
| 50 km | 2.91 ns | 1.30 ns | 0.48 ns |
| 100 km | 5.87 ns | 2.63 ns | 0.97 ns |
| 138.22 km | 8.21 ns | 3.68 ns | 1.36 ns |

The 550 nm group delay at 138.22 km is **108.050 ns** relative to the vacuum chord. That is a dispersive calculation and has a different definition from the 103.743 ns refractivity-only term above. Sharing the curved **550 nm trajectory** while separately integrating the correct group index for each wavelength changed the computed 400–700 nm spread by **about 0.001 ns** at 138.22 km. This is a promising timing shortcut for tested fixed endpoints. Test it separately where a ray grazes terrain, where angles determine visibility, or where strong layers change the available path. In the example the two color arrival directions differed by roughly 0.0027°, even though their timing difference was insensitive to tracing them on distinct curves.

The 8.21 ns is a two-color separation. It does not specify the width of a detected waveform. Distant air showers are spectrally reddened by atmospheric transmission. A detector waveform needs the wavelength-dependent emission, transmission, mirror response, and SiPM photon-detection efficiency, plus geometry and the shower's emission-time profile. Dispersion exceeds the 0.1 ns ray timing target even for the 600–700 nm example. Its effect on a trigger or on effective area has not been quantified. [Ciddor phase-index paper](https://doi.org/10.1364/AO.35.001566). [Ciddor and Hill group-index paper](https://pubmed.ncbi.nlm.nih.gov/18305787/). [Trinity ICRC study showing spectral reddening](https://pos.sissa.it/395/1179/pdf).

### Extinction and the effective-area proxy

Curvature can change optical depth by keeping a ray above dense air or ground-level aerosols. In the illustrative 138 km case, the nominal extinction parameters gave transmitted fractions roughly **4.46% straight** and **4.71% curved**. This is a few-percent relative transmission difference and about a quarter of a percentage point in absolute transmission. It depends on wavelength, aerosol structure, range, and ray altitude. It is not a site measurement. In the acceptance model the smooth extinction proxy used molecular and aerosol scale heights of 8 km and 1.5 km and illustrative ground-level coefficients of 0.012 and \(0.015\,{\rm km}^{-1}\).

The saved reduced acceptance calculation used shared events for the bent and straight comparisons. For the nominal **5 km shower**, smooth ground, and an **isotropic \(E^{-2}\)** spectrum from **10 to 1,000 PeV**, the estimated relative acceptance change was **+0.270%**. Newly accepted events added **0.958%** of the straight-ray weight and lost events removed **0.688%**. The Monte Carlo standard error was about **0.029 percentage points**. That uncertainty is numerical and excludes model and weather systematics. At individual energies the central estimate moved from about +0.4 to +0.5% at 10–56 PeV to about −0.21% at 1,000 PeV. This is why horizon extension alone cannot be turned into an effective-area gain by comparing areas of circles.

The proxy used a 60° by 5° camera, a 0.3° image-length threshold, simplified tau emergence, and an empirical attenuated photon-density model with differential transmission and ray spreading. The primary light-yield range was 25–195 km and the calculation probed alternatives. It did not model real site terrain, run-by-run conditions, or a time-resolved trigger or reconstruction. It reported a direction-averaged quantity proportional to diffuse aperture, with an energy-weighted ratio for the cited number. A source-specific effective area requires directional event weights. Trinity Demonstrator hardware and Trinity One's assumed acceptance geometry must not be conflated. Read the ZIP's README before reusing a number or changing a setting.

## 5. Frisco Peak and what a real atmosphere could change

The Trinity Demonstrator is at **about 2,930 m** on Frisco Peak and its optical axis points at **280° azimuth**, roughly west. Its weather station reports local pressure, temperature, humidity and wind, logging once per second according to the commissioning paper. Its horizon camera saves snapshots every five minutes. Summit records anchor local conditions and horizon images can test apparent skyline stability if camera astrometry and stability are controlled. The summit weather describes one location, while a grazing ray can spend tens of kilometers over the basins. [Trinity Demonstrator commissioning paper](https://arxiv.org/html/2503.11864v1).

In dry air, refractivity \(n-1\) approximately follows molecular density, proportional to \(P/T\) for a fixed composition. Ciddor also accounts for humidity and composition. On clear nights, cold dense air can collect on basin floors with warmer air on top. The inversion can sharpen the vertical refractivity gradient and enhance downward bending. Strength and layer depth can differ by basin, time and azimuth. Western Utah's MATERHORN campaign documented different nocturnal inversion structures in neighboring desert basins. That is regional evidence for the mechanism. This conversation established no Frisco Peak inversion climatology or along-sightline refractive-index measurements. [MATERHORN field campaign](https://journals.ametsoc.org/view/journals/bams/96/11/bams-d-13-00131.1.xml). [NIST air refractive index model](https://www.nist.gov/publications/index-refraction-air).

### Sensitivity calculation already completed

I reran the 138.22 km fixed-endpoint geometry with the same 1.5 km source and 3.0 km mirror. The perturbation multiplied the smooth density profile by \(1+0.02\exp[-(h-1.5\,{\rm km})/(0.2\,{\rm km})]\), with the layer extending across the modeled basin. This is a scenario, with a 2% density excess at the valley floor tapering over 200 m. It supplies no measured site profile or weather frequency.

| Observable | Smooth | With the modeled cold layer |
|---|---:|---:|
| Apparent arrival elevation shift relative to the chord at 550 nm | 0.108° | 0.117° |
| Extra geometric length at 550 nm | 8.79 cm | 12.18 cm |
| 400–700 nm timing separation | 8.21 ns | 8.24 ns |
| 600–700 nm timing separation | 1.36 ns | 1.37 ns |
| 550 nm arrival time above vacuum chord | 108.050 ns | 108.642 ns |

The changes were **0.009°** in image location, **3.4 cm** in extra geometric length, about **0.04 ns** in the 400–700 nm timing separation, and about **0.59 ns** in absolute 550 nm arrival time. The layer changes the refractivity gradient sampled by the ray and adds a similar delay to both colors. This is why chromatic spread stayed relatively stable in this scenario while absolute travel time moved. Real terrain can turn a small angular or height change into a binary visibility change. The earlier +0.27% effective-area estimate is provisional for the real site, including its sign. The layer sensitivity calculation does not determine how much site acceptance changes.

### First site-specific check if Kiet asks to continue the physics

Use the Demonstrator's **280°** direction and field width as a concrete test sightline. Choose a short set of representative observing nights with timestamps and sky conditions. Obtain a terrain cross-section along the sightline and NOAA hourly HRRR native-level pressure, temperature, humidity, and geopotential heights along it. Convert those to phase and group refractive indices, cross-check summit values against Trinity's station and available valley surface observations, and trace the same near-horizon sightlines through the smooth model and the measured or modeled atmospheric fields. HRRR provides 3 km horizontal grid spacing and is useful for the broader structure. Thin inversion layers and their lateral extent need an observational check or a sensitivity envelope.

Report apparent positions of recognizable ridges, clearance against the actual terrain, changes in the absolute delay and color separation, and any visibility changes. Compare predicted ridge shifts with astrometrically calibrated horizon-camera frames if the frames and pointing history are available. If weather logs or frames are unavailable, label the limit and perform the terrain and atmospheric-model analysis independently. Only rerun production acceptance after resolving which sightlines or timing-dependent cuts are affected. A dedicated dispersion study can parallel this by combining the detected wavelength distribution with Trinity's waveform and trigger model. [NOAA HRRR overview](https://rapidrefresh.noaa.gov/hrrr/). [NOAA native-level products](https://www.nco.ncep.noaa.gov/pmb/products/hrrr/).

## 6. Files to carry into the new chat

Attach the files relevant to the question or open the saved items by exact filename. Temporary /tmp paths and HPC paths quoted in old reports may be inaccessible. The fork and archived results are preferable sources for M4.

| Saved file | What it contains |
|---|---|
| trinity_one_refraction_estimate.zip | Reduced paired-acceptance model with README, source, batch results, and CSV |
| verify_138km_ray_length.py | Independent spherical and chord-coordinate length check. Run with Python, NumPy, SciPy, and mpmath. Use --plot with Matplotlib to regenerate the figure |
| trinity_138km_chord_check.png | Plot of height above the straight chord for the fixed-endpoint 138.22 km ray |
| trinity_five_near_horizon_rays.pdf and .png | Five example ray trajectories with a smooth index background |
| trinity_ray_table_design.png and trinity_grazing_ray.png | Table geometry and grazing-ray diagrams |
| trinity_mirror_arrow_refraction.pdf and trinity_mirror_arrow_1500m.pdf | Vertical-arrow imaging examples |
| trinity_tau_end_on.pdf, trinity_tau_four_tilts.pdf, trinity_tau_5km_images.pdf | Continuous line-source images, including the 5 km cases at different offsets |
| Test_Backward_Ray/Plan.md, Result.md, and results/ in the fork | Milestone definitions, experiment provenance, tracked numerical results, and frozen-array checks |

## 7. Keep the decisions distinct

- **Numerical accuracy** asks whether a lookup represents the chosen atmosphere and endpoints. M4 measures this. A high numerical precision target can be useful even when real atmospheric profiles are uncertain by more.
- **Computational suitability** asks whether the accurate lookup is fast enough for production. Query-angle evaluation of the dip is accurate in the reported grid and expensive for a new zenith. The timing shortcut of sharing one trajectory across colors addresses a separate cost.
- **Detector significance** asks how much geometry, transmission, or timing changes images, triggers, and effective area for real showers. The smooth model gave a small net acceptance difference and nanosecond chromatic differences. Frisco Peak terrain and weather, the detected spectrum, and trigger logic remain necessary for a site-specific answer.

When Kiet asks “how close are we,” the answer depends on which question he means. The split candidate met sampled absolute accuracy against validated controls, M4 remains unclosed, and the Frisco Peak detector impact still needs data. When he asks for an Agent request, make it paste-ready and give the specific observations that will let him decide whether to proceed.

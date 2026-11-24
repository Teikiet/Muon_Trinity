# Electromagnetic treatment: CORSIKA 7.8010 vs CORSIKA 8

**Scope.** Physics and code comparison of the electromagnetic (EM) component --
electrons, positrons, photons, and their coupling to muons and Cherenkov light.
No simulations; all statements are traceable to the sources listed below.

**Sources.**

- CORSIKA 7.8010: `/uufs/chpc.utah.edu/common/home/soldin-group1/software/corsika-78010`
  - `src/corsika.F` (84 803 lines; EGS4 is embedded in this file)
  - `doc/CORSIKA_PHYSICS.pdf` (extracted with `pdftotext -layout`), `doc/CORSIKA_GUIDE7.8010.pdf`
  - `src/EGSDAT6*`-style cross-section data sets, `run/corsika78010Linux_*` binaries
- CORSIKA 8: `/uufs/chpc.utah.edu/common/home/u1520754/corsika`
  (commit `ba97a3c1b`, tag distance `corsika8-v1.0-beta1-508`)
  - `corsika/modules/proposal/`, `corsika/detail/modules/proposal/`
  - `corsika/modules/{ParticleCut,BetheBlochPDG}.hpp`, `corsika/modules/thinning/EMThinning.hpp`
  - `corsika/modules/tracking/`, `corsika/modules/cherenkov/`
  - PROPOSAL **7.6.2** (`conanfile.py:67`)

---

## 1. Executive summary

| # | Difference | Consequence |
|---|---|---|
| 1 | C7 has **two** EM engines: full MC **EGS4** and analytic **NKG**; C8 has **only** a full MC engine (**PROPOSAL 7.6.2**) driven by the generic process sequence | C8 cannot produce NKG-style analytic results; C8 has no "EGS4 vs NKG" comparison axis |
| 2 | C7's EM engine is a **self-contained Fortran sub-shower program** with its own particle stack; C8's is a set of **pluggable processes** (`Interaction`, `ContinuousProcess`, `ParticleCut`, `EMThinning`) acting on the same stack as hadrons | C8's EM is composable (writers, thinning, cuts, Cherenkov are independent processes); C7's is monolithic |
| 3 | **Cut semantics**: both codes cut on **kinetic** energy, but C7 uses one `ECUTS`/`ELCUT` value per species (had, mu, e, gamma) with 4 values only, while C8's `ParticleCut` takes separate cuts for e, gamma, had, mu and tau | Values map **1:1** for the four C7 species; the residual differences are the stochastic/continuous split (row 6) and the missing tau slot in C7 |
| 4 | **LPM**: in C7 LPM is a **compile-time** choice (`LPM`, or automatically with `THIN`/`PARALLEL`/`MULTITHIN`) -- there is **no input-card keyword** -- and the compiled variant calls `BREMSLPM`/`PAIRLPM` for every EM interaction (Migdal, rejection, `RHOF(ALT)`); C8 applies LPM always, via PROPOSAL `BremsLPM`/`EpairLPM`/`PhotoPairLPM` with a **local-density correction** | The binary used here (`corsika78010Linux_SIBYLL_urqmd_inclined`) prints `LPM_EFFECT IS ACTIVE`, so LPM is active in **both** codes; the difference is the implementation, not the presence/absence |
| 5 | C7 **discards** low-energy EM particles with negligible chance to reach the observation level (3--5 % N_e at 1e15 eV; switched off for THIN/Cherenkov/profiles); C8 has **no such mechanism** | C8 N_e is free of this bias but expected a few % higher than C7-EGS4 at identical cuts, at higher CPU cost |
| 6 | **Stochastic/continuous splitting**: PROPOSAL uses the threshold `min(E*v_cut, e_cut)` (`EnergyCutSettings.h:42-48`), with `v_cut = 0.01` only for brems/pair/triplet and `v_cut = 1` for **ionization** (so ionization delta-rays are cut by the absolute `e_cut` alone, `ProposalProcessBase.hpp:71-73`); EGS4 uses fixed absolute cutoffs (ECUT/AE, PCUT/AP) | At high energy both are absolute-cut driven; the largest difference is at low energy (E <~ e_cut/v_cut ~ 1 GeV), plus C8's continuous handling of soft brems between `e_cut` and `E*v_cut` |
| 7 | C7 transports tau+/tau- only if compiled with the `TAULEP` option (needs TAUOLA); C8 always propagates tau+/tau- through PROPOSAL | New physics channel in C8 (and absent from the C7 binary used here, which has no TAUOLA) |
| 8 | C7 offers `PRESAMPLING`, `PRESHOWER`, radial thinning (`RMAX`), `STEPFC`, `THINMAX` as **compile-time** options; C8 has no equivalent | Not 1:1 portable (and none of these is compiled into the binary used here) |
| 9 | C8 computes cross sections **per actual medium and nuclear composition** from the geometry; C7 uses air tables plus a pressure/saturation correction | C8 is material-generic (also for non-air media) |
| 10 | Cherenkov: C7 emits photons **inside** the tracking step (`CERENK`) and *forces* EGS4; C8 has a **separate** `CherenkovProcess` fed by the tracked steps, with dispersion, absorption tables and an exact curved-ray tracer | Different production sampling and timing systematics |

## 2. Architecture

### 2.1 CORSIKA 7

```
BOX2 (corsika.F:6760)                       stack / tracking loop
 +- EM (15592)                              dispatch for e+/-, gamma
 |   +- NKG (51461)   if FNKG               analytic, no particles
 |   +- EGS4 (41945)  if FEGS               full MC sub-shower
 |       stack: X,Y,Z,U,V,W,E,IQ,IR,WT(, ...)   local EGS4 arrays, energy in MeV
 |       region index IR via -BOUND(K)        5-layer slabs (built-in models;
 |                                              ATMEXT uses its own layer table)
 |       energy ceilings: UP (gamma), UE (e+/-)   guard against table range
 |       +- ELECTR (42566)   e+/- transport: MSCAT, MOLLER, BHABHA, ANNIH,
 |       |                                  BREMS / BREMSLPM, LPMEFFECT
 |       +- PHOTON (47380)   gamma transport: PAIR / PAIRLPM, COMPT, PHOTO, LPMEFFECT
```

- The EGS4 code is *part of* `corsika.F`; cross sections and branching ratios come
  from external `EGSDAT6 x.x` files (unit KMPI=12), with automatic data-set
  selection based on `ELCUT(3)/ELCUT(4)` (guide section 3.3.2).
- Muons are **not** in EGS4; they have dedicated routines: `MUBREM` (22569),
  `MUPAIR` (46765), `MUNUCL` (23331), `MUCOUL`, `MSCAT` (46643).
- Cherenkov: `CERENK` (76429), called from tracking, with `CERSIZ` bunching;
  the guide (section 3.4.1) states that the `CERENKOV` option *automatically
  activates EGS4*.

### 2.2 CORSIKA 8

```
Cascade::run()  ->  ProcessSequence
 +- proposal::Interaction        (SecondariesProcess)  discrete: gamma, e+/-, mu+/-, tau+/-
 |    cross_builder<GammaDef/EMinusDef/EPlusDef/Mu*Def/Tau*Def>   (ProposalProcessBase.hpp:57-219)
 |    LPM_calculator + CheckForLPM (InteractionModel.hpp:57-90, InteractionModel.inl:198-262)
 |    HadronicPhotonModel (photonuclear -> SOPHIA / HE model above threshold)
 +- proposal::ContinuousProcess  (ContinuousProcess)   displacement integral + multiple scattering
 +- BetheBlochPDG                (hadrons only; replaces PROPOSAL ionization for hadrons)
 +- ParticleCut                  (kills secondaries/continuous steps below kinetic cuts)
 +- EMThinning                   (1->2 EM vertices below threshold)
 +- LongitudinalProfile / ProductionProfile / EnergyLossWriter / TrackWriter ...
 +- cherenkov::CherenkovProcess  (independent photon emitter)
```

- `proposal::tracked = {Photon, Electron, Positron, MuMinus, MuPlus, TauMinus, TauPlus}`
  (`ProposalProcessBase.hpp:23`).
- `v_cut = 0.01`, `energycut_table_values = {1000,100,20,10,3,1,0.4,0.25,0.15,0.05} MeV`
  (`ProposalProcessBase.hpp:32-40`).
- PROPOSAL tables path: `corsika_data("PROPOSAL")` (`ProposalProcessBase.inl:75`).

### 2.3 Compile-time option set of the C7 binary used here

C7 features are chosen when the Fortran is extracted/compiled, not in the input card.
`run/corsika78010Linux_SIBYLL_urqmd_inclined` was probed with `strings`/`nm`:

| Compiled | Evidence (banner string / symbol) |
|---|---|
| EGS4 + NKG | `SUBROUTINE EGS4`, `SUBROUTINE NKG` reachable (source) |
| CERENKOV | `CHERENKOV RADIATION IS GENERATED` |
| CERWLEN (wavelength-dependent n) | `WITH WAVELENGTH DEPENDENCE` |
| IACT / telescope interface | `INTERFACE FOR SYSTEMS OF TELESCOPES` |
| CURVED | `CURVED VERSION WITH SLIDING PLANAR ATMOSPHERE` |
| UPWARD | `UPWARD VERSION FOR UPWARD GOING PARTICLES` |
| **LPM** | `LPM_EFFECT IS ACTIVE`, symbols `bremslpm_`, `pairlpm_` |
| ATMEXT | `ATMOSPHERIC REFRACTION IS TAKEN INTO ACCOUNT`, symbols `rhofx_`, `heighx_`, `atmo.c` |
| CHARM | `CHARMED PARTICLES ARE EXPLICITELY TREATED` |
| SIBYLL **2.3e** | `S I B Y L L  2.3e`; `src/Makefile.am` lists `sibyll2.3e.f` only |

**Not** compiled: `THIN` (`THINNING IS ACTIVE` absent), `MULTITHIN`, `TAULEP` (no
TAUOLA symbols), `PRESAMPLING`, `PRESHOWER`, `CONEX`/`CASCADE`, `COMPACT`.

Consequences: LPM is on; thinning is unavailable; tau+/tau- are not transported; the
atmosphere comes from the ATMEXT table (`ATMOSPHERE 6 T` -> `atmprof6.dat`, MODTRAN
US Standard 1976) rather than `ATMOD 17`; Cherenkov photons get wavelengths and
dispersion.

---

## 3. Process-by-process mapping

| Physics process | CORSIKA 7 (routine @ line) | CORSIKA 8 (PROPOSAL parametrization) |
|---|---|---|
| gamma -> e+e- | `PAIR` (47151) / `PAIRLPM` (47149), EGS4 tables | `PhotoPairKochMotz` |
| gamma Compton | `COMPT` (41635) | `ComptonKleinNishina` |
| gamma photoelectric | `PHOTO` (47291) | `PhotoeffectSauter` |
| gamma -> mu+mu- | inside EGS4 pair with me -> m_mu, sigma -> (me/m_mu)^2 sigma_ee (11.4 microbarn above 1 TeV), physics guide 7.2.1 | `PhotoMuPairBurkhardtKelnerKokoulin` |
| gamma-nucleus | custom: resonances 0.32/0.72/1.03 GeV + continuum, sigma_gamma_p = 73.7 s^0.073 + 191.7/s^0.602 microbarn, air x A^0.91 = 11.44; 1pi/2pi/Dalitz; HDPM between 3 and 80 GeV; HE model >80 GeV (pi0/eta, or pi+ for SIBYLL) | `PhotoproductionHeckC7Shadowing` (same C7 parametrization) + `HadronicPhotonModel`: photon -> hadrons, LE model below / HE model above `-T` (default 79.4 GeV) |
| e+/- bremsstrahlung | `BREMS` (41462) or `BREMSLPM` (41460) -- chosen at **compile time** (`#if __THIN__` -> LPM variant, else `#if __LPM__||__PARALLEL__||__MULTITHIN__`, else plain; `corsika.F:45024-45060`) | `BremsElectronScreening`; stochastic above `min(E*v_cut, e_cut)` |
| e+/- Moeller / Bhabha (delta-rays) | `MOLLER` (46541), `BHABHA` (41363) -- discrete above the electron cutoff AE (derived from `ECUT`), continuous below | `IonizBergerSeltzerMoller` / `IonizBergerSeltzerBhabha` with `v_cut = 1` (`ProposalProcessBase.hpp:71-73`), i.e. discrete above the **absolute** `e_cut` (= PROPOSAL table cut, ~10 MeV for `--emcut 0.015`) |
| e+ annihilation in flight | `ANNIH` (41133) | `AnnihilationHeitler` |
| e+/- -> e+e-e+e- (triplet) | no triplet routine in C7's EGS4 (no `triplet` string in `corsika.F`) | `EpairForElectronPositron` |
| e+/-, mu+/- ionization | EGS4 dE/dx tables with modified Sternheimer pressure dependence: dE/dx = (61.14 + 5.58 ln E) MeV/X0, saturated at (86.65 + 8e-6 h) MeV/X0; C7 Bethe-Bloch (k1 = 0.153287 MeV g^-1 cm^2, k2 = 9.386417) for hadrons/muons | continuous part: `IonizBetheBlochRossi` (mu, tau), `IonizBergerSeltzerMoller/Bhabha` (e+/-), hadrons `BetheBlochPDG`, integrated with `displacement->SolveTrackIntegral / UpperLimitTrackIntegral`; the delta-ray part above `e_cut` stays stochastic |
| mu brems / mu pair / mu photonuclear | `MUBREM` (22569), `MUPAIR` (46765), `MUNUCL` (23331) | `BremsKelnerKokoulinPetrukhin`, `EpairKelnerKokoulinPetrukhin`, `PhotoAbramowiczLevinLevyMaor97` + `ShadowButkevichMikheyev` |
| tau EM | only with the `TAULEP` compile option (needs TAUOLA; **not** in the binary used here) | same electron/muon-style set for `TauMinusDef`/`TauPlusDef` |
| Multiple scattering | `MSCAT` (46643): Moliere (GEANT3 algorithm) or Gaussian, **muons only**, once per step at the mid-point; electrons inside EGS4 | `PROPOSAL::multiple_scattering` with `MultipleScatteringType::MoliereInterpol`, applied **every continuous step for every charged tracked particle**, sampled via `CalculateScatteringAngle2D`, applied as `step.add_dU()` (direction change, **no displacement**) -- `ContinuousProcess.inl:35,62-118,143` |
| Magnetic deflection | all charged particles; electron step clamped to **11.5 deg** per step (small-angle approximation limit) | `TrackingLeapFrogCurved/Straight` use `getMagneticField(position)`; step clamped by `--max-deflection-angle` (0.2 rad default) |
| LPM | `LPMEFFECT` (46450): Migdal Eqs. 46/47/58/60/61/63 with `CONLPM = 3.5156e7`, `S1SQLPM = 1.0797e-8`, `FOVERZLOG = 5.4514e-2`, air density `RHOF(ALT)`; rejection sampling; applied to `BREMSLPM`/`PAIRLPM` only | `LPM_calculator` = {`PhotoPairLPM`, `BremsLPM`, `EpairLPM`}; `CheckForLPM` samples `rnd > suppression_factor` -> reject; suppression computed with **density correction = rho_local/rho_baseline** (`InteractionModel.inl:205-262`) |
| Cuts | `ECUTS` -> `ELCUT(1..4)` = had, mu, e, gamma, all **kinetic** [GeV] (header comment `corsika.F:245-246`); defaults **0.3, 0.3, 0.003, 0.003** (`corsika.F:11075-11078`, card at `12165-12168`); hadrons are cut per nucleon (`ELCUT(1)*A`), and EGS4 converts with `ECUT = 1000*ELCUT(3) + m_e`, `PCUT = 1000*ELCUT(4)` (i.e. it adds the rest mass internally) | `ParticleCut` on **kinetic** energy (e, gamma, had, mu, tau separately; nuclei per nucleon via `get_nucleus_A`); `get/set_energy_production_threshold` (default 1 MeV) sets the PROPOSAL emCut -> largest table value <= threshold (`ProposalProcessBase.inl:28-47`) |
| Thinning | `THIN EFRCTHN WMAX RMAX` (defaults 1e-4, 1e30, 0), `THINH`/`THINEM` ratios, `MTHINH` (up to 6 modes), `THIN2`/`THINMAX`; also **radial thinning** with p ~ (r/RMAX)^4. All of this is compile-time: the binary used here has **no** `THIN` (banner `THINNING IS ACTIVE` absent), so thinning is unavailable there | `EMThinning(threshold = eps*E0, maxWeight, eraseParticles)`: only 1->2 vertices with an EM projectile and two EM secondaries; Hillas thinning if both weight factors fit, else statistical thinning with clipped weights (`EMThinning.inl`); `--multithin` keeps weight-0 particles |
| Low-energy EM loss | **discarding**: survival-probability estimate to reach the next observation level; suppressed when `THIN`/Cherenkov/profiles are on (guide 7.2.1) | none |
| NKG | `NKG` (51461): analytic subshowers, s = 3T/X0 / (T/X0 + 2 ln(E/Ec)), Ec = 82 MeV, X0 = 37.1 g/cm^2, threshold correction K, 100 g/cm^2 steps, 80-point radial grid, `RADNKG`; no LPM; incompatible with `CURVED` | **absent** (only the separate 1-D `CONEX` module, `corsika/modules/conex/`, is a hybrid analytical/MC option) |
| Cherenkov | `CERENK` (76429): per-step, `CERSIZ`-bunched photons, beta > 1/n, wavelength band `WAVLGL/WAVLGU`, `CEFFIC` absorption, only downward-going particles, lowest observation level | `corsika::cherenkov::CherenkovProcess`: production from tracked steps, wavelength range, group/phase dispersion, absorption table, telescope/ground/shower projection, curved-ray table + exact DOPRI5 tracer |

---

## 4. LPM in detail (same physics regime, different implementation)

**C7** (`corsika.F:46450-46540`, `SUBROUTINE LPMEFFECT(E0,E1,E2,ALT,FPAIR,FPASS)`):

```
SSQ = CONLPM * E0 / (E1*E2*RHOF(ALT))       ! Migdal Eq. 47, density dependent
if SSQ < 1:                                 ! LPM regime
   XI  = 2                    if SSQ < S1SQLPM      (Eq. 58)
   XI  = 1 - FOVERZLOG*ln(SSQ) otherwise
   S   = sqrt(SSQ/XI)
   GLPM, PHII from Migdal Eq. 46/47 (two branches at S = 0.1)
   F   = XI*(E0^2*(GLPM+2*PHII) + PHII*4*E1*E2) / (3*E0^2 + 4*E1*E2)
   FPASS = (RD(1) > F)                      ! rejection
```

- LPM is selected at **code-extraction/compile time**, not by an input keyword (the
  C7 keyword parser has only `THIN` at `corsika.F:12785`; there is no `LPM` branch).
  The call structure (`corsika.F:45024-45060`) is:

  ```
  #if __THIN__                                  -> CALL BREMSLPM
  #else
  #if __LPM__ || __PARALLEL__ || __MULTITHIN__   -> CALL BREMSLPM
  #else                                          -> CALL BREMS
  ```

  so any build with one of those options applies LPM to **every** EM brems/pair
  interaction; the plain build never does. The `NKG` option has no LPM at all.
- The binary used here prints `LPM_EFFECT IS ACTIVE` and contains `bremslpm_` /
  `pairlpm_` symbols (while `THINNING IS ACTIVE` is absent), i.e. it was built with
  `LPM`/`PARALLEL` and LPM is **on**.
- Uses the local air density `RHOF(ALT)` (barometric profile).

**C8** (`InteractionModel.hpp:57-90`, `InteractionModel.inl:198-262`):

- `LPM_calculator` builds, for the interaction types present,
  `PROPOSAL::crosssection::PhotoPairLPM`, `BremsLPM`, `EpairLPM`
  (on the *default* parametrizations `PhotoPairKochMotz`,
  `BremsElectronScreening`).
- After a brems/pair/epair interaction is sampled, `CheckForLPM` computes
  `suppression_factor` (arguments `x`, `v`, `rho`, `beta`, `xi` as appropriate)
  and applies **rejection sampling**: the interaction is rejected when
  `rnd > suppression_factor`.
- `density_correction = rho_local / rho_baseline` -- important in a stratified
  atmosphere, and it makes the treatment correct layer by layer.
- Consequences: always on, no user flag; same physical regime, different
  (PROPOSAL) implementation and different density handling.

---

## 5. Cut and threshold bookkeeping

| Concept | C7 | C8 |
|---|---|---|
| Tracking cut | `ECUTS` = **kinetic** energy [GeV], one value per species (had, mu, e, gamma); hadrons per nucleon | `ParticleCut` = kinetic energy, per species; separate e/gamma/had/mu/tau (hadrons per nucleon) |
| Detector-level default | 0.3 / 0.3 / 0.003 / 0.003 GeV **kinetic** (had, mu, e, gamma); EGS4 internally uses `ECUT = E_kin + m_e` for e+/- | `c8_air_shower`: 0.5 MeV (e/gamma), 0.3 GeV (had/mu/tau) **kinetic**; `muon_cherenkov_3d`: 15 MeV |
| Stochastic/continuous split | fixed absolute cutoffs: EGS4 `ECUT`/`AE` for e+/- and `PCUT`/`AP` for photons, plus the energy threshold of the tabulated data (`EGSDAT6` low-energy threshold 0.05-3 MeV) | `min(E*v_cut, e_cut)` (`EnergyCutSettings.h:42-48`): `v_cut = 0.01` for brems/pair/triplet, `v_cut = 1` for ionization (`ProposalProcessBase.hpp:71-73`); `e_cut` = PROPOSAL table value derived from the production threshold |
| Secondary production threshold | implicit in the EGS4 data set | `set_energy_production_threshold(code, E)` -- default 1 MeV; the apps set it to `min(emcut, hadcut, mucut, taucut)` |
| Below-cut energy | energy deposit into the environment | removed by `ParticleCut`, energy routed to the writer (e.g. `EnergyLossWriter`) |

**Practical mapping.** `ECUTS` are kinetic energies, so they map **1:1** onto the C8
flags -- no mass subtraction is needed:

```
ECUTS  Eh  Emu  Ee  Egamma   ->   --hadcut Eh --mucut Emu --emcut Ee
```

(`Ee` and `Egamma` must be equal because the C8 apps pass one `emcut` to both the
electron and the photon threshold; `ParticleCut` itself accepts two separate values.)
Example: `ECUTS .3 .3 .003 .003` -> `--hadcut 0.3 --mucut 0.3 --emcut 0.003`.

Only *inside* EGS4 is the rest mass added: `ECUT = 1000*ELCUT(3) + m_e` MeV,
`PCUT = 1000*ELCUT(4)` MeV (`corsika.F`, EGS4 region, lines 1357/1359 relative to
~41000).

---

## 6. Thinning

**C7** (guide sections 4.55-4.58)

- `THIN EFRCTHN WMAX RMAX`, defaults `1.E-4, 1.E30, 0.`; active below eps*E0 per
  species; weight limit `WMAX` (no thinning above it).
- `THINH` / `THINEM` (`THINRAT`, `WEITRAT`) decouple hadronic and EM
  thresholds/weights via the ratios `eps_em/eps_had` and `w_em/w_had`.
- `MTHINH` (MULTITHIN): up to 6 simultaneous thinning modes with individual
  `EFRCTHN, WMAX, THINRAT, WEITRAT`.
- `THIN2` (`THINMAX`): "all particles at maximum weight", small
  energy-conservation violation.
- `RMAX`: radial thinning, survival probability `(r/RMAX)^4` -- particle output only.
- Enabling `THIN` **also switches on LPM**.

**C8** (`corsika/modules/thinning/EMThinning.hpp`, `corsika/detail/modules/thinning/EMThinning.inl`)

- `EMThinning(threshold, maxWeight, eraseParticles)`; applies only when the
  projectile is EM (`is_em`: e-, e+, gamma -- `ParticleProperties.hpp:153`) and the
  vertex has exactly two EM secondaries; only below `threshold`.
- Hillas thinning if both `f1 = 1/p1`, `f2 = 1/p2` fit inside
  `fMax = maxWeight/parentWeight`; otherwise statistical thinning with clipped
  weights.
- No radial thinning, no per-species ratios, effectively one weight level;
  `--multithin` merely keeps weight-0 particles on the stack.

---

## 7. Energy-loss / tracking numerics

| | C7 | C8 |
|---|---|---|
| Continuous loss integration | analytic Bethe-Bloch with k1, k2 for dry air (muons/hadrons); EGS4 tables for e+/- | PROPOSAL `displacement` integral solved exactly for a target energy (`SolveTrackIntegral`) and inverted for the step limit (`UpperLimitTrackIntegral`), i.e. **grammage-based** |
| Step-size control | `STEPFC` (`STEPFC 1.0`) scales the EM multiple-scattering step; field deflection clamped at 11.5 deg | `getMaxStepLength` limits the continuous loss to <=10 % of the energy and to the propagation threshold (`ContinuousProcess.inl:164-196`); tracking limits the deflection angle |
| Medium model | built-in 5-layer parameterizations (`BOUND`, `RHOF`) or, with the **ATMEXT** compile option, a tabulated MODTRAN/user atmosphere; optional `CURVED`/`SLANT`/`UPWARD` geometry. The binary used here has ATMEXT + CURVED + UPWARD compiled | arbitrary 3-D geometry/medium via `IMediumModel`, `getIntegratedGrammage`, `getArclengthFromGrammage` |
| Cross sections | air tables (PEGS/EGSDAT) | built per medium from the actual `NuclearComposition` (`ProposalProcessBase.inl:50-70`) |

---

## 8. Features present on only one side

**Only in CORSIKA 7**

- EGS4 engine and the `NKG` analytic option.
- `PRESAMPLING` and `PRESHOWER 2.0` (compile-time; **absent** from the binary used here).
- `STEPFC`, `THINMAX`/`THIN2`, `RMAX` radial thinning, `MULTITHIN` weight bookkeeping (compile-time; the `THIN` family is **absent** here).
- Observation-level EM discarding.
- Energy-indexed `EGSDAT6` cross-section data sets.
- Built-in photonuclear resonance model (no external interaction model needed below 3 GeV).
- Pressure/saturation correction of the Sternheimer ionization loss.
- tau+/tau- transport, but only with the `TAULEP` option (needs TAUOLA; absent here).

**Only in CORSIKA 8**

- tau+/tau- transport unconditionally.
- LPM built in and always applied, with local-density correction.
- PROPOSAL cross sections per material and composition (not restricted to air).
- `EpairForElectronPositron` (triplet production) for e+/-.
- Moliere multiple scattering for e+/-, mu+/- **and** tau+/-.
- Composable processes and writers; per-process step control.
- Exact curved-ray Cherenkov propagation with absorption tables.
- Pluggable hadronic models in the photonuclear branch (SOPHIA + HE model, configurable threshold).

---

## 9. Recipe for comparable C7 / C8 EM runs

1. **Same hadronic model** -- careful: this C7 installation compiles **SIBYLL 2.3e**
   (`src/Makefile.am` lists only `sibyll2.3e.f`/`sibyll2.3e-star.f`; the binary banner
   reads `S I B Y L L  2.3e`), not 2.3d. C8 `main` only has 2.3d, so an exact match
   needs the upstream `sibyll_23e` branch. Otherwise expect a model-level difference.
2. **Same photonuclear switch** -- C7 uses ~80 GeV (physics guide 7.2.1; no literal
   constant could be located in `corsika.F`); C8: `-T 80` (default 79.4 GeV).
3. **Same atmosphere** -- both use the 4-column table `Alt[km] rho thick n-1`, but
   C7 reaches it only through the **ATMEXT** compile option: `ATMOSPHERE i T`
   (MODTRAN models, `i = 6` -> `atmprof6.dat`) or `ATMA/ATMB/ATMC/ATMLAY` for
   `ATMOD 0/10`. `ATMOD n` alone selects a **built-in** parameterization (n = 17 is
   Keilhauer US-Std) and takes no file. C8: `--atmosphere-file`. Note C7 heights are
   in cm (`OBSLEV`), C8 in m.
4. **Map cuts 1:1** -- `ECUTS` are kinetic, like the C8 flags:
   `--hadcut ECUTS(1) --mucut ECUTS(2) --emcut ECUTS(3)`, with `ECUTS(4)` (gamma)
   = `ECUTS(3)` unless the C8 app is extended with a separate photon cut.
   Do **not** subtract rest masses.
5. **LPM** -- *nothing to do on the C7 side*: `LPM` is not an input keyword (parser has
   only `THIN`, `corsika.F:12785`); it is a compile-time option, and the binary used
   here already has it (`LPM_EFFECT IS ACTIVE`, `bremslpm_`/`pairlpm_`). Only a C7
   build without `LPM`/`THIN`/`PARALLEL`/`MULTITHIN` would lack LPM.
6. **Thinning** -- only meaningful if the C7 binary was compiled with `THIN`: C7
   `THIN eps W` <-> C8 `--emthin eps --max-weight W`. The binary used here has **no**
   `THIN`, so C7 cannot thin at all; keep C8 thinning off (`--emthin 0`) for
   comparability. Note C8 thinning acts only on 1->2 EM vertices.
7. **Expect residuals of a few % in N_e** even then, from: C7's observation-level
   discarding (3-5 % at 1e15 eV; only off with THIN/Cherenkov/profiles), the
   stochastic/continuous split (absolute EGS4 cutoffs vs PROPOSAL
   `min(E*v_cut, e_cut)`, relevant below ~1 GeV), different cross-section
   parametrizations, Moliere implementation and step control, and the geometry
   (C7: curved/ATMEXT table in this build; C8: 3-D medium).
8. **Energy-budget cross-check** -- both codes print a line like
   `total energy budget (GeV): ... dEdX=... ground=...`; a mismatch there indicates
   a cut/threshold mapping problem before looking at N_e.
9. **Dispersion / Cherenkov wavelength** -- the C7 binary used here has `CERWLEN`
   (banner `WITH WAVELENGTH DEPENDENCE`), so C7 *does* apply
   `0.967 + 0.033*(400/lambda)^2.5` (with the maximum over the band for the emission
   test, `corsika.F:76626`/`76909`). Do **not** use `--disable-dispersion` to match
   C7; note that C8 additionally applies a group-index term `0.1155*(...)` that C7
   lacks, which shows up as small timing differences.
10. **RNG streams** -- C7 uses three seeds (`SEED` for hadronic / EGS4 / Cherenkov),
    C8 a single `--seed`; no event-by-event match is possible, only statistical
    agreement.

---

## 10. Verification notes (how each statement was established)

- C7 dispatch and subroutine inventory: `grep -n '^ *SUBROUTINE' src/corsika.F`;
  `EM` at 15592 with `IF (FNKG) CALL NKG` (15688) and `IF (FEGS) CALL EGS4` (15692);
  all routine line numbers from the same grep.
- C7 cuts: `ELCUT(1..4) = 0.3/0.3/0.003/0.003` at `corsika.F:11075-11078`;
  `ECUTS` parsing at `12165-12168`. **They are kinetic energies**: header comment
  `ECUTS 4F KINETIC ENERGY CUTS FOR HADRONS, MUONS, ELECTRONS AND GAMMAS IN GEV`
  (`corsika.F:245-246`); electron test `IF (EKIN .LE. ELCUT(3))`, muon
  `E(NP)-PRRMMU > ELCUT(2)*1000`, hadron `ENUCL-AMASS > ELCUT(1)*1000` with
  `ELCUT(1)*NINT(A)` for nuclei; EGS4 conversion
  `ECUT(IRL) = 1000*ELCUT(3)+PRM`, `PCUT(IRL) = 1000*ELCUT(4)`.
- C8 hadron cut per nucleon: `ParticleCut.inl:81-82` divides by `get_nucleus_A(pid)`.
- C7 LPM: `corsika.F:46450-46540` (`CONLPM`, `S1SQLPM`, `FOVERZLOG`, Migdal
  branches, rejection). Compile-time gating: `corsika.F:45024-45060`
  (`#if __THIN__` / `#if __LPM__||__PARALLEL__||__MULTITHIN__` -> `BREMSLPM`, else
  `BREMS`); no `LPM` branch in the keyword parser (`THIN` at `12785`).
- C7 reference-index dispersion: `corsika.F:76626` (`ETCMAX`) and `76909`
  (`ETACOR`), guarded by `__CERWLEN__`.
- C7 compile options of the binary used here: banner strings and symbols listed in
  section 2.3 (probed with `strings -a` / `nm` on
  `run/corsika78010Linux_SIBYLL_urqmd_inclined`); SIBYLL version from
  `src/Makefile.am` (`sibyll2.3e.f`) and the binary banner.
- C7 ATMEXT atmosphere functions: `bernlohr/atmo.c` (`heighx_` returns
  `top_of_atmosphere` for thickness 0, `hmax = 120e5` cm).
- C8 stochastic/continuous threshold: PROPOSAL `EnergyCutSettings.h:42-48`
  ("the lower from `E*v_cut` and `e_cut`"); C8's choices
  `v_cut = 0.01` (brems/pair) and `v_cut = 1` (ionization) in
  `ProposalProcessBase.hpp:57-205`.
- C7 EM/NKG description and options: `doc/CORSIKA_PHYSICS.pdf` sections 3.1-3.2,
  7.1-7.2; `doc/CORSIKA_GUIDE7.8010.pdf` sections 3.3, 3.4.1, 4.55-4.58
  (extracted with `pdftotext -layout`).
- C8 process set: `corsika/modules/proposal/ProposalProcessBase.hpp:57-219`;
  `v_cut` and table grid: lines 32-40; emCut selection:
  `ProposalProcessBase.inl:28-47`.
- C8 LPM: `corsika/modules/proposal/InteractionModel.hpp:57-90`,
  `corsika/detail/modules/proposal/InteractionModel.inl:198-262`.
- C8 continuous/scattering: `corsika/detail/modules/proposal/ContinuousProcess.inl:21-196`.
- C8 thinning: `corsika/modules/thinning/EMThinning.hpp`,
  `corsika/detail/modules/thinning/EMThinning.inl`.
- C8 cuts: `corsika/modules/ParticleCut.hpp`; production threshold default 1 MeV:
  `corsika/framework/core/ParticleProperties.hpp:59-64`.
- PROPOSAL version: `~/.conan2/p/b/propo*/p/include/PROPOSAL/version.h` -> 7.6.2;
  parametrization headers under `PROPOSAL/crosssection/parametrization/`.

---

## 11. Open points worth checking numerically later

- Size of the N_e offset between C7-EGS4 (discarding on/off) and C8 at identical
  kinetic cuts, at 1e15 eV and 1e17 eV.
- LPM: both codes apply it here, so compare the two implementations
  (Migdal rejection with `RHOF(ALT)` vs PROPOSAL suppression factors with
  `rho_local/rho_baseline`) on X_max above 1e17 eV -- the question is the size of the
  implementation difference, not presence/absence.
- Low-energy stochastic/continuous difference: for E below ~`e_cut/v_cut` (~1 GeV with
  `e_cut` = 10 MeV) C8's threshold is `E*v_cut` while EGS4 uses fixed `AE`/`AP`;
  quantify the effect on electron number, arrival times and Cherenkov light (relevant
  for `muon_cherenkov_3d`).
- How much of any residual N_e offset comes from this split and from C7's EM
  discarding, rather than from the cut values themselves (the cut values map 1:1, so
  they are not the cause).
- Hadronic-model mismatch: C7 here is SIBYLL 2.3e, C8 main is 2.3d; quantify (or
  remove by using the `sibyll_23e` branch) for hadron primaries.


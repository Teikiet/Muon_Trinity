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
| 3 | **Cut semantics**: both codes cut on **kinetic** energy, but C7 uses one `ECUTS`/`ELCUT` value per species (had, mu, e, gamma) with 4 values only, while C8's `ParticleCut` takes separate cuts for e, gamma, had, mu and tau; C8 additionally splits stochastic/continuous at `v_cut = 1 %` | Values map **1:1** for the four C7 species; the residual difference is the stochastic/continuous split and the missing tau slot in C7 |
| 4 | **LPM**: C7 optional (only with `LPM`/`THIN`/`MULTITHIN`/`PARALLEL`), Migdal formula, rejection sampling; C8 **always on**, via PROPOSAL `BremsLPM`/`EpairLPM`/`PhotoPairLPM`, rejection sampling with a **local-density correction** | At >=1e17 eV C8 is systematically more suppressed than default C7 |
| 5 | C7 **discards** low-energy EM particles with negligible chance to reach the observation level (3--5 % N_e at 1e15 eV; switched off for THIN/Cherenkov/profiles); C8 has **no such mechanism** | C8 N_e is unbiased but a few % higher than C7-EGS4 at equal cuts, at higher CPU cost |
| 6 | **delta-rays**: C7 samples Moeller/Bhabha at every energy above the cut; C8 only above `v_cut = 1 %`, below that continuous | Different low-energy electron track-length bookkeeping (matters for timing and Cherenkov) |
| 7 | C7 has no tau transport; C8 propagates tau+/tau- through PROPOSAL | New physics channel in C8 |
| 8 | C7 has `PRESAMPLING`, `PRESHOWER`, radial thinning (`RMAX`), `STEPFC`, `THINMAX`; C8 has none of these | Not 1:1 portable |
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
 |       region index IR via -BOUND(K)        5-layer atmosphere slabs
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

---

## 3. Process-by-process mapping

| Physics process | CORSIKA 7 (routine @ line) | CORSIKA 8 (PROPOSAL parametrization) |
|---|---|---|
| gamma -> e+e- | `PAIR` (47151) / `PAIRLPM` (47149), EGS4 tables | `PhotoPairKochMotz` |
| gamma Compton | `COMPT` (41635) | `ComptonKleinNishina` |
| gamma photoelectric | `PHOTO` (47291) | `PhotoeffectSauter` |
| gamma -> mu+mu- | inside EGS4 pair with me -> m_mu, sigma -> (me/m_mu)^2 sigma_ee (11.4 microbarn above 1 TeV), physics guide 7.2.1 | `PhotoMuPairBurkhardtKelnerKokoulin` |
| gamma-nucleus | custom: resonances 0.32/0.72/1.03 GeV + continuum, sigma_gamma_p = 73.7 s^0.073 + 191.7/s^0.602 microbarn, air x A^0.91 = 11.44; 1pi/2pi/Dalitz; HDPM between 3 and 80 GeV; HE model >80 GeV (pi0/eta, or pi+ for SIBYLL) | `PhotoproductionHeckC7Shadowing` (same C7 parametrization) + `HadronicPhotonModel`: photon -> hadrons, LE model below / HE model above `-T` (default 79.4 GeV) |
| e+/- bremsstrahlung | `BREMS` (41462) / `BREMSLPM` (41460) | `BremsElectronScreening` |
| e+/- Moeller / Bhabha (delta-rays) | `MOLLER` (46541), `BHABHA` (41363) -- discrete at all fractions above cut | `IonizBergerSeltzerMoller` / `IonizBergerSeltzerBhabha` -- **discrete only above v_cut = 1 %** |
| e+ annihilation in flight | `ANNIH` (41133) | `AnnihilationHeitler` |
| e+/- -> e+e-e+e- (triplet) | not treated in C7 EGS4 | `EpairForElectronPositron` |
| e+/-, mu+/- ionization | EGS4 dE/dx tables with modified Sternheimer pressure dependence: dE/dx = (61.14 + 5.58 ln E) MeV/X0, saturated at (86.65 + 8e-6 h) MeV/X0; C7 Bethe-Bloch (k1 = 0.153287 MeV g^-1 cm^2, k2 = 9.386417) for hadrons/muons | continuous: `IonizBetheBlochRossi` (mu, tau), `IonizBergerSeltzerMoller/Bhabha` (e+/-), hadrons `BetheBlochPDG`; numerically integrated with `displacement->SolveTrackIntegral / UpperLimitTrackIntegral` |
| mu brems / mu pair / mu photonuclear | `MUBREM` (22569), `MUPAIR` (46765), `MUNUCL` (23331) | `BremsKelnerKokoulinPetrukhin`, `EpairKelnerKokoulinPetrukhin`, `PhotoAbramowiczLevinLevyMaor97` + `ShadowButkevichMikheyev` |
| tau EM | -- (tau not transported) | same electron/muon-style set for `TauMinusDef`/`TauPlusDef` |
| Multiple scattering | `MSCAT` (46643): Moliere (GEANT3 algorithm) or Gaussian, **muons only**, once per step at the mid-point; electrons inside EGS4 | `PROPOSAL::multiple_scattering` with `MultipleScatteringType::MoliereInterpol`, applied **every continuous step for every charged tracked particle**, sampled via `CalculateScatteringAngle2D`, applied as `step.add_dU()` (direction change, **no displacement**) -- `ContinuousProcess.inl:35,62-118,143` |
| Magnetic deflection | all charged particles; electron step clamped to **11.5 deg** per step (small-angle approximation limit) | `TrackingLeapFrogCurved/Straight` use `getMagneticField(position)`; step clamped by `--max-deflection-angle` (0.2 rad default) |
| LPM | `LPMEFFECT` (46450): Migdal Eqs. 46/47/58/60/61/63 with `CONLPM = 3.5156e7`, `S1SQLPM = 1.0797e-8`, `FOVERZLOG = 5.4514e-2`, air density `RHOF(ALT)`; rejection sampling; applied to `BREMSLPM`/`PAIRLPM` only | `LPM_calculator` = {`PhotoPairLPM`, `BremsLPM`, `EpairLPM`}; `CheckForLPM` samples `rnd > suppression_factor` -> reject; suppression computed with **density correction = rho_local/rho_baseline** (`InteractionModel.inl:205-262`) |
| Cuts | `ECUTS` -> `ELCUT(1..4)` = had, mu, e, gamma, all **kinetic** [GeV] (header comment `corsika.F:245-246`); defaults **0.3, 0.3, 0.003, 0.003** (`corsika.F:11075-11078`, card at `12165-12168`); hadrons are cut per nucleon (`ELCUT(1)*A`), and EGS4 converts with `ECUT = 1000*ELCUT(3) + m_e`, `PCUT = 1000*ELCUT(4)` (i.e. it adds the rest mass internally) | `ParticleCut` on **kinetic** energy (e, gamma, had, mu, tau separately; nuclei per nucleon via `get_nucleus_A`); `get/set_energy_production_threshold` (default 1 MeV) sets the PROPOSAL emCut -> largest table value <= threshold (`ProposalProcessBase.inl:28-47`) |
| Thinning | `THIN EFRCTHN WMAX RMAX` (defaults 1e-4, 1e30, 0), `THINH`/`THINEM` ratios, `MTHINH` (up to 6 modes), `THIN2`/`THINMAX`; also **radial thinning** with p ~ (r/RMAX)^4 | `EMThinning(threshold = eps*E0, maxWeight, eraseParticles)`: only 1->2 vertices with an EM projectile and two EM secondaries; Hillas thinning if both weight factors fit, else statistical thinning with clipped weights (`EMThinning.inl`); `--multithin` keeps weight-0 particles |
| Low-energy EM loss | **discarding**: survival-probability estimate to reach the next observation level; suppressed when `THIN`/Cherenkov/profiles are on (guide 7.2.1) | none |
| NKG | `NKG` (51461): analytic subshowers, s = 3T/X0 / (T/X0 + 2 ln(E/Ec)), Ec = 82 MeV, X0 = 37.1 g/cm^2, threshold correction K, 100 g/cm^2 steps, 80-point radial grid, `RADNKG`; no LPM; incompatible with `CURVED` | **absent** (only the separate 1-D `CONEX` module, `corsika/modules/conex/`, is a hybrid analytical/MC option) |
| Cherenkov | `CERENK` (76429): per-step, `CERSIZ`-bunched photons, beta > 1/n, wavelength band `WAVLGL/WAVLGU`, `CEFFIC` absorption, only downward-going particles, lowest observation level | `corsika::cherenkov::CherenkovProcess`: production from tracked steps, wavelength range, group/phase dispersion, absorption table, telescope/ground/shower projection, curved-ray table + exact DOPRI5 tracer |

---

## 4. LPM in detail (largest physics difference at high energy)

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

- *Only active* with the `LPM`, `THIN`, `MULTITHIN` or `PARALLEL` options
  (guide section 3.3.2) -- i.e. a default C7 EGS4 run **without** thinning has no
  LPM. The `NKG` option has no LPM at all.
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
| Stochastic/continuous split | implicit in the EGS4 tables and the energy threshold of the tabulated data (`EGSDAT6` low-energy threshold 0.05-3 MeV) | explicit: `v_cut = 0.01` (relative loss) for brems/pair/ionization delta-rays; `emCut` from the table grid, derived from the production threshold |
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
| Medium model | 5-layer flat atmosphere (`BOUND`, `RHOF`) with optional `CURVED`/`SLANT` corrections | arbitrary 3-D geometry/medium via `IMediumModel`, `getIntegratedGrammage`, `getArclengthFromGrammage` |
| Cross sections | air tables (PEGS/EGSDAT) | built per medium from the actual `NuclearComposition` (`ProposalProcessBase.inl:50-70`) |

---

## 8. Features present on only one side

**Only in CORSIKA 7**

- EGS4 engine and the `NKG` analytic option.
- `PRESAMPLING` and `PRESHOWER 2.0`.
- `STEPFC`, `THINMAX`/`THIN2`, `RMAX` radial thinning, `MULTITHIN` weight bookkeeping.
- Observation-level EM discarding.
- Energy-indexed `EGSDAT6` cross-section data sets.
- Built-in photonuclear resonance model (no external interaction model needed below 3 GeV).
- Pressure/saturation correction of the Sternheimer ionization loss.

**Only in CORSIKA 8**

- tau+/tau- transport.
- LPM always on, with local-density correction.
- PROPOSAL cross sections per material and composition (not restricted to air).
- `EpairForElectronPositron` (triplet production) for e+/-.
- Moliere multiple scattering for e+/-, mu+/- **and** tau+/-.
- Composable processes and writers; per-process step control.
- Exact curved-ray Cherenkov propagation with dispersion and absorption tables.
- Pluggable hadronic models in the photonuclear branch (SOPHIA + HE model, configurable threshold).

---

## 9. Recipe for comparable C7 / C8 EM runs

1. **Same hadronic model** -- C7: `SIBYLL 2.3d` (note: this C7 installation even
   ships `sibyll2.3e.f` and `sibyll2.3e-star.f`); C8: `-M SIBYLL-2.3d`.
2. **Same photonuclear switch** -- C7 hard-codes 80 GeV; C8: `-T 80`
   (default 79.4 GeV).
3. **Same atmosphere** -- both read 4-column tables `Alt[km] rho thick n-1`; pass
   the same file to C7 (`ATMOD`) and C8 (`--atmosphere-file`). Note C7 heights are
   in cm (`OBSLEV`), C8 in m.
4. **Map cuts 1:1** -- `ECUTS` are kinetic, like the C8 flags:
   `--hadcut ECUTS(1) --mucut ECUTS(2) --emcut ECUTS(3)`, with `ECUTS(4)` (gamma)
   = `ECUTS(3)` unless the C8 app is extended with a separate photon cut.
   Do **not** subtract rest masses.
5. **LPM** -- add `LPM T` to the C7 card (otherwise C7 has no LPM and will diverge
   from C8 above ~1e17 eV).
6. **Thinning** -- if used: C7 `THIN eps W` <-> C8 `--emthin eps --max-weight W`.
   Remember that C7's `THIN` also enables LPM and disables EM discarding, and that
   C8 thinning acts only on 1->2 EM vertices.
7. **Expect residuals of a few % in N_e** even then, from: delta-ray treatment
   (C7 discrete Moeller/Bhabha at all fractions vs C8 1 % split), C7's
   observation-level discarding (3-5 % at 1e15 eV; only off with
   THIN/Cherenkov/profiles), the different stochastic/continuous split at the
   threshold, Moliere implementation and step control, and flat slabs vs 3-D
   medium.
8. **Energy-budget cross-check** -- both codes print a line like
   `total energy budget (GeV): ... dEdX=... ground=...`; a mismatch there indicates
   a cut/threshold mapping problem before looking at N_e.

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
  branches, rejection).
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
- Effect of C7's `LPM T` vs C8's always-on LPM on X_max above 1e17 eV.
- Qualitative impact of the delta-ray split (`v_cut = 1 %`) on electron arrival
  times / Cherenkov light, which matters for `muon_cherenkov_3d`.
- How much of any residual N_e offset comes from the stochastic/continuous split
  and from C7's EM discarding, rather than from the cut values themselves
  (the cut values map 1:1, so they are not the cause).


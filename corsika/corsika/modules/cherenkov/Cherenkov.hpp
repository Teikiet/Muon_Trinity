#pragma once

#include <corsika/framework/process/ContinuousProcess.hpp>
#include <corsika/framework/geometry/FourVector.hpp>
#include <corsika/framework/core/PhysicalUnits.hpp>
#include <corsika/framework/core/Logging.hpp>
#include <corsika/framework/core/ParticleProperties.hpp>
#include <corsika/framework/core/Step.hpp>
#include <corsika/media/ShowerAxis.hpp>
#include <corsika/modules/cherenkov/AtmosphericAbsorption.hpp>
#include <corsika/modules/cherenkov/CurvedRayTable.hpp>
#include <corsika/modules/cherenkov/PlaneRayTable.hpp>
#include <corsika/modules/cherenkov/CurvedAbsorptionTable.hpp>
#include <corsika/modules/cherenkov/RefractiveIndexTable.hpp>
#include <corsika/modules/cherenkov/Dopri5.hpp>
#include <corsika/modules/cherenkov/TangentPropagator.hpp>

#include <array>
#include <atomic>
#include <cstdio>
#include <cstdlib>
#include <functional>
#include <limits>
#include <memory>
#include <mutex>
#include <string>
#include <fstream>   // step-A A/B CSV (see enableTraceAB)
#include <utility>
#include <vector>

namespace corsika::cherenkov {

  // Projection mode for Cherenkov photons
  enum class ProjectionMode {
    Ground,      // Project to fixed ground z-plane (fails for horizontal showers)
    ShowerAxis,  // Project to plane perpendicular to shower axis
    Telescope    // Project to telescope surface perpendicular to shower axis with finite radius
  };

  /// Which integrator the exact tracers use.  RK4 is the default, the reference and the
  /// fallback: it is the integrator every acceptance test and every production number in
  /// diagnostics/phase1_geometry.md was measured with.  DOPRI5 is an opt-in adaptive
  /// 5(4) pair (see Dopri5.hpp); it is only eligible when the index is separable and the
  /// refractive-index table is valid, because its error control scales the optical-path
  /// component by f_group, which needs the separable decomposition.
  /// TANGENT is the Phase-4 regularised mode: the same ray, integrated in the
  /// turning-point variable (Phi, s, Sigma, v) with r = r_t + v^2.  It is opt-in and
  /// independent of DOPRI5: both are selected by this one switch.
  /// AUTO (Phase 4 step 2) is the production setting: the tangent mode is attempted
  /// first for every ray, and a REFUSAL falls back to DOPRI5 for that same ray.  It is
  /// selection per ray, not a mid-ray switch, because the regularised coordinate covers
  /// the whole path (v runs from negative, through the turning point, to positive), so a
  /// ray never needs two integrations; the safeguard that hysteresis would provide is
  /// the counted fallback instead.
  enum class TracerIntegrator { RK4, DOPRI5, TANGENT, AUTO };

  /// Per-run counters for the exact tracers (Phase 3).  Atomic: the photon loop is
  /// parallel.  `cappedSteps` counts accepted steps whose size was clipped by the
  /// configured maximum, i.e. steps where the controller wanted to go larger -- the
  /// direct measure of a restrictive cap.
  struct TracerStats {
    std::size_t accepted{};
    std::size_t rejected{};
    std::size_t fEvaluations{};
    std::size_t minStepFailures{};
    std::size_t cappedSteps{};
    std::size_t crossingIterations{};
    std::size_t dopriRays{};
    std::size_t rk4Rays{};
    std::size_t tangentRays{};        ///< Phase 4: rays served by the tangent mode
    std::size_t tangentUncertified{}; ///< ... refused (degenerate turning point, step
                                      ///< guard, above the atmosphere): never silent
    std::size_t tangentFallbacks{};   ///< AUTO: refused and re-traced by DOPRI5
    std::size_t impactRejections{};   ///< Phase 4 step 3: steps shortened for the hit budget
    std::size_t impactAccepted{};     ///< ... steps accepted under the impact criterion
    std::size_t impactUncertifiedSteps{}; ///< ... steps that could not meet the budget
    /// WHY the tangent solver refused, one entry per refusal site -- the aggregate
    /// tangentUncertified merges five causes, which is why "76 % refused" was not
    /// actionable.  Indices: 0 launch/normal degenerate, 1 plane behind, 2 radial ray,
    /// 3 p <= q(floor), 4 turning-radius bracket failed, 5 hit the ground first,
    /// 6 min-step failed, 7 step limit.
    std::size_t tangentRefuse[8]{};
    double hMin{0.0};
    double hMean{0.0};
    double hMax{0.0};
  };

  class CherenkovProcess : public corsika::ContinuousProcess<CherenkovProcess> {
    /// Uniform distribution for absorption survival draws
    std::uniform_real_distribution<double> absorptionUniform_{0.0, 1.0};
  public:
    // HitRecorder stores projected hit position (ground coords for Ground/Telescope modes,
    // shower-plane coords for ShowerAxis mode)
    using HitRecorder = std::function<void(
      double x_m,              // projected x coordinate
      double y_m,              // projected y coordinate
      double z_m,              // projected z coordinate
      double lambda_nm,        // wavelength
      double z_prod_m,         // production height
      double dir_x,            // photon direction x (projection coordinates)
      double dir_y,            // photon direction y (projection coordinates)
      double dir_z,            // photon direction z (projection coordinates)
      double dir_ground_x,     // photon direction x in ground coordinates
      double dir_ground_y,     // photon direction y in ground coordinates
      double dir_ground_z,     // photon direction z in ground coordinates
      double time_ns,          // arrival time
      double weight,           // bunch weight (number of photons this bunch represents)
      double n_prod,           // refractive index at production height
      double path_length_m,    // optical path length in meters
      int parent_pdg)>;        // PDG code of the emitting (parent) particle, e.g. +-13 mu,
                               // +-11 e, 22 photon

    /// Lightweight per-step profiling accumulators (diagnostics; off by default).
    struct ProfileAccumulators {
      double total_s{0.0};      // whole doContinuous()
      double production_s{0.0}; // photon-production integral + Poisson draw
      double bunchloop_s{0.0};  // per-bunch projection + timing + absorption + record
      double timing_s{0.0};     // atmospheric-delay computation (fast or segment loop)
      double recorder_s{0.0};   // HitRecorder call (e.g. CSV/eventio write)
      std::size_t ri_calls{0};  // refractiveIndexFunc_ calls
      std::size_t bunches{0};   // bunches generated
      std::size_t recorded{0};  // bunches handed to the recorder
    };

    // ---- step C: the plane crossing that lies BEHIND the launch state ---------
    // A photon cannot cross a plane that is behind it, so a crossing at tPlane <= 0 is a
    // hit ONLY when the launch state is (within kPlaneBackTolerance_m of) the plane
    // itself -- the numerical-tangency case of a launch-and-continue whose sphere impact
    // coincides with the dish plane.  Anything farther behind is REFUSED
    // (nPlaneRejected_) and the caller falls back to the exact plane tracer from the
    // emission, which is the correct answer for that ray.
    //
    // This is not hypothetical.  Measured on the 30 deg / telescope configuration
    // (1e7 GeV muon, 1500 m dish, E1e7_zen30): 64 137 of 66 829 launch-and-continue
    // calls (96 %) had the plane 0.5-870 m BEHIND the table's sphere impact (median
    // ~58 m, scaling as 0.58 * the off-axis distance), and the old code scored every one
    // of them as a hit at a stale position: 43 % of the photons then fell outside the
    // aperture (38 253 of 66 829 bunches recorded) and the survivors were displaced by up
    // to 1.5 km with arrival times late by up to 9.5 us.  The earlier "backward = 0 in
    // production" measurement was made on the EMISSION-launched route (where it is indeed
    // 0), not on the launch-and-continue route the comment was attached to.
    struct PlaneBackStats {
      std::size_t calls{};        ///< calls that reached the crossing test
      std::size_t backward{};     ///< tPlane <= 0 entered
      std::size_t nearZero{};     ///< ... and |tPlane| <= kPlaneBackTolerance_m: accepted
      std::size_t rejected{};     ///< ... and farther behind: REFUSED (not a hit)
      double minTPlane{};         ///< most negative tPlane seen [m] (+inf when none)
    };
    PlaneBackStats planeBackStats() const {
      PlaneBackStats s;
      s.calls = nPlaneCalls_.load();
      s.backward = nPlaneBack_.load();
      s.nearZero = nPlaneTangent_.load();
      s.minTPlane = planeMinT_.load();
      s.rejected = nPlaneRejected_.load();
      return s;
    }
    void resetPlaneBackStats() const {
      nPlaneCalls_ = 0; nPlaneBack_ = 0; nPlaneTangent_ = 0; nPlaneRejected_ = 0;
      planeMinT_ = std::numeric_limits<double>::infinity();
    }

    // ---- one-step plane propagation for the REFUSED backward cases -------------
    // When the telescope plane lies behind the table's sphere impact (the branch above),
    // the certified plane tracer refuses to continue and the photon takes the exact tracer
    // from its emission.  That is the dominant cost of a horizon-pointing run: at 88 deg,
    // 47 % of the gated photons are refused (up to 205 km behind), and the exact re-trace is
    // ~99 % of the tracer time.  `advanceStateToPlane` advances the SAME launch state to the
    // plane with one step of the tracers' own direction ODE, three orders of magnitude
    // cheaper, and every served step carries its own error estimate, checked against
    // `planeBackStepBudget_m_`.  Off by default (setPlaneBackStep) until the acceptance
    // gates pass; the exact tracer remains the answer for every refused step.
    /// Arrival-angle bins for the launch-state probe: <1e-3, <1e-2, <0.1, >=0.1.
    static constexpr int kProbeMuBins = 4;
    struct PlaneStepStats {
      std::size_t calls{};       ///< attempts made (refused backward cases seen)
      std::size_t served{};      ///< accepted: the step's error estimate was within budget
      std::size_t overBudget{};  ///< refused: error estimate > budget -> exact tracer
      std::size_t noRoot{};      ///< refused: no admissible crossing (no real root, or ahead)
      std::size_t degenerate{};  ///< refused: |n.u| ~ 0 or no curvature/plane information
      double maxErr_m{};         ///< worst ACCEPTED step error estimate [m]
      // ---- hybrid (certified backward continuation) + Phase A diagnostics ----------
      std::size_t hybridCalls{};     ///< reversed-integration attempts on a refused case
      std::size_t hybridServed{};    ///< ... answered by the certified integrator
      std::size_t hybridFailed{};    ///< ... refused by it (escaped / step limit / no hit)
      double hybridMaxWalk_m{};      ///< longest backward walk served [m]
      std::size_t diagRows{};        ///< refused photons A/B'd against the exact tracer
      std::size_t diagHybridOk{};    ///< ... on which the hybrid produced an impact
      std::size_t diagStepOk{};      ///< ... on which the one-step produced an impact
      double diagHybridMaxErr_m{};   ///< worst |impact_hybrid - impact_exact| [m]
      double diagStepMaxErr_m{};     ///< worst |impact_step - impact_exact| [m]
      double diagHybridErrSum_m{};   ///< sum of |impact_hybrid - impact_exact| [m] (mean)
      double diagStepErrSum_m{};     ///< sum of |impact_step - impact_exact| [m] (mean)
      double diagHybridMaxTime_ns{}; ///< worst |dT_hybrid - dT_exact| [ns]
      double diagStepMaxTime_ns{};   ///< worst |dT_step - dT_exact| [ns]
      std::size_t diagHybridOver5cm{}; ///< ... hybrid impacts off by more than 5 cm
      std::size_t diagStepOver5cm{};   ///< ... one-step impacts off by more than 5 cm
      std::size_t preCutFired{};       ///< refused a trace: crossing PROVABLY outside
      std::size_t preCutFalseCut{};    ///< fired but the exact impact WAS inside (must be 0)
      std::size_t refusedRouteDropped{}; ///< refused photons the exact tracer then dropped
      double preCutBoundMin_m{};     ///< smallest lower bound the pre-cut computed [m]
      double diagHybridMaxGeoErr_m{};    ///< worst |geometric_path_hybrid - exact| [m]
      double diagHybridOptErrSum_ns{};   ///< sum of |dT_hybrid - dT_exact| [ns] (mean)
      double diagHybridWorstWalk_m{};    ///< walk length of the worst-impact-error photon [m]
      double diagHybridGeoWorstWalk_m{}; ///< walk length of the worst-PATH-error photon [m]
      std::size_t diagAxial{};           ///< refused photons with |u.n| >= 0.99 (well conditioned)
      double diagAxialMaxErr_m{};        ///< worst hybrid impact error on that subset [m]
      double diagAxialMaxTime_ns{};      ///< worst hybrid time error on that subset [ns]
      // ---- Phase A2: WHERE the path error lives (table vs walk) -----------------------
      // A second exact trace per diag row, from the emission to a plane PARALLEL to the
      // telescope plane but through the table's own impact point.  Its crossing is the
      // table's state, so the 18.7 km is split into the table's stored path (hypothesis a:
      // the table's path is the wrong quantity) and our reversed walk's route
      // (hypothesis b: the walk takes a different route between the same two points).
      std::size_t probeOk{};              ///< rows where the parallel-plane probe ran
      double probeMaxPosErr_m{};          ///< worst |probe impact - table impact| (launch POSITION)
      double probeMaxDirErr_rad{};        ///< worst direction difference (launch DIRECTION)
      double probeMaxTablePathErr_m{};    ///< worst |exact path to X_t - table's own path|
      double probeTablePathErrSum_m{};    ///< signed sum -> mean and SIGN of the table's bias
      double probeMaxTableOptErr_ns{};    ///< ... the same for the optical path [ns]
      double probeMaxSegmentErr_m{};      ///< worst |exact X_t->plane - reversed walk|
      double probeSegmentErrSum_m{};      ///< signed sum -> mean and SIGN of the walk's bias
      double probeMaxSegmentOptErr_ns{};  ///< ... the same for the optical path [ns]
      double probeWorstWalk_m{};          ///< walk length of the worst segment error [m]
      double probeMaxTableChordDiff_m{};  ///< |table path - chord(emission, X_t)| (is it a chord?)
      double probeMaxExactChordDiff_m{};  ///< |exact path - the same chord| on the same ray
      double probePosErrSum_m{};          ///< sum of the launch POSITION error -> mean
      double probeDirErrSum_rad{};        ///< sum of the launch DIRECTION error -> mean
      /// The launch-state error against the arrival angle: 4 mu bins,
      /// [2e-4,1e-3) [1e-3,1e-2) [1e-2,0.1) [0.1,1].  A smooth degradation towards the
      /// horizon is a table-resolution/interpolation question (fixable); a flat profile is
      /// not.
      std::size_t probeMuRows[kProbeMuBins]{};   ///< rows per mu bin
      double probeMuMaxDirErr_rad[kProbeMuBins]{};  ///< worst launch direction error per bin
      double probeMuMaxPosErr_m[kProbeMuBins]{};    ///< worst launch position error per bin
      // ---- Phase A3: which leg is wrong -- the STATE or the INTEGRATOR? ---------------
      // The same leg (X_t -> telescope plane, walked backwards with -u) is integrated TWICE
      // on the same photon: once from the table's state (what the hybrid does) and once from
      // the EXACT state at the same point (which the A2 probe supplies).  The endpoints are
      // the same either way, so any length difference is the launch state's doing; if instead
      // the two agree, the earlier "walk error" was a mis-pairing and the leg integration is
      // consistent.
      std::size_t legOk{};               ///< probe-derived leg integrated successfully
      double legCtrlMaxErr_m{};          ///< |probe leg - exact stretch| (apparatus control)
      double legCtrlSum_m{};             ///< signed sum -> mean
      double legEndVsExactMaxErr_m{};    ///< |probe leg endpoint - exact plane crossing|
      double legVsHybridMaxErr_m{};      ///< |probe leg - hybrid leg| (state-only difference)
      double legVsHybridSum_m{};         ///< signed sum -> mean
      std::size_t legVsHybridOver1km{};  ///< ... of those, how many exceed 1 km
      double legWorstWalk_m{};           ///< walk length of the worst legVsHybrid photon
      // ---- Stage 0.2: the grid spacing a plane table would need ----------------------
      // The exact tracer is re-run from the emission with the direction nudged by +-delta
      // along two transverse axes; the change in the plane answer per radian is what a
      // table's grid spacing has to resolve.  Worst case over the real refused photons.
      std::size_t gradRows{};            ///< rows where the gradient was probed
      double gradDelta_rad{};            ///< the nudge used [rad]
      double gradMaxImpactPerRad_m{};    ///< worst |d(impact)/d(theta)| [m/rad]
      double gradMaxPathPerRad_m{};      ///< worst |d(path)/d(theta)| [m/rad]
      double gradMinImpactPerRad_m{};    ///< smallest non-zero (the spread matters too)
      double gradWorstWalk_m{};          ///< walk of the worst-impact-gradient photon
      // S0.1b: the same gradients, split by whether the EXACT crossing lands in the dish.
      // The accuracy window is ~1.2 % of the refused population and carries ~50 % of the
      // yield, so the in-window numbers are the ones the table has to live with.
      std::size_t gradInRows{};          ///< sampled photons whose exact crossing is in the dish
      std::size_t gradOutRows{};         ///< ... and outside it
      double gradInMaxImpactPerRad_m{};  ///< worst |d impact/d theta| INSIDE the aperture
      double gradInMaxPathPerRad_m{};    ///< worst |d path/d theta| INSIDE the aperture
      double gradOutMaxImpactPerRad_m{}; ///< ... outside
      double gradOutMaxPathPerRad_m{};   ///< ... outside
      double gradInMinImpactPerRad_m{};  ///< smallest in-window gradient (the spread)
      // ---- S0.3: can a compact representation reproduce the crossing? -----------------
      // The smallest useful table node is "state + tangent at two nodes".  The ray is
      // reconstructed as a cubic Hermite from the emission (state known, s=0) to the A2
      // probe's crossing (state from the exact tracer, s=probeGeo), the plane crossing is
      // SOLVED on that curve, and point and path are compared with the exact answers.
      std::size_t repOk{};               ///< rows where the representation was built
      double repMaxPointErr_m{};         ///< worst |reconstructed - exact crossing| [m]
      double repMaxPathErr_m{};          ///< worst |reconstructed - exact path| [m]
      double repInWindowMaxPointErr_m{}; ///< ... restricted to photons landing in the dish
      double repInWindowMaxPathErr_m{};  ///< ... restricted to photons landing in the dish
      std::size_t repFalseReject{};      ///< rejections that would have lost an in-dish photon
      double repMarginHeadroom_m{};      ///< worst margin left on an in-dish photon [m]
    };
    PlaneStepStats planeStepStats() const {
      PlaneStepStats s;
      s.calls = nPlaneStepCalls_.load();
      s.served = nPlaneStepServed_.load();
      s.overBudget = nPlaneStepOverBudget_.load();
      s.noRoot = nPlaneStepNoRoot_.load();
      s.degenerate = nPlaneStepDegenerate_.load();
      s.maxErr_m = planeStepMaxErr_.load();
      s.hybridCalls = nPlaneHybridCalls_.load();
      s.hybridServed = nPlaneHybridServed_.load();
      s.hybridFailed = nPlaneHybridFailed_.load();
      s.hybridMaxWalk_m = planeHybridMaxWalk_m_.load();
      s.diagRows = nPlaneDiagRows_.load();
      s.diagHybridOk = nPlaneDiagHybridOk_.load();
      s.diagStepOk = nPlaneDiagStepOk_.load();
      s.diagHybridMaxErr_m = planeDiagHybridMaxErr_m_.load();
      s.diagStepMaxErr_m = planeDiagStepMaxErr_m_.load();
      s.diagHybridErrSum_m = planeDiagHybridErrSum_m_.load();
      s.diagStepErrSum_m = planeDiagStepErrSum_m_.load();
      s.diagHybridMaxTime_ns = planeDiagHybridMaxTime_ns_.load();
      s.diagStepMaxTime_ns = planeDiagStepMaxTime_ns_.load();
      s.diagHybridOver5cm = nPlaneDiagHybridOver5cm_.load();
      s.diagStepOver5cm = nPlaneDiagStepOver5cm_.load();
      s.preCutFired = nPlanePreCutFired_.load();
      s.preCutFalseCut = nPlanePreCutFalseCut_.load();
      s.refusedRouteDropped = nPlaneRefusedRouteDropped_.load();
      s.preCutBoundMin_m = planePreCutBoundMin_m_.load();
      s.diagHybridMaxGeoErr_m = planeDiagHybridMaxGeoErr_m_.load();
      s.diagHybridOptErrSum_ns = planeDiagHybridOptErrSum_ns_.load();
      s.diagHybridWorstWalk_m = planeDiagHybridWorstWalk_m_.load();
      s.diagHybridGeoWorstWalk_m = planeDiagHybridGeoWorstWalk_m_.load();
      s.diagAxial = nPlaneDiagAxial_.load();
      s.diagAxialMaxErr_m = planeDiagAxialMaxErr_m_.load();
      s.diagAxialMaxTime_ns = planeDiagAxialMaxTime_ns_.load();
      s.probeOk = nPlaneDiagProbeOk_.load();
      s.probeMaxPosErr_m = planeDiagProbeMaxPosErr_m_.load();
      s.probeMaxDirErr_rad = planeDiagProbeMaxDirErr_rad_.load();
      s.probeMaxTablePathErr_m = planeDiagProbeMaxTablePathErr_m_.load();
      s.probeTablePathErrSum_m = planeDiagProbeTablePathErrSum_m_.load();
      s.probeMaxTableOptErr_ns = planeDiagProbeMaxTableOptErr_ns_.load();
      s.probeMaxSegmentErr_m = planeDiagProbeMaxSegmentErr_m_.load();
      s.probeSegmentErrSum_m = planeDiagProbeSegmentErrSum_m_.load();
      s.probeMaxSegmentOptErr_ns = planeDiagProbeMaxSegmentOptErr_ns_.load();
      s.probeWorstWalk_m = planeDiagProbeWorstWalk_m_.load();
      s.probeMaxTableChordDiff_m = planeDiagProbeMaxTableChordDiff_m_.load();
      s.probeMaxExactChordDiff_m = planeDiagProbeMaxExactChordDiff_m_.load();
      s.probePosErrSum_m = planeDiagProbePosErrSum_m_.load();
      s.probeDirErrSum_rad = planeDiagProbeDirErrSum_rad_.load();
      for (int i = 0; i < kProbeMuBins; ++i) {
        s.probeMuRows[i] = planeDiagProbeMuRows_[i].load();
        s.probeMuMaxDirErr_rad[i] = planeDiagProbeMuMaxDirErr_rad_[i].load();
        s.probeMuMaxPosErr_m[i] = planeDiagProbeMuMaxPosErr_m_[i].load();
      }
      s.legOk = nPlaneDiagLegOk_.load();
      s.legCtrlMaxErr_m = planeDiagLegCtrlMaxErr_m_.load();
      s.legCtrlSum_m = planeDiagLegCtrlSum_m_.load();
      s.legEndVsExactMaxErr_m = planeDiagLegEndVsExactMaxErr_m_.load();
      s.legVsHybridMaxErr_m = planeDiagLegVsHybridMaxErr_m_.load();
      s.legVsHybridSum_m = planeDiagLegVsHybridSum_m_.load();
      s.legVsHybridOver1km = nPlaneDiagLegVsHybridOver1km_.load();
      s.legWorstWalk_m = planeDiagLegWorstWalk_m_.load();
      s.gradRows = nPlaneGradRows_.load();
      s.gradDelta_rad = planeGradDelta_rad_;
      s.gradMaxImpactPerRad_m = planeGradMaxImpactPerRad_m_.load();
      s.gradMaxPathPerRad_m = planeGradMaxPathPerRad_m_.load();
      s.gradMinImpactPerRad_m = planeGradMinImpactPerRad_m_.load();
      s.gradWorstWalk_m = planeGradWorstWalk_m_.load();
      s.gradInRows = nPlaneGradInRows_.load();
      s.gradOutRows = nPlaneGradOutRows_.load();
      s.gradInMaxImpactPerRad_m = planeGradInMaxImpactPerRad_m_.load();
      s.gradInMaxPathPerRad_m = planeGradInMaxPathPerRad_m_.load();
      s.gradOutMaxImpactPerRad_m = planeGradOutMaxImpactPerRad_m_.load();
      s.gradOutMaxPathPerRad_m = planeGradOutMaxPathPerRad_m_.load();
      s.gradInMinImpactPerRad_m = planeGradInMinImpactPerRad_m_.load();
      s.repOk = nPlaneRepOk_.load();
      s.repMaxPointErr_m = planeRepMaxPointErr_m_.load();
      s.repMaxPathErr_m = planeRepMaxPathErr_m_.load();
      s.repInWindowMaxPointErr_m = planeRepInWindowMaxPointErr_m_.load();
      s.repInWindowMaxPathErr_m = planeRepInWindowMaxPathErr_m_.load();
      s.repFalseReject = nPlaneRepFalseReject_.load();
      s.repMarginHeadroom_m = planeRepMarginHeadroom_m_.load();
      return s;
    }
    /// Log-binned walk-length / in-plane-offset histogram of the REFUSED continuations.
    /// Bins: 1 m, 10 m, 100 m, 1 km, 3 km, 10 km, 30 km, 100 km, 300 km (and overflow).
    static constexpr int kPlaneHistBins = 9;
    struct PlaneHistStats {
      std::size_t walk[kPlaneHistBins]{};      ///< |t| (straight-line estimate) [m]
      std::size_t offset[kPlaneHistBins]{};    ///< in-plane offset of the sphere state [m]
      std::size_t preCutFired[kPlaneHistBins]{}; ///< of the above, pre-cut by walk bin
    };
    PlaneHistStats planeHistStats() const {
      PlaneHistStats s;
      for (int i = 0; i < kPlaneHistBins; ++i) {
        s.walk[i] = planeWalkHist_[i].load();
        s.offset[i] = planeOffsetHist_[i].load();
        s.preCutFired[i] = planePreCutFiredHist_[i].load();
      }
      return s;
    }
    void resetPlaneStepStats() const {
      nPlaneStepCalls_ = 0; nPlaneStepServed_ = 0; nPlaneStepOverBudget_ = 0;
      nPlaneStepNoRoot_ = 0; nPlaneStepDegenerate_ = 0; planeStepMaxErr_ = 0.0;
      nPlaneHybridCalls_ = 0; nPlaneHybridServed_ = 0; nPlaneHybridFailed_ = 0;
      planeHybridMaxWalk_m_ = 0.0;
      nPlaneDiagRows_ = 0; nPlaneDiagHybridOk_ = 0; nPlaneDiagStepOk_ = 0;
      nPlaneDiagHybridOver5cm_ = 0; nPlaneDiagStepOver5cm_ = 0;
      planeDiagHybridMaxErr_m_ = 0.0; planeDiagStepMaxErr_m_ = 0.0;
      planeDiagHybridMaxTime_ns_ = 0.0; planeDiagStepMaxTime_ns_ = 0.0;
      planeDiagHybridErrSum_m_ = 0.0; planeDiagStepErrSum_m_ = 0.0;
      nPlanePreCutFired_ = 0; nPlanePreCutFalseCut_ = 0; nPlaneRefusedRouteDropped_ = 0;
      planePreCutBoundMin_m_ = std::numeric_limits<double>::infinity();
      planeDiagHybridMaxGeoErr_m_ = 0.0;
      planeDiagHybridOptErrSum_ns_ = 0.0;
      planeDiagHybridWorstWalk_m_ = 0.0;
      planeDiagHybridGeoWorstWalk_m_ = 0.0;
      nPlaneDiagAxial_ = 0;
      planeDiagAxialMaxErr_m_ = 0.0;
      planeDiagAxialMaxTime_ns_ = 0.0;
      nPlaneDiagProbeOk_ = 0;
      planeDiagProbeMaxPosErr_m_ = 0.0;
      planeDiagProbeMaxDirErr_rad_ = 0.0;
      planeDiagProbeMaxTablePathErr_m_ = 0.0;
      planeDiagProbeTablePathErrSum_m_ = 0.0;
      planeDiagProbeMaxTableOptErr_ns_ = 0.0;
      planeDiagProbeMaxSegmentErr_m_ = 0.0;
      planeDiagProbeSegmentErrSum_m_ = 0.0;
      planeDiagProbeMaxSegmentOptErr_ns_ = 0.0;
      planeDiagProbeWorstWalk_m_ = 0.0;
      planeDiagProbeMaxTableChordDiff_m_ = 0.0;
      planeDiagProbeMaxExactChordDiff_m_ = 0.0;
      planeDiagProbePosErrSum_m_ = 0.0;
      planeDiagProbeDirErrSum_rad_ = 0.0;
      for (int i = 0; i < kProbeMuBins; ++i) {
        planeDiagProbeMuRows_[i] = 0;
        planeDiagProbeMuMaxDirErr_rad_[i] = 0.0;
        planeDiagProbeMuMaxPosErr_m_[i] = 0.0;
      }
      nPlaneDiagLegOk_ = 0;
      planeDiagLegCtrlMaxErr_m_ = 0.0;
      planeDiagLegCtrlSum_m_ = 0.0;
      planeDiagLegEndVsExactMaxErr_m_ = 0.0;
      planeDiagLegVsHybridMaxErr_m_ = 0.0;
      planeDiagLegVsHybridSum_m_ = 0.0;
      nPlaneDiagLegVsHybridOver1km_ = 0;
      planeDiagLegWorstWalk_m_ = 0.0;
      nPlaneGradRows_ = 0;
      planeGradMaxImpactPerRad_m_ = 0.0;
      planeGradMaxPathPerRad_m_ = 0.0;
      planeGradMinImpactPerRad_m_ = std::numeric_limits<double>::infinity();
      planeGradWorstWalk_m_ = 0.0;
      nPlaneGradInRows_ = 0;
      nPlaneGradOutRows_ = 0;
      planeGradInMaxImpactPerRad_m_ = 0.0;
      planeGradInMaxPathPerRad_m_ = 0.0;
      planeGradOutMaxImpactPerRad_m_ = 0.0;
      planeGradOutMaxPathPerRad_m_ = 0.0;
      planeGradInMinImpactPerRad_m_ = std::numeric_limits<double>::infinity();
      nPlaneRepOk_ = 0;
      planeRepMaxPointErr_m_ = 0.0;
      planeRepMaxPathErr_m_ = 0.0;
      planeRepInWindowMaxPointErr_m_ = 0.0;
      planeRepInWindowMaxPathErr_m_ = 0.0;
      nPlaneRepFalseReject_ = 0;
      planeRepMarginHeadroom_m_ = -std::numeric_limits<double>::infinity();
      for (int i = 0; i < kPlaneHistBins; ++i) {
        planeWalkHist_[i] = 0; planeOffsetHist_[i] = 0; planePreCutFiredHist_[i] = 0;
      }
    }
    /// What the refused backward cases are allowed to do (see planeStepStats()).
    ///   Off    -- nothing; the refused photon is re-traced exactly from its emission
    ///             (the default, and what --disable-cherenkov-curved-table produces).
    ///   Step   -- the one-step curvature-corrected propagation (advanceStateToPlane),
    ///             budget-gated by setPlaneBackStepBudget().
    ///   Hybrid -- seed the CERTIFIED integrator with the table's own sphere state and the
    ///             reversed direction (-u) and let it walk to the plane: no parabolic walk
    ///             approximation at all (see planeContinueBackwardFromTableState()).
    ///   Auto   -- the pre-cut first (planePreCutOutside(), a proved bound, no trace at
    ///             all), then Step, then Hybrid, then the exact tracer.
    ///   Diag   -- serve NOTHING (production behaviour is untouched, so the yield is
    ///             bit-identical by construction) but A/B the Hybrid and Step candidates
    ///             against the exact tracer that is running anyway, and fill the walk /
    ///             in-plane-offset histograms.  This is the measurement that decides
    ///             whether either method may ever answer.
    enum class PlaneBackMode { Off, Step, Hybrid, Auto, Diag };

    /// Enable the one-step plane propagation for refused backward continuations.
    void setPlaneBackStep(bool const on) {
      planeBackMode_ = on ? PlaneBackMode::Step : PlaneBackMode::Off;
    }
    bool planeBackStep() const { return planeBackMode_ == PlaneBackMode::Step; }
    void setPlaneBackMode(PlaneBackMode const m) { planeBackMode_ = m; }
    PlaneBackMode planeBackMode() const { return planeBackMode_; }
    /// True for the modes that may SERVE a refused continuation (Step/Hybrid/Auto); Diag
    /// only measures, Off does nothing.
    bool planeBackServing() const {
      return planeBackMode_ == PlaneBackMode::Step || planeBackMode_ == PlaneBackMode::Hybrid ||
             planeBackMode_ == PlaneBackMode::Auto;
    }

    // ---- Plan B, Stage 2: the telescope-PLANE table ---------------------------
    // The shell table above answers where a ray crosses the r = r_obs SPHERE; the
    // telescope needs its PLANE.  PlaneRayTable (its own header) tabulates the
    // plane answer directly, built from the same exact tracer this process uses.
    // Modes:
    //   Off  (default) -- nothing changes; the table is not even built.
    //   On             -- the table answers the crossing.  A photon it cannot
    //                     reconstruct (NoSolution / OutOfGrid) is re-traced
    //                     EXACTLY -- never the shell continuation, never a stale
    //                     or invented answer.  An "Outside" answer is a sound
    //                     rejection: the caller's aperture test cuts it.
    //   Diag           -- the table runs, every photon is compared with the exact
    //                     tracer, and NOTHING is served (production-identical by
    //                     construction).  This is where falseReject is measured;
    //                     it must stay 0.
    enum class PlaneTableMode { Off, On, Diag };
    void setPlaneTableMode(PlaneTableMode const m) { planeTableMode_ = m; }
    PlaneTableMode planeTableMode() const { return planeTableMode_; }

    /// Grid definition: nH nodes in h (above the OBSERVER's level) from h0 to hMax,
    /// nMu nodes in mu = |cos theta_arrival| from muMin to muMax.  Defaults are the
    /// span and resolution measured on the 88-93 deg telescope populations
    /// (corsika_band_test/stage1_2, stage1_3): 64 x 128 nodes over h in [0.2, 200] m
    /// and mu in [0.005, 0.15] -> 0.04 s to build, ~3 mm in-window accuracy.
    void setPlaneTableGrid(std::size_t const nH, std::size_t const nMu, double const hMax_m,
                           double const muMin, double const muMax) {
      if (nH >= 2 && nMu >= 2 && hMax_m > 0.0 && muMin > 0.0 && muMax > muMin) {
        planeGrid_.nH = nH;
        planeGrid_.nMu = nMu;
        planeGrid_.hMax_m = hMax_m;
        planeGrid_.muMin = muMin;
        planeGrid_.muMax = muMax;
      }
    }
    std::size_t planeTableNodes() const { return planeGrid_.nH * planeGrid_.nMu; }

    /// Stage 2b: the GRADED h axis.  `hBreak_m` ends the fine block (spacing `dhLo_m`,
    /// needed because the in-dish accuracy scales like dh^2), and above it the axis grows
    /// geometrically by `gradeRatio` per row out to the `setPlaneTableGrid` hMax, so one
    /// table can span the whole gated population (h up to ~120 km) without paying fine
    /// spacing where it is not needed.  Above `serveMaxH_m` a row is REJECT-ONLY (see
    /// PlaneRayTable::setServeMaxH), and a far row answers "Outside" only beyond
    /// aperture + margin + `rejectGate_m`, so a coarse far row can never drop a photon
    /// that the exact tracer would have recorded.  With `hBreak_m <= 0` the axis stays
    /// uniform and none of this changes anything (the Stage-2 behaviour).
    void setPlaneTableGrade(double const hBreak_m, double const dhLo_m,
                            double const gradeRatio, double const hMax_m,
                            double const serveMaxH_m, double const rejectGate_m) {
      if (hBreak_m >= 0.0 && hBreak_m < hMax_m) planeGrid_.hBreak_m = hBreak_m;
      if (hMax_m > planeGrid_.hMin_m) planeGrid_.hMax_m = hMax_m;
      if (dhLo_m > 0.0 && dhLo_m < hMax_m) planeGrid_.dhLo_m = dhLo_m;
      if (gradeRatio > 1.0 && gradeRatio <= 2.0) planeGrid_.gradeRatio = gradeRatio;
      if (serveMaxH_m > 0.0) planeGrid_.serveMaxH_m = serveMaxH_m;
      if (rejectGate_m >= 0.0) planeGrid_.rejectGate_m = rejectGate_m;
    }

    /// Stage 4: the graded mu axis (see PlaneGrid).  The fine block [muLo, muBreak] uses
    /// spacing dMuLo - the value that keeps the in-dish accuracy - and above muBreak the
    /// axis grows geometrically by muRatio out to the upper edge.  muLo must reach below
    /// the arrival angles a horizon-pointing telescope collects (measured: the bulk of the
    /// 90 deg refused population sat below 1e-3).
    void setPlaneTableMuAxis(double const muLo, double const muBreak, double const dMuLo,
                             double const muRatio) {
      if (muLo > 0.0 && muLo < planeGrid_.muMax) planeGrid_.muMin = muLo;
      if (muBreak > planeGrid_.muMin && muBreak < planeGrid_.muMax) planeGrid_.muBreak = muBreak;
      if (dMuLo > 0.0) planeGrid_.dMuLo = dMuLo;
      if (muRatio > 1.0 && muRatio <= 2.0) planeGrid_.muRatio = muRatio;
    }
    double planeTableServeMaxH() const { return planeGrid_.serveMaxH_m; }
    double planeTableRejectGate() const { return planeGrid_.rejectGate_m; }
    double planeTableHBreak() const { return planeGrid_.hBreak_m; }
    /// Stage 2b: see PlaneGrid::scanWindow.
    void setPlaneTableScanWindow(double const f) {
      if (f >= 1.0 && f <= 10.0) planeGrid_.scanWindow = f;
    }

    /// Stage 2b-0 census binning.  Most gated photons at 88 deg lie OUTSIDE the narrow
    /// 200 m h axis (89 % in the 88 deg/400 m run and in the full band) and Stage 2
    /// showed the payoff of this table is COVERAGE -- a photon the grid spans is cheap to
    /// REJECT, and that is where the 452 s of exact tracing lives.  These bins record
    /// where the refused photons actually are, so the graded axis is designed from the
    /// measured population instead of a guess.  Bin k holds
    /// kPlaneOGHEdgesM[k] <= h < kPlaneOGHEdgesM[k+1] (h in metres above the OBSERVER's
    /// level, the grid's own convention); h < 0 (rising emissions, which need their own
    /// axis) and h > 130 km go to their own counters, as does mu > 0.25.
    static constexpr int kPlaneOGHBins = 20;
    static constexpr double kPlaneOGHEdgesM[kPlaneOGHBins + 1] = {
        0.0,    100.0, 200.0,  300.0, 500.0, 700.0, 1000.0, 1500.0, 2000.0, 3000.0, 5000.0,
        7000.0, 1.0e4, 1.5e4,  2.0e4, 3.0e4, 5.0e4,  7.0e4,  1.0e5,  1.2e5,  1.3e5};
    static constexpr int kPlaneOGMuBins = 8;
    static constexpr double kPlaneOGMuEdges[kPlaneOGMuBins + 1] = {
        0.0, 0.02, 0.04, 0.06, 0.08, 0.10, 0.15, 0.20, 0.25};
    /// Stage 2b: how many NoSolution photons to log in full per run (see planeTableRoute).
    static constexpr std::size_t kPlaneNoSolLogMax = 20;

    /// What the plane table did (Stage 2 accounting).  Every refusal is routed to
    /// the exact tracer and counted, so a photon is never silently lost.
    struct PlaneTableStats {
      std::size_t calls{};             ///< photons offered to the table
      std::size_t served{};            ///< answered (Hit or Outside)
      std::size_t servedInDish{};      ///< ... of those, inside the aperture
      std::size_t rejectedOutside{};   ///< answered Outside (the caller's aperture cut)
      std::size_t refusedNoSolution{}; ///< no crossing on the reconstruction -> exact tracer
      std::size_t refusedOutOfGrid{};  ///< outside the tabulated domain -> exact tracer
      std::size_t diagRows{};          ///< diag: photons compared against the exact tracer
      std::size_t falseReject{};       ///< diag: said Outside, exact crossing INSIDE (must be 0)
      std::size_t falseServe{};        ///< diag: said Hit, exact crossing outside
      double maxResidual_m{};          ///< diag: worst |d impact| vs the exact crossing [m]
      double sumResidual_m{};          ///< diag: sum of those (for the mean)
      double maxPathResidual_m{};      ///< diag: worst |d geometric path| [m]
      std::size_t buildNodes{};
      std::size_t buildRefused{};
      double buildSeconds{};
      bool available{false};
      bool attempted{false};
      std::string unavailableReason;
      // ---- Stage 2b: the axis that was actually built, and the serving policy ----
      std::size_t gridHNodes{};       ///< h rows actually built (a graded axis decides this)
      std::size_t gridMuNodes{};      ///< mu columns actually built (Stage 4: graded axis)
      bool cacheHit{};                ///< the table came from the on-disk cache
      double gridHBreak_m{};          ///< 0 when the axis is uniform
      double gridDhLo_m{};            ///< near spacing actually used
      double gridGradeRatio{};        ///< geometric tail factor actually used
      double serveMaxH_m{};           ///< above this h the table only rejects
      double rejectGate_m{};          ///< extra distance required for a far "Outside"
      // ---- Stage 2b-0: the OutOfGrid census (where the grid cannot follow) ------
      std::size_t outOfGridH[kPlaneOGHBins]{};   ///< h bins, see kPlaneOGHEdgesM
      std::size_t outOfGridMu[kPlaneOGMuBins]{};  ///< mu bins, see kPlaneOGMuEdges
      std::size_t outOfGridHNeg{};    ///< h < 0: rising emissions (a separate axis)
      std::size_t outOfGridHOver{};   ///< h > 130 km
      std::size_t outOfGridMuOver{};  ///< mu > 0.25
    };
    PlaneTableStats planeTableStats() const;
    void resetPlaneTableStats() const;
    /// Impact budget [m] for that step (default 1e-3).  A step whose own error estimate
    /// exceeds it is refused and the exact tracer is kept, so the bound is enforced, not
    /// hoped for.  0 disables the propagation entirely.
    void setPlaneBackStepBudget(double const m) { planeBackStepBudget_m_ = (m > 0.0) ? m : 0.0; }
    double planeBackStepBudget() const { return planeBackStepBudget_m_; }

    /// Stage 2b: build the plane table EAGERLY, at a moment when the process is idle.
    /// In production the table is otherwise built lazily on the first gated photon -- i.e.
    /// while every other worker thread is mid-shower, which stretches the same 1.65 s of
    /// work to ~9 s of wall clock (measured: a standalone probe builds the identical axis
    /// with the identical RI table and tracer in 1.65 s, while the runs report 8.8-9.1 s
    /// "table preparation" at both narrow and full band).  Calling this right after
    /// construction moves that cost out of the shower.  A no-op when the mode is Off or the
    /// table has already been built.
    void preparePlaneTable() const;

    /// Deterministic absorption bookkeeping (see absorptionWeightStats()).
    /// Absorption multiplies the bunch weight by exp(-tau); bunches whose survival falls
    /// below kAbsorptionKeepFloor are dropped for file size and the weight they would
    /// have carried is accumulated here, so the truncation bias is reported.
    struct AbsorptionWeightStats {
      long double emittedWeight{0.0};   ///< weight handed to the absorption step
      long double recordedWeight{0.0};  ///< weight actually recorded
      long double cutWeight{0.0};       ///< weight lost to the keep-floor cut
      std::size_t evaluatedBunches{0};
      std::size_t cutBunches{0};
      // WAVE 5 instrument: the tau / survival distribution that ACTUALLY reaches the
      // weight.  Built in-process (a CSV write throttled the run and was lost to an OOM),
      // printed once at the end.  It answers the one open W2 question: is the run-level
      // mean survival consistent with the per-bunch tau, or is the bookkeeping wrong?
      std::size_t tauCount{0};
      double tauSum{0.0};
      double tauSumSq{0.0};
      double tauMax{0.0};
      double survSum{0.0};
      std::size_t bSurvLt01{0};
      std::size_t bSurvLt05{0};
      std::size_t bSurvLt09{0};
      std::size_t bSurvHigh{0};
      // WAVE 5 probe: do the two routes agree on xi (sin theta_arrival) and on the perigee
      // flag for the SAME photon?  When both exist (A/B sample) this settles the convention.
      std::size_t xiCmpCount{0};
      double xiDiffSum{0.0};
      double xiDiffMax{0.0};
      std::size_t xiFlagMismatch{0};
      // WAVE 5: the gated substitution's own tau against the tracer's, on the same photon.
      std::size_t substCount{0};
      double substTracerSum{0.0};
      double substTableSum{0.0};
      double substDiffMaxAbs{0.0};
      std::size_t substRejected{0};
    };

  private:
    double refractiveIndex_;
    double fLambdaMin;
    double fLambdaMax;
    double fBunchSize;
    /// Fix A (yield-weighted emission): how the emission POINT of a bunch is drawn inside
    /// its tracking step.
    ///   true  -> the position is sampled from the *yield-weighted* distribution of the
    ///            step, i.e. in proportion to where the photons are actually produced
    ///            (dN/ds ∝ n(z)-1 ∝ air density).  This is the physically correct
    ///            placement and is mandatory whenever a tracking step spans a large
    ///            density range: one 100 km step over the whole atmosphere would
    ///            otherwise spread the light uniformly in altitude instead of
    ///            concentrating it in the last few km.
    ///   false -> legacy behaviour: every bunch is placed uniformly along the step.
    /// The step's TOTAL photon number, its Poisson draw and the bunch weights are
    /// identical either way (they come from the step integral); only the spatial /
    /// altitude distribution differs.  Kept as an A/B switch
    /// (--cherenkov-uniform-emission).
    bool enableYieldWeightedEmission_{true};
    double groundZ_m_;
    double earthRadiusM_;  // Earth's radius in meters (for height above sea level calculation)
    ProjectionMode projectionMode_;
    // Fixed shower axis (primary particle direction) used for all projections
    std::shared_ptr<corsika::media::ShowerAxis const> primaryShowerAxis_;
    // Shower core coordinates (for ShowerAxis projection mode)
    double showerCoreX_m_;
    double showerCoreY_m_;
    double showerCoreZ_m_;
    // Telescope parameters (for Telescope projection mode)
    mutable double telescopeX_m_;
    mutable double telescopeY_m_;
    mutable double telescopeZ_m_;
    double telescopeRadius_m_;
    // Original telescope center (for per-event reset and correction offsets)
    double telescopeXOriginal_m_;
    double telescopeYOriginal_m_;
    double telescopeZOriginal_m_;
    // Telescope pointing direction (azimuth and zenith angles in radians)
    double telescopeAzimuth_rad_;
    double telescopeZenith_rad_;
    // Shower pointing direction (as backup for telescope if not specified)
    double showerAzimuth_rad_;
    double showerZenith_rad_;
    // Optional altitude and wavelength-dependent refractive index: takes absolute z [m] and wavelength [nm]
    // Returns pair<n_phase, n_group> for refraction and timing calculations respectively
    // When enableDispersion is false, both values are equal (no dispersion correction)
    std::function<std::pair<double, double>(double, double)> refractiveIndexFunc_;
    bool enableDispersion_{};  // apply wavelength-dependent group delay when true
    bool enableCurvature_{};   // account for curved photon paths in stratified atmosphere when true
    // Atmospheric absorption table for Monte Carlo absorption of Cherenkov photons
    AtmosphericAbsorption absorptionTable_;
    bool enableAbsorption_{};  // apply atmospheric absorption when true
    HitRecorder recorder_;
    mutable std::shared_ptr<spdlog::logger> logger_;
    /// Dedicated RNG for atmospheric absorption decisions.
    /// Isolated from the main Cherenkov RNG to avoid disturbing
    /// photon generation and particle propagation sequences.
    mutable std::mt19937_64 absorptionRNG_;
    mutable std::size_t absorptionDraws_{0};  ///< survival draws taken (always 0 now)
    /// Weight-attenuation bookkeeping (deterministic absorption, see AbsorptionWeightStats)
    mutable AbsorptionWeightStats absorptionWeights_;
    // ---- step A A/B diagnostics (mutable: traceCurvedGround is const) ----------
    mutable std::size_t abMaxRows_{0};
    mutable std::size_t abRows_{0};
    mutable std::string abPath_;
    mutable std::mutex abMutex_;  ///< serialises the CSV writes across threads
    /// WAVE 5: rows written to <abPath>.legacy.csv, the legacy route's own tau against
    /// the tabulated one on the SAME photon.  This is the instrument that replaced a
    /// six-photon sample: it answers whether the factor-2 bulk difference is uniform
    /// (a bug) or tail-only (a path effect), and whether the legacy integral is a chord.
    mutable std::size_t abLegacyRows_{0};
    mutable std::once_flag legacyAbsOnce_;
    mutable std::shared_ptr<CurvedAbsorptionTable const> legacyAbsTable_;
    // step-C counters (atomic: the photon loop is parallel)
    mutable std::atomic<std::size_t> nPlaneCalls_{0}, nPlaneBack_{0}, nPlaneTangent_{0},
        nPlaneRejected_{0};
    // One-step plane propagation for refused backward continuations (see planeStepStats()).
    mutable std::atomic<std::size_t> nPlaneStepCalls_{0}, nPlaneStepServed_{0},
        nPlaneStepOverBudget_{0}, nPlaneStepNoRoot_{0}, nPlaneStepDegenerate_{0};
    mutable std::atomic<double> planeStepMaxErr_{0.0};
    // ---- Phase A: certified backward continuation (hybrid) + its diagnostics ---------
    // The hybrid seeds the CERTIFIED integrator with the table's sphere state and -u, so
    // it carries no walk approximation; these counters say how often it is asked, how
    // often it answers, and how long the backward walks it answers get.
    mutable std::atomic<std::size_t> nPlaneHybridCalls_{0}, nPlaneHybridServed_{0},
        nPlaneHybridFailed_{0};
    mutable std::atomic<double> planeHybridMaxWalk_m_{0.0};
    // Mode Diag: the hybrid and one-step candidates are run on the SAME refused photon as
    // the exact tracer that is running anyway, and compared against it.  Nothing is served,
    // so a Diag run is production-identical by construction -- it is a measurement, and it
    // is the only thing that can license the serving modes.
    mutable std::atomic<std::size_t> nPlaneDiagRows_{0}, nPlaneDiagHybridOk_{0},
        nPlaneDiagStepOk_{0}, nPlaneDiagHybridOver5cm_{0}, nPlaneDiagStepOver5cm_{0};
    mutable std::atomic<double> planeDiagHybridMaxErr_m_{0.0}, planeDiagStepMaxErr_m_{0.0},
        planeDiagHybridMaxTime_ns_{0.0}, planeDiagStepMaxTime_ns_{0.0},
        planeDiagHybridErrSum_m_{0.0}, planeDiagStepErrSum_m_{0.0};
    // The path/time side of the same comparison: a position that matches to centimetres can
    // still carry a path length that is off by kilometres at grazing, where the ray is
    // nearly tangent and the length is a difference of two large numbers.
    mutable std::atomic<double> planeDiagHybridMaxGeoErr_m_{0.0},
        planeDiagHybridOptErrSum_ns_{0.0}, planeDiagHybridWorstWalk_m_{0.0},
        planeDiagHybridGeoWorstWalk_m_{0.0};
    // The WELL-CONDITIONED subset (|u.n| >= 0.99): the gate the hybrid would need if the
    // ill-conditioned crossings were the whole story.
    mutable std::atomic<std::size_t> nPlaneDiagAxial_{0};
    mutable std::atomic<double> planeDiagAxialMaxErr_m_{0.0}, planeDiagAxialMaxTime_ns_{0.0};
    // Phase A2: the parallel-plane probe (see PlaneStepStats).
    mutable std::atomic<std::size_t> nPlaneDiagProbeOk_{0};
    mutable std::atomic<double> planeDiagProbeMaxPosErr_m_{0.0}, planeDiagProbeMaxDirErr_rad_{0.0},
        planeDiagProbeMaxTablePathErr_m_{0.0}, planeDiagProbeTablePathErrSum_m_{0.0},
        planeDiagProbeMaxTableOptErr_ns_{0.0}, planeDiagProbeMaxSegmentErr_m_{0.0},
        planeDiagProbeSegmentErrSum_m_{0.0}, planeDiagProbeMaxSegmentOptErr_ns_{0.0},
        planeDiagProbeWorstWalk_m_{0.0}, planeDiagProbeMaxTableChordDiff_m_{0.0},
        planeDiagProbeMaxExactChordDiff_m_{0.0}, planeDiagProbePosErrSum_m_{0.0},
        planeDiagProbeDirErrSum_rad_{0.0};
    // The launch-state error against the arrival angle (see PlaneStepStats::kProbeMuBins).
    mutable std::atomic<std::size_t> planeDiagProbeMuRows_[kProbeMuBins];
    mutable std::atomic<double> planeDiagProbeMuMaxDirErr_rad_[kProbeMuBins],
        planeDiagProbeMuMaxPosErr_m_[kProbeMuBins];
    // Phase A3: the two-leg comparison (see PlaneStepStats).
    mutable std::atomic<std::size_t> nPlaneDiagLegOk_{0}, nPlaneDiagLegVsHybridOver1km_{0};
    mutable std::atomic<double> planeDiagLegCtrlMaxErr_m_{0.0}, planeDiagLegCtrlSum_m_{0.0},
        planeDiagLegEndVsExactMaxErr_m_{0.0}, planeDiagLegVsHybridMaxErr_m_{0.0},
        planeDiagLegVsHybridSum_m_{0.0}, planeDiagLegWorstWalk_m_{0.0};
    // Stage 0.2: the direction-gradient probe (see PlaneStepStats).
    mutable std::atomic<std::size_t> nPlaneGradRows_{0};
    mutable std::atomic<double> planeGradMaxImpactPerRad_m_{0.0}, planeGradMaxPathPerRad_m_{0.0},
        planeGradMinImpactPerRad_m_{std::numeric_limits<double>::infinity()},
        planeGradWorstWalk_m_{0.0};
    // S0.1b: the gradient split by aperture acceptance.
    mutable std::atomic<std::size_t> nPlaneGradInRows_{0}, nPlaneGradOutRows_{0};
    mutable std::atomic<double> planeGradInMaxImpactPerRad_m_{0.0},
        planeGradInMaxPathPerRad_m_{0.0}, planeGradOutMaxImpactPerRad_m_{0.0},
        planeGradOutMaxPathPerRad_m_{0.0},
        planeGradInMinImpactPerRad_m_{std::numeric_limits<double>::infinity()};
    // S0.3: the Hermite-representation test.
    mutable std::atomic<std::size_t> nPlaneRepOk_{0};
    mutable std::atomic<double> planeRepMaxPointErr_m_{0.0}, planeRepMaxPathErr_m_{0.0},
        planeRepInWindowMaxPointErr_m_{0.0}, planeRepInWindowMaxPathErr_m_{0.0};
    mutable std::atomic<std::size_t> nPlaneRepFalseReject_{0};
    mutable std::atomic<double> planeRepMarginHeadroom_m_{
        -std::numeric_limits<double>::infinity()};
    /// The nudge used by the direction-gradient probe [rad].  Two scales matter:
    ///   1e-6 rad  -> the local derivative (the S0.2/S0.1b numbers, already recorded);
    ///   1.2e-3 rad -> ONE GRID CELL of the existing table, i.e. the scale over which a table
    ///                 would have to interpolate.  Run with this value to get the secant slope
    ///                 across a cell: |movement across a cell| = printed slope x 1.2e-3.
    double planeGradDelta_rad_{1.2e-3};
    // Pre-cut (see planePreCutOutside): a refused photon whose crossing is PROVABLY outside
    // the aperture skips the exact trace.  `falseCut` is the empirical check on the bound
    // (it must stay 0): measured in Diag, enforced in Auto.
    mutable std::atomic<std::size_t> nPlanePreCutFired_{0}, nPlanePreCutFalseCut_{0};
    // Refused photons the exact tracer then DROPPED (escaped atmosphere / step limit):
    // the only refused population a continuation could ever add to the yield.
    mutable std::atomic<std::size_t> nPlaneRefusedRouteDropped_{0};
    mutable std::atomic<std::size_t> planeWalkHist_[kPlaneHistBins]{};
    mutable std::atomic<std::size_t> planeOffsetHist_[kPlaneHistBins]{};
    mutable std::atomic<std::size_t> planePreCutFiredHist_[kPlaneHistBins]{};
    mutable std::atomic<double> planePreCutBoundMin_m_{
        std::numeric_limits<double>::infinity()};
    PlaneBackMode planeBackMode_{PlaneBackMode::Off};
    double planeBackStepBudget_m_{1.0e-3};
    mutable std::atomic<double> planeMinT_{std::numeric_limits<double>::infinity()};
    // ---- Telescope-mode acceptance counters ----------------------------------------
    // These used to be function-local ints inside doContinuous() and were NEVER printed,
    // which is why a 43 % aperture loss in the launch-and-continue configuration was
    // invisible in the run log (the curved-route summary said "dropped 0" because the loss
    // happens after traceCurvedGround() has returned a (stale) hit).  Atomic for the same
    // reason as the step-C counters.
    mutable std::atomic<std::size_t> telHits_{0}, telMisses_{0}, telParallel_{0},
        telApertureCut_{0};
    // Phase A provenance: of the photons that took the REFUSED route (table hit, plane
    // continuation refused, exact re-trace from the emission), how many the aperture
    // RECORDED and how many it cut.  `recordedRefused` is the size of the entire prize a
    // better continuation could win; `apertureCutRefused` is the population the pre-cut
    // exists to remove from the tracing budget.
    mutable std::atomic<std::size_t> telHitsRefused_{0}, telApertureCutRefused_{0};
    struct TraceABRow {
      double hEmit{}, mu{}, lambdaNm{};
      int statusTable{-1};
      double Ltable{}, Llegacy{}, dLrel{}, dImpact{};
      double xTable{}, yTable{}, xLegacy{}, yLegacy{};
      double tauTable{}, tauLegacy{}, tauChordTable{}, tauChordLegacy{};
      double tauRefQuad{};  ///< step A' referee: exact quadrature along the refracted ray
      double tauRefQuadLo{};  ///< WAVE 5: the same quadrature at 500 samples (convergence test)
      int legacyOk{0};
      // ---- 2g-h2n tilt-coordinate work: which side of the A/B is off the PLANE? -----
      // The two routes are supposed to report the SAME telescope-plane crossing.  The
      // csv's x/y columns cannot show whether either one is off the plane, because the
      // plane is tilted in y: a point can satisfy x,y and still sit metres off it.  These
      // columns carry the third coordinate and the signed plane residual (P - T).n_hat of
      // each route, plus the two launch states, so a single production run settles which
      // side is wrong instead of inferring it from the impact difference.
      double zTable{}, zLegacy{};          ///< third impact coordinate
      double planeResTable{}, planeResLegacy{};  ///< (P - T).n_hat, m (0 == on the plane)
      double planeResSphere{};             ///< same residual for the table's r = r_obs state
      double hopTable{}, hopLegacy{};      ///< path the tracer itself added, m
      double xEmit{}, yEmit{}, zEmit{};    ///< photon emission position (launch state)
      double dxEmit{}, dyEmit{}, dzEmit{}; ///< photon emission direction (launch state)
      // The table's OWN arrival state at r = r_obs: the launch state of the continuation.
      // Comparing it with an independent integration of the same photon separates a table
      // LOOKUP error from a CONTINUATION error -- the two have identical symptoms in x/y.
      double xSphere{}, ySphere{}, zSphere{};
      double dxSphere{}, dySphere{}, dzSphere{};
      double thetaObs{}, tableGeoPath{}, tableOptPath{};
    };
    void writeTraceAB_(TraceABRow const& row) const;
    /// Per-photon gate classification (2g-h2n wave 1).  Atomic because the gate runs in
    /// the same parallel loop as the tracing and is not owned by CurvedTableState
    /// (which is created lazily by traceCurvedGround, i.e. after the gate).
    mutable std::atomic<std::size_t> gatePassed_{0}, gateRejected_{0};
    // ---- Phase 2: cost accounting (same reasoning as the gate counters: the cuts fire
    // before CurvedTableState exists, so they cannot live there) -------------------
    /// Photons refused before any tracing because they are provably unreachable:
    /// (a) Telescope: moving outward from a radius more than one aperture above the
    ///     dish, so no crossing of the dish plane can be inside the aperture;
    /// (b) rayTraceSpherical: emitted above the target sphere and moving outward.
    mutable std::atomic<std::size_t> upgoingPreCut_{0};
    /// Tracer failures by kind.  Counted ALWAYS, logged only for the first few: the
    /// "escaped atmosphere" warning used to fire once per photon (40 032 lines on one
    /// production event).
    mutable std::atomic<std::size_t> escapedAtmosphere_{0};
    mutable std::atomic<std::size_t> maxStepsReached_{0};

    // ---- Phase 3: integrator selection and its counters --------------------------
    TracerIntegrator tracerIntegrator_{TracerIntegrator::RK4};
    // Step-4 production defaults (see diagnostics/phase4_plan.md, "Step 2/3/4").
    // The previous triple (1e-3, 1e-9, 1e-4) left 9 of 20 reference rays 8-58 mm from the
    // converged referee; this triple keeps every one of them under 1.4 mm, and the AUTO
    // route was re-validated at it.  Cost: ~1.7x the accepted steps of the old default.
    double dopriAtolPos_m_{1.0e-9};  ///< [m] position, per component
    double dopriAtolDir_{1.0e-15};   ///< [-] direction cosine
    double dopriAtolOpt_m_{1.0e-10}; ///< [m] Sigma (group path)
    double dopriMinStep_m_{1.0e-3};
    double dopriMaxStep_m_{0.0};    ///< 0 => the RK4 heuristic cap
    double impactBudget_m_{0.0};    ///< Phase 4 step 3: 0 => impact control off
    bool crossingRelanding_{false}; ///< Phase 4 step 3: land the crossing on the plane
    mutable std::atomic<std::size_t> impactUncertified_{0};
    mutable std::atomic<std::size_t> impactUncDopri_{0}, impactUncTangent_{0}, impactOver1mm_{0};
    mutable std::atomic<double> impactMaxSum_{0.0}, impactMinCn_{1.0};
    mutable std::atomic<std::size_t> trAccepted_{0}, trRejected_{0}, trF_{0},
        trMinStepFail_{0}, trCapped_{0}, trCrossIters_{0}, trDopriRays_{0}, trRk4Rays_{0},
        trTangentRays_{0}, trTangentUncertified_{0}, trTangentFallbacks_{0},
        trImpactRej_{0}, trImpactOk_{0}, trImpactUncSteps_{0};
    /// WHY the tangent solver refused, one counter per refusal site (the aggregate
    /// trTangentUncertified_ merges five different causes, which is why "76 % refused" was
    /// not actionable): 0 launch/normal degenerate, 1 plane behind, 2 radial ray,
    /// 3 p <= q(floor) (no turning point above the floor), 4 turning-radius bracket failed,
    /// 5 hit the ground before the plane, 6 min-step failed, 7 step limit.
    mutable std::atomic<std::size_t> trTangentRefuse_[8]{};
    mutable std::atomic<double> trHMin_{1.0e300}, trHMax_{0.0};
    // Ray-tracing wall time (always measured, not only under --enable-cherenkov-profile);
    // see rayTraceSeconds().  Atomic for the same reason as the counters above.
    mutable std::atomic<double> rayTraceSeconds_{0.0}, rayTraceTablePrepSeconds_{0.0};
    // Extinction coefficient function: returns extinction per meter at altitude and wavelength
    std::function<double(double, double)> extinctionCoeffFunc_;

    // Optional vertical refractivity table for the closed-form straight-line timing
    // path (see RefractiveIndexTable.hpp). When present (and the refractive-index
    // function is separable), the 10-100 segment timing loop is replaced by an
    // exact closed-form column integral.
    std::shared_ptr<RefractiveIndexTable const> refractiveIndexTable_;
    bool enableFastTiming_{false};  // set in the ctor from refractiveIndexTable_
    // Separability of n(z,lam)-1 = N(z)*f(lam), measured once in the ctor.  This is
    // what lets the tracers take BOTH the phase and the group index and their radial
    // derivative from the refractive-index table (N, dN/dz) instead of three
    // refractiveIndexFunc_ calls per step.  Deliberately independent of
    // enableFastTiming_, which is a TIMING switch: --disable-cherenkov-fast-timing
    // must not silently change how the trajectory is integrated.
    bool separableIndex_{false};

    // ---- curved-ray table: lazy, synchronized, process-lifetime state --------
    // Held through a shared_ptr so that copies of CherenkovProcess share ONE table
    // and ONE set of counters (documented semantics: counters are per-run and are
    // reset only with no tracing in flight; independent concurrent runs need
    // separate CherenkovProcess instances). Initialization runs exactly once under
    // a once_flag; the counters are atomic so concurrent lookups do not race.
    struct CurvedTableState {
      std::once_flag once;
      std::shared_ptr<CurvedRayTable const> table;
      /// Wave 2c: accumulated optical depth along the refracted ray, (h, xi, lambda).
      /// It replaces the geometry table's own tau for the curved route (19x smaller and
      /// measured 3.8e-4 against an independent quadrature vs 3.4e-3 for the 5-node
      /// in-table version).  Wave 4b removed that in-table version entirely: when this
      /// pointer is null the route falls back to the exact chord optical depth and
      /// counts it in absFallbackTau (mirrored as CurvedTableStats::absFallbackTau).
      std::shared_ptr<CurvedAbsorptionTable const> absTable;
      std::atomic<std::size_t> absHits{0};
      /// of those, the rays whose path visited the perigee (both legs accumulated)
      std::atomic<std::size_t> absSumRule{0};
      std::atomic<std::size_t> absFallbacks{0};
      /// Rays where absorption is on but no absorption table exists: tau = 0 and counted
      /// (absFallbackTau counts the chord last resort; this one is the build failure).
      std::atomic<std::size_t> absMissing{0};
      bool attempted{false};
      bool available{false};
      std::string unavailableReason;
      std::atomic<std::size_t> bypassed{0};
      std::atomic<std::size_t> attemptedLookups{0};
      std::atomic<std::size_t> hits{0};
      std::atomic<std::size_t> rejected[9]{};
      std::atomic<std::size_t> legacyFallbackSucceeded{0};
      std::atomic<std::size_t> legacyFallbackFailed{0};
      std::atomic<std::size_t> bypassedLegacySucceeded{0};
      std::atomic<std::size_t> bypassedLegacyFailed{0};
      std::atomic<std::size_t> finalDrop{0};
      // ---- per-photon classification (2g-h2n wave 1) -------------------------
      // These replace the Monte-Carlo estimates of the acceptance fractions with the
      // numbers a production run actually sees: how many photons reach the gate, how
      // many of those the table answers, and split by the branch that answered.
      std::atomic<std::size_t> gatePassed{0};   // pre-check gate accepted
      std::atomic<std::size_t> gateRejected{0}; // pre-check gate dropped (straight line far off)
      std::atomic<std::size_t> tableHitAbove{0}; // table Hit, emission above r_obs (outward block)
      std::atomic<std::size_t> tableHitBelow{0}; // table Hit, emission below r_obs (inward block)
      /// table Hit whose PLANE continuation was refused (see
      /// CurvedTableStats::planeContinuationRefused): the photon then takes the exact
      /// plane tracer from the emission.
      std::atomic<std::size_t> planeContinuationRefused{0};
      /// Of those refused continuations, how many the one-step plane propagation answered
      /// instead (see setPlaneBackStep): these are table hits, not exact re-traces.
      std::atomic<std::size_t> planeStepServed{0};
    };
    mutable std::shared_ptr<CurvedTableState> curvedState_;

    // ---- Plan B, Stage 2: the plane table's state ------------------------------
    // One table per pointing: the telescope plane IS part of the table's
    // definition, and this process has exactly one pointing, so the table is built
    // once for the run.  The build is 0.04 s for the default 64 x 128 grid
    // (measured, corsika_band_test/stage1_3), so no on-disk cache is needed.
    struct PlaneTableState {
      std::once_flag once;
      std::shared_ptr<PlaneRayTable const> table;
      bool attempted{false};
      bool available{false};
      bool cacheHit{false};
      std::string unavailableReason;
      std::size_t buildNodes{0};
      std::size_t buildRefused{0};
      double buildSeconds{0.0};
      // Stage 2b: the axis and the serving policy that were ACTUALLY built (environment
      // overrides included), so the log and the counters report what was used rather than
      // what was requested.  The knobs are also readable from the environment
      // (PB_HMAX_M, PB_HBREAK_M, PB_DHLO_M, PB_RATIO, PB_SERVEMAXH_M, PB_GATE_M) so a
      // parameter sweep costs one 25 s run instead of a rebuild: the PB_* convention
      // already used by corsika_band_test/stage1_2.
      std::size_t gridHNodes{0};
      std::size_t gridMuNodes{0};
      double gridHBreak_m{0.0};
      double gridDhLo_m{0.0};
      double gridGradeRatio{1.0};
      double serveMaxH_m{1.0e30};
      double rejectGate_m{0.0};
      double scanWindow{1.0};
    };
    mutable std::shared_ptr<PlaneTableState> planeState_;
    PlaneTableMode planeTableMode_{PlaneTableMode::Off};
    struct PlaneGrid {
      std::size_t nH{64}, nMu{128};  ///< nH / nMu are the UNIFORM-axis counts (used only
                                     ///< when the corresponding break is <= the lower edge:
                                     ///< a graded axis decides its own node count)
      double hMin_m{0.2}, hMax_m{95000.0};
      // ---- Stage 4: the graded mu axis ------------------------------------------------
      // A uniform mu axis wastes its resolution on the far tail and cannot index the
      // TANGENT photons a horizon-pointing telescope collects: at 90 deg the census put
      // 27 022 of 33 049 refused photons below mu = 0.02, the bulk below 1e-3, i.e. below
      // the old muMin = 0.005.  Shape: uniform dMuLo on [muMin, muBreak], then geometric
      // by muRatio out to muMax (or a warped mu = muMin + (muMax - muMin) * u^muExp when
      // muExp > 1).  muMin = 1e-5 covers everything a tangent photon can need.
      double muMin{1.0e-5}, muMax{0.15};
      double muBreak{0.06};    ///< end of the fine mu block (two-level shape)
      double dMuLo{3.0e-4};    ///< uniform spacing on [muMin, muBreak]
      double muRatio{1.12};    ///< geometric step factor in the mu tail
      double muExp{0.0};       ///< > 1 selects the warped shape instead (env-only sweep)
      // ---- Stage 2b: the GRADED h axis -- THESE DEFAULTS ARE THE MEASURED PRODUCTION
      // CONFIG, so `--cherenkov-plane-table on` alone gives the full speed-up.  Measured
      // at 88 deg full band (384 619 gated photons): tracing 452 -> 13.2 s, total wall
      // 473 -> 44 s, yield bit-identical, 355 811 photons rejected cheaply, and
      // falseReject 0 over 324 798 photons checked against the exact tracer
      // (corsika_band_test/stage2b/README.md).  Set hBreak_m <= hMin_m (or PB_HBREAK_M=0)
      // to get the Stage-1/2 uniform axis back.
      double hBreak_m{200.0};       ///< end of the fine block; <= hMin -> uniform axis
      double dhLo_m{0.5};           ///< fine spacing on [hMin, hBreak]
      double gradeRatio{1.08};      ///< geometric step factor in the tail
      double serveMaxH_m{200.0};    ///< above this h the table only REJECTS (never serves)
      /// Beyond aperture + margin required before a far row may answer "Outside".  It must
      /// exceed the table's worst extrapolation error or a photon truly in the aperture
      /// could be rejected.  Measured with the graded mu axis (Stage 4) at 88 deg: worst
      /// 502 m at gate 100 and at gate 600 (the errors sit on photons already kilometres
      /// out, so every variant gives falseReject 0 on 4 233 photons); the 4 000 m value
      /// below was measured to be a mistake at 88 deg - it turns 4 700 cheap rejections
      /// into exact traces (served 4 758 -> 537) because the rejected population there sits
      /// at 0.1-4 km, not at tens of km.  600 m is the calibrated value: > the worst error,
      /// and it costs only ~3 % of the rejections against the aggressive 100 m setting.
      double rejectGate_m{600.0};
      /// How far past the tabulated path a reject-only row may look for the crossing, in
      /// units of that row's tabulated path.  A grazing photon arrives on the ASCENDING
      /// branch, hundreds of km beyond the descending crossing the builder stores, so a far
      /// row needs > 1 here; near rows always use exactly 1.
      double scanWindow{2.5};
    };
    PlaneGrid planeGrid_{};
    mutable std::atomic<std::size_t> planeCalls_{0};
    mutable std::atomic<std::size_t> planeServed_{0};
    mutable std::atomic<std::size_t> planeServedInDish_{0};
    mutable std::atomic<std::size_t> planeRejectedOutside_{0};
    mutable std::atomic<std::size_t> planeRefusedNoSolution_{0};
    mutable std::atomic<std::size_t> planeRefusedOutOfGrid_{0};
    mutable std::atomic<std::size_t> planeDiagRows_{0};
    mutable std::atomic<std::size_t> planeFalseReject_{0};
    mutable std::atomic<std::size_t> planeFalseServe_{0};
    // Stage 2b-0: the OutOfGrid census (see PlaneTableStats::outOfGridH).
    mutable std::atomic<std::size_t> planeOGH_[kPlaneOGHBins]{};
    mutable std::atomic<std::size_t> planeOGMu_[kPlaneOGMuBins]{};
    mutable std::atomic<std::size_t> planeOGHNeg_{0};
    mutable std::atomic<std::size_t> planeOGHOver_{0};
    mutable std::atomic<std::size_t> planeOGMuOver_{0};
    /// Stage 2b: how many NoSolution photons have been logged so far (capped, see
    /// kPlaneNoSolLogMax) -- the diagnostic that tells a poisoned cell from a crossing
    /// outside the tabulated path.
    mutable std::atomic<std::size_t> planeNoSolLog_{0};
    mutable std::atomic<double> planeMaxResidual_m_{0.0};
    mutable std::atomic<double> planeSumResidual_m_{0.0};
    mutable std::atomic<double> planeMaxPathResidual_m_{0.0};

    bool enableCurvedTable_{true};
    /// On-disk table cache directory ("" = disabled); see setTableCacheDir().
    std::string tableCacheDir_{};
    /// WAVE 5: grazing rejection band [m] — lookup guard, not part of the table or its cache
    /// key. 2400 m puts the cut at mu ~= 0.0347, just above the last coarse bin of the impact
    /// cliff (0.244 m at mu 0.031-0.033); above 0.033 the table is millimetre-accurate
    /// (0.011 m at 0.033-0.040, 0.006 m above 0.040). Calibration: 164 m per 0.001 of mu,
    /// from the measured cuts at 400 m (mu 0.0225) and 1500 m (mu 0.0292).
    double grazingClearanceM_{2400.0};
    int timingSegmentsOverride_{0}; // 0 = built-in heuristic; >0 = fixed count
                                    // (high-resolution validation reference)

    // Lightweight per-step profiling (diagnostics; disabled by default)
    mutable ProfileAccumulators profile_;
    bool enableProfiling_{false};

    // Telescope basis vectors (local axes in world coordinates)
    double telescopeBasisX_x_{};
    double telescopeBasisX_y_{};
    double telescopeBasisX_z_{};
    double telescopeBasisY_x_{};
    double telescopeBasisY_y_{};
    double telescopeBasisY_z_{};
    double telescopeBasisZ_x_{};
    double telescopeBasisZ_y_{};
    double telescopeBasisZ_z_{};

    // Telescope position correction configuration
    bool enableTelescopePositionCorrection_{};
    double telescopePositionCorrectionFraction_{};
    std::size_t telescopePositionCorrectionInterval_{};

    // Telescope position correction state (mutable because doContinuous is const)
    mutable std::size_t telescopePositionCorrectionStepCounter_{};
    mutable bool telescopePositionCorrectionCandidateValid_{};
    mutable double telescopePositionCorrectionCandidateEnergyGeV_{};
    mutable int telescopePositionCorrectionCandidatePid_{};
    mutable double telescopePositionCorrectionCandidatePosX_m_{};
    mutable double telescopePositionCorrectionCandidatePosY_m_{};
    mutable double telescopePositionCorrectionCandidatePosZ_m_{};
    mutable double telescopePositionCorrectionCandidateDirX_{};
    mutable double telescopePositionCorrectionCandidateDirY_{};
    mutable double telescopePositionCorrectionCandidateDirZ_{};
    mutable bool telescopePositionCorrectionLastUpdateValid_{};
    mutable int telescopePositionCorrectionLastUpdatePid_{};
    mutable std::mutex telescopePositionCorrectionMutex_;

    // Helper function to compute local atmospheric scale height from refractive index gradient
    double computeLocalScaleHeight(double z) const;

    // Helper to compute telescope local basis vectors from pointing angles
    void computeTelescopeBasis() noexcept;

    // Track and apply telescope position correction using the most energetic charged particle
    void handleTelescopePositionCorrection(double energy_GeV,
                         double pos_x_m,
                         double pos_y_m,
                         double pos_z_m,
                         double dir_x,
                         double dir_y,
                         double dir_z,
                         int pid) const;

    // Apply the current correction candidate (mutex must be held)
    bool applyTelescopePositionCorrectionCandidate() const;

  public:
    // Spherical ray tracing to tilted plane using Bouguer's formula: n(r)*r*sin(theta) = const
    // Returns true if ray reaches the plane; outputs impact point and optical/geometric path lengths
    // Exposed for the Telescope-mode acceptance set (test-only use), on the same
    // terms as rayTraceSpherical() below; the production path is unchanged and
    // still goes through doContinuous().
    bool rayTraceSphericalToPlane(double x0, double y0, double z0_altitude,
           double dx, double dy, double dz,
           double plane_x, double plane_y, double plane_z,
           double norm_x, double norm_y, double norm_z,
           double& x_impact, double& y_impact, double& z_impact,
           double& optical_path, double& geometric_path,
           double lambdaNm,
           double& accumulated_tau,
           double& dx_impact, double& dy_impact, double& dz_impact,
           double maxRadialStep_m = 100.0) const;

    /// Adaptive DOPRI5 5(4) variant of rayTraceSphericalToPlane (Phase 3).  Same
    /// contract, same args; used only when tracerIntegrator() == DOPRI5 and the index
    /// is separable with a valid table.  The RK4 version above stays the reference and
    /// the fallback.
    bool rayTracePlaneDopri(double x0, double y0, double z0_altitude,
                            double dx, double dy, double dz,
                            double plane_x, double plane_y, double plane_z,
                            double norm_x, double norm_y, double norm_z,
                            double& x_impact, double& y_impact, double& z_impact,
                            double& optical_path, double& geometric_path,
                            double lambdaNm,
                            double& accumulated_tau,
                            double& dx_impact, double& dy_impact, double& dz_impact,
                            double maxRadialStep_m = 100.0) const;

    /// Phase 4: regularised (turning-point) variant, same contract.  Integrates in
    /// y = (Phi, s, Sigma, v) with r = r_t + v^2 and the conserved invariant
    /// p = n r sin(psi); selected by tracerIntegrator() == TANGENT.
    bool rayTracePlaneTangent(double x0, double y0, double z0_altitude,
                              double dx, double dy, double dz,
                              double plane_x, double plane_y, double plane_z,
                              double norm_x, double norm_y, double norm_z,
                              double& x_impact, double& y_impact, double& z_impact,
                              double& optical_path, double& geometric_path,
                              double lambdaNm,
                              double& accumulated_tau,
                              double& dx_impact, double& dy_impact, double& dz_impact,
                              double maxRadialStep_m = 100.0) const;

    /// Curved ground tracing with the table as the default for eligible rays.
    /// Returns true on a hit and fills the same outputs as rayTraceSpherical().
    /// Eligibility (one predicate, evaluated in one place):
    ///   enableCurvature_ && enableCurvedTable_ && Ground projection
    ///   && !(enableAbsorption_ && extinctionCoeffFunc_)   [absorption -> legacy]
    ///   && refractiveIndexTable_ valid && table built/valid && coverage holds
    /// On a table rejection or an ineligible ray the UNCHANGED legacy tracer runs
    /// and the outcome is accounted for separately.
    /// Which route answered a photon.  Returned by traceCurvedGround() so the caller (the
    /// telescope aperture test) can attribute an accept/cut to the route that produced it --
    /// the provenance the run log needs to say whether a continuation improvement can ever
    /// change the yield (see TelescopeAcceptanceStats::recordedRefused).
    enum class Route : int {
      None = 0,              ///< never reached the table (ineligible / curvature off)
      TableContinuation = 1, ///< table hit + certified plane continuation accepted
      TableStep = 2,         ///< table hit + one-step propagation served the plane
      TableHybrid = 3,       ///< table hit + certified backward walk from the sphere state
      RefusedLegacy = 4,     ///< table hit, continuation refused -> exact tracer from emission
      PreCut = 5,            ///< refused, and provably outside the aperture: no trace at all
      TablePlane = 6,        ///< Plan B: the telescope-PLANE table served the crossing
    };
    bool traceCurvedGround(double x0, double y0, double z0, double dx, double dy, double dz,
                           double lambdaNm, double& x_ground, double& y_ground, double& z_ground,
                           double& optical_path, double& geometric_path,
                           double& accumulated_tau, bool& usedTable,
                           Route* route = nullptr) const;
    // ---- Phase A: certified backward continuation of the table's sphere state --------
    /// Continue the table's own sphere state to the telescope plane with the CERTIFIED
    /// integrator, walking BACKWARD along the ray (seeded with -u).  The table answers for
    /// the r = r_obs SPHERE; telescope mode needs its PLANE, and at horizon pointing the
    /// plane lies up to ~205 km BEHIND the table's sphere impact (measured: min tPlane
    /// -204 738.9 m), where the forward continuation refuses.  Geometric optics is
    /// reversible, so the same curve traversed backwards reaches the same plane crossing --
    /// with no parabolic walk approximation at all: the walk error that makes
    /// `advanceStateToPlane` refuse the long cases simply does not exist here.
    ///
    /// `segment_*` are the magnitudes of the BACKWARD stretch (positive), so the caller
    /// SUBTRACTS them from the table's own path/tau (the photon crosses the plane before it
    /// reaches the sphere state).  The returned direction is flipped back to the photon's
    /// propagation sense (the integrator ran with -u).  Returns false and changes nothing
    /// when the certified tracer refuses (escaped atmosphere, step limit, no crossing), in
    /// which case the caller keeps the exact tracer.
    bool planeContinueBackwardFromTableState(double sx, double sy, double sz, double sdx,
                                             double sdy, double sdz, double lambdaNm,
                                             double& x_impact, double& y_impact,
                                             double& z_impact, double& segment_optical,
                                             double& segment_geometric, double& segment_tau,
                                             double& dx_impact, double& dy_impact,
                                             double& dz_impact, double& walk_m) const;

    /// Provable pre-cut for a refused continuation: the plane crossing can be displaced
    /// IN-PLANE from the table's sphere state by at most |t| * sqrt(1 - s0^2) (the
    /// transverse part of the remaining stretch), with |t| bounded by the straight-line
    /// walk inflated for refraction.  If even that optimistic end is outside the aperture,
    /// the photon cannot be recorded and the exact trace is pure cost.  Returns true when
    /// the crossing is provably outside and writes the conservative lower bound on the
    /// in-plane distance to `bound_m`.  Never silent: counted in planeStepStats().
    bool planePreCutOutside(double d0_m, double s0, double inPlaneOffset_m,
                            double& bound_m) const;

    /// Plan B, Stage 2: answer the telescope-plane crossing from the plane table.
    /// Returns true when the table SERVED the photon (the outputs are filled; the
    /// caller's own aperture test then decides Hit vs Outside).  When it returns
    /// false, `refused` distinguishes "the table was asked and could not
    /// reconstruct the photon" (true -- the caller must use the EXACT tracer, never
    /// the shell continuation) from "not applicable" (false -- the caller keeps its
    /// normal routes).  In Diag mode it measures against the exact tracer and
    /// serves nothing, so it always returns false with refused == false.
    bool planeTableRoute(double x0, double y0, double z0, double dx, double dy, double dz,
                         double lambdaNm, double& x_out, double& y_out, double& z_out,
                         double& optical_path, double& geometric_path,
                         double& accumulated_tau, double& dir_x, double& dir_y, double& dir_z,
                         bool& usedTable, Route* route, bool& refused) const;

    /// Log-binned histogram helpers for the refused-continuation diagnostics.
    static int planeHistBin(double metres);

    void planeWalkHistogram(double metres, bool preCutFired) const;
    void planeOffsetHistogram(double metres) const;

    /// Stage 2b-0: record the (h, mu) of a photon the grid could not index.  Cheap
    /// (two relaxed atomic bumps) and only ever called from the OutOfGrid branch.
    void planeOutOfGridCensus(double hGrid, double mu) const;

    /// The one-off build (Stage 2 / 2b), shared by planeTableRoute() and
    /// preparePlaneTable() so the two can never disagree about what was built.
    void buildPlaneTableOnce_() const;


    /// Phase dispersion factor f_phase = (n_phase - 1)/N at a radius, the convention the
    /// plane tracers use to rebuild the index from the refractivity table.  Returns 1 when
    /// the table is unavailable (no dispersion information) and 0 when N vanishes.
    double phaseDispersionAt(double r_abs, double lambdaNm) const;
    /// The tracers' own ray curvature kappa(r) = (dN/dz)/n_phase: from the refractivity
    /// table when it is usable (their Phase 1b path), otherwise the centred log-derivative
    /// of the phase index.  Factored out so the one-step propagation below cannot drift from
    /// the certified integrators.
    double rayKappaAt(double r_abs, double lambdaNm, double fPhase) const;
    /// One-step, curvature-corrected propagation of a launch state to the telescope plane,
    /// for the backward cases the certified tracer refuses (see planeStepStats()).
    ///
    ///     a(s) = kappa(r) * (r_hat - (u.r_hat) u)
    ///     p(L) = p0 + L u0 + 0.5 L^2 a0,   u(L) = u0 + L a0
    ///
    /// The plane crossing is the root of a quadratic in L; kappa is re-evaluated at the
    /// predicted midpoint and the step re-solved, and the distance between the two impact
    /// points is this step's own error estimate (`errEstimate_m`).  Returns false (and
    /// changes nothing) when there is no admissible crossing, when the crossing is ahead of
    /// the launch state, or when the estimate exceeds the configured budget -- in every one
    /// of those cases the caller keeps the exact tracer.  A served step also carries the
    /// path/optical/tau bookkeeping of a BACKWARD segment (negative L shortens them), the
    /// same convention as the sub-tolerance branch of rayTraceSphericalToPlane.
    bool advanceStateToPlane(double x0, double y0, double z0, double dx, double dy, double dz,
                             double lambdaNm, double& x_impact, double& y_impact,
                             double& z_impact, double& optical_path, double& geometric_path,
                             double& accumulated_tau, double& dx_impact, double& dy_impact,
                             double& dz_impact, double& errEstimate_m) const;

    // Spherical ray tracing using Bouguer's formula: n(r)*r*sin(theta) = const
    // Returns true if ray reaches ground; outputs ground x/y (Cartesian), optical and geometric path lengths.
    // Exposed for the CurvedRayTable legacy comparison (test-only use); the
    // production path is unchanged and still goes through doContinuous().
    bool rayTraceSpherical(double x0, double y0, double z0_altitude,
                 double dx, double dy, double dz,
                 double& x_ground, double& y_ground, double& z_ground,
                 double& optical_path, double& geometric_path,
                 double lambdaNm,
                 double& accumulated_tau,
                 double maxRadialStep_m = 100.0) const;

  private:

  public:
    CherenkovProcess(double refractiveIndex,
                     double lambdaMin   = 300.0,
                     double lambdaMax   = 900.0,
                     double bunchSize   = 5.0,
                     double groundZ_m   = 0.0,
                     HitRecorder recorder = HitRecorder{},
                     ProjectionMode mode = ProjectionMode::Ground,
                     std::shared_ptr<corsika::media::ShowerAxis const> primaryShowerAxis = nullptr,
                     double showerCoreX_m = 0.0,
                     double showerCoreY_m = 0.0,
                     double showerCoreZ_m = 0.0,
                     double telescopeX_m = 0.0,
                     double telescopeY_m = 0.0,
                     double telescopeZ_m = 0.0,
                     double telescopeRadius_m = 0.0,
                     std::function<std::pair<double, double>(double, double)> refractiveIndexFunc = {},
                     double earthRadiusM = 6.371e6,
                     double telescopeAzimuth_rad = -1.0,
                     double telescopeZenith_rad = -1.0,
                     double showerAzimuth_rad = 0.0,
                     double showerZenith_rad = 0.0,
                     bool enableDispersion = true,
                     bool enableCurvature = false,
                     const std::string& absorptionFile = "",
                     double telescopePositionCorrectionFraction = 0.0,
                     std::shared_ptr<RefractiveIndexTable const> refractiveIndexTable = nullptr,
                     bool enableCurvedTable = true);

    // ---- curved-ray table accounting ----------------------------------------
    // The five classes below satisfy, by construction:
    //   total     = bypassed + attempted
    //   attempted = hits + sum(rejected)
    //   sum(rejected) = legacyFallbackSucceeded + legacyFallbackFailed
    //   finalDrop = bypassedLegacyFailed + legacyFallbackFailed
    // A table rejection rescued by the (unchanged) legacy tracer reproduces the
    // baseline acceptance for that ray; a legacy failure does not. Whether a table
    // hit would have failed in the legacy tracer is NOT observable from these
    // counters -- that needs a separate both-routes comparison run.
    struct CurvedTableStats {
      std::size_t bypassed{};                 // ineligible by the predicate
      std::size_t attempted{};                // table lookups actually made
      std::size_t hits{};                     // table hits used
      std::size_t rejected[9]{};              // by CurvedRayTable::Status value
      std::size_t legacyFallbackSucceeded{};  // after a table rejection
      std::size_t legacyFallbackFailed{};
      std::size_t bypassedLegacySucceeded{};  // legacy used because ineligible
      std::size_t bypassedLegacyFailed{};
      std::size_t finalDrop{};
      // per-photon classification (see CurvedTableState)
      std::size_t gatePassed{};
      std::size_t gateRejected{};
      std::size_t tableHitAbove{};
      std::size_t tableHitBelow{};
      /// Rays the table answered with Status::Hit but whose PLANE continuation was
      /// refused: the crossing lies behind the table's sphere impact (beyond
      /// kPlaneBackTolerance_m), or the continuation tracer failed.  These photons are
      /// NOT dropped -- they fall back to the exact plane tracer from the emission, which
      /// is what --disable-cherenkov-curved-table would have produced.  A large number
      /// here means the table is being asked a question it cannot answer for this
      /// geometry (see the tolerance comment in the header).
      std::size_t planeContinuationRefused{};
      /// Refused continuations answered by the one-step plane propagation (setPlaneBackStep).
      std::size_t planeStepServed{};
      /// Plane crossings refused because they lie behind the launch state (mirrors
      /// PlaneBackStats::rejected).  Non-zero on the EMISSION-launched route means a
      /// photon was emitted past the dish plane, i.e. a genuine miss, not a phantom hit.
      std::size_t planeBackRejected{};
      /// Phase 2: Telescope photons refused before tracing because they move outward
      /// from a radius more than one aperture above the dish (provably unrecordable).
      std::size_t upgoingPreCut{};
      /// Phase 2: tracer failures by kind, counted always and logged only a few times.
      std::size_t escapedAtmosphere{};
      std::size_t maxStepsReached{};
      /// Wave 2c/4b: tau taken from the absorption table, and the rays answered by the
      /// exact chord instead (the table rejects them inside a tangency).  Their sum is
      /// the number of rays the curved route gave a tau to; tauMissing counts the rays
      /// where absorption is on but no absorption table exists (build failure), which
      /// get tau = 0 rather than an invented value.
      std::size_t absTableTau{};
      std::size_t absFallbackTau{};
      /// rays answered with the dip/sum rule (path visited the perigee)
      std::size_t absSumRule{};
      /// absorption on but no absorption table at all (build failure): tau = 0, counted
      std::size_t tauMissing{};
      bool tableAvailable{};                  // built and valid this run
      bool tableAttempted{};                  // initialization was run
      std::string unavailableReason;
    };
    CurvedTableStats curvedTableStats() const;
    /// Telescope-mode acceptance counters.  These used to be function-local ints inside
    /// doContinuous() and were never reported, which hid a 43 % aperture loss in the
    /// launch-and-continue configuration (the curved-route summary said "dropped 0"
    /// because the loss happens after traceCurvedGround() returned a stale hit).
    struct TelescopeAcceptanceStats {
      std::size_t hits{};         ///< bunches handed to the recorder
      std::size_t misses{};       ///< dropped after the gate (all reasons)
      std::size_t parallel{};     ///< ... of those, ray parallel to the plane
      std::size_t apertureCut{};  ///< ... of those, outside the dish radius
      /// ---- provenance of the refused backward continuations (Phase A) --------------
      /// Photons whose PLANE continuation the table refused, then re-traced exactly from
      /// the emission, and which the aperture test nevertheless RECORDED.  This is the
      /// entire prize of any continuation improvement: a non-zero count is the only way a
      /// hybrid/step can change the yield (and therefore the physics); 0 means every
      /// continuation change is a pure cost optimisation.
      std::size_t recordedRefused{};
      /// ... of those refused photons, how many the aperture cut (the pre-cuttable ones).
      std::size_t apertureCutRefused{};
    };
    TelescopeAcceptanceStats telescopeAcceptanceStats() const {
      TelescopeAcceptanceStats s;
      s.hits = telHits_.load();
      s.misses = telMisses_.load();
      s.parallel = telParallel_.load();
      s.apertureCut = telApertureCut_.load();
      s.recordedRefused = telHitsRefused_.load();
      s.apertureCutRefused = telApertureCutRefused_.load();
      return s;
    }
    void resetTelescopeAcceptanceStats() const {
      telHits_ = 0; telMisses_ = 0; telParallel_ = 0; telApertureCut_ = 0;
    }
    /// One INFO block with the per-photon classification of the curved route (gate,
    /// table hits split by branch, rejections by status, legacy outcomes).  Call once
    /// at the end of a run: the module has no finalize hook, so this is pull-based.
    void logCurvedTableStats() const;
    /// The last few absorption-table rejections (hA, hB, xi, lambda, status), i.e. the
    /// rays whose tau had to keep the geometry table's own value.  Diagnostics only: the
    /// buffer lives in CurvedAbsorptionTable and holds the last 32 entries.  Empty when
    /// the absorption table does not exist.
    std::vector<CurvedAbsorptionTable::Rejection> absorptionRejections() const;
    /// Reset the counters. Only safe with no tracing in flight.
    void resetCurvedTableStats() const;
    /// True when the table is built, valid and enabled.
    bool curvedTableActive() const;
    void setEnableCurvedTable(bool v) { enableCurvedTable_ = v; }
    bool enableCurvedTable() const { return enableCurvedTable_; }
    /// Directory for the on-disk table cache ("" = disabled).  The geometry and
    /// absorption tables cost 31.3 s + 17.9 s and 249 MB to BUILD and are pure
    /// deterministic functions of the profile and the configuration, so a second
    /// run with the same parameters can read them in ~0.3 s instead.  A cached file
    /// is used ONLY if its embedded key matches this run's parameters and sampled
    /// profile; otherwise it is ignored and the table is rebuilt, so a stale cache
    /// can never affect a result silently.
    void setTableCacheDir(std::string dir) { tableCacheDir_ = std::move(dir); }
    std::string const& tableCacheDir() const { return tableCacheDir_; }
    /// WAVE 5: grazing rejection band [m] applied by the geometry table's lookup guard.
    /// 0 keeps only the structural dh_in_ guard (the pre-wave-5 behaviour); larger values
    /// send the horizon cliff to the exact tracer, which now keeps the table's tau thanks
    /// to the decoupling in the rejection path.
    void setGrazingClearance(double m) { grazingClearanceM_ = (m > 0.0) ? m : 0.0; }
    double grazingClearance() const { return grazingClearanceM_; }

    // ---- 2g-h2n step A: per-photon A/B against the plane integrator -----------
    /// Diagnostic switch.  When count > 0, the first `count` Telescope-mode photons that
    /// the TABLE answers are ALSO integrated with the plane tracer from the same emission
    /// state, and one CSV row per photon is appended to `path`:
    ///
    ///   id, h_emit_m, mu, lambda_nm, status_table,
    ///   L_table_m, L_legacy_m, dL_rel, d_impact_m, x_table, y_table, x_legacy, y_legacy,
    ///   tau_table, tau_legacy, tau_chord_table, tau_chord_legacy, legacy_ok
    ///
    /// The production result is untouched: the A/B trace is an extra call, discarded
    /// afterwards.  `tau_table` is the tabulated value BEFORE the launch-and-continue
    /// segment, `tau_legacy` the plane tracer's own quadrature, and the two `tau_chord`
    /// columns are the exact chord integrals (§24) to each route's own impact point, so a
    /// disagreement can be attributed to the optical depth or to the geometry.
    void enableTraceAB(std::size_t count, std::string path) const;

    /// Step A': the REFEREE for the step-A comparison.  Exact quadrature of
    /// alpha(h, lambda) along the refracted ray with invariant xi = sin(theta_arrival),
    /// using the SAME refractive-index table the absorption table is built from, and
    /// visiting the perigee twice when the photon descends to it and comes back up.
    ///
    /// This replaces the straight-chord referee used first: a chord is not the photon's
    /// path, and at grazing the refracted ray dips to a perigee far below the emission, so
    /// the chord referee made the (correct) table look 537 % high.
    double absorptionTauQuadrature(double lambdaNm, double hEmitAboveSea,
                                   double hObsAboveSea, double xi,
                                   bool descendsAtEmit, int nSamples = 20000) const;
    std::size_t traceABRows() const { return abRows_; }


    // ---- absorption ownership contract --------------------------------------
    // Absorption is DETERMINISTIC: every route produces an optical depth and the caller
    // multiplies the bunch weight by exp(-tau).  No RNG is involved anywhere, so there
    // is nothing to double-count; the state only says WHERE the tau came from:
    //   NotEvaluated          - no absorption integral was computed; the chord-based
    //                           model applies (straight line / curvature disabled)
    //   OpticalDepthAvailable - the tracer integrated tau along the ray (curved table,
    //                           launch-and-continue, or the sphere integrator)
    enum class AbsorptionState { NotEvaluated, OpticalDepthAvailable };

    /// The single seam for the absorption step, so it is testable in isolation.
    /// Returns the survival probability exp(-tau) -- NEVER samples, never consumes
    /// randomness.  tau is the state-appropriate optical depth: the tracer's value for
    /// OpticalDepthAvailable, the exact chord integral for NotEvaluated.
    double absorptionTransmission(AbsorptionState state, double accumulatedTau, double lambdaNm,
                                  double hEmitAboveSea, double hDetAboveSea, double pathLength,
                                  double cosZenith) const;

    /// Number of absorption draws taken.  Always 0 now (the model is deterministic);
    /// kept so tests can assert that no randomness is consumed on any route.
    std::size_t absorptionDrawCount() const { return absorptionDraws_; }
    void resetAbsorptionDrawCount() const { absorptionDraws_ = 0; }

    /// ---- deterministic absorption bookkeeping (weight attenuation) --------------
    /// exp(-tau) is the exact expectation of how many of a bunch's photons survive, so
    /// multiplying the recorded weight by it keeps the yield unbiased and removes only
    /// the binomial variance of the old survival sampling.
    AbsorptionWeightStats const& absorptionWeightStats() const { return absorptionWeights_; }
    void resetAbsorptionWeightStats() const { absorptionWeights_ = AbsorptionWeightStats{}; }
    /// Survival below this is dropped instead of recorded (see AbsorptionWeightStats).
    static constexpr double kAbsorptionKeepFloor = 1.0e-4;

    /// ---- the plane crossing that lies BEHIND the launch state --------------------
    /// A photon cannot reach a plane it has already left.  A crossing at tPlane <= 0 is
    /// therefore a hit ONLY within this tolerance of the launch state, i.e. the
    /// numerical-tangency case of a launch-and-continue whose table sphere impact
    /// coincides with the dish plane.  Farther behind, the crossing is REFUSED (counted
    /// in PlaneBackStats::rejected) and the caller falls back to the exact plane tracer
    /// from the emission.
    ///
    /// Why this is not a no-op: on the 30 deg / telescope configuration (1e7 GeV muon,
    /// 1500 m dish) the sphere impact sits 0.58 * (off-axis distance) BEHIND the dish
    /// plane, i.e. 0.5-870 m for a 1500 m aperture (median ~58 m for the physical 135 m
    /// image).  96 % of the launch-and-continue calls hit this branch, and the old code
    /// scored each of them as a hit at a stale position: 43 % of the photons fell outside
    /// the aperture and the survivors were displaced by up to 1.5 km with arrival times
    /// late by up to 9.5 us.  The tolerance is deliberately tight: the straight-line
    /// advance is accurate to < 1e-3 m over the sub-metre stretch it is meant for.
    static constexpr double kPlaneBackTolerance_m = 1.0;
    /// The same value, for tests and for callers that want to state the rule explicitly.
    double planeBackTolerance() const { return kPlaneBackTolerance_m; }


    // Reset telescope position correction at the start of each event
    void resetTelescopePositionCorrectionForEvent();

    struct TelescopePositionCorrectionResult {
      bool enabled{};
      bool has_update{};
      double offset_local_x_m{};
      double offset_local_y_m{};
      double offset_local_z_m{};
      int last_update_pid{};
    };

    TelescopePositionCorrectionResult getTelescopePositionCorrectionResult() const;

    /// Enable/disable the lightweight per-step profiler (off by default).
    void setProfiling(bool const on) { enableProfiling_ = on; }
    /// Accumulated profile since the last resetProfile().
    ProfileAccumulators const& getProfile() const { return profile_; }
    /// Reset the accumulated profile.
    void resetProfile() const { profile_ = ProfileAccumulators{}; }
    /// Force a fixed segment count in the (non-fast) timing path; 0 = heuristic.
    /// Useful as a high-resolution validation reference.
    void setTimingSegmentsOverride(int const n) { timingSegmentsOverride_ = n; }
    /// True when the closed-form straight-line timing path is active.
    bool fastTimingEnabled() const { return enableFastTiming_; }
    /// Force the closed-form straight-line timing path on/off (validation toggle).
    /// Disabling it falls back to the segment loop.
    void setFastTiming(bool const on) { enableFastTiming_ = on; }

    // ---- Phase 3: tracer integrator selection (see TracerIntegrator) ------------
    void setTracerIntegrator(TracerIntegrator const t) { tracerIntegrator_ = t; }
    TracerIntegrator tracerIntegrator() const { return tracerIntegrator_; }
    /// DOPRI5 tolerances: absolute position [m], absolute+relative direction
    /// (dimensionless), absolute optical-path/group-path [m].  Deliberately NOT scaled
    /// by the Earth-centred radius: 1e-9 of 6.4e6 m would be 6 mm of impact error.
    void setDopriTolerances(double const atolPos_m, double const atolDir,
                            double const atolOpt_m) {
      dopriAtolPos_m_ = (atolPos_m > 0.0) ? atolPos_m : 1.0e-9;
      dopriAtolDir_ = (atolDir > 0.0) ? atolDir : 1.0e-15;
      dopriAtolOpt_m_ = (atolOpt_m > 0.0) ? atolOpt_m : 1.0e-10;
    }
    double dopriAtolPos() const { return dopriAtolPos_m_; }
    /// Minimum step (failure guard) and maximum step [m].  A maximum <= 0 means "use the
    /// RK4 heuristic cap" (H_local/20 capped at 1000 m, plus the radial cap), which is
    /// what keeps the DOPRI5 path inside the region where it is validated.
    void setDopriStepLimits(double const minStep_m, double const maxStep_m) {
      dopriMinStep_m_ = (minStep_m > 0.0) ? minStep_m : 1.0e-3;
      dopriMaxStep_m_ = (maxStep_m > 0.0) ? maxStep_m : 0.0;
    }
    double dopriMaxStep() const { return dopriMaxStep_m_; }
    double dopriMinStep() const { return dopriMinStep_m_; }

    // ---- Phase 4, step 3: impact-aware accuracy control --------------------------
    /// Impact budget [m].  When > 0, a step is shortened until the estimated error
    /// PROJECTED ONTO THE TARGET PLANE is within that ray's share of the budget.  The
    /// projection is what the plain per-component tolerance cannot express: a position
    /// error along the plane normal moves the hit by delta/(n.u), which for a shallow ray
    /// is tens of times the error itself (phase4_plan.md, step 3).
    /// 0 (the default) disables the control and leaves the tracer bit-identical to Phase 3.
    void setImpactBudget(double const b_m) { impactBudget_m_ = (b_m > 0.0) ? b_m : 0.0; }
    double impactBudget() const { return impactBudget_m_; }
    /// Crossing correction: re-land the crossing step ON the plane so the 5th-order state,
    /// rather than the quartic interpolant's interior value, is the hit.
    void setCrossingRelanding(bool const on) { crossingRelanding_ = on; }
    bool crossingRelanding() const { return crossingRelanding_; }
    /// Rays whose impact budget could not be met even at the minimum step, i.e. traced but
    /// NOT certified.  Reported, never silent.
    std::size_t impactUncertified() const { return impactUncertified_.load(); }
    // ---- diagnostics for the UNCERTIFIED population (task 6) ---------------------
    /// Of the uncertified rays: how many were served by each branch.
    std::size_t impactUncDopri() const { return impactUncDopri_.load(); }
    std::size_t impactUncTangent() const { return impactUncTangent_.load(); }
    /// Accumulated PROJECTED local error sum_k |dX_k| of the worst uncertified ray [m].
    /// This is the tracer's own estimate of that ray's impact-error scale -- an estimate,
    /// not a bound, and it is NOT a substitute for a reference measurement.
    double impactMaxSum() const { return impactMaxSum_.load(); }
    /// Of the uncertified rays, how many have sum_k |dX_k| > 1 mm (the stated goal).
    std::size_t impactOver1mm() const { return impactOver1mm_.load(); }
    /// Smallest |n.u| (ray-to-plane-normal cosine) seen on an uncertified ray: 1 = head-on,
    /// 0 = the ray runs in the plane.  This is the geometric cause of the amplification.
    double impactMinCn() const { return impactMinCn_.load(); }

    /// Aggregated tracer counters for the run (see TracerStats).
    TracerStats tracerStats() const;
    void resetTracerStats() const;

    // ---- ray-tracing wall time (always measured, independent of --enable-cherenkov-profile)
    /// Time spent inside the ray-tracing paths: `traceCurvedGround` (gate, geometry-table
    /// lookup, exact-tracer fallbacks, plane continuation) plus the one-off preparation of
    /// the geometry/absorption tables on the first traced ray.  Photon production and the
    /// per-bunch bookkeeping (travel time, absorption draw, recorder) are NOT included.
    ///
    /// Measured on every run, so a caller can report the cascade time net of the ray-tracing
    /// loop, which runs INSIDE `EAS.run()` (the photons are produced and traced per tracking
    /// step).  The cost is two steady_clock reads per traced ray; with the serial photon loop
    /// this build uses, the value is exactly the wall time to subtract.
    double rayTraceSeconds() const { return rayTraceSeconds_.load(); }
    /// The part of rayTraceSeconds() spent preparing the geometry/absorption tables (cache
    /// load or build) on the first traced ray.  One-off per run, so subtract it from
    /// rayTraceSeconds() for a per-ray view of the tracer.
    double rayTraceTablePrepSeconds() const { return rayTraceTablePrepSeconds_.load(); }
    void resetRayTraceSeconds() const { rayTraceSeconds_ = 0.0; rayTraceTablePrepSeconds_ = 0.0; }

    /// Set the Cherenkov bunch size (photons per bunch). Larger bunches reduce the
    /// number of bunches (hence output size and CPU cost) at the price of coarser
    /// statistical granularity. Intended to be called per event with an
    /// energy-dependent value (CORSIKA 7 CERSIZ-like). Ignored if <= 0.
    void setBunchSize(double const b) { if (b > 0.0) { fBunchSize = b; } }
    double getBunchSize() const { return fBunchSize; }

    /// Fix A: draw the emission point of each bunch from the yield-weighted distribution
    /// inside its tracking step (default, physically correct) instead of placing it
    /// uniformly along the step (legacy A/B behaviour).  The step total, the Poisson draw
    /// and the bunch weights are unaffected by this switch; only the altitude/spatial
    /// distribution of the emitted light changes.  See --cherenkov-uniform-emission.
    void setYieldWeightedEmission(bool const on) { enableYieldWeightedEmission_ = on; }
    bool yieldWeightedEmission() const { return enableYieldWeightedEmission_; }

    template <typename TParticle, typename TTrack>
    corsika::units::si::LengthType
    getMaxStepLength(TParticle const& particle, TTrack const& track) const;

    // REQUIRED by ContinuousProcess
    template <typename TParticle>
    corsika::ProcessReturn doContinuous(corsika::Step<TParticle>& step,
                                        bool const stepLimit) const;
  };

} // namespace corsika::cherenkov

#include <corsika/modules/cherenkov/Cherenkov.inl>

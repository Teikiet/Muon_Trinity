#include <cstdlib>  // getenv for the step-C diagnostic
#include <corsika/framework/core/PhysicalUnits.hpp>
#include <corsika/framework/core/Logging.hpp>
#include <corsika/framework/core/ParticleProperties.hpp>
#include <corsika/framework/core/Step.hpp>
#include <corsika/framework/random/RNGManager.hpp>

#include <algorithm>
#include <chrono>
#include <cmath>

namespace corsika::cherenkov {

  using namespace corsika::units::si;

  // ---------------------------------------------------------------------------
  // Phase 1 (geometry): cubic Hermite dense output for one RK4 step.
  //
  // The tracers already carry the position AND the direction as RK4 state, so the
  // endpoint tangents (ds*u0, ds*u1) are known.  Interpolating the position with
  // them -- instead of linearly between the two step ends, i.e. along the chord --
  // is what makes the crossing of a surface *inside* the step accurate.
  //
  // Why this matters: the chord-to-arc sagitta is c^2/(8*rho) with rho ~ 5e6 m
  // (1/r + n'/n), i.e. 1.3-1.9 mm at the production step sizes (300-400 m).  That
  // was the dominant geometry error of both tracers, two orders above their RK4
  // truncation (< 0.1 um at the same step size).  Measured on a 2-D vertical
  // section (exp atmosphere): linear 1.92 mm at 126 steps -> < 0.001 mm with this
  // interpolation, at the same step count.
  //
  // The direction is taken from the Hermite TANGENT (renormalised).  It equals the
  // endpoint directions exactly at t = 0 and t = 1, and avoids the previous
  // end-of-step direction, whose error is (1-alpha)*ds*kappa ~ 8e-5 rad at 400 m.
  // ---------------------------------------------------------------------------
  namespace {
    struct HermiteStep {
      double x0{0.0}, z0{0.0}, ux0{0.0}, uz0{0.0}; // step start (position, unit dir)
      double x1{0.0}, z1{0.0}, ux1{0.0}, uz1{0.0}; // step end
      double ds{0.0};                             // step arc length

      /// Position at t in [0,1] [m].
      inline void pos(double const t, double& x, double& z) const noexcept {
        double const t2 = t * t;
        double const t3 = t2 * t;
        double const h00 = 2.0 * t3 - 3.0 * t2 + 1.0;
        double const h10 = t3 - 2.0 * t2 + t;
        double const h01 = -2.0 * t3 + 3.0 * t2;
        double const h11 = t3 - t2;
        x = h00 * x0 + h10 * ds * ux0 + h01 * x1 + h11 * ds * ux1;
        z = h00 * z0 + h10 * ds * uz0 + h01 * z1 + h11 * ds * uz1;
      }

      /// d(position)/dt [m]; the tangent direction is this, normalised.
      inline void dpos(double const t, double& dx, double& dz) const noexcept {
        double const t2 = t * t;
        double const d00 = 6.0 * t2 - 6.0 * t;
        double const d10 = 3.0 * t2 - 4.0 * t + 1.0;
        double const d01 = -6.0 * t2 + 6.0 * t;
        double const d11 = 3.0 * t2 - 2.0 * t;
        dx = d00 * x0 + d10 * ds * ux0 + d01 * x1 + d11 * ds * ux1;
        dz = d00 * z0 + d10 * ds * uz0 + d01 * z1 + d11 * ds * uz1;
      }

      /// Unit direction at t in [0,1]; exactly the endpoint directions at t=0,1.
      inline void dir(double const t, double& ux, double& uz) const noexcept {
        double dx = 0.0, dz = 0.0;
        dpos(t, dx, dz);
        double const n = std::sqrt(dx * dx + dz * dz);
        if (n > 1.0e-300) {
          ux = dx / n;
          uz = dz / n;
        } else {
          ux = ux1;
          uz = uz1;
        }
      }
    };
  } // namespace

  inline CherenkovProcess::CherenkovProcess(
      double refractiveIndex,
      double lambdaMin,
      double lambdaMax,
      double bunchSize,
      double groundZ_m,
      HitRecorder recorder,
      ProjectionMode mode,
      std::shared_ptr<corsika::media::ShowerAxis const> primaryShowerAxis,
      double showerCoreX_m,
      double showerCoreY_m,
      double showerCoreZ_m,
      double telescopeX_m,
      double telescopeY_m,
      double telescopeZ_m,
      double telescopeRadius_m,
      std::function<std::pair<double, double>(double, double)> refractiveIndexFunc,
      double earthRadiusM,
      double telescopeAzimuth_rad,
      double telescopeZenith_rad,
      double showerAzimuth_rad,
      double showerZenith_rad,
      bool enableDispersion,
      bool enableCurvature,
      const std::string& absorptionFile,
      double telescopePositionCorrectionFraction,
      std::shared_ptr<RefractiveIndexTable const> refractiveIndexTable,
      bool enableCurvedTable)
      : refractiveIndex_(refractiveIndex)
      , fLambdaMin(lambdaMin)
      , fLambdaMax(lambdaMax)
      , fBunchSize(bunchSize)
      , groundZ_m_(groundZ_m)
      , earthRadiusM_(earthRadiusM)
      , projectionMode_(mode)
      , primaryShowerAxis_(primaryShowerAxis)
      , showerCoreX_m_(showerCoreX_m)
      , showerCoreY_m_(showerCoreY_m)
      , showerCoreZ_m_(showerCoreZ_m)
      , telescopeX_m_(telescopeX_m)
      , telescopeY_m_(telescopeY_m)
      , telescopeZ_m_(telescopeZ_m)
      , telescopeRadius_m_(telescopeRadius_m)
      , telescopeXOriginal_m_(telescopeX_m)
      , telescopeYOriginal_m_(telescopeY_m)
      , telescopeZOriginal_m_(telescopeZ_m)
      , telescopeAzimuth_rad_(telescopeAzimuth_rad)
      , telescopeZenith_rad_(telescopeZenith_rad)
      , showerAzimuth_rad_(showerAzimuth_rad)
      , showerZenith_rad_(showerZenith_rad)
      , refractiveIndexFunc_(std::move(refractiveIndexFunc))
      , enableDispersion_(enableDispersion)
      , enableCurvature_(enableCurvature)
      , enableAbsorption_(false)
      , recorder_(std::move(recorder))
      , logger_(corsika::get_logger("CherenkovProcess"))
      , absorptionRNG_(std::mt19937_64(98765))
      , refractiveIndexTable_(std::move(refractiveIndexTable))
      , enableFastTiming_(false)
      , enableCurvedTable_(enableCurvedTable)
  {

    // Load atmospheric absorption table if file is provided
    if (!absorptionFile.empty()) {
      try {
        absorptionTable_.load(absorptionFile);
        enableAbsorption_ = true;
        auto [wl_min, wl_max] = absorptionTable_.getWavelengthRange();
        auto [h_min, h_max] = absorptionTable_.getHeightRange();
        CORSIKA_LOGGER_INFO(
            logger_,
            "Atmospheric absorption enabled: file={}, wavelength range=[{}, {}] nm, height range=[{}, {}] m",
            absorptionFile, wl_min, wl_max, h_min, h_max);
      } catch (const std::exception& e) {
        CORSIKA_LOGGER_ERROR(logger_, "Failed to load absorption file '{}': {}", absorptionFile, e.what());
        enableAbsorption_ = false;
      }
    }
    
    // Build extinction coefficient function if absorption table is loaded
    if (absorptionTable_.isLoaded()) {
      extinctionCoeffFunc_ = [this](double h_m, double lambda_nm) -> double {
        // Local extinction coefficient = d tau / d h of the table's interpolant.
        //
        // This used to be a symmetric +-25 m box average.  A box average is unbiased
        // only for a path that samples both sides of a height NODE equally, and the
        // shipped MODTRAN table has 1 km slabs: a grazing ray that stays just above a
        // node received the AVERAGE of the two slab slopes over tens of kilometres
        // (at h = 2000 m: 8.97e-5 instead of the 4.01e-5 of the slab it is in).
        // Narrowing the box cannot fix that -- at a node the average is
        // width-independent -- so this is a one-sided difference instead: it returns
        // the slope of the slab the point is actually in, which is exactly the model
        // the acceptance reference integrates (tau piecewise linear in altitude).
        // Measured on the frozen set this removed the last four >1 % cells:
        // 2000/100 8.5 % -> <0.02 %, 3000/10 2.0 %, 2000/50 1.3 %, 3000/50 1.2 %.
        auto const height_range = absorptionTable_.getHeightRange();
        double constexpr kDh_m = 1.0;
        double const hc = std::max(height_range.first, std::min(height_range.second, h_m));
        double h_lo = std::max(height_range.first, hc);
        double h_hi = std::min(height_range.second, h_lo + kDh_m);
        if (h_hi - h_lo < 1.0e-6) {  // at the top of the table: step down instead
          h_hi = hc;
          h_lo = std::max(height_range.first, h_hi - kDh_m);
        }
        double const actual_dh = h_hi - h_lo;
        if (actual_dh <= 0.0) return 0.0;
        double const tau_lo = absorptionTable_.getOpticalDepth(lambda_nm, h_lo);
        double const tau_hi = absorptionTable_.getOpticalDepth(lambda_nm, h_hi);
        // CONVENTION: the shipped tables (and tools/convert_npz_to_dat.py, which passes
        // CHASM ecoeff through unchanged) store the CUMULATIVE COLUMN from the ground
        // up, i.e. tau(h) = int_0^h alpha dh, so tau INCREASES with h and the local
        // extinction is +d tau/dh. The previous (tau_lo - tau_hi) assumed the opposite
        // ordering and returned exactly 0 for every h with the shipped profiles, which
        // silently disabled the tracer's optical-depth integration.
        return std::max(0.0, (tau_hi - tau_lo) / actual_dh);
      };
    }

    computeTelescopeBasis();

    // --- closed-form straight-line timing setup (P1) -------------------------
    // The fast path requires a valid vertical refractivity table AND a separable
    // refractive-index function, n(z,lam)-1 = N(z)*f(lam). A cheap four-point check
    // detects non-separable functions and falls back to the segment loop.
    if (refractiveIndexTable_ && refractiveIndexTable_->valid() && refractiveIndexFunc_) {
      // Rank-1 check on a small grid: n(z,lam)-1 must equal N(z)*f(lam), i.e.
      // M[i][j]*M[i2][j2] == M[i][j2]*M[i2][j] for all i,i2 (heights) and j,j2
      // (wavelengths). Sampling a grid (rather than four points) makes it much
      // harder for a non-separable model to pass by chance.
      constexpr int nz = 4;
      constexpr int nl = 4;
      double M[nz][nl];
      double maxAbs = 0.0;
      for (int i = 0; i < nz; ++i) {
        double const zi = refractiveIndexTable_->zMin() +
                          (0.05 + 0.30 * i) *
                              (refractiveIndexTable_->zMax() - refractiveIndexTable_->zMin());
        for (int j = 0; j < nl; ++j) {
          double const lam =
              fLambdaMin + (fLambdaMax - fLambdaMin) * j / double(nl - 1);
          M[i][j] = refractiveIndexFunc_(zi - earthRadiusM_, lam).second - 1.0;
          maxAbs = std::max(maxAbs, std::abs(M[i][j]));
        }
      }
      double maxDet = 0.0;
      for (int i = 0; i < nz; ++i) {
        for (int i2 = i + 1; i2 < nz; ++i2) {
          for (int j = 0; j < nl; ++j) {
            for (int j2 = j + 1; j2 < nl; ++j2) {
              maxDet = std::max(maxDet, std::abs(M[i][j] * M[i2][j2] - M[i][j2] * M[i2][j]));
            }
          }
        }
      }
      bool const separable =
          (maxDet <= 1e-6 * std::max(maxAbs * maxAbs, 1e-30));
      enableFastTiming_ = separable;
      separableIndex_ = separable;
      CORSIKA_LOGGER_INFO(
          logger_,
          "Cherenkov closed-form timing {} (table nodes={}, separability grid {}x{}, "
          "maxDet={:.3e}, scale={:.3e})",
          enableFastTiming_ ? "ENABLED" : "disabled", refractiveIndexTable_->size(), nz, nl,
          maxDet, maxAbs * maxAbs);
    } else {
      CORSIKA_LOGGER_INFO(logger_,
                          "Cherenkov closed-form timing disabled (no refractive-index table)");
    }

    // Configure telescope position correction
    double const clamped_fraction = std::max(0.0, std::min(1.0, telescopePositionCorrectionFraction));
    telescopePositionCorrectionFraction_ = clamped_fraction;
    enableTelescopePositionCorrection_ = (clamped_fraction > 0.0);
    if (enableTelescopePositionCorrection_) {
      double const inv = 1.0 / clamped_fraction;
      telescopePositionCorrectionInterval_ =
          std::max<std::size_t>(1, static_cast<std::size_t>(std::llround(inv)));
    } else {
      telescopePositionCorrectionInterval_ = 0;
    }
    telescopePositionCorrectionStepCounter_ = 0;
    telescopePositionCorrectionCandidateValid_ = false;
    telescopePositionCorrectionLastUpdateValid_ = false;
    telescopePositionCorrectionLastUpdatePid_ = 0;

    std::string modeStr = (mode == ProjectionMode::Ground ? "Ground" : 
                          (mode == ProjectionMode::ShowerAxis ? "ShowerAxis" : "Telescope"));
    CORSIKA_LOGGER_INFO(
        logger_,
        "CherenkovProcess initialized: n={}, lambda=[{},{}] nm, groundZ={} m, earthRadius={} m, mode={}, absorption={}",
        refractiveIndex_, fLambdaMin, fLambdaMax, groundZ_m_, earthRadiusM_, modeStr, enableAbsorption_ ? "on" : "off");
    
    if (mode == ProjectionMode::Telescope) {
      CORSIKA_LOGGER_INFO(
          logger_,
          "Telescope surface: position=({}, {}, {}) m, radius={} m, azimuth={:.4f} rad, zenith={:.4f} rad",
          telescopeX_m_, telescopeY_m_, telescopeZ_m_, telescopeRadius_m_, 
          telescopeAzimuth_rad_, telescopeZenith_rad_);
    }
  }

  // Helper function to compute local atmospheric scale height from refractive index gradient
  inline double CherenkovProcess::computeLocalScaleHeight(double z) const {
    if (!refractiveIndexFunc_) return 8000.0;  // default
    
    double const dz = 100.0;  // small altitude step in meters
    // Use reference wavelength 400nm for scale height calculation (phase index)
    double const n1 = refractiveIndexFunc_(z, 400.0).first;
    double const n2 = refractiveIndexFunc_(z + dz, 400.0).first;
    double const N1 = n1 - 1.0;
    double const N2 = n2 - 1.0;
    
    // Guard against invalid refractivity values
    if (N1 <= 1e-12 || N2 <= 1e-12 || N2 >= N1) {
      return 8000.0;  // fallback for extreme altitudes
    }
    
    // Guard against N2 being too close to N1 (where log(N2/N1) → 0)
    // This would cause unreasonably large scale heights or division by near-zero
    double const ratio = N2 / N1;
    double const log_ratio = std::log(ratio);
    
    // If magnitude of logarithm is too small, the gradient is too flat
    if (std::abs(log_ratio) < 1e-6) {
      return 8000.0;  // fallback when gradient is effectively zero
    }
    
    // H = -dz / ln(N2/N1)
    return -dz / log_ratio;
  }

  inline void CherenkovProcess::computeTelescopeBasis() noexcept {
    double const cos_zen = std::cos(telescopeZenith_rad_);
    double const sin_zen = std::sin(telescopeZenith_rad_);
    double const cos_az = std::cos(telescopeAzimuth_rad_);
    double const sin_az = std::sin(telescopeAzimuth_rad_);

    // Z-axis points in the telescope direction (azimuth, zenith)
    telescopeBasisZ_x_ = sin_zen * cos_az;
    telescopeBasisZ_y_ = sin_zen * sin_az;
    telescopeBasisZ_z_ = -cos_zen;  // Negative because zenith 0 points down

    // X-axis is parallel to ground and perpendicular to Z-axis
    double const horiz_norm = std::sqrt(telescopeBasisZ_x_ * telescopeBasisZ_x_ +
                                       telescopeBasisZ_y_ * telescopeBasisZ_y_);
    if (horiz_norm > 1e-10) {
      telescopeBasisX_x_ = -sin_az;
      telescopeBasisX_y_ = cos_az;
      telescopeBasisX_z_ = 0.0;
    } else {
      telescopeBasisX_x_ = 1.0;
      telescopeBasisX_y_ = 0.0;
      telescopeBasisX_z_ = 0.0;
    }

    // Y-axis completes the right-handed system: Y = Z x X
    telescopeBasisY_x_ = telescopeBasisZ_y_ * telescopeBasisX_z_ -
                         telescopeBasisZ_z_ * telescopeBasisX_y_;
    telescopeBasisY_y_ = telescopeBasisZ_z_ * telescopeBasisX_x_ -
                         telescopeBasisZ_x_ * telescopeBasisX_z_;
    telescopeBasisY_z_ = telescopeBasisZ_x_ * telescopeBasisX_y_ -
                         telescopeBasisZ_y_ * telescopeBasisX_x_;
  }

  inline void CherenkovProcess::handleTelescopePositionCorrection(
      double energy_GeV,
      double pos_x_m,
      double pos_y_m,
      double pos_z_m,
      double dir_x,
      double dir_y,
      double dir_z,
      int pid) const {
    if (!enableTelescopePositionCorrection_ ||
        projectionMode_ != ProjectionMode::Telescope ||
        telescopePositionCorrectionInterval_ == 0) {
      return;
    }

    std::lock_guard<std::mutex> lock(telescopePositionCorrectionMutex_);

    if (!telescopePositionCorrectionCandidateValid_ ||
        energy_GeV > telescopePositionCorrectionCandidateEnergyGeV_) {
      telescopePositionCorrectionCandidateValid_ = true;
      telescopePositionCorrectionCandidateEnergyGeV_ = energy_GeV;
      telescopePositionCorrectionCandidatePid_ = pid;
      telescopePositionCorrectionCandidatePosX_m_ = pos_x_m;
      telescopePositionCorrectionCandidatePosY_m_ = pos_y_m;
      telescopePositionCorrectionCandidatePosZ_m_ = pos_z_m;
      telescopePositionCorrectionCandidateDirX_ = dir_x;
      telescopePositionCorrectionCandidateDirY_ = dir_y;
      telescopePositionCorrectionCandidateDirZ_ = dir_z;
    }

    ++telescopePositionCorrectionStepCounter_;
    if (telescopePositionCorrectionStepCounter_ >= telescopePositionCorrectionInterval_) {
      if (telescopePositionCorrectionCandidateValid_) {
        bool const updated = applyTelescopePositionCorrectionCandidate();
        if (updated) {
          telescopePositionCorrectionLastUpdateValid_ = true;
          telescopePositionCorrectionLastUpdatePid_ = telescopePositionCorrectionCandidatePid_;
        }
      }
      telescopePositionCorrectionStepCounter_ = 0;
      telescopePositionCorrectionCandidateValid_ = false;
    }
  }

  inline bool CherenkovProcess::applyTelescopePositionCorrectionCandidate() const {
    double const num = (telescopeX_m_ - telescopePositionCorrectionCandidatePosX_m_) * telescopeBasisZ_x_ +
                       (telescopeY_m_ - telescopePositionCorrectionCandidatePosY_m_) * telescopeBasisZ_y_ +
                       (telescopeZ_m_ - telescopePositionCorrectionCandidatePosZ_m_) * telescopeBasisZ_z_;
    double const den = telescopePositionCorrectionCandidateDirX_ * telescopeBasisZ_x_ +
                       telescopePositionCorrectionCandidateDirY_ * telescopeBasisZ_y_ +
                       telescopePositionCorrectionCandidateDirZ_ * telescopeBasisZ_z_;
    if (std::abs(den) < 1e-10) {
      return false;
    }

    double const t_hit = num / den;
    if (t_hit <= 0.0) {
      return false;
    }

    telescopeX_m_ = telescopePositionCorrectionCandidatePosX_m_ + t_hit * telescopePositionCorrectionCandidateDirX_;
    telescopeY_m_ = telescopePositionCorrectionCandidatePosY_m_ + t_hit * telescopePositionCorrectionCandidateDirY_;
    telescopeZ_m_ = telescopePositionCorrectionCandidatePosZ_m_ + t_hit * telescopePositionCorrectionCandidateDirZ_;
    return true;
  }

  inline void CherenkovProcess::resetTelescopePositionCorrectionForEvent() {
    std::lock_guard<std::mutex> lock(telescopePositionCorrectionMutex_);
    telescopeX_m_ = telescopeXOriginal_m_;
    telescopeY_m_ = telescopeYOriginal_m_;
    telescopeZ_m_ = telescopeZOriginal_m_;
    telescopePositionCorrectionStepCounter_ = 0;
    telescopePositionCorrectionCandidateValid_ = false;
    telescopePositionCorrectionLastUpdateValid_ = false;
    telescopePositionCorrectionLastUpdatePid_ = 0;
  }

  inline CherenkovProcess::TelescopePositionCorrectionResult
  CherenkovProcess::getTelescopePositionCorrectionResult() const {
    TelescopePositionCorrectionResult result;
    result.enabled = enableTelescopePositionCorrection_;
    std::lock_guard<std::mutex> lock(telescopePositionCorrectionMutex_);
    double const dx = telescopeX_m_ - telescopeXOriginal_m_;
    double const dy = telescopeY_m_ - telescopeYOriginal_m_;
    double const dz = telescopeZ_m_ - telescopeZOriginal_m_;
    result.offset_local_x_m = dx * telescopeBasisX_x_ + dy * telescopeBasisX_y_ + dz * telescopeBasisX_z_;
    result.offset_local_y_m = dx * telescopeBasisY_x_ + dy * telescopeBasisY_y_ + dz * telescopeBasisY_z_;
    result.offset_local_z_m = dx * telescopeBasisZ_x_ + dy * telescopeBasisZ_y_ + dz * telescopeBasisZ_z_;
    result.has_update = telescopePositionCorrectionLastUpdateValid_;
    result.last_update_pid = telescopePositionCorrectionLastUpdatePid_;
    return result;
  }

  // Ray trace photon in a spherically stratified atmosphere to a tilted plane (Bouguer's formula)
  // n(r) * r * sin(theta) = constant along the ray
  // Uses FULL SPHERICAL GEOMETRY (Earth-centered coordinates) for accurate Bouguer invariant
  // Properly handles super-inclined/grazing rays
  inline bool CherenkovProcess::rayTraceSphericalToPlane(
      double x0, double y0, double z0_altitude,
      double dx, double dy, double dz,
      double plane_x, double plane_y, double plane_z,
      double norm_x, double norm_y, double norm_z,
      double& x_impact, double& y_impact, double& z_impact,
      double& optical_path, double& geometric_path,
      double lambdaNm,
      double& accumulated_tau,
      double& dx_impact, double& dy_impact, double& dz_impact,
      double maxRadialStep_m) const {

    // --- Step 2m (2g-h2l): the CERTIFIED engine, with a different stop ---------
    // This tracer now runs the same integrator as rayTraceSpherical(): a fixed
    // propagation-plane frame, the direction carried as state, RK4 on
    // (position, direction), one transverse step controller with a radial cap, and a
    // tau quadrature fixed in altitude.  Only the stopping surface differs: the signed
    // distance to the telescope plane, which is AFFINE in the plane coordinates
    //     d(x_plane, z_plane) = A*x_plane + B*z_plane - C,
    // so the crossing fraction is exact in position.
    //
    // The previous Bouguer walk was replaced, not repaired.  Measured with the new
    // acceptance set (testCherenkovPlaneTracerAcceptance, 90 deg pointing):
    //   * it advanced the transverse coordinate with dx_sign = -1 and
    //     az_sign = (t_hat_y >= 0 ? +1 : -1), while t_hat is DEFINED as the
    //     tangential part of the photon direction, so u.t_hat = +sin(theta0) > 0
    //     ALWAYS: the ray was walked BACKWARDS in the transverse coordinate, never
    //     reached the plane and escaped at h = 100 km (48/48 set-A cells and 18/18
    //     set-C cells returned "no path");
    //   * dr = |dx cos(theta)/(sin(theta)cos(alpha) + cos(theta)sin(alpha))| divides
    //     by zero for near-vertical rays (h_cur = inf at step 1);
    //   * the 1 km chord branch required direction == -1, i.e. it could never fire for
    //     the ascending half of the field of view.
    // Reusing the certified machinery also gives the 90 deg case its measured
    // behaviour: theta step-insensitivity, 1e-5 geometry, tau <= 0.5 %.

    if (!refractiveIndexFunc_) {
      CORSIKA_LOGGER_WARN(logger_, "rayTraceSphericalToPlane: no refractiveIndexFunc");
      return false;
    }

    // ---- Phase 3: opt-in adaptive integrator ------------------------------------
    // The RK4 path below is the reference, the acceptance-test subject and the
    // fallback; DOPRI5 is taken only when it is enabled AND has what its error control
    // needs (a separable index and a valid table, so the Sigma component scales with
    // f_group).
    bool const tangentReady = separableIndex_ && refractiveIndexTable_ &&
                              refractiveIndexTable_->valid();
    if (tangentReady && (tracerIntegrator_ == TracerIntegrator::TANGENT ||
                         tracerIntegrator_ == TracerIntegrator::AUTO)) {
      // The tangent attempt is cheap when it refuses (the bracket solve rejects before any
      // stepping), and AUTO falls back to the regular tracer for the SAME ray, so a ray
      // is never lost.  A refusal is counted, never silent.
      if (rayTracePlaneTangent(x0, y0, z0_altitude, dx, dy, dz, plane_x, plane_y,
                               plane_z, norm_x, norm_y, norm_z, x_impact, y_impact,
                               z_impact, optical_path, geometric_path, lambdaNm,
                               accumulated_tau, dx_impact, dy_impact, dz_impact,
                               maxRadialStep_m)) {
        return true;
      }
      if (tracerIntegrator_ == TracerIntegrator::AUTO) ++trTangentFallbacks_;
      if (tracerIntegrator_ == TracerIntegrator::TANGENT) return false;
      // AUTO: fall through to the regular tracer below.
    }
    if ((tracerIntegrator_ == TracerIntegrator::DOPRI5 ||
         tracerIntegrator_ == TracerIntegrator::AUTO) &&
        separableIndex_ && refractiveIndexTable_ && refractiveIndexTable_->valid()) {
      return rayTracePlaneDopri(x0, y0, z0_altitude, dx, dy, dz, plane_x, plane_y,
                                plane_z, norm_x, norm_y, norm_z, x_impact, y_impact,
                                z_impact, optical_path, geometric_path, lambdaNm,
                                accumulated_tau, dx_impact, dy_impact, dz_impact,
                                maxRadialStep_m);
    }
    ++trRk4Rays_;

    // Absorption is NOT sampled here: the tracer's only job is geometry + tau (see
    // absorptionTransmission).  Nothing below consumes randomness.

    double const R_E = earthRadiusM_;
    double const px = x0, py = y0, pz = z0_altitude;
    double const r0 = std::sqrt(px * px + py * py + pz * pz);
    if (!(r0 > 0.0)) return false;

    double const r_hat_x = px / r0, r_hat_y = py / r0, r_hat_z = pz / r0;
    double const cos_theta0 = dx * r_hat_x + dy * r_hat_y + dz * r_hat_z;
    double const sin_theta0 = std::sqrt(std::max(0.0, 1.0 - cos_theta0 * cos_theta0));

    // Tangential unit vector.  By construction u.t_hat = sin(theta0) >= 0, so with
    // pos = z_plane*r_hat + x_plane*t_hat the x_plane coordinate always grows along
    // the photon (no sign hack, no mirror).
    double const tang_x = dx - cos_theta0 * r_hat_x;
    double const tang_y = dy - cos_theta0 * r_hat_y;
    double const tang_z = dz - cos_theta0 * r_hat_z;
    double const tang_mag = std::sqrt(tang_x * tang_x + tang_y * tang_y + tang_z * tang_z);
    double t_hat_x, t_hat_y, t_hat_z;
    if (tang_mag > 1e-12) {
      t_hat_x = tang_x / tang_mag;
      t_hat_y = tang_y / tang_mag;
      t_hat_z = tang_z / tang_mag;
    } else {
      double ref_x = 0.0, ref_y = 0.0, ref_z = 1.0;
      if (std::abs(r_hat_z) > 0.9) { ref_x = 1.0; ref_y = 0.0; ref_z = 0.0; }
      t_hat_x = r_hat_y * ref_z - r_hat_z * ref_y;
      t_hat_y = r_hat_z * ref_x - r_hat_x * ref_z;
      t_hat_z = r_hat_x * ref_y - r_hat_y * ref_x;
      double const tn = std::sqrt(t_hat_x * t_hat_x + t_hat_y * t_hat_y + t_hat_z * t_hat_z);
      t_hat_x /= tn;
      t_hat_y /= tn;
      t_hat_z /= tn;
    }

    // Signed distance to the plane, in plane coordinates.
    double const A = t_hat_x * norm_x + t_hat_y * norm_y + t_hat_z * norm_z;
    double const B = r_hat_x * norm_x + r_hat_y * norm_y + r_hat_z * norm_z;
    double const Cp = plane_x * norm_x + plane_y * norm_y + plane_z * norm_z;
    if (std::abs(A) < 1e-15 && std::abs(B) < 1e-15) return false;  // degenerate plane

    // tau quadrature (Step 3b): fixed in altitude, floored by the transverse length.
    constexpr double kTauSubStep_m = 10.0;
    constexpr double kTauSubStepTransverse_m = 50.0;

    double x_plane = 0.0, z_plane = r0, r_cur = r0;
    double u_x_plane = sin_theta0, u_z_plane = cos_theta0;
    double d_cur = A * x_plane + B * z_plane - Cp;

    int const max_steps = 10000;
    double const max_altitude = 100000.0;

    double x_prev = x_plane, z_prev = z_plane, r_prev = r_cur;
    double up_x = u_x_plane, up_z = u_z_plane;   // direction at the step start (Hermite)
    double optical_prev = optical_path, geometric_prev = geometric_path;
    double tau_prev = accumulated_tau;
    double d_prev = d_cur;

    // ---- Phase 1: index and group path straight from the refractive-index table ----
    // When n(z,lam)-1 = N(z)*f(lam) is separable (measured in the ctor) the tracers
    // need N(z), dN/dz and f_phase/f_group, all of which the table already holds.
    // That replaces the three refractiveIndexFunc_ calls per step (each a binary
    // search over 12000 nodes) by O(1) lookups, and it takes dN/dz from the stored
    // piecewise-exponential log-slope instead of a +-1 m finite difference.  The
    // finite-difference branch is kept verbatim for non-separable indices and for
    // runs without a table.
    bool const useIndexTable = separableIndex_ && refractiveIndexTable_ &&
                               refractiveIndexTable_->valid() && refractiveIndexFunc_;
    double fPhase = 1.0, fGroup = 1.0;
    if (useIndexTable) {
      auto const ng0 = refractiveIndexFunc_(r0 - R_E, lambdaNm);
      double const Nr0 = refractiveIndexTable_->N(r0);
      if (Nr0 > 1.0e-12) {
        fPhase = (ng0.first - 1.0) / Nr0;
        fGroup = (ng0.second - 1.0) / Nr0;
      } else {
        fPhase = 0.0;
        fGroup = 0.0;
      }
    }

    // --- the plane can lie BEHIND the starting state ---------------------------
    // A photon cannot reach a plane it has already left, so a backward crossing is a hit
    // ONLY within kPlaneBackTolerance_m of the launch state (the numerical-tangency case
    // of a launch-and-continue whose table sphere impact coincides with the dish plane).
    // Farther behind, the crossing is REFUSED and counted (nPlaneRejected_); the caller
    // then falls back to the exact plane tracer from the emission, which is the correct
    // answer for that ray.
    //
    // Measured reality of the launch-and-continue regime: on the 30 deg / telescope
    // configuration (1e7 GeV muon, 1500 m dish) the table's sphere impact lies
    // 0.58 * the off-axis distance BEHIND the dish plane, i.e. 0.5-870 m, and 96 % of the
    // calls (64 137 of 66 829) reach this branch.  The "backward = 0 in production"
    // measurement this branch used to cite was taken on the EMISSION-launched route
    // (where it is indeed 0) and does not apply here.
    //
    // In the legitimate (sub-tolerance) case the remaining stretch is sub-metre and very
    // nearly straight -- the curvature over 1 m displaces it by under 1e-6 m -- so the
    // straight-line advance is used.  Every call whose plane is AHEAD (tPlane > 0) falls
    // through to the integrator below, so the certified downward/aim-sweep behaviour is
    // untouched.
    double const ddds = A * sin_theta0 + B * cos_theta0; // = u . n = d(plane dist)/ds
    if (std::abs(ddds) > 1.0e-12) {
      double const tPlane = -d_cur / ddds;
      ++nPlaneCalls_;
      if (tPlane <= 0.0) {
        ++nPlaneBack_;
        double prevMin = planeMinT_.load();
        while (tPlane < prevMin && !planeMinT_.compare_exchange_weak(prevMin, tPlane)) {}
        if (getenv("CHER_AB_PLANE_BACK") != nullptr) {
          CORSIKA_LOGGER_INFO(logger_,
                              "plane crossing BEHIND the launch state: tPlane={:.3f} m "
                              "d_start={:.3f} m",
                              tPlane, d_cur);
        }
        if (tPlane < -kPlaneBackTolerance_m) {
          // Not a hit: the plane is behind the launch state (see above).  Refuse instead
          // of scoring a phantom crossing; the caller falls back to the exact plane tracer
          // from the emission.
          ++nPlaneRejected_;
          return false;
        }
        ++nPlaneTangent_;  // |tPlane| <= tolerance: numerical tangency, accepted
        auto const ng0 = refractiveIndexFunc_(r0 - R_E, lambdaNm);
        double const n_group0 = ng0.second;
        x_impact = px + tPlane * dx;
        y_impact = py + tPlane * dy;
        z_impact = pz + tPlane * dz;
        dx_impact = dx;  // straight branch: the direction is unchanged
        dy_impact = dy;
        dz_impact = dz;
        geometric_path += tPlane;             // tPlane < 0: the stretch is behind us
        optical_path += n_group0 * tPlane;
        if (extinctionCoeffFunc_) {
          accumulated_tau = std::max(
              0.0, accumulated_tau - extinctionCoeffFunc_(r0 - R_E, lambdaNm) * std::fabs(tPlane));
        }
        return true;
      }
    }

    for (int step = 0; step < max_steps; ++step) {
      double const h_cur = r_cur - R_E;
      if (h_cur > max_altitude) {
        // Phase 2: counted always, logged only for the first three.  This used to emit
        // one WARN per photon -- 40 032 lines on a single production event.
        std::size_t const nEsc = escapedAtmosphere_.fetch_add(1) + 1;
        if (nEsc <= 3) {
          double const th = std::acos(std::max(-1.0, std::min(1.0, -dz))) * 180.0 / M_PI;
          CORSIKA_LOGGER_WARN(logger_,
                              "rayTraceSphericalToPlane: escaped atmosphere at step {}, "
                              "h_cur={:.1f}m > max_altitude={:.1f}m, photon zenith=({:.2f} deg) "
                              "[logged for the first 3 only; the total is reported at the end]",
                              step, h_cur, max_altitude, th);
        }
        return false;
      }
      if (h_cur < -100.0) return false;  // below sea level without reaching the plane

      // Phase 1: only the group index for the non-table fallback is needed here; the
      // phase index and its derivative are evaluated PER RK4 STAGE below (see kappaAt).
      double n_group = 1.0;
      if (!useIndexTable) {
        n_group = refractiveIndexFunc_(h_cur, lambdaNm).second;
      }
      // local zenith angles from the state, on the LOCAL radial/transverse basis
      double const rp_x = x_plane / r_cur;
      double const rp_z = z_plane / r_cur;
      double const cos_theta_signed = u_x_plane * rp_x + u_z_plane * rp_z;
      double const cos_theta_cur = std::min(1.0, std::fabs(cos_theta_signed));
      double const sin_theta_cur = std::min(1.0, std::fabs(u_x_plane * rp_z - u_z_plane * rp_x));

      double const H_scale = computeLocalScaleHeight(h_cur);
      double const dx_ctrl = std::min(H_scale / 20.0, 1000.0);
      double ds = (sin_theta_cur > 1.0e-9) ? dx_ctrl / sin_theta_cur
                                           : (maxRadialStep_m > 0.0 ? maxRadialStep_m : 100.0);
      if (maxRadialStep_m > 0.0 && cos_theta_cur > 1.0e-9) {
        ds = std::min(ds, maxRadialStep_m / cos_theta_cur);
      }

      x_prev = x_plane;
      z_prev = z_plane;
      r_prev = r_cur;
      up_x = u_x_plane;
      up_z = u_z_plane;
      optical_prev = optical_path;
      geometric_prev = geometric_path;
      tau_prev = accumulated_tau;

      // ---- RK4 on (position, direction): du/ds = (n'/n)(r_hat - (u.r_hat)u) ----
      double sigma_inc = 0.0;  // int N ds over this step (Phase 1: 4th-order group path)
      {
        // Phase 1b: kappa MUST be evaluated at the stage's own radius.  Freezing it at
        // the step start -- the previous behaviour -- makes the bending integral a
        // left-endpoint rule in n'/n, i.e. first order in ds/H, which was the dominant
        // geometry error of both tracers: measured on the frozen telescope set, impact
        // error 64 mm at ds = 100 m, 255 mm at 400 m and 769 mm at 1200 m, against
        // 0.04-7 mm with the stage-local value (and the frozen 1-2 mm crossing error
        // is removed separately by the Hermite closure).  With the separable table this
        // costs two O(1) lookups per stage and NO refractiveIndexFunc_ call; without
        // it, two function calls per stage (the ln difference is d(ln n)/dr exactly).
        auto const kappaAt = [&](double const rr) -> double {
          if (useIndexTable) {
            double const Ncur = refractiveIndexTable_->N(rr);
            double const nph = 1.0 + Ncur * fPhase;
            return (nph > 1.0e-12) ? (fPhase * refractiveIndexTable_->dNdz(rr)) / nph : 0.0;
          }
          double const hh = rr - R_E;
          double const hLo = std::max(0.0, hh - 1.0);
          double const hHi = std::max(1.0e-6, hh + 1.0);
          double const nLo = refractiveIndexFunc_(hLo, lambdaNm).first;
          double const nHi = refractiveIndexFunc_(hHi, lambdaNm).first;
          if (!(nLo > 1.0e-12) || !(nHi > 1.0e-12)) return 0.0;
          return (std::log(nHi) - std::log(nLo)) / (hHi - hLo);
        };
        auto const rayDeriv = [&](double const xq, double const zq, double const vx,
                                  double const vz, double& dxt, double& dzt, double& dvxt,
                                  double& dvzt) {
          double const rq = std::sqrt(xq * xq + zq * zq);
          double const rx = xq / rq;
          double const rz = zq / rq;
          double const ur = vx * rx + vz * rz;
          double const kq = kappaAt(rq);
          dxt = vx;
          dzt = vz;
          dvxt = kq * (rx - ur * vx);
          dvzt = kq * (rz - ur * vz);
        };
        double a1x, a1z, b1x, b1z;
        rayDeriv(x_plane, z_plane, u_x_plane, u_z_plane, a1x, a1z, b1x, b1z);
        double a2x, a2z, b2x, b2z;
        rayDeriv(x_plane + 0.5 * ds * a1x, z_plane + 0.5 * ds * a1z,
                 u_x_plane + 0.5 * ds * b1x, u_z_plane + 0.5 * ds * b1z, a2x, a2z, b2x, b2z);
        double a3x, a3z, b3x, b3z;
        rayDeriv(x_plane + 0.5 * ds * a2x, z_plane + 0.5 * ds * a2z,
                 u_x_plane + 0.5 * ds * b2x, u_z_plane + 0.5 * ds * b2z, a3x, a3z, b3x, b3z);
        double a4x, a4z, b4x, b4z;
        rayDeriv(x_plane + ds * a3x, z_plane + ds * a3z, u_x_plane + ds * b3x,
                 u_z_plane + ds * b3z, a4x, a4z, b4x, b4z);
        x_plane += ds / 6.0 * (a1x + 2.0 * a2x + 2.0 * a3x + a4x);
        z_plane += ds / 6.0 * (a1z + 2.0 * a2z + 2.0 * a3z + a4z);
        u_x_plane += ds / 6.0 * (b1x + 2.0 * b2x + 2.0 * b3x + b4x);
        u_z_plane += ds / 6.0 * (b1z + 2.0 * b2z + 2.0 * b3z + b4z);
        double const un = std::sqrt(u_x_plane * u_x_plane + u_z_plane * u_z_plane);
        u_x_plane /= un;
        u_z_plane /= un;

        // Phase 1: dSigma/ds = N(r) on the same RK4 stages.  The group optical path is
        // L + f_group*Sigma to 4th order; the previous left-endpoint rule
        // (n_group at the step START) carries a first-order bias, ~0.4 m of optical
        // path at 400 m steps (~1.2 ns).  Only when the separable table supplies N.
        if (useIndexTable) {
          auto const NofStage = [&](double const xq, double const zq) {
            return refractiveIndexTable_->N(std::sqrt(xq * xq + zq * zq));
          };
          double const sg1 = NofStage(x_prev, z_prev);
          double const sg2 = NofStage(x_prev + 0.5 * ds * a1x, z_prev + 0.5 * ds * a1z);
          double const sg3 = NofStage(x_prev + 0.5 * ds * a2x, z_prev + 0.5 * ds * a2z);
          double const sg4 = NofStage(x_prev + ds * a3x, z_prev + ds * a3z);
          sigma_inc = ds / 6.0 * (sg1 + 2.0 * sg2 + 2.0 * sg3 + sg4);
        }
      }

      geometric_path += ds;
      double const op_inc = useIndexTable ? (ds + fGroup * sigma_inc) : (n_group * ds);
      optical_path += op_inc;

      // Dense output for everything that happens INSIDE this step -- the tau
      // quadrature and the plane crossing -- through the endpoint states, instead of
      // the chord between them (Phase 1; see HermiteStep).
      HermiteStep const seg{x_prev, z_prev, up_x, up_z, x_plane, z_plane,
                            u_x_plane, u_z_plane, ds};

      double const r_new = std::sqrt(x_plane * x_plane + z_plane * z_plane);
      if (extinctionCoeffFunc_) {
        int const nByAltitude =
            static_cast<int>(std::ceil(std::abs(r_new - r_prev) / kTauSubStep_m));
        int const nByLength = static_cast<int>(std::ceil(ds / kTauSubStepTransverse_m));
        int const n_tau = std::max(1, std::max(nByAltitude, nByLength));
        double const ds_tau = ds / static_cast<double>(n_tau);
        for (int its = 0; its < n_tau; ++its) {
          double const fr = (static_cast<double>(its) + 0.5) / static_cast<double>(n_tau);
          double sx = 0.0, sz = 0.0;
          seg.pos(fr, sx, sz);   // on the arc, not on the chord
          accumulated_tau +=
              extinctionCoeffFunc_(std::sqrt(sx * sx + sz * sz) - R_E, lambdaNm) * ds_tau;
        }
      }
      r_cur = r_new;

      d_cur = A * x_plane + B * z_plane - Cp;
      if (d_prev * d_cur <= 0.0) {
        // d is affine in (x_plane, z_plane), so the fraction below is exact for the
        // CHORD.  The photon travels on the arc: the chord-to-arc separation is exactly
        // the error this refinement removes (1.3-1.9 mm at the production step sizes,
        // measured; < 0.001 mm after).  Newton on the Hermite curve, started from the
        // chord fraction.  The correction is ~1e-5 of a step, so two iterations reach
        // round-off; six are done for safety and cost ~40 ns.
        double alpha = 0.0;
        if (std::fabs(d_prev - d_cur) > 1e-300) alpha = d_prev / (d_prev - d_cur);
        alpha = std::max(0.0, std::min(1.0, alpha));

        double tc = alpha;
        for (int it = 0; it < 6; ++it) {
          double xq = 0.0, zq = 0.0, dxq = 0.0, dzq = 0.0;
          seg.pos(tc, xq, zq);
          seg.dpos(tc, dxq, dzq);
          double const fq = A * xq + B * zq - Cp;
          double const fpq = A * dxq + B * dzq;
          if (std::fabs(fpq) < 1.0e-300) break;
          double const dt = fq / fpq;
          double const tn = tc - dt;
          if (!(tn >= 0.0 && tn <= 1.0)) break;
          tc = tn;
          if (std::fabs(dt) <= 1.0e-13) break;
        }
        if (!(tc >= 0.0 && tc <= 1.0)) tc = alpha;  // never leave the bracket

        // the closing partial step replaces the full step's tau (Step 2i)
        accumulated_tau = tau_prev;
        if (extinctionCoeffFunc_) {
          double const ds_partial = tc * ds;
          int const nA =
              static_cast<int>(std::ceil(std::abs(r_cur - r_prev) * tc / kTauSubStep_m));
          int const nL = static_cast<int>(std::ceil(ds_partial / kTauSubStepTransverse_m));
          int const n_tau = std::max(1, std::max(nA, nL));
          double const ds_tau = ds_partial / static_cast<double>(n_tau);
          for (int its = 0; its < n_tau; ++its) {
            double const fr = (static_cast<double>(its) + 0.5) / static_cast<double>(n_tau);
            double sx = 0.0, sz = 0.0;
            seg.pos(tc * fr, sx, sz);
            accumulated_tau +=
                extinctionCoeffFunc_(std::sqrt(sx * sx + sz * sz) - R_E, lambdaNm) * ds_tau;
          }
        }
        double xi = 0.0, zi = 0.0;
        seg.pos(tc, xi, zi);
        x_impact = zi * r_hat_x + xi * t_hat_x;
        y_impact = zi * r_hat_y + xi * t_hat_y;
        z_impact = zi * r_hat_z + xi * t_hat_z;
        // WAVE 5: report the arrival direction.  The plane state is (transverse, radial) =
        // (x_plane, z_plane) with direction (u_x_plane, u_z_plane), and the frame maps
        // pos = z*r_hat + x*t_hat, so the direction maps the same way.  Phase 1: take it
        // from the Hermite tangent, not from the step END (off by (1-alpha)*ds*kappa,
        // i.e. ~8e-5 rad at 400 m).
        {
          double uxi = u_x_plane, uzi = u_z_plane;
          seg.dir(tc, uxi, uzi);
          double const nx = uzi * r_hat_x + uxi * t_hat_x;
          double const ny = uzi * r_hat_y + uxi * t_hat_y;
          double const nz = uzi * r_hat_z + uxi * t_hat_z;
          double const nn = std::sqrt(nx * nx + ny * ny + nz * nz);
          if (nn > 0.0) {
            dx_impact = nx / nn;
            dy_impact = ny / nn;
            dz_impact = nz / nn;
          } else {
            dx_impact = dx;
            dy_impact = dy;
            dz_impact = dz;
          }
        }
        optical_path = optical_prev + tc * op_inc;
        geometric_path = geometric_prev + tc * ds;
        return true;
      }
      d_prev = d_cur;
    }

    std::size_t const nMax = maxStepsReached_.fetch_add(1) + 1;
    if (nMax <= 3) {
      CORSIKA_LOGGER_WARN(logger_,
                          "rayTraceSphericalToPlane: FAILED - max_steps={} reached without "
                          "hitting plane [logged for the first 3 only]",
                          max_steps);
    }
    return false;
  }
  // ===========================================================================
  // Phase 3: adaptive DOPRI5 5(4) plane tracer
  // ---------------------------------------------------------------------------
  // Same contract as rayTraceSphericalToPlane (same args, same outputs, same tau
  // ownership), same ODE and same frame; only the stepping changes.  The RK4 routine
  // above stays the reference, the acceptance-test subject and the fallback.
  //
  // Differences that matter for correctness, not just speed:
  //  * the plane crossing is located on the DOPRI5 DENSE OUTPUT (quartic in the step),
  //    with a bracketed solve; the plane distance is evaluated at t = 0, 1/4, 1/2, 3/4, 1
  //    so a dip that returns to the same side is still seen (endpoint sign checks alone
  //    would miss it);
  //  * position, direction, group path and tau are all evaluated at the SAME t;
  //  * the tau quadrature keeps its altitude-fixed 10 m / 50 m rule, now driven by the
  //    dense output, so a large step does not coarsen the absorption integral;
  //  * a rejected step, a crossing solve and a model switch all invalidate FSAL.
  // ===========================================================================
  inline bool CherenkovProcess::rayTracePlaneDopri(
      double x0, double y0, double z0_altitude, double dx, double dy, double dz,
      double plane_x, double plane_y, double plane_z, double norm_x, double norm_y,
      double norm_z, double& x_impact, double& y_impact, double& z_impact,
      double& optical_path, double& geometric_path, double lambdaNm,
      double& accumulated_tau, double& dx_impact, double& dy_impact, double& dz_impact,
      double maxRadialStep_m) const {
    constexpr int ND = 5; // x_plane, z_plane, u_x, u_z, Sigma
    using Dopri = Dopri5<ND>;

    double const R_E = earthRadiusM_;
    double const px = x0, py = y0, pz = z0_altitude;
    double const r0 = std::sqrt(px * px + py * py + pz * pz);
    if (!(r0 > 0.0)) return false;

    double const r_hat_x = px / r0, r_hat_y = py / r0, r_hat_z = pz / r0;
    double const cos_theta0 = dx * r_hat_x + dy * r_hat_y + dz * r_hat_z;
    double const sin_theta0 = std::sqrt(std::max(0.0, 1.0 - cos_theta0 * cos_theta0));

    double tang_x = dx - cos_theta0 * r_hat_x;
    double tang_y = dy - cos_theta0 * r_hat_y;
    double tang_z = dz - cos_theta0 * r_hat_z;
    double const tang_mag = std::sqrt(tang_x * tang_x + tang_y * tang_y + tang_z * tang_z);
    double t_hat_x, t_hat_y, t_hat_z;
    if (tang_mag > 1e-12) {
      t_hat_x = tang_x / tang_mag;
      t_hat_y = tang_y / tang_mag;
      t_hat_z = tang_z / tang_mag;
    } else {
      double ref_x = 0.0, ref_y = 0.0, ref_z = 1.0;
      if (std::abs(r_hat_z) > 0.9) { ref_x = 1.0; ref_y = 0.0; ref_z = 0.0; }
      t_hat_x = r_hat_y * ref_z - r_hat_z * ref_y;
      t_hat_y = r_hat_z * ref_x - r_hat_x * ref_z;
      t_hat_z = r_hat_x * ref_y - r_hat_y * ref_x;
      double const tn = std::sqrt(t_hat_x * t_hat_x + t_hat_y * t_hat_y + t_hat_z * t_hat_z);
      t_hat_x /= tn; t_hat_y /= tn; t_hat_z /= tn;
    }

    double const A = t_hat_x * norm_x + t_hat_y * norm_y + t_hat_z * norm_z;
    double const B = r_hat_x * norm_x + r_hat_y * norm_y + r_hat_z * norm_z;
    double const Cp = plane_x * norm_x + plane_y * norm_y + plane_z * norm_z;
    if (std::abs(A) < 1e-15 && std::abs(B) < 1e-15) return false;

    double const d_start = B * r0 - Cp;

    // tau quadrature (same rule as the RK4 tracer)
    constexpr double kTauSubStep_m = 10.0;
    constexpr double kTauSubStepTransverse_m = 50.0;

    // ---- separability-derived dispersion factors and the table-only index ---------
    double fPhase = 1.0, fGroup = 1.0;
    {
      auto const ng0 = refractiveIndexFunc_(r0 - R_E, lambdaNm);
      double const Nr0 = refractiveIndexTable_->N(r0);
      if (Nr0 > 1.0e-12) {
        fPhase = (ng0.first - 1.0) / Nr0;
        fGroup = (ng0.second - 1.0) / Nr0;
      } else {
        fPhase = 0.0;
        fGroup = 0.0;
      }
    }
    auto const kappaAt = [&](double const rr) -> double {
      double const Ncur = refractiveIndexTable_->N(rr);
      double const nph = 1.0 + Ncur * fPhase;
      return (nph > 1.0e-12) ? (fPhase * refractiveIndexTable_->dNdz(rr)) / nph : 0.0;
    };

    double ycur[ND] = {0.0, r0, sin_theta0, cos_theta0, 0.0};
    auto const rhs = [&](double const* y, double* f) {
      double const rq = std::sqrt(y[0] * y[0] + y[1] * y[1]);
      double const rx = y[0] / rq, rz = y[1] / rq;
      double const ur = y[2] * rx + y[3] * rz;
      double const kq = kappaAt(rq);
      f[0] = y[2];
      f[1] = y[3];
      f[2] = kq * (rx - ur * y[2]);
      f[3] = kq * (rz - ur * y[3]);
      f[4] = refractiveIndexTable_->N(rq);
    };

    // ---- the backward-crossing branch (launch-and-continue), as in the RK4 tracer --
    // A crossing behind the launch state is a hit only within kPlaneBackTolerance_m;
    // farther behind it is refused (counted) so the caller can fall back to the exact
    // plane tracer from the emission.  See rayTraceSphericalToPlane() for the rationale.
    double const ddds = A * sin_theta0 + B * cos_theta0;
    if (std::abs(ddds) > 1.0e-12) {
      double const tPlane = -d_start / ddds;
      ++nPlaneCalls_;
      if (tPlane <= 0.0) {
        ++nPlaneBack_;
        double prevMin = planeMinT_.load();
        while (tPlane < prevMin && !planeMinT_.compare_exchange_weak(prevMin, tPlane)) {}
        if (tPlane < -kPlaneBackTolerance_m) {
          ++nPlaneRejected_;
          return false;
        }
        ++nPlaneTangent_;
        x_impact = px + tPlane * dx;
        y_impact = py + tPlane * dy;
        z_impact = pz + tPlane * dz;
        dx_impact = dx;
        dy_impact = dy;
        dz_impact = dz;
        // f_group * Sigma over the short straight stretch (Sigma ~ N * tPlane)
        geometric_path += tPlane;
        optical_path += tPlane + fGroup * refractiveIndexTable_->N(r0) * tPlane;
        if (extinctionCoeffFunc_) {
          accumulated_tau = std::max(
              0.0, accumulated_tau - extinctionCoeffFunc_(r0 - R_E, lambdaNm) * std::fabs(tPlane));
        }
        return true;
      }
    }


    // ---- tolerances, controller, initial step -------------------------------------
    double atol[ND] = {dopriAtolPos_m_, dopriAtolPos_m_, dopriAtolDir_, dopriAtolDir_,
                       dopriAtolOpt_m_};
    double rtol[ND] = {0.0, 0.0, 1.0e-9, 1.0e-9, 0.0};
    Dopri dp;
    dp.setTolerances(atol, rtol);
    dp.setState(ycur);
    dp.setMinStep(dopriMinStep_m_);

    // Counters are accumulated locally and flushed on EVERY return path, so a ray that
    // fails halfway still reports the work it caused.
    std::size_t cAcc = 0, cRej = 0, cF = 0, cMinFail = 0, cCapped = 0, cCross = 0;
    std::size_t cImpactRej = 0, cImpactOk = 0; // Phase 4 step 3
    std::size_t cImpactUnc = 0;               // steps that could not meet the budget
    bool rayUncert = false;                   // this RAY failed to meet it somewhere
    double sumImpact = 0.0, minCnRay = 1.0;   // task 6: for the uncertified population
    int impactTries = 0;                      // impact-driven shortenings for THIS step
    double cHMin = 1.0e300, cHMax = 0.0;
    auto const flush = [&]() {
      trAccepted_ += cAcc;
      trRejected_ += cRej;
      trF_ += cF;
      trMinStepFail_ += cMinFail;
      trCapped_ += cCapped;
      trCrossIters_ += cCross;
      trImpactRej_ += cImpactRej;
      trImpactOk_ += cImpactOk;
      trImpactUncSteps_ += cImpactUnc;
      ++trDopriRays_;
      double lo = trHMin_.load();
      while (cHMin < lo && !trHMin_.compare_exchange_weak(lo, cHMin)) {}
      double hi = trHMax_.load();
      while (cHMax > hi && !trHMax_.compare_exchange_weak(hi, cHMax)) {}
    };

    // The maximum step.  Default: exactly the RK4 caps (H_local/20, 1000 m, plus the
    // caller's radial cap), so a DOPRI5 run is directly comparable with the RK4
    // reference.  A configured dopriMaxStep_m_ > 0 REPLACES them -- that is the
    // benchmark's relaxation, and it is never silent (the caller sets it).
    auto const capFor = [&](double const* y) {
      if (dopriMaxStep_m_ > 0.0) return dopriMaxStep_m_;
      double const rr = std::sqrt(y[0] * y[0] + y[1] * y[1]);
      double const H = computeLocalScaleHeight(rr - R_E);
      double cap = std::min(H / 20.0, 1000.0);
      if (maxRadialStep_m > 0.0) { // the RK4 radial cap
        double const rx = y[0] / rr, rz = y[1] / rr;
        double const cosT = std::fabs(y[2] * rx + y[3] * rz);
        if (cosT > 1.0e-9) cap = std::min(cap, maxRadialStep_m / cosT);
      }
      return cap;
    };

    double h = std::min(1.0, capFor(ycur)); // conservative start
    double sTotal = 0.0;                  // accepted arc length of this call
    double const sigmaPrev = ycur[4];
    double const geoPrev = geometric_path, opPrev = optical_path;
    int const maxSteps = 200000;

    // ---- Phase 4, step 3: impact-weighted acceptance -------------------------------
    // A position error dx at the crossing moves the hit point by
    //     dX = dx - u (n.dx)/(n.u),
    // so the component ALONG THE PLANE NORMAL is amplified by 1/(n.u).  The per-component
    // tolerance controls |dx| and cannot see that amplification, which is exactly why the
    // shallow rays carried the largest impact error.  Everything is in the (t_hat, r_hat)
    // frame the ODE lives in: n has components (A, B) there, and u = (y[2], y[3]).
    // Returns |n.u|; sets eImpact = |dX|.
    auto const impactError = [&](double const* yq, double const* dErr) {
      double const cn = A * yq[2] + B * yq[3];      // n . u
      double const ndx = A * dErr[0] + B * dErr[1]; // n . dx
      double const udx = yq[2] * dErr[0] + yq[3] * dErr[1];
      // s = the arc-length shift of the crossing caused by dx; n.u -> 0 means the ray runs
      // in the plane and there is no crossing to speak of, so the ratio is clamped.  Such a
      // ray is refused by the ddds test above, never certified here.
      double const s = (std::fabs(cn) > 1.0e-6) ? ndx / cn : 0.0;
      double const m2 = dErr[0] * dErr[0] + dErr[1] * dErr[1] - 2.0 * s * udx + s * s;
      return std::sqrt(std::max(0.0, m2));
    };

    // Extinction over a sub-interval of the last accepted step, on the dense output,
    // with the SAME altitude-fixed rule as the RK4 tracer (10 m of radius, floored by
    // 50 m of transverse length).  A large step therefore does not coarsen tau.
    auto const tauOverStep = [&](double const t0, double const t1, double const hStep) {
      if (!extinctionCoeffFunc_) return 0.0;
      double y0q[ND], y1q[ND];
      dp.dense(t0, y0q);
      dp.dense(t1, y1q);
      double const rA = std::sqrt(y0q[0] * y0q[0] + y0q[1] * y0q[1]);
      double const rB = std::sqrt(y1q[0] * y1q[0] + y1q[1] * y1q[1]);
      double const dsSeg = (t1 - t0) * hStep;
      int const nA = static_cast<int>(std::ceil(std::abs(rB - rA) / kTauSubStep_m));
      int const nL = static_cast<int>(std::ceil(dsSeg / kTauSubStepTransverse_m));
      int const nT = std::max(1, std::max(nA, nL));
      double const dt = (t1 - t0) / double(nT);
      double const dsTau = dsSeg / double(nT);
      double acc = 0.0;
      for (int i = 0; i < nT; ++i) {
        double yq[ND];
        dp.dense(t0 + (double(i) + 0.5) * dt, yq);
        double const rr = std::sqrt(yq[0] * yq[0] + yq[1] * yq[1]);
        acc += extinctionCoeffFunc_(rr - R_E, lambdaNm) * dsTau;
      }
      return acc;
    };


    std::size_t fPrev = dp.nF;
    for (int step = 0; step < maxSteps; ++step) {
      double const* yCur = dp.state();
      double yPrev[ND];
      for (int i = 0; i < ND; ++i) yPrev[i] = yCur[i]; // needed to undo / to re-land
      double const rCur = std::sqrt(yCur[0] * yCur[0] + yCur[1] * yCur[1]);
      double const hCur = rCur - R_E;
      if (hCur > 100000.0 || hCur < -100.0) { // escaped / below sea level
        ++escapedAtmosphere_;
        flush();
        return false;
      }

      double const cap = capFor(yCur);
      double const hTry = std::min(h, cap);
      if (hTry < h - 1.0e-12) ++cCapped;
      double hNext = hTry;
      Dopri5Result const res = dp.tryStep(rhs, hTry, hNext);
      cF += dp.nF - fPrev;
      fPrev = dp.nF;

      if (res == Dopri5Result::MinStepFailed) {
        ++cMinFail;
        flush();
        return false;
      }
      if (res == Dopri5Result::Rejected) {
        ++cRej;
        h = hNext; // FSAL stays valid: the state did not move
        continue;
      }

      // ---- Phase 4, step 3: is this step good enough FOR THE HIT? --------------
      // The ODE-level test (err <= 1) has passed.  An impact budget additionally requires
      // the PROJECTED error to fit this step's share of the budget, so that the accumulated
      // hit error is bounded by impactBudget_m_ instead of by whatever 1/cos the geometry
      // happens to apply.  Share = h/L_remaining (equidistribution), with L_remaining read
      // off the plane distance and the exact rate d(plane distance)/ds = n.u.
      if (impactBudget_m_ > 0.0) {
        double const hAcc2 = dp.lastStepSize();
        double const eHit = impactError(dp.state(), dp.lastErrorVector());
        double const cn2 = A * dp.state()[2] + B * dp.state()[3];
        double const dPl = std::fabs(A * dp.state()[0] + B * dp.state()[1] - Cp);
        double const rem =
            std::max(hAcc2, (std::fabs(cn2) > 1.0e-6) ? dPl / std::fabs(cn2) : 1.0e9);
        double const lim = impactBudget_m_ * (hAcc2 / rem);
        if (eHit > lim) {
          // The embedded estimate has a ROUND-OFF FLOOR: it is a difference of two
          // solutions of magnitude r = 6.4e6 m, so it cannot go below ~1e-9 m no matter
          // how small h gets, while this equidistributed limit keeps shrinking with h.
          // Asking for less than the estimator can resolve makes the rule unsatisfiable
          // for a deliberately short step -- measured in production as 19.2 M shortened
          // steps and 7726 uncertifiable rays, all from noise.  So: never demand better
          // than a few ulp of the radius, amplified by the same 1/|n.u| the error sees.
          double const amp = 1.0 / std::max(std::fabs(cn2), 1.0e-3);
          double const noiseFloor = 8.0 * 2.22e-16 * std::max(1.0, rCur) * amp;
          double const limF = std::max(lim, noiseFloor);
          double const ratio = limF / (eHit > 0.0 ? eHit : 1.0);
          double const hNew =
              hAcc2 * std::max(0.1, std::min(1.0, 0.9 * std::pow(ratio, 0.2)));
          if (hNew >= dopriMinStep_m_ && impactTries < 16) {
            dp.setState(yPrev); // undo; setState invalidates FSAL, so k0 is recomputed
            h = hNew;
            ++impactTries;
            ++cImpactRej;
            continue;
          }
          ++cImpactUnc;    // accepted but NOT certified: counted, never silent
          rayUncert = true;
        }
        sumImpact += eHit;                            // projected error carried by this step
        minCnRay = std::min(minCnRay, std::fabs(cn2)); // amplification this ray actually saw
        ++cImpactOk;
      }

      ++cAcc;
      impactTries = 0; // a fresh step gets a fresh retry allowance

      // ---- accepted: look for the plane INSIDE this step ------------------------
      // The plane distance is sampled at 0, 1/4, 1/2, 3/4, 1 on the dense output.  A dip
      // that returns to the same side is therefore visible, which an endpoint-only sign
      // test would miss (the "grazing approaches" requirement).
      double yEnd[ND];
      dp.dense(1.0, yEnd);
      double const ts[5] = {0.0, 0.25, 0.5, 0.75, 1.0};
      double ds5[5];
      for (int k = 0; k < 5; ++k) {
        double yq[ND];
        dp.dense(ts[k], yq);
        ds5[k] = A * yq[0] + B * yq[1] - Cp;
      }
      int kBr = -1;
      for (int k = 0; k < 4; ++k)
        if (ds5[k] * ds5[k + 1] <= 0.0) { kBr = k; break; }

      double const hAcc = dp.lastStepSize();
      if (kBr >= 0) {
        // ---- bracketed solve on the dense output; position, direction, group path and
        // ---- tau are all taken at the SAME tc --------------------------------
        double lo = ts[kBr], hi = ts[kBr + 1];
        double fLo = ds5[kBr];
        for (int it = 0; it < 60; ++it) {
          double const mid = 0.5 * (lo + hi);
          double yq[ND];
          dp.dense(mid, yq);
          double const fMid = A * yq[0] + B * yq[1] - Cp;
          if (fLo * fMid <= 0.0) {
            hi = mid;
          } else {
            lo = mid;
            fLo = fMid;
          }
          ++cCross;
          if (!(hi - lo > 1.0e-13)) break;
        }
        double const tc = 0.5 * (lo + hi);
        double yq[ND];
        dp.dense(tc, yq);
        double hUse = tc * hAcc; // arc length consumed by the part of this step that counts
        int nNewton = 0;         // relanding iterations, for the CHER_CROSS_DEBUG trace

        // ---- Phase 4, step 3: optional crossing correction -- land ON the plane -----
        // The interpolant is the right tool to LOCATE the crossing, but its INTERIOR value
        // is off by O(h^5): measured +2.08 mm at t = 0.25 of a 15-unit step while both
        // endpoints are inside 0.02 mm (phase4_plan.md, step 3 task 1).  Re-take the
        // crossing step so it ENDS on the plane, and read the 5th-order STATE.  Newton on
        // the step length, with d(plane distance)/d(arc length) = n.u exactly.
        if (crossingRelanding_) {
          double const cn = A * dp.state()[2] + B * dp.state()[3];
          double const hStart = tc * hAcc;
          double hSub = hUse;
          bool landed = false;
          nNewton = 0;
          for (int it = 0; it < 8; ++it) {
            ++nNewton;
            Dopri5<ND> d2;
            d2.setTolerances(atol, rtol);
            d2.setMinStep(dopriMinStep_m_);
            double ys[ND];
            for (int k = 0; k < ND; ++k) ys[k] = yPrev[k];
            d2.setState(ys);
            double hn2 = hSub;
            if (d2.tryStep(rhs, hSub, hn2) != Dopri5Result::Accepted) {
              cF += d2.nF;      // the re-step's evaluations are real work
              hSub *= 0.5;
              continue;
            }
            cF += d2.nF;
            double const f = A * d2.state()[0] + B * d2.state()[1] - Cp;
            if (std::fabs(f) <= 1.0e-9) {
              for (int k = 0; k < ND; ++k) yq[k] = d2.state()[k];
              hUse = hSub;
              landed = true;
              break;
            }
            if (!(std::fabs(cn) > 1.0e-9)) break;
            double const hNextLand = hSub - f / cn;
            if (!(hNextLand > 0.0) || !(hNextLand < 4.0 * hStart + 1.0)) break;
            hSub = hNextLand;
          }
          if (!landed) {           // fell back to the interpolant, and counted
            ++cImpactUnc;
            rayUncert = true;
          }
        }

        accumulated_tau += tauOverStep(0.0, tc, hAcc);

        // ---- task 6 telemetry: which crossing did we pick, and how well is it converged? --
        if (std::getenv("CHER_CROSS_DEBUG")) {
          std::fprintf(stderr,
                       "[cross dopri] bracket=[%.6g,%.6g] res=[%.4e,%.4e] tc=%.9f "
                       "hAcc=%.6g reland=%d newton=%d hUse=%.6g planeRes=%.3e L=%.9f\n",
                       ts[kBr], ts[kBr + 1], ds5[kBr], ds5[kBr + 1], tc, hAcc,
                       crossingRelanding_ ? 1 : 0, nNewton, hUse,
                       A * yq[0] + B * yq[1] - Cp, sTotal + hUse);
        }

        x_impact = yq[1] * r_hat_x + yq[0] * t_hat_x;
        y_impact = yq[1] * r_hat_y + yq[0] * t_hat_y;
        z_impact = yq[1] * r_hat_z + yq[0] * t_hat_z;
        {
          double const uxi = yq[2], uzi = yq[3];
          double const nx = uzi * r_hat_x + uxi * t_hat_x;
          double const ny = uzi * r_hat_y + uxi * t_hat_y;
          double const nz = uzi * r_hat_z + uxi * t_hat_z;
          double const nn = std::sqrt(nx * nx + ny * ny + nz * nz);
          if (nn > 0.0) {
            dx_impact = nx / nn;
            dy_impact = ny / nn;
            dz_impact = nz / nn;
          } else {
            dx_impact = dx;
            dy_impact = dy;
            dz_impact = dz;
          }
        }
        geometric_path = geoPrev + sTotal + hUse;
        optical_path = opPrev + (sTotal + hUse) + fGroup * (yq[4] - sigmaPrev);
        if (rayUncert) { // per RAY, only for rays actually served
          ++impactUncertified_;
          ++impactUncDopri_;
          if (sumImpact > 1.0e-3) ++impactOver1mm_;
          double m = impactMaxSum_.load();
          while (sumImpact > m && !impactMaxSum_.compare_exchange_weak(m, sumImpact)) {}
          double c = impactMinCn_.load();
          while (minCnRay < c && !impactMinCn_.compare_exchange_weak(c, minCnRay)) {}
        }
        flush();
        return true;
      }

      // ---- no crossing: accumulate the whole step ------------------------------
      accumulated_tau += tauOverStep(0.0, 1.0, hAcc);
      sTotal += hAcc;
      geometric_path = geoPrev + sTotal;
      optical_path = opPrev + sTotal + fGroup * (yEnd[4] - sigmaPrev);
      cHMin = std::min(cHMin, hAcc);
      cHMax = std::max(cHMax, hAcc);
      h = hNext; // FSAL hand-off is armed by the stepper itself
    }

    std::size_t const nMax = maxStepsReached_.fetch_add(1) + 1;
    if (nMax <= 3) {
      CORSIKA_LOGGER_WARN(logger_,
                          "rayTracePlaneDopri: step limit reached without hitting the "
                          "plane [logged for the first 3 only]");
    }
    flush();
    return false;
  }
  // ===========================================================================
  // Phase 4, step 1: regularised (turning-point) plane tracer
  // ---------------------------------------------------------------------------
  // Same contract as rayTraceSphericalToPlane / rayTracePlaneDopri: same args, same
  // outputs, same tau ownership.  Only the independent variable changes: the state is
  //
  //     y = (Phi, s, Sigma, v),    r = r_t + v^2,
  //
  // with r_t the turning radius (q(r_t) = p, q = n r) and p = n r sin(psi) the conserved
  // invariant.  v is carried as a state component so the RHS stays autonomous and the
  // dense output delivers (Phi, s, Sigma, v) at the same t:
  //
  //     dPhi/dv = 2 p / [ (r_t+v^2) sqrt(B) ],  ds/dv = 2 q / sqrt(B),
  //     dSigma/dv = N ds/dv,                    dv/dv = 1,
  //     B(v) = ( q(r_t+v^2)^2 - p^2 ) / v^2,    B(0) = 2 p q'(r_t)  (finite).
  //
  // Refusals (returns false, counted) rather than silent approximations:
  //   * no bracketed turning radius, or q'(r_t) <= 0 (degenerate/ducting) -> TangentGeometry;
  //   * the ray reaches the ground before the plane;
  //   * the ray reaches the top of the atmosphere;
  //   * the step guard / minimum step is hit.
  // ===========================================================================
  inline bool CherenkovProcess::rayTracePlaneTangent(
      double x0, double y0, double z0_altitude, double dx, double dy, double dz,
      double plane_x, double plane_y, double plane_z, double norm_x, double norm_y,
      double norm_z, double& x_impact, double& y_impact, double& z_impact,
      double& optical_path, double& geometric_path, double lambdaNm,
      double& accumulated_tau, double& dx_impact, double& dy_impact, double& dz_impact,
      double maxRadialStep_m) const {
    constexpr int ND = 4; // Phi, s, Sigma, v
    using Dopri = Dopri5<ND>;

    double const R_E = earthRadiusM_;
    double const px = x0, py = y0, pz = z0_altitude;
    double const r0 = std::sqrt(px * px + py * py + pz * pz);
    if (!(r0 > 0.0)) return false;

    double const r_hat_x = px / r0, r_hat_y = py / r0, r_hat_z = pz / r0;
    double const cos_theta0 = dx * r_hat_x + dy * r_hat_y + dz * r_hat_z;
    double const sin_theta0 = std::sqrt(std::max(0.0, 1.0 - cos_theta0 * cos_theta0));

    double tang_x = dx - cos_theta0 * r_hat_x;
    double tang_y = dy - cos_theta0 * r_hat_y;
    double tang_z = dz - cos_theta0 * r_hat_z;
    double const tang_mag = std::sqrt(tang_x * tang_x + tang_y * tang_y + tang_z * tang_z);
    double t_hat_x, t_hat_y, t_hat_z;
    if (tang_mag > 1e-12) {
      t_hat_x = tang_x / tang_mag;
      t_hat_y = tang_y / tang_mag;
      t_hat_z = tang_z / tang_mag;
    } else {
      double ref_x = 0.0, ref_y = 0.0, ref_z = 1.0;
      if (std::abs(r_hat_z) > 0.9) { ref_x = 1.0; ref_y = 0.0; ref_z = 0.0; }
      t_hat_x = r_hat_y * ref_z - r_hat_z * ref_y;
      t_hat_y = r_hat_z * ref_x - r_hat_x * ref_z;
      t_hat_z = r_hat_x * ref_y - r_hat_y * ref_x;
      double const tn = std::sqrt(t_hat_x * t_hat_x + t_hat_y * t_hat_y + t_hat_z * t_hat_z);
      t_hat_x /= tn; t_hat_y /= tn; t_hat_z /= tn;
    }

    double const A = t_hat_x * norm_x + t_hat_y * norm_y + t_hat_z * norm_z;
    double const Bn = r_hat_x * norm_x + r_hat_y * norm_y + r_hat_z * norm_z;
    double const Cp = plane_x * norm_x + plane_y * norm_y + plane_z * norm_z;
    if (std::abs(A) < 1e-15 && std::abs(Bn) < 1e-15) { ++trTangentRefuse_[0]; return false; }

    constexpr double kTauSubStep_m = 10.0;
    constexpr double kTauSubStepTransverse_m = 50.0;

    // ---- dispersion factors and the tangent geometry ---------------------------
    double fPhase = 1.0, fGroup = 1.0;
    {
      auto const ng0 = refractiveIndexFunc_(r0 - R_E, lambdaNm);
      double const Nr0 = refractiveIndexTable_->N(r0);
      if (Nr0 > 1.0e-12) {
        fPhase = (ng0.first - 1.0) / Nr0;
        fGroup = (ng0.second - 1.0) / Nr0;
      } else {
        fPhase = 0.0;
        fGroup = 0.0;
      }
    }
    TangentGeometry const geo(*refractiveIndexTable_, fPhase);

    // ---- the backward-crossing branch (launch-and-continue), as in the others -----
    // A crossing behind the launch state is a hit only within kPlaneBackTolerance_m;
    // farther behind it is refused (counted) so the caller can fall back to the exact
    // plane tracer from the emission.  See rayTraceSphericalToPlane() for the rationale.
    double const d_start = Bn * r0 - Cp;
    double const ddds = A * sin_theta0 + Bn * cos_theta0;
    if (std::abs(ddds) > 1.0e-12) {
      double const tPlane = -d_start / ddds;
      if (tPlane <= 0.0) {
        ++nPlaneCalls_;
        ++nPlaneBack_;
        double prevMin = planeMinT_.load();
        while (tPlane < prevMin && !planeMinT_.compare_exchange_weak(prevMin, tPlane)) {}
        if (tPlane < -kPlaneBackTolerance_m) {
          ++nPlaneRejected_;
          ++trTangentRefuse_[1];
          return false;
        }
        ++nPlaneTangent_;
        x_impact = px + tPlane * dx;
        y_impact = py + tPlane * dy;
        z_impact = pz + tPlane * dz;
        dx_impact = dx;
        dy_impact = dy;
        dz_impact = dz;
        geometric_path += tPlane;
        optical_path += tPlane + fGroup * geo.N(r0) * tPlane;
        if (extinctionCoeffFunc_) {
          accumulated_tau = std::max(
              0.0, accumulated_tau - extinctionCoeffFunc_(r0 - R_E, lambdaNm) * std::fabs(tPlane));
        }
        ++trTangentRays_; // served by the launch-and-continue branch
        return true;
      }
    }

    // ---- invariant, turning radius and the starting v ---------------------------
    double const p = TangentGeometry::invariant(geo.q(r0), cos_theta0);
    // The floor of the tangent mode is the EARTH'S SURFACE, not the observation level:
    // groundZ_m_ is the sphere target of Ground mode (3 km in the telescope runs), and
    // using it here refused every ray that dips below the dish -- which is exactly the
    // population the mode exists for.  The floor matches the regular tracers' -100 m.
    double const rGround = R_E - 100.0;
    // The regularisation only needs a turning point to MEASURE HEIGHTS FROM; it does not
    // need the ray ever to reach it, so the floor is *allowed* to sit below the ground.
    // MEASURED, AND NOT WORTH IT: extending it is a 1.6x REGRESSION on the population it
    // targets.  On the zen 88 / 119.99 km / 1e7 GeV runs (21 620 gated photons, same seed
    // and radius, only this offset changed) the per-photon cost goes
    //     -0.1 km (shipped)  7 908 tangent / 13 712 dopri5   7 434 evals/photon  0.893 ms
    //     -1   km            9 287 / 12 333                   --                0.953 ms
    //     -3   km           11 986 /  9 634                   --                1.042 ms
    //     -10  km           20 076 /  1 544                 12 058 evals/photon  1.422 ms
    // The reason is that the sub-ground-perigee half is the STEEP half (a ray steeper than
    // the apparent horizon has r_t below the ground), and a steep ray is not stiff in the
    // ordinary (r, Phi) frame at all -- so the regularised v-coordinate buys nothing there
    // and costs extra work.  The mode's own domain is the *shallow* half, which it already
    // served.  The floor therefore stays at the ground by default, and the offset is kept
    // as a diagnostic knob for other geometries (e.g. a telescope pointing below the
    // horizon): CHER_TANGENT_FLOOR_M sets it in metres (e.g. -10000), default -100.
    static double const kFloorOffset_m = [] {
      char const* s = std::getenv("CHER_TANGENT_FLOOR_M");
      return s ? std::atof(s) : -100.0;
    }();
    double const rFloor = R_E + kFloorOffset_m;
    double rt = 0.0;
    if (!(p > 0.0)) { ++trTangentRefuse_[2]; return false; } // radial ray: nothing to regularise
    // CHEAP NECESSARY CONDITION, O(1): a turning point above the floor exists only if
    // p = q(r0) sin(psi) > q(floor).  Without this, AUTO pays a 90-iteration bracket
    // solve for every ray of a shower that is not near-horizontal -- which is the common
    // case (a 43 km muon descends at ~3 deg, so every photon fails the test).
    if (!(p > geo.q(rFloor))) {
      ++trTangentUncertified_;
      ++trTangentRefuse_[3];
      return false;
    }
    if (!geo.turningRadius(p, std::max(1.0, rFloor - 900.0), r0, rt)) {
      ++trTangentUncertified_; // degenerate or un-bracketed: report, do not guess
      ++trTangentRefuse_[4];
      return false;
    }
    // A turning radius below the ground does NOT invalidate the ray: it may cross the
    // telescope plane first.  The loop stops at r <= r_ground instead ("do not force the
    // ray through the turn" is enforced there, not here).

    // Starting v: sign from the radial direction cosine (dr/ds), magnitude from the
    // radial distance to the turning point.  v > 0 means "already past the turn".
    double const v0 = ((cos_theta0 >= 0.0) ? 1.0 : -1.0) *
                      std::sqrt(std::max(0.0, r0 - rt));
    double const rTop = R_E + 100000.0;
    double const vMax = std::sqrt(std::max(0.0, rTop - rt));

    double ycur[ND] = {0.0, 0.0, 0.0, v0};
    auto const rhs = [&](double const* y, double* f) {
      double const v = y[3];
      double const r = rt + v * v;
      double const qv = geo.q(r);
      double const Bv = geo.B(rt, p, v);
      double const sB = std::sqrt(std::max(Bv, 1.0e-300));
      f[0] = 2.0 * p / (r * sB); // dPhi/dv
      f[1] = 2.0 * qv / sB;      // ds/dv
      f[2] = geo.N(r) * f[1];    // dSigma/dv
      f[3] = 1.0;                // dv/dv
    };

    // Tolerances.  Phi is in RADIANS and the impact lever arm is r, so its absolute
    // tolerance is atol_pos/r0 -- 1e-9 rad at the Earth's surface would be 6 mm of
    // impact and must not be used.  v is exact (dv/dv = 1), so it is not controlled.
    // Factor 1/2: with atol_Phi = atol_pos/r0 exactly, the measured arc error at the
    // crossing was 1.19 mm for a 1 mm request (the tolerance is a per-step budget, and
    // the accumulated error sits at it), so the request is halved to make the stated
    // millimetre conservative.
    double atol[ND] = {0.5 * dopriAtolPos_m_ / std::max(1.0, r0),
                       0.5 * dopriAtolPos_m_, dopriAtolOpt_m_, 1.0e30};
    double rtol[ND] = {0.0, 0.0, 0.0, 0.0};
    Dopri dp;
    dp.setTolerances(atol, rtol);
    dp.setState(ycur);
    dp.setMinStep(dopriMinStep_m_);

    // Plane distance of a STATE (Phi, s, Sigma, v) -- the dense-output version exists as
    // planeDist(); this one takes the state vector, for the impact acceptance.
    auto const planeDistState = [&](double const* y) {
      double const v = y[3];
      double const r = rt + v * v;
      return A * (r * std::sin(y[0])) + Bn * (r * std::cos(y[0])) - Cp;
    };

    std::size_t cAcc = 0, cRej = 0, cF = 0, cMinFail = 0, cCapped = 0, cCross = 0;
    std::size_t cImpactRej = 0, cImpactOk = 0, cImpactUnc = 0; // Phase 4 step 3
    bool rayUncert = false;
    double sumImpact = 0.0, minCnRay = 1.0; // task 6: for the uncertified population
    int impactTries = 0;
    double cHMin = 1.0e300, cHMax = 0.0;
    auto const flush = [&]() {
      trAccepted_ += cAcc;
      trRejected_ += cRej;
      trF_ += cF;
      trMinStepFail_ += cMinFail;
      trCapped_ += cCapped;
      trCrossIters_ += cCross;
      trImpactRej_ += cImpactRej;
      trImpactOk_ += cImpactOk;
      trImpactUncSteps_ += cImpactUnc;
      double lo = trHMin_.load();
      while (cHMin < lo && !trHMin_.compare_exchange_weak(lo, cHMin)) {}
      double hi = trHMax_.load();
      while (cHMax > hi && !trHMax_.compare_exchange_weak(hi, cHMax)) {}
    };

    // Step cap expressed as a RADIAL advance: dr = 2 v h + h^2 = capR  =>  h = -v + sqrt(v^2+capR).
    auto const capFor = [&](double const v) {
      double capR;
      if (dopriMaxStep_m_ > 0.0) {
        capR = dopriMaxStep_m_;
      } else {
        capR = std::min(computeLocalScaleHeight(rt + v * v - R_E) / 20.0, 1000.0);
        if (maxRadialStep_m > 0.0) capR = std::min(capR, maxRadialStep_m);
      }
      return -v + std::sqrt(v * v + capR);
    };

    // Extinction over a sub-interval of the last accepted step, from the dense output,
    // with the same altitude-fixed 10 m / 50 m rule as the other tracers.
    auto const tauOverStep = [&](double const t0, double const t1) {
      if (!extinctionCoeffFunc_) return 0.0;
      double y0q[ND], y1q[ND];
      dp.dense(t0, y0q);
      dp.dense(t1, y1q);
      double const rA = rt + y0q[3] * y0q[3];
      double const rB = rt + y1q[3] * y1q[3];
      double const dsSeg = y1q[1] - y0q[1];
      int const nA = static_cast<int>(std::ceil(std::abs(rB - rA) / kTauSubStep_m));
      int const nL = static_cast<int>(std::ceil(std::abs(dsSeg) / kTauSubStepTransverse_m));
      int const nT = std::max(1, std::max(nA, nL));
      double const dt = (t1 - t0) / double(nT);
      double const dsTau = dsSeg / double(nT);
      double acc = 0.0;
      for (int i = 0; i < nT; ++i) {
        double yq[ND];
        dp.dense(t0 + (double(i) + 0.5) * dt, yq);
        double const rr = rt + yq[3] * yq[3];
        acc += extinctionCoeffFunc_(rr - R_E, lambdaNm) * dsTau;
      }
      return acc;
    };

    // (Phi, v) at parameter t of the current step -> plane coordinates and plane distance.
    auto const planeDist = [&](double const t, double& dOut, double& xpOut,
                               double& zpOut) {
      double yq[ND];
      dp.dense(t, yq);
      double const v = yq[3];
      double const r = rt + v * v;
      double const xp = r * std::sin(yq[0]);
      double const zp = r * std::cos(yq[0]);
      dOut = A * xp + Bn * zp - Cp;
      xpOut = xp;
      zpOut = zp;
    };
    double const geoPrev = geometric_path, opPrev = optical_path;
    double h = std::min(1.0, capFor(v0));
    std::size_t fPrev = dp.nF;
    int const maxSteps = 400000;

    for (int step = 0; step < maxSteps; ++step) {
      double yPrev[ND];
      for (int i = 0; i < ND; ++i) yPrev[i] = dp.state()[i];
      double const sPrevArc = dp.state()[1];
      double const vCur = dp.state()[3];
      if (rt + vCur * vCur <= rGround) { // hit the ground before the plane
        ++trTangentUncertified_;
        ++trTangentRefuse_[5];
        flush();
        return false;
      }
      if (vCur > vMax) { // above the atmosphere without a crossing
        ++escapedAtmosphere_;
        flush();
        return false;
      }
      double const hTry = std::min(std::min(h, capFor(vCur)), std::max(1.0e-6, vMax - vCur));
      if (hTry < h - 1.0e-12) ++cCapped;
      double hNext = hTry;
      Dopri5Result const res = dp.tryStep(rhs, hTry, hNext);
      cF += dp.nF - fPrev;
      fPrev = dp.nF;
      if (res == Dopri5Result::MinStepFailed) {
        ++cMinFail;
        ++trTangentUncertified_;
        ++trTangentRefuse_[6];
        flush();
        return false;
      }
      if (res == Dopri5Result::Rejected) {
        ++cRej;
        h = hNext;
        continue;
      }

      // ---- Phase 4 step 3: impact-weighted acceptance -------------------------------
      // Same contract as the DOPRI plane tracer, but the state is (Phi, s, Sigma, v) with
      // r = rt + v^2, so a local error (dPhi, dv) displaces the position by
      //     dx = ( z_p dPhi + 2 v sin(Phi) dv ,  -x_p dPhi + 2 v cos(Phi) dv )
      // in the (t_hat, r_hat) frame, where the plane has components (A, Bn).  Projecting
      // through dX = dx - u (n.dx)/(n.u) is then identical to the Cartesian branch.
      // The budget share uses the ARC LENGTH this step advanced (state[1] delta), not the
      // step in v, because v is not an arc length here.
      if (impactBudget_m_ > 0.0) {
        double const* dE = dp.lastErrorVector();
        double const vC = dp.state()[3];
        double const rC = rt + vC * vC;
        double const PhiC = dp.state()[0];
        double const sPhi = std::sin(PhiC), cPhi = std::cos(PhiC);
        double const xpC = rC * sPhi, zpC = rC * cPhi;
        double const dxp = zpC * dE[0] + 2.0 * vC * sPhi * dE[3];
        double const dzp = -xpC * dE[0] + 2.0 * vC * cPhi * dE[3];
        double const sPsi = geo.sinPsi(rC, p);
        double const cPsi =
            ((vC >= 0.0) ? 1.0 : -1.0) * std::sqrt(std::max(0.0, 1.0 - sPsi * sPsi));
        double const uxp = cPsi * sPhi + sPsi * cPhi;
        double const uzp = cPsi * cPhi - sPsi * sPhi;
        double const cn = A * uxp + Bn * uzp;  // n . u
        double const ndx = A * dxp + Bn * dzp; // n . dx
        double const udx = uxp * dxp + uzp * dzp;
        double const sh = (std::fabs(cn) > 1.0e-6) ? ndx / cn : 0.0;
        double const eHit =
            std::sqrt(std::max(0.0, dxp * dxp + dzp * dzp - 2.0 * sh * udx + sh * sh));
        double const dsStep = std::max(0.0, dp.state()[1] - sPrevArc);
        double const dPl = std::fabs(planeDistState(dp.state()));
        double const rem = std::max(dsStep, (std::fabs(cn) > 1.0e-6) ? dPl / std::fabs(cn)
                                                                     : 1.0e9);
        double const lim = impactBudget_m_ * ((rem > 0.0) ? dsStep / rem : 0.0);
        if (eHit > lim) {
          double const amp = 1.0 / std::max(std::fabs(cn), 1.0e-3);
          double const noiseFloor = 8.0 * 2.22e-16 * std::max(1.0, rC) * amp;
          double const limF = std::max(lim, noiseFloor);
          double const ratio = limF / (eHit > 0.0 ? eHit : 1.0);
          double const hNew =
              dp.lastStepSize() * std::max(0.1, std::min(1.0, 0.9 * std::pow(ratio, 0.2)));
          if (hNew >= dopriMinStep_m_ && impactTries < 16) {
            dp.setState(yPrev); // undo; setState invalidates FSAL
            h = hNew;
            ++impactTries;
            ++cImpactRej;
            continue;
          }
          ++cImpactUnc;
          rayUncert = true;
        }
        sumImpact += eHit;                             // projected error carried by this step
        minCnRay = std::min(minCnRay, std::fabs(cn));  // amplification this ray actually saw
        ++cImpactOk;
      }

      ++cAcc;
      impactTries = 0;
      cHMin = std::min(cHMin, dp.lastStepSize());
      cHMax = std::max(cHMax, dp.lastStepSize());

      // ---- plane crossing inside this step (5-point scan, as in the DOPRI tracer) ---
      double const ts[5] = {0.0, 0.25, 0.5, 0.75, 1.0};
      double ds5[5];
      for (int k = 0; k < 5; ++k) {
        double xpd = 0.0, zpd = 0.0;
        planeDist(ts[k], ds5[k], xpd, zpd);
      }
      int kBr = -1;
      for (int k = 0; k < 4; ++k)
        if (ds5[k] * ds5[k + 1] <= 0.0) { kBr = k; break; }

      if (kBr >= 0) {
        double lo = ts[kBr], hi = ts[kBr + 1];
        double fLo = ds5[kBr];
        for (int it = 0; it < 60; ++it) {
          double const mid = 0.5 * (lo + hi);
          double dq = 0.0, xpd = 0.0, zpd = 0.0;
          planeDist(mid, dq, xpd, zpd);
          if (fLo * dq <= 0.0) {
            hi = mid;
          } else {
            lo = mid;
            fLo = dq;
          }
          ++cCross;
          if (!(hi - lo > 1.0e-13)) break;
        }
        double const tc = 0.5 * (lo + hi);
        double yq[ND];
        dp.dense(tc, yq);
        double const v = yq[3];
        double const r = rt + v * v;
        double const Phi = yq[0];
        double const xp = r * std::sin(Phi);
        double const zp = r * std::cos(Phi);

        accumulated_tau += tauOverStep(0.0, tc);

        x_impact = zp * r_hat_x + xp * t_hat_x;
        y_impact = zp * r_hat_y + xp * t_hat_y;
        z_impact = zp * r_hat_z + xp * t_hat_z;
        {
          // direction: sin(psi) = p/q(r), cos(psi) = sign(v) sqrt(1 - sin^2)
          double const sPsi = geo.sinPsi(r, p);
          double const cPsi = ((v >= 0.0) ? 1.0 : -1.0) *
                              std::sqrt(std::max(0.0, 1.0 - sPsi * sPsi));
          double const uxp = cPsi * std::sin(Phi) + sPsi * std::cos(Phi);
          double const uzp = cPsi * std::cos(Phi) - sPsi * std::sin(Phi);
          double const nx = uzp * r_hat_x + uxp * t_hat_x;
          double const ny = uzp * r_hat_y + uxp * t_hat_y;
          double const nz = uzp * r_hat_z + uxp * t_hat_z;
          double const nn = std::sqrt(nx * nx + ny * ny + nz * nz);
          if (nn > 0.0) {
            dx_impact = nx / nn;
            dy_impact = ny / nn;
            dz_impact = nz / nn;
          } else {
            dx_impact = dx;
            dy_impact = dy;
            dz_impact = dz;
          }
        }
        geometric_path = geoPrev + yq[1];
        optical_path = opPrev + yq[1] + fGroup * yq[2];
        ++trTangentRays_; // SERVED: a failed attempt is counted only as uncertified
        if (rayUncert) {  // per RAY, only for rays actually served
          ++impactUncertified_;
          ++impactUncTangent_;
          if (sumImpact > 1.0e-3) ++impactOver1mm_;
          double m = impactMaxSum_.load();
          while (sumImpact > m && !impactMaxSum_.compare_exchange_weak(m, sumImpact)) {}
          double c = impactMinCn_.load();
          while (minCnRay < c && !impactMinCn_.compare_exchange_weak(c, minCnRay)) {}
        }
        flush();
        return true;
      }

      // ---- no crossing: accumulate and continue ------------------------------------
      accumulated_tau += tauOverStep(0.0, 1.0);
      geometric_path = geoPrev + dp.state()[1];
      optical_path = opPrev + dp.state()[1] + fGroup * dp.state()[2];
      h = hNext;
    }

    std::size_t const nMax = maxStepsReached_.fetch_add(1) + 1;
    if (nMax <= 3) {
      CORSIKA_LOGGER_WARN(logger_,
                          "rayTracePlaneTangent: step limit reached without hitting the "
                          "plane [logged for the first 3 only]");
    }
    ++trTangentUncertified_;
    ++trTangentRefuse_[7];
    flush();
    return false;
  }




  // Ray trace photon in a spherically stratified atmosphere with full 3D support
  // Handles both upward and downward-going rays using Bouguer's invariant
  // Detects turning points for upward rays and integrates until hitting ground
  // --- absorption: deterministic transmission, never a draw --------------------
  // Returns exp(-tau) with tau from the state-appropriate source.  Absorption is applied
  // by multiplying the bunch weight (see processPhotons), so:
  //   * the recorded yield is unbiased -- exp(-tau) is exactly the expected fraction of
  //     a bunch's photons that survive, and a bunch is a set of photons on ONE path
  //     (same lambda, same trajectory), so one exp(-tau) is the right factor for all of
  //     them;
  //   * the binomial variance of the old survival sampling is removed (variance
  //     reduction, not a bias);
  //   * nothing here consumes randomness, so the photon stream stays paired between
  //     configurations -- which is what makes an A/B yield comparison meaningful.
  inline double CherenkovProcess::absorptionTransmission(AbsorptionState state,
                                                         double accumulatedTau, double lambdaNm,
                                                         double hEmitAboveSea,
                                                         double hDetAboveSea, double pathLength,
                                                         double cosZenith) const {
    if (!enableAbsorption_) return 1.0;
    if (state == AbsorptionState::OpticalDepthAvailable) {
      return std::exp(-std::max(0.0, accumulatedTau));
    }
    // NotEvaluated: no tau was integrated along the ray -> exact chord integral.
    // arcLength <= 0 means "only the heights are known"; the helper then falls back to
    // the vertical column difference.
    double const tau = absorptionTable_.getOpticalDepthChord(
        lambdaNm, hEmitAboveSea, hDetAboveSea, pathLength, earthRadiusM_);
    (void)cosZenith;
    return std::exp(-std::max(0.0, tau));
  }

  // --- step A': the quadrature referee ----------------------------------------
  // tau = int alpha(h) ds along the REFRACTED ray, with ds = dh / cos(psi) and
  // cos(psi) = sqrt(1 - (p / (n(h)(R+h)))^2), p = xi * n(r_obs) r_obs.  The integral is
  // taken in u = sqrt(h - h_t), where h_t is the true perigee (A(h_t) = p), so the sqrt
  // singularity is removed by the substitution rather than sampled.  When the photon
  // descends at emission and its perigee lies below the observation level, the path
  // visits the perigee and BOTH legs are accumulated.
  inline double CherenkovProcess::absorptionTauQuadrature(double lambdaNm, double hEmit,
                                                          double hObs, double xi,
                                                          bool descendsAtEmit,
                                                          int nSamples) const {
    if (!extinctionCoeffFunc_ || !refractiveIndexTable_) return 0.0;
    auto const& ri = *refractiveIndexTable_;
    auto Aof = [&](double h) {
      double const z = earthRadiusM_ + h;
      return z + ri.N(z) * z;  // n r = (1 + N) r
    };
    double const p = xi * Aof(hObs);
    double h_t = 0.0;
    if (Aof(0.0) < p) {
      double lo = 0.0, hi = 50000.0;
      for (int it = 0; it < 80; ++it) {
        double const mid = 0.5 * (lo + hi);
        (Aof(mid) < p) ? (lo = mid) : (hi = mid);
      }
      h_t = 0.5 * (lo + hi);
    }
    auto cosPsi = [&](double h) {
      double const s = p / Aof(h);
      return (s < 1.0) ? std::sqrt(std::max(0.0, 1.0 - s * s)) : 0.0;
    };
    auto leg = [&](double a, double b) {
      if (!(b > a)) return 0.0;
      double const ua = std::sqrt(std::max(0.0, a - h_t));
      double const ub = std::sqrt(std::max(1.0e-9, b - h_t));
      int const n = std::max(16, nSamples);  // WAVE 5: was a hard 20000 (see convergence test)
      double acc = 0.0;
      for (int i = 0; i < n; ++i) {
        double const u = ua + (ub - ua) * (double(i) + 0.5) / double(n);
        double const h = h_t + u * u;
        double const c = cosPsi(h);
        if (!(c > 0.0)) continue;
        acc += extinctionCoeffFunc_(h, lambdaNm) * 2.0 * u * ((ub - ua) / double(n)) / c;
      }
      return acc;
    };
    double const hLo = std::min(hEmit, hObs), hHi = std::max(hEmit, hObs);
    if (descendsAtEmit && h_t < hLo) return leg(h_t, hEmit) + leg(h_t, hObs);
    return leg(hLo, hHi);
  }

  // --- step A: per-photon A/B diagnostics (see Cherenkov.hpp) ------------------
  inline void CherenkovProcess::enableTraceAB(std::size_t count, std::string path) const {
    std::lock_guard<std::mutex> lock(abMutex_);
    abMaxRows_ = count;
    abRows_ = 0;
    abPath_ = std::move(path);
    if (count == 0 || abPath_.empty()) return;
    std::ofstream out(abPath_);  // truncate and write the header
    out << "id,h_emit_m,mu,lambda_nm,status_table,L_table_m,L_legacy_m,dL_rel,d_impact_m,"
           "x_table,y_table,x_legacy,y_legacy,tau_table,tau_legacy,"
           "tau_chord_table,tau_chord_legacy,legacy_ok,tau_ref_quad,tau_ref_quad_lo,"
           "z_table,z_legacy,plane_res_table,plane_res_legacy,plane_res_sphere,"
           "hop_table,hop_legacy,"
           "x_emit,y_emit,z_emit,dx_emit,dy_emit,dz_emit,"
           "x_sphere,y_sphere,z_sphere,dx_sphere,dy_sphere,dz_sphere,"
           "theta_obs,table_geo_path,table_opt_path\n";
    abLegacyRows_ = 0;
    std::ofstream leg(abPath_ + ".legacy.csv");
    leg << "id,h_emit_m,mu_derived,lambda_nm,tau_tracer,tau_table,tau_chord,h_impact_m,perigee\n";
  }

  inline void CherenkovProcess::writeTraceAB_(TraceABRow const& r) const {
    std::lock_guard<std::mutex> lock(abMutex_);
    std::ofstream out(abPath_, std::ios::app);
    if (!out) return;
    out.precision(10);
    out << abRows_ << ',' << r.hEmit << ',' << r.mu << ',' << r.lambdaNm << ','
        << r.statusTable << ',' << r.Ltable << ',' << r.Llegacy << ',' << r.dLrel << ','
        << r.dImpact << ',' << r.xTable << ',' << r.yTable << ',' << r.xLegacy << ','
        << r.yLegacy << ',' << r.tauTable << ',' << r.tauLegacy << ',' << r.tauChordTable
        << ',' << r.tauChordLegacy << ',' << r.legacyOk << ',' << r.tauRefQuad << ','
        << r.tauRefQuadLo << ',' << r.zTable << ',' << r.zLegacy << ','
        << r.planeResTable << ',' << r.planeResLegacy << ',' << r.planeResSphere << ','
        << r.hopTable << ',' << r.hopLegacy << ',' << r.xEmit << ',' << r.yEmit << ','
        << r.zEmit << ',' << r.dxEmit << ',' << r.dyEmit << ',' << r.dzEmit << ','
        << r.xSphere << ',' << r.ySphere << ',' << r.zSphere << ',' << r.dxSphere << ','
        << r.dySphere << ',' << r.dzSphere << ',' << r.thetaObs << ','
        << r.tableGeoPath << ',' << r.tableOptPath << '\n';
  }

  // --- ray-tracing wall time (always on; see rayTraceSeconds()) ---------------
  /// RAII timer for the ray-tracing paths.  Unlike CherenkovProfScope it is NOT gated on
  /// --enable-cherenkov-profile: the cascade report subtracts this from the EAS.run() time,
  /// so it has to be measured on every run.  Two steady_clock reads per traced ray.
  struct RayTraceScope {
    std::atomic<double>* acc_;
    std::chrono::steady_clock::time_point t0_;
    explicit RayTraceScope(std::atomic<double>* acc) noexcept
        : acc_(acc), t0_(std::chrono::steady_clock::now()) {}
    ~RayTraceScope() {
      // atomic<double> has no fetch_add before C++20, so accumulate with the same
      // compare-exchange loop the module already uses for its double counters.
      double const dt =
          std::chrono::duration<double>(std::chrono::steady_clock::now() - t0_).count();
      double cur = acc_->load(std::memory_order_relaxed);
      while (!acc_->compare_exchange_weak(cur, cur + dt, std::memory_order_relaxed)) {
        // compare_exchange_weak reloads cur on failure
      }
    }
    RayTraceScope(RayTraceScope const&) = delete;
    RayTraceScope& operator=(RayTraceScope const&) = delete;
  };

  // --- one-step plane propagation for refused backward continuations ----------
  inline double CherenkovProcess::phaseDispersionAt(double const r_abs,
                                                    double const lambdaNm) const {
    if (!(separableIndex_ && refractiveIndexTable_ && refractiveIndexTable_->valid())) return 1.0;
    double const Nr = refractiveIndexTable_->N(r_abs);
    if (!(Nr > 1.0e-12)) return 0.0;
    auto const ng = refractiveIndexFunc_(r_abs - earthRadiusM_, lambdaNm);
    return (ng.first - 1.0) / Nr;
  }

  inline double CherenkovProcess::rayKappaAt(double const r_abs, double const lambdaNm,
                                             double const fPhase) const {
    // Exactly the tracers' own curvature (their Phase 1b): table-based when usable, else the
    // centred log-derivative of the phase index.  Sharing it is what keeps the one-step
    // propagation from drifting away from the certified integrator it stands in for.
    if (separableIndex_ && refractiveIndexTable_ && refractiveIndexTable_->valid()) {
      double const Ncur = refractiveIndexTable_->N(r_abs);
      double const nph = 1.0 + Ncur * fPhase;
      return (nph > 1.0e-12) ? (fPhase * refractiveIndexTable_->dNdz(r_abs)) / nph : 0.0;
    }
    if (!refractiveIndexFunc_) return 0.0;
    double const hh = r_abs - earthRadiusM_;
    double const hLo = std::max(0.0, hh - 1.0);
    double const hHi = std::max(1.0e-6, hh + 1.0);
    double const nLo = refractiveIndexFunc_(hLo, lambdaNm).first;
    double const nHi = refractiveIndexFunc_(hHi, lambdaNm).first;
    if (!(nLo > 1.0e-12) || !(nHi > 1.0e-12)) return 0.0;
    return (std::log(nHi) - std::log(nLo)) / (hHi - hLo);
  }

  inline bool CherenkovProcess::advanceStateToPlane(
      double const x0, double const y0, double const z0, double const dx, double const dy,
      double const dz, double const lambdaNm, double& x_impact, double& y_impact,
      double& z_impact, double& optical_path, double& geometric_path, double& accumulated_tau,
      double& dx_impact, double& dy_impact, double& dz_impact, double& errEstimate_m) const {
    errEstimate_m = 0.0;
    if (planeBackStepBudget_m_ <= 0.0 || !refractiveIndexFunc_) { return false; }  // not a call
    ++nPlaneStepCalls_;

    double const nx = telescopeBasisZ_x_, ny = telescopeBasisZ_y_, nz = telescopeBasisZ_z_;
    auto planeDist = [&](double const x, double const y, double const z) {
      return (x - telescopeX_m_) * nx + (y - telescopeY_m_) * ny + (z - telescopeZ_m_) * nz;
    };
    double const r0 = std::sqrt(x0 * x0 + y0 * y0 + z0 * z0);
    double const fPhase0 = phaseDispersionAt(r0, lambdaNm);
    // a(s) = kappa(r) * (r_hat - (u.r_hat) u): the tracers' direction ODE
    auto accel = [&](double const x, double const y, double const z, double const ux,
                     double const uy, double const uz, double& ax, double& ay, double& az) {
      double const r = std::sqrt(x * x + y * y + z * z);
      if (!(r > 0.0)) return false;
      double const rx = x / r, ry = y / r, rz = z / r;
      double const ur = ux * rx + uy * ry + uz * rz;
      double const kappa = rayKappaAt(r, lambdaNm, fPhase0);
      ax = kappa * (rx - ur * ux);
      ay = kappa * (ry - ur * uy);
      az = kappa * (rz - ur * uz);
      return true;
    };
    // Roots of d0 + L s0 + 0.5 L^2 q = 0, returned as the one nearest the launch state.
    // |q| is tiny in exactly the regime this serves, so the nearly-linear case is taken
    // directly and the quadratic uses the cancellation-free form.
    auto solveL = [](double const d0, double const s0, double const q, double& L) {
      if (std::abs(q * d0) < 1.0e-12 * s0 * s0) {
        L = -d0 / s0;
        return true;
      }
      double const disc = s0 * s0 - 2.0 * q * d0;
      if (disc < 0.0) return false;
      double const sq = std::sqrt(disc);
      double const sgn = (s0 >= 0.0) ? 1.0 : -1.0;
      double const Lbig = (-s0 - sgn * sq) / q;  // no cancellation
      double const Lsmall = (std::abs(Lbig) > 1.0e-30) ? (2.0 * d0) / (q * Lbig) : 0.0;
      L = (std::abs(Lsmall) <= std::abs(Lbig)) ? Lsmall : Lbig;
      return true;
    };
    double const d0 = planeDist(x0, y0, z0);
    double const s0 = dx * nx + dy * ny + dz * nz;
    if (std::abs(s0) < 1.0e-12) { ++nPlaneStepDegenerate_; return false; }  // plane in the ray
    double ax0 = 0.0, ay0 = 0.0, az0 = 0.0;
    if (!accel(x0, y0, z0, dx, dy, dz, ax0, ay0, az0)) { ++nPlaneStepDegenerate_; return false; }
    double L1 = 0.0;
    if (!solveL(d0, s0, ax0 * nx + ay0 * ny + az0 * nz, L1)) { ++nPlaneStepNoRoot_; return false; }
    // Only the BACKWARD case is served here: a crossing ahead of the launch state belongs to
    // the certified tracer, which already ran and refused for some other reason.
    if (!(L1 < 0.0)) { ++nPlaneStepNoRoot_; return false; }

    // The curvature varies along the step, so re-evaluate it where the step actually goes
    // (predicted midpoint) and re-solve.  The distance between the two impact points is the
    // step's own error estimate -- a step-doubling-lite, and what the budget gates on.
    double const Lm = 0.5 * L1;
    double const xm = x0 + Lm * dx + 0.5 * Lm * Lm * ax0;
    double const ym = y0 + Lm * dy + 0.5 * Lm * Lm * ay0;
    double const zm = z0 + Lm * dz + 0.5 * Lm * Lm * az0;
    double axm = 0.0, aym = 0.0, azm = 0.0;
    if (!accel(xm, ym, zm, dx + Lm * ax0, dy + Lm * ay0, dz + Lm * az0, axm, aym, azm)) {
      ++nPlaneStepDegenerate_;
      return false;
    }
    double L2 = 0.0;
    if (!solveL(d0, s0, axm * nx + aym * ny + azm * nz, L2) || !(L2 < 0.0)) {
      ++nPlaneStepNoRoot_;
      return false;
    }
    double const xa = x0 + L1 * dx + 0.5 * L1 * L1 * ax0;
    double const ya = y0 + L1 * dy + 0.5 * L1 * L1 * ay0;
    double const za = z0 + L1 * dz + 0.5 * L1 * L1 * az0;
    double const xb = x0 + L2 * dx + 0.5 * L2 * L2 * axm;
    double const yb = y0 + L2 * dy + 0.5 * L2 * L2 * aym;
    double const zb = z0 + L2 * dz + 0.5 * L2 * L2 * azm;
    double const err = std::sqrt((xb - xa) * (xb - xa) + (yb - ya) * (yb - ya) +
                                 (zb - za) * (zb - za));
    if (err > planeBackStepBudget_m_) { ++nPlaneStepOverBudget_; return false; }

    double ux = dx + L2 * axm, uy = dy + L2 * aym, uz = dz + L2 * azm;
    double const un = std::sqrt(ux * ux + uy * uy + uz * uz);
    if (!(un > 0.0)) { ++nPlaneStepDegenerate_; return false; }
    ux /= un;
    uy /= un;
    uz /= un;

    x_impact = xb;
    y_impact = yb;
    z_impact = zb;
    dx_impact = ux;
    dy_impact = uy;
    dz_impact = uz;
    // Backward segment bookkeeping, the same convention as the sub-tolerance branch of
    // rayTraceSphericalToPlane: L2 < 0 shortens the geometric and optical paths and REDUCES
    // the accumulated tau (the plane crossing is nearer the emission than the sphere impact).
    double const hImpact = std::sqrt(xb * xb + yb * yb + zb * zb) - earthRadiusM_;
    double const nGroup = refractiveIndexFunc_(hImpact, lambdaNm).second;
    geometric_path += L2;
    optical_path += nGroup * L2;
    if (extinctionCoeffFunc_) {
      accumulated_tau = std::max(
          0.0, accumulated_tau - extinctionCoeffFunc_(hImpact, lambdaNm) * std::abs(L2));
    }
    double cur = planeStepMaxErr_.load(std::memory_order_relaxed);
    while (err > cur &&
           !planeStepMaxErr_.compare_exchange_weak(cur, err, std::memory_order_relaxed)) {
    }
    ++nPlaneStepServed_;
    errEstimate_m = err;
    return true;
  }

  // ---- Phase A: the certified backward continuation and the pre-cut bound ------------
  //
  // Why backward.  The table answers for the r = r_obs SPHERE; telescope mode needs the
  // crossing of its PLANE.  At 88 deg the plane normal is the telescope AXIS (2 deg above
  // horizontal), so the rays arrive nearly ALONG it (|u.n| ~ 0.999, not the cos(88 deg) =
  // 0.035 the ground plane would give) and the plane is well conditioned -- but it sits a
  // LONG way behind the sphere state: the two surfaces differ by the sphere's sagitta over
  // the whole chord, and the measured walk reaches 205 km.  Geometric optics is reversible,
  // so seeding the CERTIFIED integrator with the table's state and -u follows the same
  // curve backwards to the same plane crossing, with no parabolic walk approximation.
  inline bool CherenkovProcess::planeContinueBackwardFromTableState(
      double const sx, double const sy, double const sz, double const sdx, double const sdy,
      double const sdz, double const lambdaNm, double& x_impact, double& y_impact,
      double& z_impact, double& segment_optical, double& segment_geometric,
      double& segment_tau, double& dx_impact, double& dy_impact, double& dz_impact,
      double& walk_m) const {
    ++nPlaneHybridCalls_;
    if (!refractiveIndexFunc_) {
      ++nPlaneHybridFailed_;
      return false;
    }
    // rayTraceSphericalToPlane ADDS to the path/tau it is handed (it snapshots the caller's
    // values and integrates, Cherenkov.inl:571-572), so starting from ZERO returns the
    // SEGMENT itself -- exactly the backward stretch, with no need to unscramble the sum.
    double op = 0.0, gp = 0.0, tau = 0.0;
    double ux = 0.0, uy = 0.0, uz = 0.0;
    bool const ok = rayTraceSphericalToPlane(
        sx, sy, sz, -sdx, -sdy, -sdz, telescopeX_m_, telescopeY_m_, telescopeZ_m_,
        telescopeBasisZ_x_, telescopeBasisZ_y_, telescopeBasisZ_z_, x_impact, y_impact,
        z_impact, op, gp, lambdaNm, tau, ux, uy, uz, 100.0);
    if (!ok) {
      ++nPlaneHybridFailed_;
      return false;
    }
    // The integrator ran with -u, so the direction it reports is the reverse of the
    // photon's propagation sense: flip it back before handing it on.
    dx_impact = -ux;
    dy_impact = -uy;
    dz_impact = -uz;
    segment_optical = op;
    segment_geometric = gp;
    segment_tau = tau;
    walk_m = gp;
    double cur = planeHybridMaxWalk_m_.load(std::memory_order_relaxed);
    while (gp > cur &&
           !planeHybridMaxWalk_m_.compare_exchange_weak(cur, gp, std::memory_order_relaxed)) {
    }
    ++nPlaneHybridServed_;
    return true;
  }

  // The pre-cut.  The crossing P satisfies P = X + t u with X the table's sphere state, so
  // the IN-PLANE displacement of P from X is exactly t * u_perp, |u_perp| = sqrt(1 - s0^2),
  // and |p(P)| >= |p(X)| - |t| * sqrt(1 - s0^2) (reverse triangle inequality).  With the
  // straight-line walk inflated for refraction as the bound on |t|, that inequality is a
  // PROOF that the photon cannot land in the aperture -- so the exact trace is pure cost.
  // The 10 m slack covers the table's own 4.2 mm position error and the plane's tilt
  // bookkeeping with three orders of magnitude to spare; the false-cut counter is the
  // empirical check (it must stay 0).
  inline bool CherenkovProcess::planePreCutOutside(double const d0_m, double const s0,
                                                   double const inPlaneOffset_m,
                                                   double& bound_m) const {
    constexpr double kInflate = 1.5;      // same refraction allowance as the straight gate
    constexpr double kTMargin_m = 100.0;  // fixed walk allowance [m]
    constexpr double kSlack_m = 10.0;     // transverse + position-error margin [m]
    constexpr double kAperturePad_m = 1.0;
    if (!(std::abs(s0) > 1.0e-6)) return false;  // plane in the ray: no bound to make
    double const lEst = std::abs(d0_m) / std::abs(s0);
    double const lMax = kInflate * lEst + kTMargin_m;
    double const trans = std::sqrt(std::max(0.0, 1.0 - s0 * s0));
    bound_m = inPlaneOffset_m - (lMax * trans + kSlack_m);
    return bound_m > telescopeRadius_m_ + kAperturePad_m;
  }

  // Log bins: 1 m, 10 m, 100 m, 1 km, 3 km, 10 km, 30 km, 100 km, 300 km (last = overflow).
  inline int CherenkovProcess::planeHistBin(double const metres) {
    static constexpr double kEdges[kPlaneHistBins] = {1.0,   10.0,  100.0, 1.0e3, 3.0e3,
                                                      1.0e4, 3.0e4, 1.0e5, 3.0e5};
    double const m = std::abs(metres);
    for (int i = 0; i < kPlaneHistBins; ++i) {
      if (m < kEdges[i]) return i;
    }
    return kPlaneHistBins - 1;
  }

  inline void CherenkovProcess::planeWalkHistogram(double const metres,
                                                   bool const preCutFired) const {
    int const b = planeHistBin(metres);
    planeWalkHist_[b].fetch_add(1, std::memory_order_relaxed);
    if (preCutFired) planePreCutFiredHist_[b].fetch_add(1, std::memory_order_relaxed);
  }

  inline void CherenkovProcess::planeOffsetHistogram(double const metres) const {
    planeOffsetHist_[planeHistBin(metres)].fetch_add(1, std::memory_order_relaxed);
  }

  // Stage 2b-0: where the photons the grid cannot index actually sit.  Edges are the
  // class constants kPlaneOGHEdgesM (h, metres above the observer's level) and
  // kPlaneOGMuEdges (mu).  h < 0 gets its own counter because rising emissions need a
  // DIFFERENT axis (the launch inversion sin(theta_emit) = p/(n r_emit) < 1 stops at
  // about -2 km for mu ~ 0.035), and h > 130 km / mu > 0.25 have overflows so the bins
  // can never silently swallow a photon.
  inline void CherenkovProcess::planeOutOfGridCensus(double const hGrid,
                                                     double const mu) const {
    if (hGrid < 0.0) {
      planeOGHNeg_.fetch_add(1, std::memory_order_relaxed);
    } else if (hGrid >= kPlaneOGHEdgesM[kPlaneOGHBins]) {
      planeOGHOver_.fetch_add(1, std::memory_order_relaxed);
    } else {
      int b = kPlaneOGHBins - 1;
      for (int i = 0; i < kPlaneOGHBins; ++i) {
        if (hGrid < kPlaneOGHEdgesM[i + 1]) {
          b = i;
          break;
        }
      }
      planeOGH_[b].fetch_add(1, std::memory_order_relaxed);
    }
    if (mu > kPlaneOGMuEdges[kPlaneOGMuBins]) {
      planeOGMuOver_.fetch_add(1, std::memory_order_relaxed);
    } else {
      int b = kPlaneOGMuBins - 1;
      for (int i = 0; i < kPlaneOGMuBins; ++i) {
        if (mu < kPlaneOGMuEdges[i + 1]) {
          b = i;
          break;
        }
      }
      planeOGMu_[b].fetch_add(1, std::memory_order_relaxed);
    }
  }

  // ===========================================================================
  // Plan B, Stage 2: the telescope-PLANE table
  // ---------------------------------------------------------------------------
  // The shell table answers where a ray crosses the r = r_obs SPHERE; telescope
  // mode needs its PLANE, and for the grazing photons that matter the two
  // crossings are unrelated (measured: up to 205 km apart at 88 deg), which is why
  // the shell route ends in a continuation that mostly refuses.  PlaneRayTable
  // tabulates the plane answer directly, built from the SAME exact tracer this
  // process uses, so the physics is not new: the table is exact at its nodes and
  // the two-node Hermite reproduces the in-window crossing to millimetres
  // (measured on the 71 real 88 deg photons: 2.7 mm impact, 0.0023 ns, 71/71
  // served, corsika_band_test/stage1_2).
  //
  // Contract:
  //   * Hit      -> the crossing, inside the aperture + 1 m margin: served.
  //   * Outside  -> a crossing outside the aperture: ALSO served, as a sound
  //                 rejection (the caller's aperture test cuts it).  The safety net
  //                 is the margin plus the falseReject counter, which Diag mode
  //                 measures against the exact tracer and which must stay 0.
  //   * NoSolution / OutOfGrid -> NOT served: the caller re-traces EXACTLY (never
  //                 the shell continuation).  Counted by reason, never silent.
  // The table is built at the reference wavelength 400 nm: the dispersion
  // dependence is f_phase/f_group = 1 +- 4e-4 over the 398-402 nm proxy band,
  // worth ~3 mm of optical path (0.01 ns) against the 1 ns gate.
  // ---- Stage 2b: the one-off build, shared by the route and the eager preparation ----
  // (a member function, so where it sits relative to planeTableRoute does not matter)
  inline void CherenkovProcess::buildPlaneTableOnce_() const {
    if (planeTableMode_ == PlaneTableMode::Off) return;
    if (!planeState_) planeState_ = std::make_shared<PlaneTableState>();
    PlaneTableState& ps = *planeState_;
    std::call_once(ps.once, [&]() {
      RayTraceScope prepScope(&rayTraceTablePrepSeconds_);
      ps.attempted = true;
      if (!refractiveIndexTable_ || !refractiveIndexTable_->valid()) {
        ps.unavailableReason = "no refractive-index table";
        return;
      }
      // ---- Stage 2b: the h axis, graded when hBreak_m lies inside the span ------
      // A uniform axis cannot be both fine near the dish (dh <= ~0.6 m is what the
      // measured dh^2 scaling needs for the in-dish accuracy) and wide enough to reach
      // the h ~ 120 km emissions that dominate the OutOfGrid population, so above the
      // break the axis grows geometrically.  The effective axis is reported in ps and
      // logged, so a run always says what it used.
      auto const envD = [](char const* const name, double const fallback) {
        char const* const v = std::getenv(name);
        return (v != nullptr && *v != '\0') ? std::strtod(v, nullptr) : fallback;
      };
      double const hMin = planeGrid_.hMin_m;
      double const hMax = envD("PB_HMAX_M", planeGrid_.hMax_m);
      double const hBreak = envD("PB_HBREAK_M", planeGrid_.hBreak_m);
      double const dhLo = envD("PB_DHLO_M", planeGrid_.dhLo_m);
      double const ratio = envD("PB_RATIO", planeGrid_.gradeRatio);
      // ---- Stage 4: the mu axis (graded; see PlaneGrid for the measured why) ----
      double const muMin = envD("PB_MUMIN", planeGrid_.muMin);
      double const muMax = envD("PB_MUMAX", planeGrid_.muMax);
      double const muBreak = envD("PB_MUBREAK", planeGrid_.muBreak);
      double const dMuLo = envD("PB_DMULO", planeGrid_.dMuLo);
      double const muRatio = envD("PB_MURATIO", planeGrid_.muRatio);
      double const muExp = envD("PB_MUEXP", planeGrid_.muExp);
      double const nMuD = envD("PB_NMU", double(planeGrid_.nMu));
      std::size_t const nMuUniform = (nMuD >= 2.0) ? std::size_t(nMuD) : planeGrid_.nMu;
      ps.serveMaxH_m = envD("PB_SERVEMAXH_M", planeGrid_.serveMaxH_m);
      ps.rejectGate_m = envD("PB_GATE_M", planeGrid_.rejectGate_m);
      ps.scanWindow = envD("PB_WINDOW", planeGrid_.scanWindow);
      ps.gridHBreak_m = hBreak;
      ps.gridDhLo_m = dhLo;
      ps.gridGradeRatio = ratio;
      // ---- both axes, built BEFORE the cache is consulted ------------------------
      // The key mixes the axis VALUES, so any change of shape or spacing is automatically
      // a different table (a graded axis has no single parameter that captures it).
      std::vector<double> hAxis;
      if (hBreak > hMin && hBreak < hMax && dhLo > 0.0) {
        hAxis.push_back(hMin);
        for (double h = hMin + dhLo; h < hBreak; h += dhLo) hAxis.push_back(h);
        if (hAxis.back() < hBreak) hAxis.push_back(hBreak);
        double const r = (ratio > 1.0) ? ratio : 1.08;
        double h = hAxis.back();
        for (int guard = 0; h < hMax && guard < 2000; ++guard) {
          h *= r;
          if (h >= hMax) break;
          hAxis.push_back(h);
        }
        hAxis.push_back(hMax);
      } else {
        std::size_t const n = (planeGrid_.nH >= 2) ? planeGrid_.nH : 64;
        for (std::size_t i = 0; i < n; ++i) {
          hAxis.push_back(hMin + (hMax - hMin) * double(i) / double(n - 1));
        }
      }
      std::vector<double> muAxis;
      if (muExp > 1.0) {  // warped shape: uniform in u, mu = muMin + (muMax-muMin) u^muExp
        for (std::size_t j = 0; j < nMuUniform; ++j) {
          double const u = double(j) / double(nMuUniform - 1);
          muAxis.push_back(muMin + (muMax - muMin) * std::pow(u, muExp));
        }
      } else if (muBreak > muMin && muBreak < muMax && dMuLo > 0.0) {  // two-level shape
        muAxis.push_back(muMin);
        for (double m = muMin + dMuLo; m < muBreak; m += dMuLo) muAxis.push_back(m);
        if (muAxis.back() < muBreak) muAxis.push_back(muBreak);
        double const r = (muRatio > 1.0) ? muRatio : 1.12;
        double m = muAxis.back();
        for (int guard = 0; m < muMax && guard < 2000; ++guard) {
          m *= r;
          if (m >= muMax) break;
          muAxis.push_back(m);
        }
        muAxis.push_back(muMax);
      } else {  // uniform (the Stage-1/2 shape)
        for (std::size_t j = 0; j < nMuUniform; ++j) {
          muAxis.push_back(muMin + (muMax - muMin) * double(j) / double(nMuUniform - 1));
        }
      }
      ps.gridHNodes = hAxis.size();
      ps.gridMuNodes = muAxis.size();
      // ---- Stage 2b: the on-disk cache ------------------------------------------
      // The key mixes EVERY build input: the pointing (so a table can never be reused for
      // another telescope), the depth policy, the grid and serving policy, the reference
      // wavelength, and 32 sampled N(z)/dNdz(z) pairs plus the profile's extent (two runs
      // can share every parameter and still differ in the atmosphere).  A mismatch is a
      // rebuild, never a silent reuse.
      std::string cachePath;
      std::uint64_t cacheKey = 0;
      if (!tableCacheDir_.empty() && refractiveIndexTable_ && refractiveIndexTable_->valid()) {
        std::uint64_t k = PlaneRayTable::kKeySeed;
        auto mixD = [&k](double const v) { k = PlaneRayTable::mixKey(k, v); };
        mixD(telescopeX_m_);
        mixD(telescopeY_m_);
        mixD(telescopeZ_m_);
        mixD(telescopeBasisZ_x_);
        mixD(telescopeBasisZ_y_);
        mixD(telescopeBasisZ_z_);
        PlaneObserverGeometry const geom =
            makePlaneObserverGeometry({telescopeX_m_, telescopeY_m_, telescopeZ_m_});
        mixD(geom.radius);
        mixD(geom.nodeDepthFactor);
        mixD(geom.nodeDepthMax_m);
        mixD(400.0);  // the builder's reference wavelength
        mixD(double(hAxis.size()));
        for (double const v : hAxis) mixD(v);
        mixD(double(muAxis.size()));
        for (double const v : muAxis) mixD(v);
        mixD(ps.serveMaxH_m);
        mixD(ps.rejectGate_m);
        mixD(ps.scanWindow);
        mixD(double(refractiveIndexTable_->size()));
        mixD(refractiveIndexTable_->zMin());
        mixD(refractiveIndexTable_->zMax());
        for (int i = 0; i < 32; ++i) {
          double const t01 = (double(i) + 0.5) / 32.0;
          double const z = refractiveIndexTable_->zMin() +
                           t01 * (refractiveIndexTable_->zMax() - refractiveIndexTable_->zMin());
          mixD(refractiveIndexTable_->N(z));
          mixD(refractiveIndexTable_->dNdz(z));
        }
        cacheKey = k;
        char nm[64] = {};
        std::snprintf(nm, sizeof nm, "/plane_ray_table_%016llx.bin",
                      static_cast<unsigned long long>(cacheKey));
        cachePath = tableCacheDir_ + nm;
        auto cached = std::make_shared<PlaneRayTable>(2, 2);
        std::string why;
        if (cached->loadFromFile(cachePath, cacheKey, &why)) {
          ps.table = cached;
          ps.available = true;
          ps.cacheHit = true;
          ps.buildNodes = cached->nH() * cached->nMu();
          ps.gridHNodes = cached->nH();
          ps.gridMuNodes = cached->nMu();
          CORSIKA_LOGGER_INFO(logger_,
                              "PlaneRayTable loaded from cache: {} ({}x{} nodes, key {:016x})",
                              cachePath, cached->nH(), cached->nMu(),
                              static_cast<unsigned long long>(cacheKey));
          return;
        }
        CORSIKA_LOGGER_INFO(logger_,
                            "PlaneRayTable cache miss ({}: {}); building and writing {}",
                            cachePath, why, cachePath);
      }
      auto tab = std::make_shared<PlaneRayTable>(hAxis.size(), muAxis.size());
      for (std::size_t i = 0; i < hAxis.size(); ++i) {
        for (std::size_t j = 0; j < muAxis.size(); ++j) {
          tab->setCoord(i, j, {hAxis[i], muAxis[j]});
        }
      }
      tab->setApertureRadius(telescopeRadius_m_);
      tab->setServeMaxH(ps.serveMaxH_m);
      tab->setRejectGate(ps.rejectGate_m);
      tab->setScanWindowFactor(ps.scanWindow);
      PlaneObserverGeometry const obs =
          makePlaneObserverGeometry({telescopeX_m_, telescopeY_m_, telescopeZ_m_});
      auto const tracer = [this](double const ax0, double const ay0, double const az0,
                                 double const aux, double const auy, double const auz,
                                 double const apx, double const apy, double const apz,
                                 double const anx, double const any, double const anz,
                                 double& axh, double& ayh, double& azh, double& aopt,
                                 double& ageo, double const alam, double& atau, double& adx,
                                 double& ady, double& adz) {
        return rayTraceSphericalToPlane(ax0, ay0, az0, aux, auy, auz, apx, apy, apz, anx, any,
                                        anz, axh, ayh, azh, aopt, ageo, alam, atau, adx, ady,
                                        adz, 100.0);
      };
      auto const nAtR = [this](double const r) {
        return refractiveIndexTable_ ? (1.0 + refractiveIndexTable_->N(r)) : 1.0;
      };
      auto const t0 = std::chrono::steady_clock::now();
      PlaneRayBuildStats const bst =
          buildPlaneRayTable(*tab, obs, 400.0 /* reference wavelength */, tracer, nAtR);
      ps.buildSeconds =
          std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
      ps.buildNodes = bst.nodes;
      ps.buildRefused = bst.refused;
      ps.table = tab;
      ps.available = true;
      CORSIKA_LOGGER_INFO(logger_,
                          "PlaneRayTable built: {}x{} = {} nodes ({} refused) in {:.2f} s, "
                          "aperture {:.1f} m, dish ({:.0f},{:.0f},{:.0f}) m",
                          ps.gridHNodes, ps.gridMuNodes, bst.nodes, bst.refused,
                          ps.buildSeconds, telescopeRadius_m_, telescopeX_m_, telescopeY_m_,
                          telescopeZ_m_);
      CORSIKA_LOGGER_INFO(logger_,
                          "PlaneRayTable axis (Stage 2b/4): {} h rows in [{:.3g}, {:.3g}] m, "
                          "break {:.3g} m (dhLo {:.3g} m), tail ratio {:.4g} | {} mu nodes in "
                          "[{:.4g}, {:.4g}] (break {:.4g}, dMuLo {:.4g}, ratio {:.4g}, warp "
                          "{:.3g}) | serveMaxH {:.3g} m, rejectGate {:.3g} m, scan window "
                          "{:.3g} x LB for those rows (above serveMaxH a row only rejects)",
                          ps.gridHNodes, hMin, hAxis.back(), ps.gridHBreak_m, ps.gridDhLo_m,
                          ps.gridGradeRatio, ps.gridMuNodes, muMin, muMax, muBreak, dMuLo,
                          muRatio, muExp, ps.serveMaxH_m, ps.rejectGate_m, ps.scanWindow);
      if (!cachePath.empty()) {
        if (tab->saveToFile(cachePath, cacheKey)) {
          CORSIKA_LOGGER_INFO(logger_,
                              "PlaneRayTable written to cache: {} ({}x{} nodes, key {:016x})",
                              cachePath, tab->nH(), tab->nMu(),
                              static_cast<unsigned long long>(cacheKey));
        } else {
          CORSIKA_LOGGER_WARN(logger_, "PlaneRayTable could not be written to cache: {}",
                              cachePath);
        }
      }
    });
  }

  inline void CherenkovProcess::preparePlaneTable() const { buildPlaneTableOnce_(); }

  inline bool CherenkovProcess::planeTableRoute(
      double const x0, double const y0, double const z0, double const dx, double const dy,
      double const dz, double const lambdaNm, double& x_out, double& y_out, double& z_out,
      double& optical_path, double& geometric_path, double& accumulated_tau, double& dir_x,
      double& dir_y, double& dir_z, bool& usedTable, Route* route, bool& refused) const {
    refused = false;
    if (planeTableMode_ == PlaneTableMode::Off) return false;
    ++planeCalls_;
    buildPlaneTableOnce_();
    PlaneTableState& ps = *planeState_;
    if (!ps.available) {
      ++planeRefusedOutOfGrid_;  // nothing was answerable at all
      refused = true;
      return false;
    }
    // ---- the photon's grid coordinates (the shell table's own convention) -----
    // h is above the OBSERVER's level (r_emit = r_obs + h, the same convention the
    // builder used) and mu is the Bouguer transverse parameter, so the plane table
    // and the shell table index the same photon the same way.
    double const rEmit = std::sqrt(x0 * x0 + y0 * y0 + z0 * z0);
    double const rObs = std::sqrt(telescopeX_m_ * telescopeX_m_ +
                                  telescopeY_m_ * telescopeY_m_ +
                                  telescopeZ_m_ * telescopeZ_m_);
    if (!(rEmit > 0.0) || !(rObs > 0.0)) return false;
    double const hGrid = rEmit - rObs;
    double const cRad = (x0 * dx + y0 * dy + z0 * dz) / rEmit;
    double const sinTh = std::sqrt(std::max(0.0, 1.0 - cRad * cRad));
    double const nEmit = 1.0 + refractiveIndexTable_->N(rEmit);
    double const nObs = 1.0 + refractiveIndexTable_->N(rObs);
    double const pInv = nEmit * rEmit * sinTh;
    double const pCrit = nObs * rObs;
    double const mu = std::sqrt(std::max(0.0, 1.0 - (pInv / pCrit) * (pInv / pCrit)));

    PlaneRayTable::Photon ph;
    ph.p0 = {x0, y0, z0};
    ph.u = {dx, dy, dz};
    ph.plane = {telescopeX_m_, telescopeY_m_, telescopeZ_m_};
    ph.n = {telescopeBasisZ_x_, telescopeBasisZ_y_, telescopeBasisZ_z_};
    ph.hEmission = hGrid;
    ph.mu = mu;
    PlaneRayTable::Result const r = ps.table->lookup(ph);

    bool const answered =
        (r.status == PlaneLookupStatus::Hit || r.status == PlaneLookupStatus::Outside);
    double const ddx = r.point[0] - telescopeX_m_, ddy = r.point[1] - telescopeY_m_,
                 ddz = r.point[2] - telescopeZ_m_;
    double const dn =
        ddx * telescopeBasisZ_x_ + ddy * telescopeBasisZ_y_ + ddz * telescopeBasisZ_z_;
    double const qx = ddx - dn * telescopeBasisZ_x_, qy = ddy - dn * telescopeBasisZ_y_,
                 qz = ddz - dn * telescopeBasisZ_z_;
    bool const inDish =
        answered && std::sqrt(qx * qx + qy * qy + qz * qz) <= telescopeRadius_m_;

    if (answered) {
      ++planeServed_;
      if (inDish) ++planeServedInDish_;
      if (r.status == PlaneLookupStatus::Outside) ++planeRejectedOutside_;
    } else if (r.status == PlaneLookupStatus::OutOfGrid) {
      ++planeRefusedOutOfGrid_;
      planeOutOfGridCensus(hGrid, mu);  // Stage 2b-0: where the grid cannot follow
      refused = true;  // -> the caller re-traces EXACTLY (never the continuation)
    } else {
      ++planeRefusedNoSolution_;
      // ---- Stage 2b: log the first few refusals in full ---------------------------
      // "The curve does not reach the plane" has three very different causes and they
      // need different fixes (see corsika_band_test/stage2b/README.md):
      //   * a cell mixing a REFUSED (zeroed) node  -> tabulated path ~ 0
      //   * the crossing OUTSIDE the tabulated path -> f(s=0) and f(s=LB) share a sign
      //   * a status bug                            -> a solved root with a large
      //                                               in-plane distance should be Outside
      // Twenty lines per run is enough to tell them apart and cannot flood the log.
      std::size_t const nNS = planeNoSolLog_.fetch_add(1) + 1;
      if (nNS <= kPlaneNoSolLogMax) {
        CORSIKA_LOGGER_WARN(logger_,
                            "plane table NoSolution #{}/{}: h {:.6g} m mu {:.6g} | cell "
                            "row {} col {} (refused node: {}) | tabulated path {:.6g} m | "
                            "f(s=0) {:.6g} m f(s=LB) {:.6g} m | in-plane {:.6g} m",
                            nNS, kPlaneNoSolLogMax, hGrid, mu, r.gridRow, r.gridCol,
                            r.cellHasRefusedNode ? "yes" : "no", r.tabulatedPath_m,
                            r.planeDistStart_m, r.planeDistEnd_m, r.inPlaneDist);
      }
      refused = true;
    }

    // ---- Diag: measure against the exact tracer, serve nothing ---------------
    if (planeTableMode_ == PlaneTableMode::Diag) {
      double ex = 0.0, ey = 0.0, ez = 0.0, eopt = 0.0, egeo = 0.0, etau = 0.0;
      double edx = 0.0, edy = 0.0, edz = 0.0;
      if (rayTraceSphericalToPlane(x0, y0, z0, dx, dy, dz, telescopeX_m_, telescopeY_m_,
                                   telescopeZ_m_, telescopeBasisZ_x_, telescopeBasisZ_y_,
                                   telescopeBasisZ_z_, ex, ey, ez, eopt, egeo, lambdaNm, etau,
                                   edx, edy, edz, 100.0)) {
        ++planeDiagRows_;
        double const gx = ex - telescopeX_m_, gy = ey - telescopeY_m_, gz = ez - telescopeZ_m_;
        double const gn = gx * telescopeBasisZ_x_ + gy * telescopeBasisZ_y_ +
                          gz * telescopeBasisZ_z_;
        double const rx2 = gx - gn * telescopeBasisZ_x_, ry2 = gy - gn * telescopeBasisZ_y_,
                     rz2 = gz - gn * telescopeBasisZ_z_;
        bool const exactInDish =
            std::sqrt(rx2 * rx2 + ry2 * ry2 + rz2 * rz2) <= telescopeRadius_m_;
        if (answered) {
          double const mx = r.point[0] - ex, my = r.point[1] - ey, mz = r.point[2] - ez;
          double const dImp = std::sqrt(mx * mx + my * my + mz * mz);
          double const dPath = std::fabs(r.geoPath - egeo);
          double cur = planeMaxResidual_m_.load(std::memory_order_relaxed);
          while (dImp > cur && !planeMaxResidual_m_.compare_exchange_weak(
                                   cur, dImp, std::memory_order_relaxed)) {
          }
          cur = planeSumResidual_m_.load(std::memory_order_relaxed);
          while (!planeSumResidual_m_.compare_exchange_weak(cur, cur + dImp,
                                                            std::memory_order_relaxed)) {
          }
          cur = planeMaxPathResidual_m_.load(std::memory_order_relaxed);
          while (dPath > cur && !planeMaxPathResidual_m_.compare_exchange_weak(
                                    cur, dPath, std::memory_order_relaxed)) {
          }
          // THE safety net: the table answered Outside for a photon whose exact
          // crossing was inside the dish -- a photon that would have been recorded
          // and is lost.  This must stay 0.
          if (r.status == PlaneLookupStatus::Outside && exactInDish) ++planeFalseReject_;
          if (r.status == PlaneLookupStatus::Hit && !exactInDish) ++planeFalseServe_;
        }
      }
      refused = false;  // diag never redirects the caller: production-identical
      return false;
    }

    // ---- On: serve the crossing (the caller's aperture test decides) ---------
    if (answered) {
      x_out = r.point[0];
      y_out = r.point[1];
      z_out = r.point[2];
      optical_path = r.optPath;
      geometric_path = r.geoPath;
      accumulated_tau = r.tau;
      dir_x = r.dir[0];
      dir_y = r.dir[1];
      dir_z = r.dir[2];
      usedTable = true;
      if (route != nullptr) *route = Route::TablePlane;
      return true;
    }
    return false;
  }

  inline CherenkovProcess::PlaneTableStats CherenkovProcess::planeTableStats() const {
    PlaneTableStats s;
    s.calls = planeCalls_.load();
    s.served = planeServed_.load();
    s.servedInDish = planeServedInDish_.load();
    s.rejectedOutside = planeRejectedOutside_.load();
    s.refusedNoSolution = planeRefusedNoSolution_.load();
    s.refusedOutOfGrid = planeRefusedOutOfGrid_.load();
    s.diagRows = planeDiagRows_.load();
    s.falseReject = planeFalseReject_.load();
    s.falseServe = planeFalseServe_.load();
    s.maxResidual_m = planeMaxResidual_m_.load();
    s.sumResidual_m = planeSumResidual_m_.load();
    s.maxPathResidual_m = planeMaxPathResidual_m_.load();
    if (planeState_) {
      s.attempted = planeState_->attempted;
      s.available = planeState_->available;
      s.unavailableReason = planeState_->unavailableReason;
      s.buildNodes = planeState_->buildNodes;
      s.buildRefused = planeState_->buildRefused;
      s.buildSeconds = planeState_->buildSeconds;
      s.gridHNodes = planeState_->gridHNodes;
      s.gridMuNodes = planeState_->gridMuNodes;
      s.cacheHit = planeState_->cacheHit;
      s.gridHBreak_m = planeState_->gridHBreak_m;
      s.gridDhLo_m = planeState_->gridDhLo_m;
      s.gridGradeRatio = planeState_->gridGradeRatio;
      s.serveMaxH_m = planeState_->serveMaxH_m;
      s.rejectGate_m = planeState_->rejectGate_m;
    }
    for (int i = 0; i < kPlaneOGHBins; ++i) s.outOfGridH[i] = planeOGH_[i].load();
    for (int i = 0; i < kPlaneOGMuBins; ++i) s.outOfGridMu[i] = planeOGMu_[i].load();
    s.outOfGridHNeg = planeOGHNeg_.load();
    s.outOfGridHOver = planeOGHOver_.load();
    s.outOfGridMuOver = planeOGMuOver_.load();
    return s;
  }

  inline void CherenkovProcess::resetPlaneTableStats() const {
    planeCalls_ = 0;
    planeServed_ = 0;
    planeServedInDish_ = 0;
    planeRejectedOutside_ = 0;
    planeRefusedNoSolution_ = 0;
    planeRefusedOutOfGrid_ = 0;
    planeDiagRows_ = 0;
    planeFalseReject_ = 0;
    planeFalseServe_ = 0;
    planeMaxResidual_m_ = 0.0;
    planeSumResidual_m_ = 0.0;
    planeMaxPathResidual_m_ = 0.0;
    for (int i = 0; i < kPlaneOGHBins; ++i) planeOGH_[i] = 0;
    for (int i = 0; i < kPlaneOGMuBins; ++i) planeOGMu_[i] = 0;
    planeOGHNeg_ = 0;
    planeOGHOver_ = 0;
    planeOGMuOver_ = 0;
    planeNoSolLog_ = 0;
  }

  // --- curved ground tracing: table by default, legacy on rejection/ineligible ---
  inline bool CherenkovProcess::traceCurvedGround(
      double x0, double y0, double z0, double dx, double dy, double dz, double lambdaNm,
      double& x_ground, double& y_ground, double& z_ground, double& optical_path,
      double& geometric_path, double& accumulated_tau, bool& usedTable, Route* route) const {
    // Which route answers this photon (see Route).  The caller uses it to attribute the
    // aperture accept/cut to the route that produced it -- the provenance that says whether
    // a continuation improvement can ever change the yield.
    if (route != nullptr) *route = Route::None;
    // The whole ray-tracing route is timed here -- gate, table lookup, exact-tracer
    // fallbacks and the plane continuation -- so the caller can report the cascade time
    // net of the tracing loop (it runs inside EAS.run()).  RAII: every return path counts.
    RayTraceScope traceScope(&rayTraceSeconds_);
    usedTable = false;
    if (!curvedState_) curvedState_ = std::make_shared<CurvedTableState>();
    CurvedTableState& st = *curvedState_;

    // ---- phase 1: configuration/physics prerequisites (cheap, no table) ------
    // 2g-h2m: tau is now TABULATED (CurvedRayTable stores int alpha ds at a few
    // wavelength nodes), so absorption no longer excludes the fast path.  The table
    // is built with the production extinction function and returns the ray's own
    // optical depth, which the caller turns into a weight factor (no sampling).
    bool const absorptionActive = enableAbsorption_ && extinctionCoeffFunc_;
    // 2g-h2m: Telescope mode is NOT served by this table.  The table returns the
    // crossing of the r = r_obs SPHERE, the telescope needs the crossing of its
    // PLANE, and at grazing incidence the two are unrelated: a photon at
    // cos(theta) = 0.0095 crosses the plane 1.4 m below the sphere, which is 147 m of
    // lateral travel (measured, 3100 m / 10 km: plane crossing 1.39 m from the dish = a
    // hit, sphere crossing 146.8 m away = a miss).  The lever is 1/cos(theta) ~ 100 at
    // horizon pointing, so a plane-parametrised table (traced from the dish) is needed
    // instead of a reuse.  Ground mode is unaffected: there the sphere IS the target.
    bool const prerequisites = enableCurvature_ && enableCurvedTable_ &&
                               (projectionMode_ == ProjectionMode::Ground ||
                                projectionMode_ == ProjectionMode::Telescope) &&
                               refractiveIndexTable_ && refractiveIndexTable_->valid();

    // WAVE 5: the plane tracer reports the arrival direction too, so the legacy route can
    // build its tau with the SAME (xi, perigee) test the table route uses.
    double ground_dir_x = 0.0, ground_dir_y = 0.0, ground_dir_z = 0.0;
    auto legacy = [&]() {
      if (projectionMode_ == ProjectionMode::Telescope) {
        // The Telescope route must fall back to the PLANE tracer, not the sphere one.
        return rayTraceSphericalToPlane(x0, y0, z0, dx, dy, dz, telescopeX_m_, telescopeY_m_,
                                        telescopeZ_m_, telescopeBasisZ_x_, telescopeBasisZ_y_,
                                        telescopeBasisZ_z_, x_ground, y_ground, z_ground,
                                        optical_path, geometric_path, lambdaNm, accumulated_tau,
                                        ground_dir_x, ground_dir_y, ground_dir_z);
      }
      return rayTraceSpherical(x0, y0, z0, dx, dy, dz, x_ground, y_ground, z_ground, optical_path,
                               geometric_path, lambdaNm, accumulated_tau);
    };

    // ---- Plan B, Stage 2: the telescope-PLANE table answers FIRST -------------
    // Only in Telescope mode, only when enabled.  On a serve the caller's own
    // aperture test decides Hit vs Outside; on a refusal the photon goes STRAIGHT
    // to the exact tracer from its emission (never the shell continuation).  The
    // default Off never enters here, so the `off` path stays byte-identical to the
    // old baseline.
    if (planeTableMode_ != PlaneTableMode::Off &&
        projectionMode_ == ProjectionMode::Telescope && enableCurvature_ &&
        refractiveIndexTable_ && refractiveIndexTable_->valid()) {
      bool refused = false;
      bool const served =
          planeTableRoute(x0, y0, z0, dx, dy, dz, lambdaNm, x_ground, y_ground, z_ground,
                          optical_path, geometric_path, accumulated_tau, ground_dir_x,
                          ground_dir_y, ground_dir_z, usedTable, route, refused);
      if (served) {
        return true;
      }
      if (refused) {
        // The table was asked and could not reconstruct this photon (its grid does
        // not span that emission height / arrival angle yet).  Fall through to the
        // normal routes -- the shell table and its continuation still handle those
        // photons exactly as they did before, so enabling the plane table can only
        // ADD served photons, never remove any.
      }
      // Diag (and a refusal): measured, or not reconstructable -- either way fall
      // through to the normal routes, which is why diag is production-identical.
    }

    if (!prerequisites) {
      ++st.bypassed;
      bool const ok = legacy();
      // ---- WAVE 5: give the legacy route a REFRACTED-PATH tau ---------------------
      // Measured on the legacy route: its own integral equals the exact CHORD to its own
      // impact to 0.998-1.000 in every mu bin, which leaves the mean tau 17 % low
      // (0.2103 vs the table's 0.2461) and the absorbed fraction 9.81 % instead of 12.14 %.
      // The absorption table IS the refracted-path integral (0.03 % vs an exact quadrature),
      // so when absorption is on, tau comes from it.
      //
      // The endpoints follow the TABLE route's convention exactly -- emission height to the
      // OBSERVER height (not the plane impact, which spans 2.3-5.0 km for a 3 km telescope),
      // xi from the conserved invariant, perigee flag from the emission's radial direction.
      // The first attempt used the plane-impact height and a different perigee test and moved
      // the wrong way; that is what this fixes.
      if (abMaxRows_ > 0 && ok && absorptionActive && extinctionCoeffFunc_ && refractiveIndexTable_ &&
          refractiveIndexTable_->valid()) {
        if (!legacyAbsTable_) {
          std::call_once(legacyAbsOnce_, [&]() {
            RefractiveIndexTable const& ril = *refractiveIndexTable_;
            std::vector<double> absLam;
            for (double l = 300.0; l <= 620.0 + 1.0e-9; l += 5.0) absLam.push_back(l);
            auto dispF = [this](double lam) {
              double const Nr = refractiveIndexTable_->N(groundZ_m_);
              if (!refractiveIndexFunc_ || !(Nr > 1.0e-12)) return 1.0;
              double const hRef = groundZ_m_ - earthRadiusM_;
              return (refractiveIndexFunc_(hRef, lam).first - 1.0) / Nr;
            };
            auto t = std::make_shared<CurvedAbsorptionTable>(ril, earthRadiusM_, groundZ_m_,
                                                            extinctionCoeffFunc_, absLam, dispF);
            if (t->valid()) legacyAbsTable_ = std::move(t);
          });
        }
        if (legacyAbsTable_) {
          double const tauTracer = accumulated_tau;
          double const rEmit = std::sqrt(x0 * x0 + y0 * y0 + z0 * z0);
          double const rImp =
              std::sqrt(x_ground * x_ground + y_ground * y_ground + z_ground * z_ground);
          double const vRadEmit = (rEmit > 0.0) ? (x0 * dx + y0 * dy + z0 * dz) / rEmit : 0.0;
          // WAVE 5: xi and the perigee flag come from the ARRIVAL state, exactly as the table
          // route does.  sin(theta_arr) is the table's second axis, and a path that descends
          // at emission yet arrives ASCENDING has been through its perigee, so both legs count.
          // The earlier attempt used the emitted direction instead: xi came out wrong and the
          // perigee branch over-triggered (28 % vs the 12 % target).
          double const vRadArr =
              (rImp > 0.0) ? (x_ground * ground_dir_x + y_ground * ground_dir_y +
                              z_ground * ground_dir_z) / rImp
                           : 0.0;
          double const xi = std::sqrt(std::max(0.0, 1.0 - vRadArr * vRadArr));
          double const hA = rEmit - earthRadiusM_;
          // ENDPOINT: the tracer's own impact height, not the observer level.  The observer
          // level is the TABLE route's convention only because that route then adds the
          // sphere->plane continuation leg; the legacy tracer traces straight to the plane, so
          // its tau must be evaluated between the same two heights it actually crossed.
          double const hB = rImp - earthRadiusM_;
          bool const visitsPerigee = (vRadEmit < 0.0 && vRadArr > 0.0);
          auto const ta = legacyAbsTable_->tauBetween(hA, hB, xi, lambdaNm, visitsPerigee);
          // WAVE 5 — STILL NOT THE DEFAULT.  With the arrival direction threaded through and
          // xi / perigee taken from it, the substitution gives absorbed = 26.76 % against the
          // table's 12.14 % (it was 28.16 % with the emitted-direction xi).  So the perigee
          // flag was NOT the missing piece; the residual is in the xi convention (the table
          // route's |sin(theta_obs)| comes from the table's own reconstruction, which is not
          // the same quantity as sin(theta) computed from the plane tracer's final state).
          // Gated behind --cherenkov-trace-ab until that is understood; the validated default
          // (legacy keeps its own tau) is unchanged.
          if (abMaxRows_ > 0 && ta.ok()) {
            accumulated_tau = ta.tau;
            // WAVE 5 probe: the substituted tau against the tracer's, per photon.
            ++absorptionWeights_.substCount;
            absorptionWeights_.substTracerSum += tauTracer;
            absorptionWeights_.substTableSum += ta.tau;
            double const dsub = std::abs(ta.tau - tauTracer);
            if (dsub > absorptionWeights_.substDiffMaxAbs) {
              absorptionWeights_.substDiffMaxAbs = dsub;
            }
          } else if (!ta.ok()) {
            ++st.absFallbacks;
            ++absorptionWeights_.substRejected;
          }
          if (abMaxRows_ > 0) {
            double const tauChord =
                absorptionTable_.getOpticalDepthChord(lambdaNm, hA, rImp - earthRadiusM_,
                                                      std::sqrt((x_ground - x0) * (x_ground - x0) +
                                                                (y_ground - y0) * (y_ground - y0) +
                                                                (z_ground - z0) * (z_ground - z0)),
                                                      earthRadiusM_);
            std::lock_guard<std::mutex> lock(abMutex_);
            if (abLegacyRows_ < abMaxRows_) {
              std::ofstream out(abPath_ + ".legacy.csv", std::ios::app);
              if (out) {
                out.precision(10);
                out << abLegacyRows_ << ',' << hA << ','
                    << std::sqrt(std::max(0.0, 1.0 - xi * xi)) << ',' << lambdaNm << ','
                    << tauTracer << ',' << (ta.ok() ? ta.tau : -1.0) << ',' << tauChord << ','
                    << hB << ',' << int(visitsPerigee) << '\n';
                ++abLegacyRows_;
              }
            }
          }
        }
      }
      if (ok) { ++st.bypassedLegacySucceeded; } else { ++st.bypassedLegacyFailed; ++st.finalDrop; }
      return ok;
    }

    // ---- phase 2: lazy, synchronized initialization -------------------------
    std::call_once(st.once, [&]() {
      // One-off table setup (cache load or build + absorption table): timed separately
      // from the per-ray tracing, so it can be reported on its own.
      RayTraceScope prepScope(&rayTraceTablePrepSeconds_);
      st.attempted = true;
      RefractiveIndexTable const& ri = *refractiveIndexTable_;
      double const rObs = groundZ_m_;
      // The table samples N(r_obs + h) for h in [0, hTop], so coverage is checked on
      // that radial interval - BOTH bounds, with r_obs (not the Earth radius) as the
      // origin, because the RI table is indexed by ABSOLUTE z: below zMin() it silently
      // clamps and above zMax() it silently extrapolates.
      //
      // hTop is therefore CLAMPED to the coverage instead of being a fixed 120 km.  A
      // fixed 120 km made the build refuse for EVERY observation level above sea level:
      // a 3 km ASL telescope asks for [6374000, 6494000] while the shipped 0-120 km
      // profile tops out at 6490990, so the table never existed, traceCurvedGround
      // silently bypassed to the legacy tracer for every photon (measured on the 2g-h2n
      // Step D run: tableAvailable=false, 3804/3804 photons blind-legacy, 2071 of them
      // dropped) and the acceptance set could not see it because it builds its own
      // 0-130 km table.  Emissions above the clamped top are rejected as AboveTable and
      // take the documented fallback, which is correct: there is no Cherenkov up there.
      double const hTop = std::min(120000.0, ri.zMax() - rObs);
      if (!(rObs >= ri.zMin() - 1.0) || !(hTop > 1000.0)) {
        st.available = false;
        st.unavailableReason = "refractive-index table does not cover [" + std::to_string(rObs) +
                               ", " + std::to_string(rObs + 120000.0) + "] (has [" +
                               std::to_string(ri.zMin()) + ", " + std::to_string(ri.zMax()) +
                               "], usable top " + std::to_string(rObs + hTop) + ")";
        return;
      }
      if (hTop < 119999.0) {
        CORSIKA_LOGGER_INFO(logger_,
                            "CurvedRayTable top clamped to the refractive-index coverage: "
                            "hTop={:.0f} m (requested 120000, RI table tops out at {:.0f} m)",
                            hTop, ri.zMax());
      }
      // tau no longer lives in this table (wave 4b): CurvedAbsorptionTable owns it, with
      // 65 wavelength nodes instead of 5 and no 64 MiB block here.
      // ---- wave 5: reuse an on-disk build when it matches this configuration ----
      // The build is 31.3 s and 229 MB; the file also carries a key over the build
      // parameters AND 32 sampled N/dNdz pairs, so a different atmosphere file or
      // observation level is a MISS (rebuild), never a wrong answer.
      std::string const cacheDir = tableCacheDir_;
      std::string const geomFile =
          cacheDir.empty() ? std::string{} : cacheDir + "/curved_ray_table.bin";
      auto const geomKey =
          CurvedRayTable::buildKey(ri, earthRadiusM_, rObs, hTop, 800, 10.0, 100.0, 30000.0, 0.02);
      std::shared_ptr<CurvedRayTable> tab;
      if (!geomFile.empty()) {
        auto cand = std::make_shared<CurvedRayTable>();
        std::string why;
        auto const t0 = std::chrono::steady_clock::now();
        if (cand->loadFromFile(geomFile, ri, geomKey, &why)) {
          double const dt =
              std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
          CORSIKA_LOGGER_INFO(logger_, "CurvedRayTable LOADED from cache: {:.2f} s, {:.0f} MB ({})",
                              dt, cand->memoryMB(), geomFile);
          tab = std::move(cand);
        } else {
          CORSIKA_LOGGER_INFO(logger_, "CurvedRayTable cache miss ({}): rebuilding", why);
        }
      }
      if (!tab) {
      auto const tBuild0 = std::chrono::steady_clock::now();
      tab = std::make_shared<CurvedRayTable>(ri, earthRadiusM_, rObs, hTop, 800, 10.0, 100.0,
                                                 30000.0, 0.02);
      double const buildS =
          std::chrono::duration<double>(std::chrono::steady_clock::now() - tBuild0).count();
      CORSIKA_LOGGER_INFO(logger_,
                          "CurvedRayTable build: {:.1f} s, {:.0f} MB (one-time, "
                          "process lifetime)",
                          buildS, tab->memoryMB());
      if (tab->valid() && !geomFile.empty()) {
        if (tab->saveToFile(geomFile, geomKey)) {
          CORSIKA_LOGGER_INFO(logger_, "CurvedRayTable cached to {}", geomFile);
        } else {
          CORSIKA_LOGGER_WARN(logger_, "CurvedRayTable cache write FAILED ({}); continuing",
                              geomFile);
        }
      }
      }  // if (!tab)
      if (!tab->valid()) {
        st.available = false;
        st.unavailableReason = "CurvedRayTable build failed";
        return;
      }
      tab->setGrazingClearance(grazingClearanceM_);  // WAVE 5 lookup guard (not in the cache)
      st.table = std::move(tab);
      st.available = true;
      CORSIKA_LOGGER_INFO(logger_,
                          "CurvedRayTable built: hNodes={} muNodes={} memory={:.1f} MB "
                          "muMin={:.2e} muBreak={:.6f}",
                          st.table->hNodes(), st.table->muNodes(), st.table->memoryMB(),
                          st.table->muMin(), st.table->muBreak());

      // ---- wave 2c: the absorption table, (h, xi, lambda) --------------------
      // 65 x 56 x 256 = 3.6 MB against 67 MB for the geometry table's five tau nodes, and
      // measured 3.8e-4 against an independent quadrature (the in-table version is
      // 3.4e-3).  Built with the same extinction function the geometry table uses, and
      // with the dispersion model of this configuration, because xi = sin(theta_arrival)
      // is only exact when p_crit carries the photon's own f(lambda).
      if (absorptionActive) {
        std::vector<double> absLam;
        for (double l = 300.0; l <= 620.0 + 1.0e-9; l += 5.0) absLam.push_back(l);
        // The dispersion callback is needed twice (key + build), so name it once.
        auto const dispF = [this](double lam) {
          double const Nr = refractiveIndexTable_->N(groundZ_m_);
          if (!refractiveIndexFunc_ || !(Nr > 1.0e-12)) return 1.0;
          double const hRef = groundZ_m_ - earthRadiusM_;
          return (refractiveIndexFunc_(hRef, lam).first - 1.0) / Nr;
        };
        // ---- wave 5: same on-disk cache, keyed on sampled alpha() and f(lambda) ----
        std::string const absFile =
            cacheDir.empty() ? std::string{} : cacheDir + "/curved_abs_table.bin";
        auto const absKey = CurvedAbsorptionTable::buildKey(earthRadiusM_, rObs, absLam,
                                                            extinctionCoeffFunc_, dispF);
        std::shared_ptr<CurvedAbsorptionTable> aTab;
        if (!absFile.empty()) {
          auto cand = std::make_shared<CurvedAbsorptionTable>();
          std::string why;
          auto const t0 = std::chrono::steady_clock::now();
          if (cand->loadFromFile(absFile, ri, absKey, &why)) {
            double const dt =
                std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
            CORSIKA_LOGGER_INFO(logger_,
                                "CurvedAbsorptionTable LOADED from cache: {:.2f} s, {:.2f} MB ({})",
                                dt, cand->memoryMB(), absFile);
            aTab = std::move(cand);
          } else {
            CORSIKA_LOGGER_INFO(logger_, "CurvedAbsorptionTable cache miss ({}): rebuilding", why);
          }
        }
        if (!aTab) {
          auto const tA0 = std::chrono::steady_clock::now();
          aTab = std::make_shared<CurvedAbsorptionTable>(ri, earthRadiusM_, rObs,
                                                         extinctionCoeffFunc_, absLam, dispF);
          double const aS =
              std::chrono::duration<double>(std::chrono::steady_clock::now() - tA0).count();
          CORSIKA_LOGGER_INFO(logger_,
                              "CurvedAbsorptionTable built: {:.1f} s, {:.2f} MB, h={} xi={} "
                              "lam={} filled={}/{}",
                              aS, aTab->memoryMB(), aTab->hNodes(), aTab->xiNodes(),
                              aTab->lambdaNodes(), aTab->filledNodes(),
                              aTab->hNodes() * aTab->xiNodes() * aTab->lambdaNodes());
          if (aTab->valid() && !absFile.empty()) {
            if (aTab->saveToFile(absFile, absKey)) {
              CORSIKA_LOGGER_INFO(logger_, "CurvedAbsorptionTable cached to {}", absFile);
            } else {
              CORSIKA_LOGGER_WARN(logger_,
                                  "CurvedAbsorptionTable cache write FAILED ({}); continuing",
                                  absFile);
            }
          }
        }
        if (aTab->valid()) {
          st.absTable = aTab;
        } else {
          CORSIKA_LOGGER_WARN(logger_,
                              "CurvedAbsorptionTable build failed: keeping the geometry "
                              "table's tau");
        }
      }
    });

    if (!st.available) {
      ++st.bypassed;
      bool const ok = legacy();
      if (ok) { ++st.bypassedLegacySucceeded; } else { ++st.bypassedLegacyFailed; ++st.finalDrop; }
      return ok;
    }

    // ---- phase 3: the lookup -----------------------------------------------
    // Dispersion factors follow the production convention n = 1 + N * f, i.e.
    // f = (n - 1) / N, with N from the same refractive-index table (indexed by the
    // ABSOLUTE z = radius). refractiveIndexFunc_ takes the HEIGHT above ground.
    double const rEmit = std::sqrt(x0 * x0 + y0 * y0 + z0 * z0);
    // refractiveIndexFunc_ takes HEIGHT ABOVE SEA LEVEL (that is the convention used by
    // rayTraceSpherical: h = r - earthRadiusM_).  This used the height above the
    // observation level, so with a 3 km detector the emission was described 3 km too
    // high and the dispersion factor came out ~1.45 instead of 1: every ray was then
    // rejected as DispersionOutOfRange (measured: 22/22 eligible cells in the Telescope
    // acceptance set, and the same silent bypass in Ground mode whenever groundZ != R).
    double const hEmit = rEmit - earthRadiusM_;
    double const Nemit = refractiveIndexTable_->N(rEmit);
    std::pair<double, double> ng = refractiveIndexFunc_
                                       ? refractiveIndexFunc_(hEmit, lambdaNm)
                                       : std::make_pair(refractiveIndex_, refractiveIndex_);
    double const fPhase = (Nemit > 1e-12) ? (ng.first - 1.0) / Nemit : 1.0;
    double const fGroup = (Nemit > 1e-12) ? (ng.second - 1.0) / Nemit : 1.0;

    ++st.attemptedLookups;
    CurvedRayTable::Result const r =
        st.table->trace(x0, y0, z0, dx, dy, dz, fPhase, fGroup);
    // ---- wave 2c/4b: tau from the absorption table, exact chord as last resort -----
    // xi = sin(theta_arrival) is the photon's own Bouguer invariant normalised by
    // p_crit(lambda), which is exactly the table's second axis.  The table cannot serve
    // a ray whose observer sits inside the tangency of that column (T diverges on the
    // far side of it); those rays - measured 4 of 37 on the frozen acceptance set - take
    // the exact straight-chord integral instead, and are COUNTED (absFallbackTau), never
    // silently zero.  With the chord's ambiguity removed (it is now parametrised by the
    // chord length) that path is good to 0.03-0.7 % on the same four rows.
    double tauRoute = 0.0;
    double xiTable = -1.0;
    bool visPerigeeTable = false;
    if (st.absTable) {
      double const xi = std::fabs(std::sin(r.theta_obs));
      // Does the photon's path descend to the perigee and climb back?  Emitting with a
      // negative radial component and arriving with a positive one means the perigee was
      // visited, and then BOTH legs accumulate tau (the table's cumulative is referenced
      // at the perigee).  The table cannot know this from two heights; the tracer can.
      double const rImp = std::sqrt(r.x * r.x + r.y * r.y + r.z * r.z);
      double const vRadEmit = (rEmit > 0.0) ? (x0 * dx + y0 * dy + z0 * dz) / rEmit : 0.0;
      double const vRadArr = (rImp > 0.0) ? (r.x * r.dx + r.y * r.dy + r.z * r.dz) / rImp : 0.0;
      bool const visitsPerigee = (vRadEmit < 0.0 && vRadArr > 0.0);
      xiTable = xi;
      visPerigeeTable = visitsPerigee;
      auto const ta = st.absTable->tauBetween(rEmit - earthRadiusM_,
                                              groundZ_m_ - earthRadiusM_, xi, lambdaNm,
                                              visitsPerigee);
      if (ta.ok()) {
        tauRoute = ta.tau;
        ++st.absHits;
        if (visitsPerigee) ++st.absSumRule;
      } else {
        ++st.absFallbacks;
        // Endpoints of the chord the table refused: the emission and the sphere impact.
        double const cx = r.x - x0, cy = r.y - y0, czc = r.z - z0;
        double const chordL = std::sqrt(cx * cx + cy * cy + czc * czc);
        tauRoute = absorptionTable_.getOpticalDepthChord(lambdaNm, hEmit,
                                                        std::sqrt(r.x * r.x + r.y * r.y + r.z * r.z) -
                                                            earthRadiusM_,
                                                        chordL, earthRadiusM_);
      }
    } else if (absorptionActive) {
      // Absorption is on but the absorption table was not built (its WARN is emitted at
      // build time).  Nothing is invented: tau stays 0 and is counted SEPARATELY from
      // the chord fallback, so "0" can never be mistaken for "small".
      ++st.absMissing;
    }
    // A table HIT whose PLANE continuation is refused must NOT fall into the Ground-mode
    // branch below: that branch records the table's sphere impact as the hit, which is
    // precisely the stale position this refusal exists to remove (measured: it put 43 % of
    // the photons outside the aperture).  Such a photon takes the exact plane tracer from
    // the emission instead, at the bottom of this function.
    bool planeContinuationRefused = false;
    // Set when the one-step propagation (not the certified continuation) answered the PLANE
    // question: it must return early exactly like `cont == true`, or the Ground-mode branch
    // below would score the stale SPHERE position a second time (measured: it doubled the hit
    // count, 2770 vs 2367 tableHitAbove, and cost 21 % of the recorded yield).
    bool planeAnsweredByStep = false;
    // ---- Phase A: candidates for the REFUSED backward cases -------------------------
    // Declared here because the comparison against the exact tracer happens at the bottom
    // of this function, long after the refusal is detected.  In mode Diag nothing below
    // changes the returned answer: these are measurements on photons the exact tracer
    // already decides, so a Diag run is production-identical by construction.
    bool diagHybridOk = false, diagStepOk = false, diagPreCut = false;
    double diagHybridX = 0.0, diagHybridY = 0.0, diagHybridZ = 0.0, diagHybridOpt = 0.0;
    double diagHybridGeo = 0.0, diagHybridWalk = 0.0;
    double diagHybridOptSeg = 0.0, diagHybridGeoSeg = 0.0;
    double diagStepX = 0.0, diagStepY = 0.0, diagStepZ = 0.0, diagStepOpt = 0.0;
    // Phase A2 probe: the exact trace from the EMISSION to the plane parallel to the
    // telescope plane through the table's own impact point (see the diag block below).
    bool probeOk = false;
    double probeX = 0.0, probeY = 0.0, probeZ = 0.0, probeOpt = 0.0, probeGeo = 0.0;
    double probeTau = 0.0, probeDirX = 0.0, probeDirY = 0.0, probeDirZ = 0.0;
    // Phase A3: the same leg, launched from the EXACT state at the probe's crossing.
    bool legOk = false;
    double legX = 0.0, legY = 0.0, legZ = 0.0, legOpt = 0.0, legGeo = 0.0, legTau = 0.0;
    double legDirX = 0.0, legDirY = 0.0, legDirZ = 0.0;
    // |u.n| of the refused photon: the crossing condition number.  Near 1 the plane is
    // perpendicular to the ray and the crossing is unique and well conditioned; small means
    // the ray runs nearly IN the plane, where several crossings exist and the "backward"
    // walk can pick a different one than the forward tracer.
    double diagS0 = 0.0;
    if (r.status == CurvedRayTable::Status::Hit &&
        projectionMode_ == ProjectionMode::Telescope) {
      // The table answers for the r = r_obs SPHERE; the telescope needs the crossing of
      // its PLANE.  The state the table returns -- impact POSITION and arrival DIRECTION
      // -- is a valid launch point for the certified plane tracer, but ONLY while the
      // plane lies ahead of it (or within kPlaneBackTolerance_m, the numerical-tangency
      // case).  In the 30 deg / telescope configuration the plane lies
      // 0.58 * (off-axis distance) BEHIND that point, and the old code accepted the
      // resulting phantom crossing: 96 % of the calls (64 137 of 66 829), 43 % of the
      // photons then lost to the aperture, the survivors displaced by up to 1.5 km with
      // arrival times late by up to 9.5 us.  A refused continuation is NOT a drop: it
      // falls through to the exact plane tracer from the emission below, i.e. to exactly
      // what --disable-cherenkov-curved-table produces for that photon.
      double op = r.optical_path_m;
      double gp = r.geometric_path_m;
      double tau = tauRoute; // absorption table, or the counted chord last resort
      double dcx = 0.0, dcy = 0.0, dcz = 0.0;
      bool const cont = rayTraceSphericalToPlane(
          r.x, r.y, r.z, r.dx, r.dy, r.dz, telescopeX_m_, telescopeY_m_, telescopeZ_m_,
          telescopeBasisZ_x_, telescopeBasisZ_y_, telescopeBasisZ_z_, x_ground, y_ground,
          z_ground, op, gp, lambdaNm, tau, dcx, dcy, dcz, 100.0);
      if (cont) {
        ++st.hits;
        if (route != nullptr) *route = Route::TableContinuation;
        // split by branch: emission above r_obs is answered by the outward block, below
        // it by the inward one (the population the below-observation work exists for)
        if (std::sqrt(x0 * x0 + y0 * y0 + z0 * z0) >= groundZ_m_) {
          ++st.tableHitAbove;
        } else {
          ++st.tableHitBelow;
        }
        optical_path = op;
        geometric_path = gp;
        accumulated_tau = tau;
        usedTable = true;
      } else {
        // The plane lies behind the table's sphere impact (beyond kPlaneBackTolerance_m),
        // or the continuation tracer failed.  What happens next is the mode:
        //   Diag   -- measure the Hybrid and Step candidates against the exact tracer that
        //             runs anyway; serve NOTHING (production-identical by construction);
        //   Auto   -- pre-cut the provably-outside cases (no trace at all), else Hybrid,
        //             else Step, else the exact tracer;
        //   Hybrid -- the certified backward continuation (no walk approximation at all);
        //   Step   -- the one-step propagation, budget-gated (see advanceStateToPlane);
        //   Off    -- nothing: the exact plane tracer from the emission decides, i.e.
        //             exactly what --disable-cherenkov-curved-table produces.
        // In every case the table is never allowed to score a stale position, and never
        // allowed to drop a photon it cannot serve.
        //
        // First, the two numbers that decide both the hybrid's cost and the pre-cut's reach,
        // computed from the state the table already returned (no trace): the signed plane
        // distance d0, the normal component s0 = u.n, the straight-line walk |t| ~ |d0/s0|
        // (the measured walk reaches 205 km -- this is NOT a small quantity), and the
        // IN-PLANE offset of the sphere state from the dish.
        double const d0 = (r.x - telescopeX_m_) * telescopeBasisZ_x_ +
                          (r.y - telescopeY_m_) * telescopeBasisZ_y_ +
                          (r.z - telescopeZ_m_) * telescopeBasisZ_z_;
        double const s0 = r.dx * telescopeBasisZ_x_ + r.dy * telescopeBasisZ_y_ +
                          r.dz * telescopeBasisZ_z_;
        double const srx = r.x - telescopeX_m_, sry = r.y - telescopeY_m_,
                     srz = r.z - telescopeZ_m_;
        double const sxg =
            srx * telescopeBasisX_x_ + sry * telescopeBasisX_y_ + srz * telescopeBasisX_z_;
        double const syg =
            srx * telescopeBasisY_x_ + sry * telescopeBasisY_y_ + srz * telescopeBasisY_z_;
        double const inPlaneOffset = std::sqrt(sxg * sxg + syg * syg);
        double const walkEst = (std::abs(s0) > 1.0e-12) ? std::abs(d0 / s0) : 0.0;
        double preCutBound_m = 0.0;
        bool const preCutOutside = planePreCutOutside(d0, s0, inPlaneOffset, preCutBound_m);
        diagS0 = s0;
        planeWalkHistogram(walkEst, preCutOutside);
        planeOffsetHistogram(inPlaneOffset);
        // The bound's own margin: the smallest lower bound the pre-cut has computed, i.e.
        // how close a cut ever came to the aperture.  Printed, so a cut is never silent.
        double bcur = planePreCutBoundMin_m_.load(std::memory_order_relaxed);
        while (preCutBound_m < bcur &&
               !planePreCutBoundMin_m_.compare_exchange_weak(bcur, preCutBound_m,
                                                             std::memory_order_relaxed)) {
        }
        diagPreCut = preCutOutside;

        // ---- Diag: measure BOTH candidates on this photon, serve nothing --------------
        if (planeBackMode_ == PlaneBackMode::Diag) {
          double hx = 0.0, hy = 0.0, hz = 0.0, hux = 0.0, huy = 0.0, huz = 0.0;
          double hop = 0.0, hgp = 0.0, htau = 0.0, hwalk = 0.0;
          diagHybridOk = planeContinueBackwardFromTableState(
              r.x, r.y, r.z, r.dx, r.dy, r.dz, lambdaNm, hx, hy, hz, hop, hgp, htau, hux,
              huy, huz, hwalk);
          if (diagHybridOk) {
            diagHybridX = hx;
            diagHybridY = hy;
            diagHybridZ = hz;
            diagHybridOpt = op - hop;
            diagHybridGeo = gp - hgp;
            diagHybridWalk = hwalk;
            diagHybridOptSeg = hop;
            diagHybridGeoSeg = hgp;
          }
          // ---- Phase A2: the parallel-plane probe ------------------------------------
          // One extra exact trace, from the EMISSION to the plane parallel to the telescope
          // plane but through the table's own impact point X_t.  The ray crosses it at X_t
          // (within the table's own error), so this single call yields BOTH halves of the
          // decomposition: the exact path emission->X_t (against the table's stored path)
          // and the exact path X_t->telescope plane (against our reversed walk's stretch).
          probeOk = rayTraceSphericalToPlane(
              x0, y0, z0, dx, dy, dz, r.x, r.y, r.z, telescopeBasisZ_x_, telescopeBasisZ_y_,
              telescopeBasisZ_z_, probeX, probeY, probeZ, probeOpt, probeGeo, lambdaNm,
              probeTau, probeDirX, probeDirY, probeDirZ, 100.0);
          // ---- Phase A3: the SAME leg from the EXACT state ---------------------------
          // The probe left us at the exact ray's state at (nearly) X_t: same position to
          // 3.55 cm, direction to 2.35e-7 rad.  Walk backwards from THERE to the telescope
          // plane, exactly as the hybrid does from the table's state.  Same endpoints, same
          // dispatcher (tangent -> dopri5): the launch state is the only difference, so the
          // length difference is the state's doing -- or there is none, and the leg is fine.
          if (probeOk) {
            legOk = rayTraceSphericalToPlane(
                probeX, probeY, probeZ, -probeDirX, -probeDirY, -probeDirZ, telescopeX_m_,
                telescopeY_m_, telescopeZ_m_, telescopeBasisZ_x_, telescopeBasisZ_y_,
                telescopeBasisZ_z_, legX, legY, legZ, legOpt, legGeo, lambdaNm, legTau,
                legDirX, legDirY, legDirZ, 100.0);
          }
          double xd = 0.0, yd = 0.0, zd = 0.0, uxd = 0.0, uyd = 0.0, uzd = 0.0, sd = 0.0;
          double opd = op, gpd = gp, taud = tau;
          diagStepOk = advanceStateToPlane(r.x, r.y, r.z, r.dx, r.dy, r.dz, lambdaNm, xd, yd,
                                           zd, opd, gpd, taud, uxd, uyd, uzd, sd);
          if (diagStepOk) {
            diagStepX = xd;
            diagStepY = yd;
            diagStepZ = zd;
            diagStepOpt = opd;
          }
        }

        // ---- Auto: the provable pre-cut, before any trace ----------------------------
        if (planeBackMode_ == PlaneBackMode::Auto && preCutOutside) {
          ++nPlanePreCutFired_;
          if (route != nullptr) *route = Route::PreCut;
          return false;  // provably unrecordable: the exact trace is pure cost
        }
        // ---- Serve, if the mode allows it -------------------------------------------
        bool served = false;
        if (planeBackMode_ == PlaneBackMode::Hybrid ||
            planeBackMode_ == PlaneBackMode::Auto) {
          double hx = 0.0, hy = 0.0, hz = 0.0, hux = 0.0, huy = 0.0, huz = 0.0;
          double hop = 0.0, hgp = 0.0, htau = 0.0, hwalk = 0.0;
          if (planeContinueBackwardFromTableState(r.x, r.y, r.z, r.dx, r.dy, r.dz, lambdaNm,
                                                  hx, hy, hz, hop, hgp, htau, hux, huy, huz,
                                                  hwalk)) {
            // The photon crosses the PLANE before it reaches the sphere state, so the
            // backward stretch is SUBTRACTED from the table's own path and tau -- the same
            // convention as the sub-tolerance branch of rayTraceSphericalToPlane.  The
            // helper returns the SEGMENT (its accumulators start at zero), not a total.
            x_ground = hx;
            y_ground = hy;
            z_ground = hz;
            optical_path = std::max(0.0, op - hop);
            geometric_path = gp - hgp;
            accumulated_tau = std::max(0.0, tau - htau);
            ++st.hits;
            if (std::sqrt(x0 * x0 + y0 * y0 + z0 * z0) >= groundZ_m_) {
              ++st.tableHitAbove;
            } else {
              ++st.tableHitBelow;
            }
            if (route != nullptr) *route = Route::TableHybrid;
            planeAnsweredByStep = true;
            usedTable = true;
            served = true;
          }
        }
        double xs = 0.0, ys = 0.0, zs = 0.0, uxs = 0.0, uys = 0.0, uzs = 0.0, stepErr = 0.0;
        double op2 = op, gp2 = gp, tau2 = tau;
        bool const stepServed =
            !served && (planeBackMode_ == PlaneBackMode::Step ||
                        planeBackMode_ == PlaneBackMode::Auto) &&
            advanceStateToPlane(r.x, r.y, r.z, r.dx, r.dy, r.dz, lambdaNm, xs, ys, zs, op2, gp2,
                                tau2, uxs, uys, uzs, stepErr);
        if (stepServed) {
          // One step answered the PLANE question: same outputs, same above/below split and
          // the same usedTable contract as an accepted continuation.
          x_ground = xs;
          y_ground = ys;
          z_ground = zs;
          optical_path = op2;
          geometric_path = gp2;
          accumulated_tau = tau2;
          ++st.hits;
          if (std::sqrt(x0 * x0 + y0 * y0 + z0 * z0) >= groundZ_m_) {
            ++st.tableHitAbove;
          } else {
            ++st.tableHitBelow;
          }
          ++st.planeStepServed;
          if (route != nullptr) *route = Route::TableStep;
          planeAnsweredByStep = true;
          usedTable = true;
          served = true;
        }
        if (!served) {
          ++st.planeContinuationRefused;
          planeContinuationRefused = true;
          if (route != nullptr) *route = Route::RefusedLegacy;
        }
      }

      // ---- step A: per-photon A/B against the plane integrator ---------------
      // Diagnostic only, and only on the ACCEPTED continuation path (cont == true): the
      // production result above is returned unchanged, the second trace is discarded.
      // tau_table is the TABULATED value before this continuation added its own segment;
      // the two chord columns are the exact integrals (§24) to each route's own impact
      // point, which separates an optical-depth error from a geometry error.  Refused
      // continuations are not sampled here -- they are counted
      // (planeContinuationRefused) and take the exact route by construction.
      if (cont && abRows_ < abMaxRows_) {
        double xl = 0.0, yl = 0.0, zl = 0.0, opl = 0.0, gpl = 0.0, taul = 0.0;
        double dlx = 0.0, dly = 0.0, dlz = 0.0;
        bool const okL = rayTraceSphericalToPlane(
            x0, y0, z0, dx, dy, dz, telescopeX_m_, telescopeY_m_, telescopeZ_m_,
            telescopeBasisZ_x_, telescopeBasisZ_y_, telescopeBasisZ_z_, xl, yl, zl, opl,
            gpl, lambdaNm, taul, dlx, dly, dlz, 100.0);
        // WAVE 5 probe: the legacy route's own xi and perigee flag, from ITS arrival state.
        // Compared against the table route's on the same photon -- if they differ, that is the
        // whole remaining W2 discrepancy and it is a convention bug, not physics.
        if (okL && xiTable >= 0.0) {
          double const rL = std::sqrt(xl * xl + yl * yl + zl * zl);
          double const vRadArrL = (rL > 0.0) ? (xl * dlx + yl * dly + zl * dlz) / rL : 0.0;
          double const xiLegacy = std::sqrt(std::max(0.0, 1.0 - vRadArrL * vRadArrL));
          double const rEmitL = std::sqrt(x0 * x0 + y0 * y0 + z0 * z0);
          double const vRadEmitL =
              (rEmitL > 0.0) ? (x0 * dx + y0 * dy + z0 * dz) / rEmitL : 0.0;
          bool const visL = (vRadEmitL < 0.0 && vRadArrL > 0.0);
          double const xiD = std::abs(xiTable - xiLegacy);
          absorptionWeights_.xiDiffSum += xiD;
          if (xiD > absorptionWeights_.xiDiffMax) absorptionWeights_.xiDiffMax = xiD;
          ++absorptionWeights_.xiCmpCount;
          if (visL != visPerigeeTable) ++absorptionWeights_.xiFlagMismatch;
        }
        TraceABRow row;
        row.hEmit = hEmit;
        row.mu = std::cos(r.theta_obs);
        row.lambdaNm = lambdaNm;
        row.statusTable = static_cast<int>(r.status);
        row.xTable = x_ground;
        row.yTable = y_ground;
        row.xLegacy = xl;
        row.yLegacy = yl;
        row.legacyOk = okL ? 1 : 0;
        row.Ltable = gp;
        row.Llegacy = gpl;
        row.dLrel = (gpl > 0.0) ? (gp - gpl) / gpl : 0.0;
        row.dImpact = okL ? std::sqrt((x_ground - xl) * (x_ground - xl) +
                                     (y_ground - yl) * (y_ground - yl) +
                                     (z_ground - zl) * (z_ground - zl))
                          : -1.0;
        row.tauTable = tauRoute;
        row.tauLegacy = taul;
        double const rT =
            std::sqrt(x_ground * x_ground + y_ground * y_ground + z_ground * z_ground);
        double const chT = std::sqrt((x_ground - x0) * (x_ground - x0) +
                                     (y_ground - y0) * (y_ground - y0) +
                                     (z_ground - z0) * (z_ground - z0));
        row.tauChordTable = absorptionTable_.getOpticalDepthChord(
            lambdaNm, hEmit, rT - earthRadiusM_, chT, earthRadiusM_);
        if (okL) {
          double const rL = std::sqrt(xl * xl + yl * yl + zl * zl);
          double const chL = std::sqrt((xl - x0) * (xl - x0) + (yl - y0) * (yl - y0) +
                                       (zl - z0) * (zl - z0));
          row.tauChordLegacy = absorptionTable_.getOpticalDepthChord(
              lambdaNm, hEmit, rL - earthRadiusM_, chL, earthRadiusM_);
        }
        // step A' referee: exact quadrature along the refracted ray to the observation
        // level (the same endpoints the tabulated tau covers)
        double const xiAB = std::fabs(std::sin(r.theta_obs));
        double const vRadEmitAB = (rEmit > 0.0) ? (x0 * dx + y0 * dy + z0 * dz) / rEmit : 0.0;
        row.tauRefQuad = absorptionTauQuadrature(
            lambdaNm, hEmit, groundZ_m_ - earthRadiusM_, xiAB, vRadEmitAB < 0.0);
        // WAVE 5: the same integral at 500 samples.  In u = sqrt(h - h_t) the integrand is
        // smooth, so midpoint convergence should be fast -- if 500 matches 20000, the
        // tangency tail can be integrated for ~1/40 of the cost, which is what makes the
        // widened geometry band affordable.
        row.tauRefQuadLo = absorptionTauQuadrature(
            lambdaNm, hEmit, groundZ_m_ - earthRadiusM_, xiAB, vRadEmitAB < 0.0, 500);
        // ---- 2g-h2n tilt work: which route is off the PLANE? ------------------------
        // Signed distance of each reported impact from the telescope plane, along its own
        // normal, plus the table's own r = r_obs state and the path each tracer added.
        // A route that really answered the plane question has 0 here; the plane is tilted
        // in y, so x/y alone cannot tell.
        auto const planeResidual = [&](double const px, double const py, double const pz) {
          return (px - telescopeX_m_) * telescopeBasisZ_x_ +
                 (py - telescopeY_m_) * telescopeBasisZ_y_ +
                 (pz - telescopeZ_m_) * telescopeBasisZ_z_;
        };
        row.zTable = z_ground;
        row.zLegacy = zl;
        row.planeResTable = planeResidual(x_ground, y_ground, z_ground);
        row.planeResLegacy = okL ? planeResidual(xl, yl, zl) : 0.0;
        row.planeResSphere = planeResidual(r.x, r.y, r.z);
        row.hopTable = gp - r.geometric_path_m;
        row.hopLegacy = gpl;
        row.xEmit = x0;
        row.yEmit = y0;
        row.zEmit = z0;
        row.dxEmit = dx;
        row.dyEmit = dy;
        row.dzEmit = dz;
        row.xSphere = r.x;
        row.ySphere = r.y;
        row.zSphere = r.z;
        row.dxSphere = r.dx;
        row.dySphere = r.dy;
        row.dzSphere = r.dz;
        row.thetaObs = r.theta_obs;
        row.tableGeoPath = r.geometric_path_m;
        row.tableOptPath = r.optical_path_m;
        writeTraceAB_(row);
        ++abRows_;
      }
      if (cont || planeAnsweredByStep) {
        return true; // the table answered the PLANE question for this photon
      }
      // Fall-through: the continuation was refused (counted above), so the exact plane
      // tracer from the emission below decides this photon -- the table is never allowed
      // to score a stale position or to drop a photon it cannot serve.
    }
    if (r.status == CurvedRayTable::Status::Hit && !planeContinuationRefused) {
      ++st.hits;
      if (route != nullptr) *route = Route::TableContinuation;
      x_ground = r.x;
      y_ground = r.y;
      z_ground = r.z;
      // optical_path_m is the GROUP optical path L + f_group*Sigma - the same
      // quantity rayTraceSpherical() returns - and the caller derives the
      // propagation time from it. The geometric+delay route is the `else` of
      // used_ray_trace, so the delay is applied EXACTLY ONCE.
      optical_path = r.optical_path_m;
      geometric_path = r.geometric_path_m;
      // tau along the same ray: CurvedAbsorptionTable, or the counted chord last
      // resort.  Zero only when absorption is disabled (then it is meaningless, not
      // missing) or when the absorption table failed to build - which is counted in
      // absFallbackTau and warned at build time, never silently absorbed.
      accumulated_tau = tauRoute;
      usedTable = true;
      return true;
    }
    if (r.status != CurvedRayTable::Status::Hit) {
      ++st.rejected[static_cast<int>(r.status)];
    }
    // A table HIT whose PLANE continuation was refused reaches this fallback too (it is
    // counted in planeContinuationRefused, NOT in rejected[], which is indexed by
    // CurvedRayTable::Status and must stay a statement about the geometry table).  Either
    // way the exact tracer decides the photon.
    bool const ok = legacy();
    if (ok) {
      ++st.legacyFallbackSucceeded;
      // ---- Phase A: the refused population, measured on the photons themselves --------
      // Nothing here changes the answer: x_ground/.../optical_path are the EXACT tracer's
      // (the reference), and the two candidates were run above, on this same photon.  This
      // is what licenses -- or forbids -- the serving modes, on the real population instead
      // of a synthetic grid.  In mode Diag nothing is ever served, so a Diag run is
      // production-identical by construction.
      if (planeBackMode_ == PlaneBackMode::Diag) {
        auto const inPlaneOf = [&](double const px, double const py, double const pz) {
          double const qx = px - telescopeX_m_, qy = py - telescopeY_m_,
                       qz = pz - telescopeZ_m_;
          double const qa =
              qx * telescopeBasisX_x_ + qy * telescopeBasisX_y_ + qz * telescopeBasisX_z_;
          double const qb =
              qx * telescopeBasisY_x_ + qy * telescopeBasisY_y_ + qz * telescopeBasisY_z_;
          return std::sqrt(qa * qa + qb * qb);
        };
        // The pre-cut's empirical check: it may only fire on photons the aperture would
        // have cut anyway.  A false cut is a photon lost to the yield, and must be 0.
        if (diagPreCut && inPlaneOf(x_ground, y_ground, z_ground) <= telescopeRadius_m_) {
          ++nPlanePreCutFalseCut_;
        }
        ++nPlaneDiagRows_;
        if (diagHybridOk) {
          ++nPlaneDiagHybridOk_;
          double const ex = diagHybridX - x_ground, ey = diagHybridY - y_ground,
                       ez = diagHybridZ - z_ground;
          double const err = std::sqrt(ex * ex + ey * ey + ez * ez);
          double const dtNs = std::fabs(diagHybridOpt - optical_path) / 299792458.0 * 1.0e9;
          double cur = planeDiagHybridMaxErr_m_.load(std::memory_order_relaxed);
          while (err > cur && !planeDiagHybridMaxErr_m_.compare_exchange_weak(
                                  cur, err, std::memory_order_relaxed)) {
          }
          if (err >= planeDiagHybridMaxErr_m_.load(std::memory_order_relaxed)) {
            double wcur = planeDiagHybridWorstWalk_m_.load(std::memory_order_relaxed);
            while (diagHybridWalk > wcur && !planeDiagHybridWorstWalk_m_.compare_exchange_weak(
                                                wcur, diagHybridWalk,
                                                std::memory_order_relaxed)) {
            }
          }
          // The PATH side: a position that matches to centimetres can still carry a length
          // that is off by kilometres at grazing (the walk is a difference of two large
          // numbers there).  This is the number the arrival time depends on.
          double const geoErr = std::fabs(diagHybridGeo - geometric_path);
          double gcur = planeDiagHybridMaxGeoErr_m_.load(std::memory_order_relaxed);
          while (geoErr > gcur && !planeDiagHybridMaxGeoErr_m_.compare_exchange_weak(
                                      gcur, geoErr, std::memory_order_relaxed)) {
          }
          if (geoErr >= planeDiagHybridMaxGeoErr_m_.load(std::memory_order_relaxed)) {
            double wcur = planeDiagHybridGeoWorstWalk_m_.load(std::memory_order_relaxed);
            while (diagHybridWalk > wcur &&
                   !planeDiagHybridGeoWorstWalk_m_.compare_exchange_weak(
                       wcur, diagHybridWalk, std::memory_order_relaxed)) {
            }
          }
          cur = planeDiagHybridMaxTime_ns_.load(std::memory_order_relaxed);
          while (dtNs > cur && !planeDiagHybridMaxTime_ns_.compare_exchange_weak(
                                   cur, dtNs, std::memory_order_relaxed)) {
          }
          double tsum = planeDiagHybridOptErrSum_ns_.load(std::memory_order_relaxed);
          while (!planeDiagHybridOptErrSum_ns_.compare_exchange_weak(tsum, tsum + dtNs,
                                                                    std::memory_order_relaxed)) {
          }
          // std::atomic<double> has no fetch_add in C++17: accumulate with a CAS loop, the
          // same pattern as RayTraceScope and planeMinT_.
          double esum = planeDiagHybridErrSum_m_.load(std::memory_order_relaxed);
          while (!planeDiagHybridErrSum_m_.compare_exchange_weak(esum, esum + err,
                                                                std::memory_order_relaxed)) {
          }
          if (err > 0.05) ++nPlaneDiagHybridOver5cm_;
          // The WELL-CONDITIONED subset only (|u.n| >= 0.99, i.e. the ray is within ~8 deg
          // of the aperture normal): if the error survives here, no crossing-selection
          // argument can excuse it and the hybrid is unusable regardless of gating.
          if (std::abs(diagS0) >= 0.99) {
            ++nPlaneDiagAxial_;
            double acur = planeDiagAxialMaxErr_m_.load(std::memory_order_relaxed);
            while (err > acur && !planeDiagAxialMaxErr_m_.compare_exchange_weak(
                                     acur, err, std::memory_order_relaxed)) {
            }
            acur = planeDiagAxialMaxTime_ns_.load(std::memory_order_relaxed);
            while (dtNs > acur && !planeDiagAxialMaxTime_ns_.compare_exchange_weak(
                                      acur, dtNs, std::memory_order_relaxed)) {
            }
          }
        }
        // ---- S0.3: can a compact representation reproduce the crossing? -----------------
        // Two nodes and their tangents: the emission (state known exactly, s = 0) and the A2
        // probe's crossing (state from the exact tracer, s = probeGeo).  Cubic Hermite in the
        // path length s, placed in space by those two states.  Then SOLVE the plane crossing
        // on the reconstructed curve (root find on the cubic, first root along the photon) and
        // compare BOTH the crossing point and the arc length with the exact answers.  This is
        // the smallest representation a table could store, so it is the right thing to fail on.
        if (probeOk && probeGeo > 1.0) {
          double const L = probeGeo;
          auto const eval = [&](double const s, double& px, double& py, double& pz) {
            double const t = s / L;
            double const t2 = t * t, t3 = t2 * t;
            double const h00 = 2.0 * t3 - 3.0 * t2 + 1.0;
            double const h10 = t3 - 2.0 * t2 + t;
            double const h01 = -2.0 * t3 + 3.0 * t2;
            double const h11 = t3 - t2;
            px = h00 * x0 + h10 * dx * L + h01 * probeX + h11 * probeDirX * L;
            py = h00 * y0 + h10 * dy * L + h01 * probeY + h11 * probeDirY * L;
            pz = h00 * z0 + h10 * dz * L + h01 * probeZ + h11 * probeDirZ * L;
          };
          auto const planeDist = [&](double const s) {
            double px = 0.0, py = 0.0, pz = 0.0;
            eval(s, px, py, pz);
            return (px - telescopeX_m_) * telescopeBasisZ_x_ +
                   (py - telescopeY_m_) * telescopeBasisZ_y_ +
                   (pz - telescopeZ_m_) * telescopeBasisZ_z_;
          };
          double sRoot = -1.0;  // first sign change along the photon, coarse scan then bisect
          double const f0 = planeDist(0.0);
          int const nScan = 64;
          for (int i = 1; i <= nScan; ++i) {
            double const sa = L * double(i - 1) / double(nScan);
            double const sb = L * double(i) / double(nScan);
            double const fa = (i == 1) ? f0 : planeDist(sa);
            if (fa * planeDist(sb) <= 0.0) {
              double lo = sa, hi = sb;
              for (int k = 0; k < 50; ++k) {
                double const mid = 0.5 * (lo + hi);
                if (planeDist(lo) * planeDist(mid) <= 0.0) {
                  hi = mid;
                } else {
                  lo = mid;
                }
              }
              sRoot = 0.5 * (lo + hi);
              break;
            }
          }
          if (sRoot >= 0.0) {
            double rx = 0.0, ry = 0.0, rz = 0.0;
            eval(sRoot, rx, ry, rz);
            double const ex = rx - x_ground, ey = ry - y_ground, ez = rz - z_ground;
            double const pointErr = std::sqrt(ex * ex + ey * ey + ez * ez);
            double const pathErr = std::fabs(sRoot - geometric_path);
            ++nPlaneRepOk_;
            auto const maxTo2 = [](std::atomic<double>& a, double const v) {
              double cur = a.load(std::memory_order_relaxed);
              while (v > cur && !a.compare_exchange_weak(cur, v, std::memory_order_relaxed)) {
              }
            };
            maxTo2(planeRepMaxPointErr_m_, pointErr);
            maxTo2(planeRepMaxPathErr_m_, pathErr);
            // is the EXACT crossing inside the dish?  (the same test as S0.1b)
            double const cwx = x_ground - telescopeX_m_, cwy = y_ground - telescopeY_m_,
                         cwz = z_ground - telescopeZ_m_;
            double const cwa =
                cwx * telescopeBasisX_x_ + cwy * telescopeBasisX_y_ + cwz * telescopeBasisX_z_;
            double const cwb =
                cwx * telescopeBasisY_x_ + cwy * telescopeBasisY_y_ + cwz * telescopeBasisY_z_;
            if (std::sqrt(cwa * cwa + cwb * cwb) <= telescopeRadius_m_) {
              maxTo2(planeRepInWindowMaxPointErr_m_, pointErr);
              maxTo2(planeRepInWindowMaxPathErr_m_, pathErr);
            }
            // ---- the rejection rule's SAFETY NET -------------------------------------
            // A table answers when the reconstructed crossing is inside the aperture (+ the
            // margin) and REJECTS otherwise.  A rejection is sound only if the exact crossing
            // is outside too.  With a margin far larger than the representation error
            // (measured: 30-133 nm in-window) this count must stay 0 -- it is the number that
            // makes "reject" safe to do without tracing.
            double const rwx = rx - telescopeX_m_, rwy = ry - telescopeY_m_,
                         rwz = rz - telescopeZ_m_;
            double const rwa =
                rwx * telescopeBasisX_x_ + rwy * telescopeBasisX_y_ + rwz * telescopeBasisX_z_;
            double const rwb =
                rwx * telescopeBasisY_x_ + rwy * telescopeBasisY_y_ + rwz * telescopeBasisY_z_;
            double const repDist = std::sqrt(rwa * rwa + rwb * rwb);
            double const exactDist = std::sqrt(cwa * cwa + cwb * cwb);
            constexpr double kRepRejectMargin_m = 1.0;  // the table's rejection margin
            if (repDist > telescopeRadius_m_ + kRepRejectMargin_m &&
                exactDist <= telescopeRadius_m_) {
              ++nPlaneRepFalseReject_;
            }
            maxTo2(planeRepMarginHeadroom_m_, exactDist - (repDist < telescopeRadius_m_
                                                               ? repDist
                                                               : telescopeRadius_m_));
          }
        }
        if (diagStepOk) {
          ++nPlaneDiagStepOk_;
          double const ex = diagStepX - x_ground, ey = diagStepY - y_ground,
                       ez = diagStepZ - z_ground;
          double const err = std::sqrt(ex * ex + ey * ey + ez * ez);
          double const dtNs = std::fabs(diagStepOpt - optical_path) / 299792458.0 * 1.0e9;
          double cur = planeDiagStepMaxErr_m_.load(std::memory_order_relaxed);
          while (err > cur && !planeDiagStepMaxErr_m_.compare_exchange_weak(
                                  cur, err, std::memory_order_relaxed)) {
          }
          cur = planeDiagStepMaxTime_ns_.load(std::memory_order_relaxed);
          while (dtNs > cur && !planeDiagStepMaxTime_ns_.compare_exchange_weak(
                                   cur, dtNs, std::memory_order_relaxed)) {
          }
          double esum = planeDiagStepErrSum_m_.load(std::memory_order_relaxed);
          while (!planeDiagStepErrSum_m_.compare_exchange_weak(esum, esum + err,
                                                              std::memory_order_relaxed)) {
          }
          if (err > 0.05) ++nPlaneDiagStepOver5cm_;
        }
        // ---- Phase A2: WHERE the path error lives --------------------------------------
        // (a) the table's stored path against the exact path to the table's own state:
        //     if this is the 18.7 km, the table's path is the wrong quantity and our walk is
        //     innocent; (b) the exact X_t -> plane stretch against our reversed walk: if THIS
        //     is the 18.7 km, the walk takes a different route between the same two points.
        // The launch-state line (position and direction error) is the bonus: it is the number
        // the whole hybrid question has been guessing at.
        // ---- Stage 0.2: how fast does the plane answer move with the direction? --------
        // A plane table must resolve this with its grid.  The exact tracer is re-run from
        // the emission with the direction nudged by +-delta along two axes transverse to it
        // (four extra traces, ~2x the diag cost), and the change in the plane crossing and
        // in the optical path is divided by delta.  Whatever this comes out to, it is the
        // grid spacing the table would need for a 5 cm / 1 ns answer.
        if (diagHybridOk) {
          double const delta = planeGradDelta_rad_;
          // two unit vectors transverse to the launch direction
          double ax = -dz, ay = 0.0, az = dx;
          double const an = std::sqrt(ax * ax + ay * ay + az * az);
          if (an > 1.0e-12) {
            ax /= an;
            az /= an;
            double const bx = dy * az - dz * ay, by = dz * ax - dx * az, bz = dx * ay - dy * ax;
            double const maxImpact = planeGradMaxImpactPerRad_m_.load();
            double const maxPath = planeGradMaxPathPerRad_m_.load();
            double worstImpact = 0.0, worstPath = 0.0;
            for (int sgn = -1; sgn <= 1; sgn += 2) {
              for (int axis = 0; axis < 2; ++axis) {
                double ux = dx + double(sgn) * delta * (axis == 0 ? ax : bx);
                double uy = dy + double(sgn) * delta * (axis == 0 ? ay : by);
                double uz = dz + double(sgn) * delta * (axis == 0 ? az : bz);
                double const un = std::sqrt(ux * ux + uy * uy + uz * uz);
                ux /= un;
                uy /= un;
                uz /= un;
                double gx = 0.0, gy = 0.0, gz = 0.0, gop = 0.0, ggp = 0.0, gtau = 0.0;
                double gdx = 0.0, gdy = 0.0, gdz = 0.0;
                if (rayTraceSphericalToPlane(x0, y0, z0, ux, uy, uz, telescopeX_m_,
                                             telescopeY_m_, telescopeZ_m_, telescopeBasisZ_x_,
                                             telescopeBasisZ_y_, telescopeBasisZ_z_, gx, gy, gz,
                                             gop, ggp, lambdaNm, gtau, gdx, gdy, gdz, 100.0)) {
                  double const ex = gx - x_ground, ey = gy - y_ground, ez = gz - z_ground;
                  double const dImp = std::sqrt(ex * ex + ey * ey + ez * ez) / delta;
                  double const dPath = std::fabs(gop - optical_path) / delta;
                  if (dImp > worstImpact) worstImpact = dImp;
                  if (dPath > worstPath) worstPath = dPath;
                }
              }
            }
            ++nPlaneGradRows_;
            // S0.1b: which side of the aperture does the EXACT crossing land on?  Only the
            // in-window photons need accuracy; the rest only need a sound rejection.
            double const cwx = x_ground - telescopeX_m_, cwy = y_ground - telescopeY_m_,
                         cwz = z_ground - telescopeZ_m_;
            double const cwa =
                cwx * telescopeBasisX_x_ + cwy * telescopeBasisX_y_ + cwz * telescopeBasisX_z_;
            double const cwb =
                cwx * telescopeBasisY_x_ + cwy * telescopeBasisY_y_ + cwz * telescopeBasisY_z_;
            bool const inWindow = std::sqrt(cwa * cwa + cwb * cwb) <= telescopeRadius_m_;
            if (inWindow) {
              ++nPlaneGradInRows_;
            } else {
              ++nPlaneGradOutRows_;
            }
            auto const maxTo = [inWindow](std::atomic<double>& a, double const v) {
              (void)inWindow;
              double cur = a.load(std::memory_order_relaxed);
              while (v > cur && !a.compare_exchange_weak(cur, v, std::memory_order_relaxed)) {
              }
            };
            if (inWindow) {
              maxTo(planeGradInMaxImpactPerRad_m_, worstImpact);
              maxTo(planeGradInMaxPathPerRad_m_, worstPath);
              if (worstImpact > 0.0) {
                double mcur = planeGradInMinImpactPerRad_m_.load(std::memory_order_relaxed);
                while (worstImpact < mcur &&
                       !planeGradInMinImpactPerRad_m_.compare_exchange_weak(
                           mcur, worstImpact, std::memory_order_relaxed)) {
                }
              }
            } else {
              maxTo(planeGradOutMaxImpactPerRad_m_, worstImpact);
              maxTo(planeGradOutMaxPathPerRad_m_, worstPath);
            }
            double cur = planeGradMaxImpactPerRad_m_.load(std::memory_order_relaxed);
            while (worstImpact > cur && !planeGradMaxImpactPerRad_m_.compare_exchange_weak(
                                            cur, worstImpact, std::memory_order_relaxed)) {
            }
            cur = planeGradMaxPathPerRad_m_.load(std::memory_order_relaxed);
            while (worstPath > cur && !planeGradMaxPathPerRad_m_.compare_exchange_weak(
                                          cur, worstPath, std::memory_order_relaxed)) {
            }
            if (worstImpact > 0.0) {
              double mcur = planeGradMinImpactPerRad_m_.load(std::memory_order_relaxed);
              while (worstImpact < mcur && !planeGradMinImpactPerRad_m_.compare_exchange_weak(
                                               mcur, worstImpact, std::memory_order_relaxed)) {
              }
            }
            (void)maxImpact;
            (void)maxPath;
            double wcur = planeGradWorstWalk_m_.load(std::memory_order_relaxed);
            while (diagHybridWalk > wcur && !planeGradWorstWalk_m_.compare_exchange_weak(
                                                wcur, diagHybridWalk,
                                                std::memory_order_relaxed)) {
            }
          }
        }
        if (probeOk) {
          ++nPlaneDiagProbeOk_;
          auto const maxUpd = [](std::atomic<double>& a, double const v) {
            double cur = a.load(std::memory_order_relaxed);
            while (v > cur && !a.compare_exchange_weak(cur, v, std::memory_order_relaxed)) {
            }
          };
          auto const sumUpd = [](std::atomic<double>& a, double const v) {
            double cur = a.load(std::memory_order_relaxed);
            while (!a.compare_exchange_weak(cur, cur + v, std::memory_order_relaxed)) {
            }
          };
          double const px = probeX - r.x, py = probeY - r.y, pz = probeZ - r.z;
          double const posErr = std::sqrt(px * px + py * py + pz * pz);
          double dot = probeDirX * r.dx + probeDirY * r.dy + probeDirZ * r.dz;
          dot = std::min(1.0, std::max(-1.0, dot));
          double const dirErr = std::acos(dot);
          double const tablePathErr = probeGeo - r.geometric_path_m;
          double const tableOptErrNs =
              (probeOpt - r.optical_path_m) / 299792458.0 * 1.0e9;
          double const chord = std::sqrt((r.x - x0) * (r.x - x0) + (r.y - y0) * (r.y - y0) +
                                         (r.z - z0) * (r.z - z0));
          maxUpd(planeDiagProbeMaxPosErr_m_, posErr);
          maxUpd(planeDiagProbeMaxDirErr_rad_, dirErr);
          maxUpd(planeDiagProbeMaxTablePathErr_m_, std::fabs(tablePathErr));
          sumUpd(planeDiagProbeTablePathErrSum_m_, tablePathErr);
          maxUpd(planeDiagProbeMaxTableOptErr_ns_, std::fabs(tableOptErrNs));
          // Is the table's stored path the CHORD (and is the exact one)?  A chord/arc mix-up
          // would show as a small constant difference, not as 18 km -- this settles it.
          maxUpd(planeDiagProbeMaxTableChordDiff_m_, std::fabs(r.geometric_path_m - chord));
          maxUpd(planeDiagProbeMaxExactChordDiff_m_, std::fabs(probeGeo - chord));
          sumUpd(planeDiagProbePosErrSum_m_, posErr);
          sumUpd(planeDiagProbeDirErrSum_rad_, dirErr);
          // The same error against the arrival angle: a smooth degradation towards the
          // horizon is a table-resolution/interpolation question; a flat profile is not.
          double const rr = std::sqrt(r.x * r.x + r.y * r.y + r.z * r.z);
          double const vRad =
              (rr > 0.0) ? (r.x * r.dx + r.y * r.dy + r.z * r.dz) / rr : 0.0;
          double const muArr = std::sqrt(std::max(0.0, 1.0 - vRad * vRad));
          int mb = 0;
          if (muArr < 1.0e-3) {
            mb = 0;
          } else if (muArr < 1.0e-2) {
            mb = 1;
          } else if (muArr < 0.1) {
            mb = 2;
          } else {
            mb = 3;
          }
          ++planeDiagProbeMuRows_[mb];
          maxUpd(planeDiagProbeMuMaxDirErr_rad_[mb], dirErr);
          maxUpd(planeDiagProbeMuMaxPosErr_m_[mb], posErr);
          // ---- Phase A3: state or integrator? ------------------------------------------
          // Control 1: the probe-derived leg against the exact stretch it should reproduce
          //             (same ray, same endpoints) -- validates the whole apparatus.
          // Control 2: its endpoint against the exact plane crossing.
          // Decisive:   its length against the HYBRID leg's length -- identical endpoints and
          //             identical dispatcher, only the launch state differs.
          if (legOk) {
            ++nPlaneDiagLegOk_;
            double const exactStretch = geometric_path - probeGeo;
            double const ctrlErr = std::fabs(legGeo - exactStretch);
            double const lx = legX - x_ground, ly = legY - y_ground, lz = legZ - z_ground;
            double const endVsExact = std::sqrt(lx * lx + ly * ly + lz * lz);
            maxUpd(planeDiagLegCtrlMaxErr_m_, ctrlErr);
            sumUpd(planeDiagLegCtrlSum_m_, legGeo - exactStretch);
            maxUpd(planeDiagLegEndVsExactMaxErr_m_, endVsExact);
            if (diagHybridOk) {
              double const vsHybrid = std::fabs(legGeo - diagHybridGeoSeg);
              maxUpd(planeDiagLegVsHybridMaxErr_m_, vsHybrid);
              sumUpd(planeDiagLegVsHybridSum_m_, legGeo - diagHybridGeoSeg);
              if (vsHybrid > 1000.0) ++nPlaneDiagLegVsHybridOver1km_;
              maxUpd(planeDiagLegWorstWalk_m_, diagHybridWalk);
            }
          }
          if (diagHybridOk) {
            double const segmentErr = (geometric_path - probeGeo) - diagHybridGeoSeg;
            double const segmentOptErrNs =
                ((optical_path - probeOpt) - diagHybridOptSeg) / 299792458.0 * 1.0e9;
            maxUpd(planeDiagProbeMaxSegmentErr_m_, std::fabs(segmentErr));
            sumUpd(planeDiagProbeSegmentErrSum_m_, segmentErr);
            maxUpd(planeDiagProbeMaxSegmentOptErr_ns_, std::fabs(segmentOptErrNs));
            maxUpd(planeDiagProbeWorstWalk_m_, diagHybridWalk);
          }
        }
      }
      // ---- WAVE 5 DECOUPLING: exact-tracer POSITION, table TAU ---------------------
      // The table refused the GEOMETRY (grazing / upgoing / beyond-critical), so the plane
      // tracer supplies the position -- 0.50 m class there, against the 4-66 m the table
      // would have produced.  It must NOT supply tau, though: its integral equals the CHORD's
      // (measured 0.998-1.000 in every mu bin), worth 2.4 pp of absorbed fraction.  The
      // absorption table is a separate object and is valid for the same ray, so tau comes
      // from it -- on the endpoints the tracer actually crossed, with xi from the ARRIVAL
      // state (both measured to agree with the table route: dxi 8e-5, 0 flag mismatches).
      // Measured cost of this decoupling: 0.06 pp (9.81 -> 9.87 %), i.e. free.
      if (st.absTable && extinctionCoeffFunc_ && refractiveIndexTable_) {
        double const rEm = std::sqrt(x0 * x0 + y0 * y0 + z0 * z0);
        double const rIm =
            std::sqrt(x_ground * x_ground + y_ground * y_ground + z_ground * z_ground);
        double const vRadEmit = (rEm > 0.0) ? (x0 * dx + y0 * dy + z0 * dz) / rEm : 0.0;
        double const vRadArr =
            (rIm > 0.0)
                ? (x_ground * ground_dir_x + y_ground * ground_dir_y + z_ground * ground_dir_z) /
                      rIm
                : 0.0;
        double const xi = std::sqrt(std::max(0.0, 1.0 - vRadArr * vRadArr));
        bool const visitsPerigee = (vRadEmit < 0.0 && vRadArr > 0.0);
        auto const ta = st.absTable->tauBetween(rEm - earthRadiusM_, rIm - earthRadiusM_, xi,
                                                lambdaNm, visitsPerigee);
        if (ta.ok()) {
          accumulated_tau = ta.tau;
          ++st.absHits;
        } else {
          // The table refuses inside the tangency (T diverges there).  The quadrature handles
          // exactly that region by the u = sqrt(h - h_t) substitution, and 500 samples match
          // 20 000 to 0.039 % (measured, 2 000 photons) at 1/40 the cost -- so the accurate tau
          // costs ~0.05 s per event on the whole refused population.
          accumulated_tau = absorptionTauQuadrature(lambdaNm, rEm - earthRadiusM_,
                                                    rIm - earthRadiusM_, xi, vRadEmit < 0.0,
                                                    500);
          ++st.absFallbacks;
        }
      }
    } else {
      ++st.legacyFallbackFailed;
      ++st.finalDrop;
      // A refused continuation that the exact tracer then DROPS is the one population a
      // continuation could ever add to the yield (see planeStepStats().refusedRouteDropped).
      if (planeContinuationRefused) ++nPlaneRefusedRouteDropped_;
    }
    return ok;
  }

  inline CherenkovProcess::CurvedTableStats CherenkovProcess::curvedTableStats() const {
    CurvedTableStats s;
    s.gatePassed = gatePassed_.load();
    s.gateRejected = gateRejected_.load();
    s.upgoingPreCut = upgoingPreCut_.load();
    s.escapedAtmosphere = escapedAtmosphere_.load();
    s.maxStepsReached = maxStepsReached_.load();
    if (!curvedState_) {
      return s;
    }
    CurvedTableState const& st = *curvedState_;
    s.bypassed = st.bypassed.load();
    s.attempted = st.attemptedLookups.load();
    s.hits = st.hits.load();
    for (int k = 0; k < 9; ++k) s.rejected[k] = st.rejected[k].load();
    s.legacyFallbackSucceeded = st.legacyFallbackSucceeded.load();
    s.legacyFallbackFailed = st.legacyFallbackFailed.load();
    s.bypassedLegacySucceeded = st.bypassedLegacySucceeded.load();
    s.bypassedLegacyFailed = st.bypassedLegacyFailed.load();
    s.finalDrop = st.finalDrop.load();
    s.tableHitAbove = st.tableHitAbove.load();
    s.tableHitBelow = st.tableHitBelow.load();
    s.planeContinuationRefused = st.planeContinuationRefused.load();
    s.planeStepServed = st.planeStepServed.load();
    s.planeBackRejected = nPlaneRejected_.load();
    s.absTableTau = st.absHits.load();
    s.absSumRule = st.absSumRule.load();
    s.absFallbackTau = st.absFallbacks.load();
    s.tauMissing = st.absMissing.load();
    s.tableAvailable = st.available;
    s.tableAttempted = st.attempted;
    s.unavailableReason = st.unavailableReason;
    return s;
  }

  inline void CherenkovProcess::resetCurvedTableStats() const {
    if (!curvedState_) return;
    CurvedTableState& st = *curvedState_;
    st.bypassed = 0;
    st.attemptedLookups = 0;
    st.hits = 0;
    for (int k = 0; k < 9; ++k) st.rejected[k] = 0;
    st.legacyFallbackSucceeded = 0;
    st.legacyFallbackFailed = 0;
    st.bypassedLegacySucceeded = 0;
    st.bypassedLegacyFailed = 0;
    st.finalDrop = 0;
    st.gatePassed = 0;
    st.gateRejected = 0;
    st.absHits = 0;
    st.absSumRule = 0;
    st.absFallbacks = 0;
    st.absMissing = 0;
    st.tableHitAbove = 0;
    st.tableHitBelow = 0;
    st.planeContinuationRefused = 0;
    st.planeStepServed = 0;
    gatePassed_ = 0;
    gateRejected_ = 0;
    upgoingPreCut_ = 0;
    escapedAtmosphere_ = 0;
    maxStepsReached_ = 0;
    telHits_ = 0;
    telMisses_ = 0;
    telParallel_ = 0;
    telApertureCut_ = 0;
    telHitsRefused_ = 0;
    telApertureCutRefused_ = 0;
  }
  // ---- Phase 3: tracer counters -------------------------------------------------
  inline TracerStats CherenkovProcess::tracerStats() const {
    TracerStats s;
    s.accepted = trAccepted_.load();
    s.rejected = trRejected_.load();
    s.fEvaluations = trF_.load();
    s.minStepFailures = trMinStepFail_.load();
    s.cappedSteps = trCapped_.load();
    s.crossingIterations = trCrossIters_.load();
    s.dopriRays = trDopriRays_.load();
    s.rk4Rays = trRk4Rays_.load();
    s.tangentRays = trTangentRays_.load();
    s.tangentUncertified = trTangentUncertified_.load();
    for (int i = 0; i < 8; ++i) s.tangentRefuse[i] = trTangentRefuse_[i].load();
    s.tangentFallbacks = trTangentFallbacks_.load();
    s.impactRejections = trImpactRej_.load();
    s.impactAccepted = trImpactOk_.load();
    s.impactUncertifiedSteps = trImpactUncSteps_.load();
    s.hMin = trHMin_.load();
    s.hMax = trHMax_.load();
    // Mean DOPRI5 step from the accumulated arc length would need another counter; the
    // per-ray flush already records min/max, and the mean is available from
    // accepted/arc length in the benchmark harness.
    s.hMean = (s.accepted > 0) ? s.hMax : 0.0;
    return s;
  }

  inline void CherenkovProcess::resetTracerStats() const {
    trAccepted_ = 0;
    trRejected_ = 0;
    trF_ = 0;
    trMinStepFail_ = 0;
    trCapped_ = 0;
    trCrossIters_ = 0;
    trDopriRays_ = 0;
    trRk4Rays_ = 0;
    trTangentRays_ = 0;
    for (int i = 0; i < 8; ++i) trTangentRefuse_[i] = 0;
    trTangentUncertified_ = 0;
    trTangentFallbacks_ = 0;
    trImpactRej_ = 0;
    trImpactOk_ = 0;
    trImpactUncSteps_ = 0;
    impactUncertified_ = 0;
    impactUncDopri_ = 0;
    impactUncTangent_ = 0;
    impactOver1mm_ = 0;
    impactMaxSum_ = 0.0;
    impactMinCn_ = 1.0;
    trHMin_ = 1.0e300;
    trHMax_ = 0.0;
  }



  inline void CherenkovProcess::logCurvedTableStats() const {
    CurvedTableStats const s = curvedTableStats();
    // Phase A: the refused-population counters live on the process (not on the per-run
    // table state), so they are fetched here and printed with the route line below.
    PlaneStepStats const ps = planeStepStats();
    std::size_t const gated = s.gatePassed + s.gateRejected;
    CORSIKA_LOGGER_INFO(
        logger_,
        "Cherenkov curved route: gate {}/{} pass ({:.3}%), table hits {} (above {}, below {}), "
        "plane continuation refused {} (plane behind launch state: {}, one-step served {}, "
        "hybrid served {}), "
        "rejected[upgoing={} dispersion={} grazing={} belowTable={} aboveTable={}], "
        "legacy after rejection {} ok/{} fail, blind legacy {} ok/{} fail, dropped {}",
        s.gatePassed, gated, gated ? 100.0 * double(s.gatePassed) / double(gated) : 0.0, s.hits,
        s.tableHitAbove, s.tableHitBelow, s.planeContinuationRefused, s.planeBackRejected,
        s.planeStepServed, ps.hybridServed,
        s.rejected[5], s.rejected[7], s.rejected[8],
        s.rejected[3], s.rejected[4], s.legacyFallbackSucceeded, s.legacyFallbackFailed,
        s.bypassedLegacySucceeded, s.bypassedLegacyFailed, s.finalDrop);
    // ---- Phase A: the refused population, and what the candidates did on it -----------
    // `recordedRefused` is the ENTIRE prize a better continuation could win: photons the
    // table refused, the exact tracer re-traced, and the aperture recorded anyway.  0 means
    // every continuation change is a pure cost optimisation and the accuracy question is
    // moot.  `preCutFalseCut` is the empirical check on the pre-cut's bound and must be 0.
    {
      auto const ta = telescopeAcceptanceStats();
      auto const ph = planeHistStats();
      auto const binList = [](std::size_t const* const v) {
        std::string out;
        for (int i = 0; i < kPlaneHistBins; ++i) {
          if (i > 0) out += "/";
          out += std::to_string(v[i]);
        }
        return out;
      };
      CORSIKA_LOGGER_INFO(
          logger_,
          "Cherenkov refused-route provenance: recorded {} of the refused, aperture-cut {}, "
          "exact-tracer dropped {} | hybrid calls {} served {} failed {} (longest walk {:.4g} m) "
          "| pre-cut fired {} false-cut {} (smallest bound {:.4g} m)",
          ta.recordedRefused, ta.apertureCutRefused, ps.refusedRouteDropped, ps.hybridCalls,
          ps.hybridServed, ps.hybridFailed, ps.hybridMaxWalk_m, ps.preCutFired,
          ps.preCutFalseCut, ps.preCutBoundMin_m);
      CORSIKA_LOGGER_INFO(
          logger_,
          "Cherenkov refused-route diagnostics: rows {} | hybrid ok {} max err {:.4g} m mean "
          "{:.4g} m over-5cm {} max dT {:.4g} ns mean dT {:.4g} ns (worst-impact walk {:.4g} m, "
          "worst-PATH walk {:.4g} m, max |d geometric path| {:.4g} m) | one-step ok {} max err "
          "{:.4g} m mean {:.4g} m over-5cm {} max dT {:.4g} ns",
          ps.diagRows, ps.diagHybridOk, ps.diagHybridMaxErr_m,
          ps.diagHybridOk ? ps.diagHybridErrSum_m / double(ps.diagHybridOk) : 0.0,
          ps.diagHybridOver5cm, ps.diagHybridMaxTime_ns,
          ps.diagHybridOk ? ps.diagHybridOptErrSum_ns / double(ps.diagHybridOk) : 0.0,
          ps.diagHybridWorstWalk_m, ps.diagHybridGeoWorstWalk_m, ps.diagHybridMaxGeoErr_m,
          ps.diagStepOk, ps.diagStepMaxErr_m,
          ps.diagStepOk ? ps.diagStepErrSum_m / double(ps.diagStepOk) : 0.0, ps.diagStepOver5cm,
          ps.diagStepMaxTime_ns);
      // The well-conditioned subset: |u.n| >= 0.99, where the crossing is unique.  If the
      // error does not survive here, the hybrid only needs a conditioning gate; if it does,
      // the launch state itself is the limit and no continuation method can fix it.
      CORSIKA_LOGGER_INFO(
          logger_,
          "Cherenkov refused-route well-conditioned subset (|u.n| >= 0.99): rows {} | hybrid "
          "max impact err {:.4g} m, max dT {:.4g} ns",
          ps.diagAxial, ps.diagAxialMaxErr_m, ps.diagAxialMaxTime_ns);
      // Phase A2: the decomposition.  `launch state` is the table's own error at the
      // refusal point (position and direction, measured against the exact ray on the same
      // parallel plane); `TABLE path` is the table's stored path against the exact path to
      // that same state (hypothesis a); `WALK` is the exact X_t -> plane stretch against our
      // reversed walk (hypothesis b).  Whichever carries the 18.7 km is the culprit.
      CORSIKA_LOGGER_INFO(
          logger_,
          "Cherenkov refused-route path decomposition (probe rows {}): launch state max |dpos| "
          "{:.4g} m, max |ddir| {:.4g} rad | TABLE stored path vs exact to the same state: max "
          "{:.4g} m, mean {:.4g} m, optical max {:.4g} ns | reversed WALK vs exact X_t->plane: "
          "max {:.4g} m, mean {:.4g} m, optical max {:.4g} ns (worst walk {:.4g} m) | chord test: "
          "table |path-chord| max {:.4g} m, exact |path-chord| max {:.4g} m",
          ps.probeOk, ps.probeMaxPosErr_m, ps.probeMaxDirErr_rad, ps.probeMaxTablePathErr_m,
          ps.probeOk ? ps.probeTablePathErrSum_m / double(ps.probeOk) : 0.0,
          ps.probeMaxTableOptErr_ns, ps.probeMaxSegmentErr_m,
          ps.probeOk ? ps.probeSegmentErrSum_m / double(ps.probeOk) : 0.0,
          ps.probeMaxSegmentOptErr_ns, ps.probeWorstWalk_m, ps.probeMaxTableChordDiff_m,
          ps.probeMaxExactChordDiff_m);
      CORSIKA_LOGGER_INFO(
          logger_,
          "Cherenkov refused-route launch-state vs arrival angle (mu bins <1e-3, <1e-2, <0.1, "
          ">=0.1): rows {}/{}/{}/{} | max |ddir| [rad] {:.3g} {:.3g} {:.3g} {:.3g} | max |dpos| "
          "[m] {:.3g} {:.3g} {:.3g} {:.3g} | means over all probe rows: |dpos| {:.4g} m, |ddir| "
          "{:.4g} rad",
          ps.probeMuRows[0], ps.probeMuRows[1], ps.probeMuRows[2], ps.probeMuRows[3],
          ps.probeMuMaxDirErr_rad[0], ps.probeMuMaxDirErr_rad[1], ps.probeMuMaxDirErr_rad[2],
          ps.probeMuMaxDirErr_rad[3], ps.probeMuMaxPosErr_m[0], ps.probeMuMaxPosErr_m[1],
          ps.probeMuMaxPosErr_m[2], ps.probeMuMaxPosErr_m[3],
          ps.probeOk ? ps.probePosErrSum_m / double(ps.probeOk) : 0.0,
          ps.probeOk ? ps.probeDirErrSum_rad / double(ps.probeOk) : 0.0);
      // Phase A3: the verdict.  `CTRL` must be tiny (the probe-derived leg reproduces the
      // exact stretch of the same ray) and `end vs exact` must be tiny (it lands on the exact
      // plane crossing).  Then `leg vs hybrid` is the effect of the LAUNCH STATE alone:
      // identical endpoints, identical dispatcher, only the table's state vs the exact one.
      CORSIKA_LOGGER_INFO(
          logger_,
          "Cherenkov refused-route two-leg test (rows {}): CTRL |probe leg - exact stretch| max "
          "{:.4g} m, mean {:.4g} m; probe-leg endpoint vs exact crossing max {:.4g} m | LEG vs "
          "HYBRID (state-only) max {:.4g} m, mean {:.4g} m, over-1km {} (worst walk {:.4g} m)",
          ps.legOk, ps.legCtrlMaxErr_m,
          ps.legOk ? ps.legCtrlSum_m / double(ps.legOk) : 0.0, ps.legEndVsExactMaxErr_m,
          ps.legVsHybridMaxErr_m,
          ps.legOk ? ps.legVsHybridSum_m / double(ps.legOk) : 0.0, ps.legVsHybridOver1km,
          ps.legWorstWalk_m);
      // Stage 0.2: the grid spacing a plane table needs.  |d impact/d theta| and
      // |d path/d theta| are what the table's angular grid must resolve: the spacing for a
      // 5 cm impact is 0.05/maxImpact [rad], for 1 ns of time it is 0.30/maxPath [rad].
      CORSIKA_LOGGER_INFO(
          logger_,
          "Cherenkov plane-table feasibility (Stage 0.2, rows {}, delta {:.2g} rad): "
          "|d impact/d theta| max {:.4g} m/rad -> grid {:.3g} rad for 5 cm (min {:.4g} m/rad) | "
          "|d path/d theta| max {:.4g} m/rad -> grid {:.3g} rad for 1 ns | worst-impact walk "
          "{:.4g} m",
          ps.gradRows, ps.gradDelta_rad, ps.gradMaxImpactPerRad_m,
          (ps.gradMaxImpactPerRad_m > 0.0) ? 0.05 / ps.gradMaxImpactPerRad_m : 0.0,
          ps.gradMinImpactPerRad_m, ps.gradMaxPathPerRad_m,
          (ps.gradMaxPathPerRad_m > 0.0) ? 0.30 / ps.gradMaxPathPerRad_m : 0.0,
          ps.gradWorstWalk_m);
      // S0.1b: the numbers that decide the project.  Only the IN-WINDOW photons (whose exact
      // crossing lands in the dish) need the table to be accurate; everything else only needs
      // a sound rejection.  If the in-window gradients are modest, Design B is feasible.
      CORSIKA_LOGGER_INFO(
          logger_,
          "Cherenkov plane-table feasibility SPLIT (rows {}): IN-window {} rows: |d impact| max "
          "{:.4g} m/rad -> grid {:.3g} rad for 5 cm (min {:.4g}), |d path| max {:.4g} m/rad -> "
          "grid {:.3g} rad for 1 ns | OUT-of-window {} rows: |d impact| max {:.4g} m/rad, |d path| "
          "max {:.4g} m/rad",
          ps.gradRows, ps.gradInRows, ps.gradInMaxImpactPerRad_m,
          (ps.gradInMaxImpactPerRad_m > 0.0) ? 0.05 / ps.gradInMaxImpactPerRad_m : 0.0,
          ps.gradInMinImpactPerRad_m, ps.gradInMaxPathPerRad_m,
          (ps.gradInMaxPathPerRad_m > 0.0) ? 0.30 / ps.gradInMaxPathPerRad_m : 0.0,
          ps.gradOutRows, ps.gradOutMaxImpactPerRad_m, ps.gradOutMaxPathPerRad_m);
      // S0.3: the smallest representable table node -- state + tangent at two nodes, cubic
      // Hermite in the path length, crossing SOLVED on the curve.  If this meets 1 cm and
      // 0.3 m on the in-window photons, a plane table is a data problem, not a physics one.
      CORSIKA_LOGGER_INFO(
          logger_,
          "Cherenkov plane-table representation test (S0.3, rows {}): ALL rows: |d point| max "
          "{:.4g} m, |d path| max {:.4g} m | IN-window: |d point| max {:.4g} m, |d path| max "
          "{:.4g} m (gates 0.05 m / 0.30 m) | rejection safety net: false rejects {} (margin 1 m), "
          "worst in-dish headroom {:.4g} m",
          ps.repOk, ps.repMaxPointErr_m, ps.repMaxPathErr_m, ps.repInWindowMaxPointErr_m,
          ps.repInWindowMaxPathErr_m, ps.repFalseReject, ps.repMarginHeadroom_m);
      CORSIKA_LOGGER_INFO(
          logger_,
          "Cherenkov refused-route histograms [bins 1/10/100 m, 1/3/10/30/100/300 km]: "
          "walk |t| {} | sphere in-plane offset {} | pre-cut fired {}",
          binList(ph.walk), binList(ph.offset), binList(ph.preCutFired));
    }
    // tau provenance for the same population (wave 4b: the geometry table no longer
    // carries any).  These count every ray that reached the lookup, i.e. including the
    // few whose GEOMETRY the table then rejects (those go to the legacy tracer with a
    // tau that nobody samples) -- so absTableTau + absFallbackTau is the number of
    // traced rays, not the number of served ones.  tauMissing counts rays where
    // absorption is on but no absorption table exists, i.e. a build failure: they get
    // tau = 0 and are never silent.
    std::size_t const withTau = s.absTableTau + s.absFallbackTau;
    CORSIKA_LOGGER_INFO(logger_,
                        "Cherenkov curved route tau: absorption table {}/{} (dip/sum rule {}), "
                        "exact chord (last resort) {}/{}, missing (no abs table) {}",
                        s.absTableTau, withTau, s.absSumRule, s.absFallbackTau, withTau,
                        s.tauMissing);
    // Phase 2: cost accounting.  upgoingPreCut is a subset of gatePassed (Telescope
    // photons refused before tracing because they move outward from more than one
    // aperture above the dish); escaped/maxSteps are tracer failures that used to emit
    // one warning per photon.
    CORSIKA_LOGGER_INFO(
        logger_,
        "Cherenkov tracer cost: upgoing pre-cut {} (of {} gated), escaped atmosphere {}, "
        "max-steps {}",
        s.upgoingPreCut, s.gatePassed, s.escapedAtmosphere, s.maxStepsReached);
  }

  inline bool CherenkovProcess::curvedTableActive() const {
    return enableCurvedTable_ && curvedState_ && curvedState_->available;
  }

  inline std::vector<CurvedAbsorptionTable::Rejection>
  CherenkovProcess::absorptionRejections() const {
    if (!curvedState_ || !curvedState_->absTable) return {};
    return curvedState_->absTable->recentRejections();
  }

  inline bool CherenkovProcess::rayTraceSpherical(
    double x0, double y0, double z0_altitude,
    double dx, double dy, double dz,
    double& x_ground, double& y_ground, double& z_ground,
    double& optical_path, double& geometric_path,
    double lambdaNm,
    double& accumulated_tau,
    double maxRadialStep_m) const {

    // Require an altitude-dependent refractive index; otherwise fall back to planar logic
    if (!refractiveIndexFunc_) {
      return false;
    }

    double const R_E = earthRadiusM_;
    // groundZ_m_ is absolute z (Earth-centered coordinate)
    double const r_ground = groundZ_m_;
    double const h_ground = r_ground - R_E;

    // Position relative to Earth center (x0,y0,z0 are absolute coordinates in rootCS)
    double const px = x0;
    double const py = y0;
    double const pz = z0_altitude;
    double const r0 = std::sqrt(px * px + py * py + pz * pz);

    // --- target classification (2g-h2k, step 2) -----------------------------
    // The target is the radius groundZ_m_.  The previous "already at or below
    // ground" short circuit returned tau = 0 whenever the target was at or above
    // the start, which silently zeroed every upward and same-altitude ray (17 of
    // 42 cells of the frozen set).  Classify the target explicitly instead:
    //   targetDir = -1 : target below the start -> first descending crossing
    //   targetDir = +1 : target above the start -> first ascending crossing
    //   targetDir =  0 : target at the start radius (|dh| < kSameAltitude_m)
    //                    -> the SECOND crossing, where the ray returns to that
    //                    radius after dipping below it
    constexpr double kSameAltitude_m = 1.0e-3;
    double const dh_target = h_ground - (r0 - R_E);
    int const targetDir =
        (dh_target > kSameAltitude_m) ? 1 : ((dh_target < -kSameAltitude_m) ? -1 : 0);

    // Step 3b (2g-h2k) quadrature: the extinction integral is sampled on
    // sub-intervals fixed in altitude (10 m of radius), with a floor set by the
    // transverse length (50 m) so that near-horizontal steps are not
    // under-sampled.  Both are independent of the geometric step size.
    constexpr double kTauSubStep_m = 10.0;
    constexpr double kTauSubStepTransverse_m = 50.0;

    // Radial unit vector at emission point (points outward/up from Earth center)
    double const r_hat_x = px / r0;
    double const r_hat_y = py / r0;
    double const r_hat_z = pz / r0;

    // cos(theta) = dot(direction, radial)
    double const cos_theta0 = dx * r_hat_x + dy * r_hat_y + dz * r_hat_z;
    double const sin_theta0 = std::sqrt(std::max(0.0, 1.0 - cos_theta0 * cos_theta0));

    // Phase 2: a photon emitted above the target sphere and moving outward has a
    // monotonically increasing radius (n*r monotonic, as the table's constructor
    // requires), so it can never reach it.  Provable, not a heuristic: this replaces
    // integrating the ray to the 100 km ceiling and returning "escaped".  Rays emitted
    // below the target (Earth-skimming) and the same-altitude family are untouched.
    if (r0 > r_ground + kSameAltitude_m && cos_theta0 >= 0.0) {
      ++upgoingPreCut_;
      return false;
    }

    // Refractive index at emission altitude
    double const h0 = r0 - R_E;
    double const n0 = refractiveIndexFunc_(h0, lambdaNm).first;  // phase index for Bouguer

    // ---- Phase 1: index and group path straight from the refractive-index table ----
    // Same contract as rayTraceSphericalToPlane(): with a separable index the table
    // supplies N, dN/dz and f_phase/f_group, so no refractiveIndexFunc_ call is made
    // per step and dN/dz is the exact log-slope instead of a +-1 m difference.
    bool const useIndexTable = separableIndex_ && refractiveIndexTable_ &&
                               refractiveIndexTable_->valid() && refractiveIndexFunc_;
    double fPhase = 1.0, fGroup = 1.0;
    if (useIndexTable) {
      auto const ng0 = refractiveIndexFunc_(h0, lambdaNm);
      double const Nr0 = refractiveIndexTable_->N(r0);
      if (Nr0 > 1.0e-12) {
        fPhase = (ng0.first - 1.0) / Nr0;
        fGroup = (ng0.second - 1.0) / Nr0;
      } else {
        fPhase = 0.0;
        fGroup = 0.0;
      }
    }

    // Ray invariant (Bouguer's formula): n * r * sin(theta) = constant
    double const ray_inv = n0 * r0 * sin_theta0;

    // Check if ray can physically reach ground (no total internal reflection)
    double const n_ground_val = refractiveIndexFunc_(h_ground, lambdaNm).first;  // phase index
    double const sin_theta_ground = ray_inv / (n_ground_val * r_ground);
    if (sin_theta_ground > 1.0 && cos_theta0 < 0.0) {
      // Only reject if ray is initially going downward and hits total internal reflection
      return false;  // Ray cannot reach ground
    }

    // Tangential unit vector in propagation plane (perpendicular to radial)
    double tang_x = dx - cos_theta0 * r_hat_x;
    double tang_y = dy - cos_theta0 * r_hat_y;
    double tang_z = dz - cos_theta0 * r_hat_z;
    double const tang_mag = std::sqrt(tang_x * tang_x + tang_y * tang_y + tang_z * tang_z);

    double t_hat_x, t_hat_y, t_hat_z;
    if (tang_mag > 1e-12) {
      t_hat_x = tang_x / tang_mag;
      t_hat_y = tang_y / tang_mag;
      t_hat_z = tang_z / tang_mag;
    } else {
      // Nearly vertical ray - build an arbitrary tangential direction via cross product
      // Choose a reference vector not parallel to r_hat, then t_hat = r_hat x ref
      double ref_x = 0.0;
      double ref_y = 0.0;
      double ref_z = 1.0;
      if (std::abs(r_hat_z) > 0.9) {
        ref_x = 1.0;
        ref_y = 0.0;
        ref_z = 0.0;
      }

      t_hat_x = r_hat_y * ref_z - r_hat_z * ref_y;
      t_hat_y = r_hat_z * ref_x - r_hat_x * ref_z;
      t_hat_z = r_hat_x * ref_y - r_hat_y * ref_x;

      double const t_norm = std::sqrt(t_hat_x * t_hat_x + t_hat_y * t_hat_y + t_hat_z * t_hat_z);
      t_hat_x /= t_norm;
      t_hat_y /= t_norm;
      t_hat_z /= t_norm;
    }

    // Plane frame convention: the propagation plane is kept CANONICAL - x_plane
    // decreases (alpha <= 0) for every azimuth, which is the branch the dr/dz_step
    // formulas were derived in. The plane -> physical mapping is the single fixed
    // mirror  pos = z_plane*r_hat - x_plane*t_hat  applied at both boundaries (the
    // straight-line basis below and the curved-crossing conversion). Since t_hat is
    // defined as the tangential part of the photon direction, the ray always moves
    // along +t_hat, so the physical transverse displacement -x_plane must be
    // positive. Deriving the sign from t_hat_y (the previous az_sign hack) put the
    // plane on the wrong branch for t_hat_y < 0 and gave an 8.1% position error.

    // 2D coordinates in the propagation plane (Earth-centered Cartesian)
    double x_plane = 0.0;
    double z_plane = r0;
    double r_cur = r0;

    // --- Step 3c (2g-h2k): unit direction in the propagation plane ------------
    // The direction is carried as state and advanced by RK4 together with the
    // position, instead of being reconstructed at the left end of every step from
    // the Bouguer invariant.  The plane -> physical mapping is
    // pos = z_plane*r_hat - x_plane*t_hat, and t_hat is built from the tangential
    // part of the photon direction (d.t_hat = sin(theta0) > 0), so
    //     d pos/ds = u_z*r_hat - u_x*t_hat  ==  cos(theta0)*r_hat + sin(theta0)*t_hat
    // gives u_z = cos(theta0) and u_x = -sin(theta0).
    double u_x_plane = -sin_theta0;
    double u_z_plane = cos_theta0;

    optical_path = 0.0;
    geometric_path = 0.0;
    accumulated_tau = 0.0;

    int const max_steps = 10000; 
    double const max_altitude = 100000.0;  // 100 km maximum

    double x_prev = x_plane;
    double z_prev = z_plane;
    double r_prev = r_cur;
    double up_x = u_x_plane, up_z = u_z_plane;  // direction at the step start (Hermite)
    double optical_prev = 0.0;
    double geometric_prev = 0.0;
    double tau_prev = 0.0;  // accumulated_tau at the start of the current step
    bool dipped_below = false; // targetDir == 0: has the ray been below the target?

    for (int step = 0; step < max_steps; ++step) {
      double const h_cur = r_cur - R_E;
      // Check if we've escaped atmosphere
      if (h_cur > max_altitude) {
        // Phase 2: counted always, logged only for the first three (see the plane tracer).
        std::size_t const nEsc = escapedAtmosphere_.fetch_add(1) + 1;
        if (nEsc <= 3) {
          double const photon_theta_rad = std::acos(std::max(-1.0, std::min(1.0, -dz)));
          double const photon_theta_deg = photon_theta_rad * 180.0 / M_PI;
          CORSIKA_LOGGER_WARN(logger_, "rayTraceSpherical: escaped atmosphere at step {}, h_cur={:.1f}m > max_altitude={:.1f}m, photon zenith=({:.2f} deg) [logged for the first 3 only]", 
                             step, h_cur, max_altitude, photon_theta_deg);
        }
        return false;
      }

      // Phase 1: only the group index for the non-table fallback is needed here; the
      // phase index and its derivative are evaluated PER RK4 STAGE (see kappaAt).
      double n_group = 1.0;
      if (!useIndexTable) {
        n_group = refractiveIndexFunc_(h_cur, lambdaNm).second;
      }
      // --- Step 2h (2g-h2k): LOCAL zenith angles from the state --------------
      // u_x_plane / u_z_plane are Cartesian components in the FIXED propagation
      // plane frame (pos = z_plane*r_hat0 - x_plane*t_hat0), not the local
      // (transverse, radial) pair.  Reading them as (sin, cos) of the zenith angle
      // is only correct at the emission azimuth: once the ray has swept an angle
      // phi, u_z = cos(chi) with chi = psi + phi, so a ray that is still climbing
      // shows u_z < 0 and was mistaken for a descending one.  On grazing rays
      // (phi up to ~1 deg over 100 km) that misfired the near-ground chord branch
      // and replaced tens of km of refracted path with a vacuum chord (measured:
      // -1.3 % to -8.6 % in the crossing path length, both signs).
      // Project the state direction onto the local radial/transverse basis of the
      // CURRENT point instead.  t_hat_plane = (z, -x)/r, so
      //   cos(psi) = u . r_hat_plane ,  sin(psi) = |u x r_hat_plane| (magnitude).
      double const rp_x = x_plane / r_cur;
      double const rp_z = z_plane / r_cur;
      double const cos_theta_signed = u_x_plane * rp_x + u_z_plane * rp_z;  // signed drift
      double const cos_theta_cur = std::min(1.0, std::fabs(cos_theta_signed));
      double const sin_theta_cur = std::min(1.0, std::fabs(u_x_plane * rp_z - u_z_plane * rp_x));


      // --- Straight-line shortcut for the FINAL approach to the target --------
      // The trigger must be the remaining PATH length, not the radial distance: a
      // ray 1 km above the target can still have tens to hundreds of km to go, and
      // the chord is only exact over the last kilometre (refraction over 1 km is
      // ~4e-5 m of sag).  The previous radial test fired over the whole path of
      // every near-horizontal ray (dist_to_ground is NEGATIVE for emitters below
      // the target), which bypassed refraction entirely for all six 3000 m cells.
      // The "genuinely above the target" margin keeps the same-altitude cells
      // (emitter on the sphere, initial drift negative) integrating the dip-and-
      // return branch instead of shortcutting it.
      constexpr double kAboveTarget_m = 1.0e-3;
      double const distRemaining_m =
          (cos_theta_signed < 0.0 && r_cur > r_ground + kAboveTarget_m)
              ? (r_cur - r_ground) / (-cos_theta_signed)
              : std::numeric_limits<double>::max();
      if (distRemaining_m <= 1000.0) {
        // Reconstruct the current 3D direction from the 2D propagation plane state
        // CONVENTION REPAIR (variant B): x_plane is a MIRRORED image of the
        // physical transverse coordinate t_hat. The curved loop below is built in
        // that mirrored frame - its dr/dz_step assume it, which is why its step
        // lengths and accumulated path are correct - so the conversions that leave
        // the frame must apply the mirror. Without it the curved part and the
        // straight-line part come out with opposite signs and partially cancel: the
        // impact point lands on the wrong side of the emission (measured 18.4 km at
        // h = 20 km, mu = 0.9, where the true displacement is 9.655 km).
        // Step 3c: direction and position come straight from the plane state,
        // in the fixed emission frame pos = z_plane*r_hat - x_plane*t_hat.
        double const dir3d_x = u_z_plane * r_hat_x - u_x_plane * t_hat_x;
        double const dir3d_y = u_z_plane * r_hat_y - u_x_plane * t_hat_y;
        double const dir3d_z = u_z_plane * r_hat_z - u_x_plane * t_hat_z;

        double const pos3d_x = z_plane * r_hat_x - x_plane * t_hat_x;
        double const pos3d_y = z_plane * r_hat_y - x_plane * t_hat_y;
        double const pos3d_z = z_plane * r_hat_z - x_plane * t_hat_z;

        // Analytical straight-line intersection with ground sphere: |pos + t*dir|^2 = r_ground^2
        double const pos_dot_dir = pos3d_x * dir3d_x + pos3d_y * dir3d_y + pos3d_z * dir3d_z;
        double const pos_dot_pos = pos3d_x * pos3d_x + pos3d_y * pos3d_y + pos3d_z * pos3d_z;
        double const discriminant = pos_dot_dir * pos_dot_dir - (pos_dot_pos - r_ground * r_ground);
        if (discriminant < 0.0) {
          // Ray does not intersect the ground sphere — miss
          return false;
        }
        double const sqrt_disc = std::sqrt(discriminant);
        // Near / far root per travel direction (Step 2).
        double t_hit = (targetDir < 0) ? (-pos_dot_dir - sqrt_disc)
                                       : (-pos_dot_dir + sqrt_disc);
        if (t_hit < 0.0) {
          t_hit = (targetDir < 0) ? (-pos_dot_dir + sqrt_disc) : (-pos_dot_dir - sqrt_disc);
        }
        if (t_hit < 0.0) {
          // Both intersections are behind us
          return false;
        }

        // Ground intersection point in 3D
        double const gx = pos3d_x + t_hit * dir3d_x;
        double const gy = pos3d_y + t_hit * dir3d_y;
        double const gz = pos3d_z + t_hit * dir3d_z;

        // Accumulate optical path and geometric path for the straight-line segment
        double const h_mid = 0.5 * (h_cur + h_ground);
        auto const [n_phase_mid, n_group_mid] = refractiveIndexFunc_(h_mid, lambdaNm);
        geometric_path += t_hit;
        optical_path += n_group_mid * t_hit;

        // Accumulate extinction along the straight-line segment (sub-steps)
        int const n_tau_steps = std::max(1, static_cast<int>(t_hit / 50.0));
        double const ds_tau = t_hit / static_cast<double>(n_tau_steps);
        for (int ts = 0; ts < n_tau_steps; ++ts) {
          double const s_mid = (static_cast<double>(ts) + 0.5) * ds_tau;
          double const tau_x = pos3d_x + s_mid * dir3d_x;
          double const tau_y = pos3d_y + s_mid * dir3d_y;
          double const tau_z = pos3d_z + s_mid * dir3d_z;
          double const tau_r = std::sqrt(tau_x * tau_x + tau_y * tau_y + tau_z * tau_z);
          double const tau_h = tau_r - R_E;
          if (enableAbsorption_ && extinctionCoeffFunc_) {
            accumulated_tau += extinctionCoeffFunc_(tau_h, lambdaNm) * ds_tau;
          }
        }

        x_ground = gx;
        y_ground = gy;
        z_ground = gz;
        return true;
      }

      // --- Normal curved ray tracing step (when > 1000m from ground) ---
      // One transverse controller for every zenith angle.  The old H_scale/100
      // branch for sin(theta) > 0.99 was a leftover from the pre-3b quadrature:
      // with RK4 on (position, direction) and an altitude-fixed tau quadrature the
      // path is step-insensitive (measured: L changes by 1e-6 relative between
      // H/100 = 80 m and H/20 = 400 m steps on 100-250 km grazing rays), while the
      // 80 m step quintupled the cost of every near-horizontal ray.
      double const H_scale = computeLocalScaleHeight(h_cur);
      double const dx = std::min(H_scale / 20.0, 1000.0);

      // --- Step 3c (2g-h2k): arc length from the same step policy -------------
      // The transverse increment dx is the controller input (H_scale/20 capped at
      // 1000 m).  With |dx_plane/ds| = sin(theta) the arc length is ds = dx/sin(theta),
      // and the radial change per step is |dh| = ds*cos(theta), so the Step-3 radial
      // cap reads ds <= maxRadialStep/cos(theta).
      double ds = (sin_theta_cur > 1.0e-9) ? dx / sin_theta_cur
                                          : (maxRadialStep_m > 0.0 ? maxRadialStep_m : 100.0);
      if (maxRadialStep_m > 0.0 && cos_theta_cur > 1.0e-9) {
        ds = std::min(ds, maxRadialStep_m / cos_theta_cur);
      }

      // Store previous state for interpolation
      x_prev = x_plane;
      z_prev = z_plane;
      r_prev = r_cur;
      up_x = u_x_plane;
      up_z = u_z_plane;
      optical_prev = optical_path;
      geometric_prev = geometric_path;
      tau_prev = accumulated_tau;

      // --- RK4 on (position, direction) in the propagation plane --------------
      // du/ds = (n'/n) (r_hat - (u.r_hat) u) is the ray equation of a spherically
      // symmetric medium.  Unlike the previous left-endpoint reconstruction it needs
      // no sign conventions and no turning-point test: the direction rotates
      // smoothly through a tangent point.  n'/n is taken once per step (it varies by
      // ~1 % over a step at H = 8 km): from the table's stored log-slope when the
      // index is separable, otherwise from a central difference of the index.
      double sigma_inc = 0.0;  // int N ds over this step (Phase 1: 4th-order group path)
      {
        // Phase 1b: stage-local kappa -- see the long note in rayTraceSphericalToPlane.
        // Freezing it at the step start was the dominant geometry error of the tracer.
        auto const kappaAt = [&](double const rr) -> double {
          if (useIndexTable) {
            double const Ncur = refractiveIndexTable_->N(rr);
            double const nph = 1.0 + Ncur * fPhase;
            return (nph > 1.0e-12) ? (fPhase * refractiveIndexTable_->dNdz(rr)) / nph : 0.0;
          }
          double const hh = rr - R_E;
          double const hLo = std::max(0.0, hh - 1.0);
          double const hHi = std::max(1.0e-6, hh + 1.0);
          double const nLo = refractiveIndexFunc_(hLo, lambdaNm).first;
          double const nHi = refractiveIndexFunc_(hHi, lambdaNm).first;
          if (!(nLo > 1.0e-12) || !(nHi > 1.0e-12)) return 0.0;
          return (std::log(nHi) - std::log(nLo)) / (hHi - hLo);
        };
        auto const rayDeriv = [&](double const xq, double const zq, double const vx,
                                  double const vz, double& dxt, double& dzt, double& dvxt,
                                  double& dvzt) {
          double const rq = std::sqrt(xq * xq + zq * zq);
          double const rx = xq / rq;
          double const rz = zq / rq;
          double const ur = vx * rx + vz * rz;
          double const kq = kappaAt(rq);
          dxt = vx;
          dzt = vz;
          dvxt = kq * (rx - ur * vx);
          dvzt = kq * (rz - ur * vz);
        };
        double a1x, a1z, b1x, b1z;
        rayDeriv(x_plane, z_plane, u_x_plane, u_z_plane, a1x, a1z, b1x, b1z);
        double a2x, a2z, b2x, b2z;
        rayDeriv(x_plane + 0.5 * ds * a1x, z_plane + 0.5 * ds * a1z,
                 u_x_plane + 0.5 * ds * b1x, u_z_plane + 0.5 * ds * b1z, a2x, a2z, b2x, b2z);
        double a3x, a3z, b3x, b3z;
        rayDeriv(x_plane + 0.5 * ds * a2x, z_plane + 0.5 * ds * a2z,
                 u_x_plane + 0.5 * ds * b2x, u_z_plane + 0.5 * ds * b2z, a3x, a3z, b3x, b3z);
        double a4x, a4z, b4x, b4z;
        rayDeriv(x_plane + ds * a3x, z_plane + ds * a3z, u_x_plane + ds * b3x,
                 u_z_plane + ds * b3z, a4x, a4z, b4x, b4z);
        x_plane += ds / 6.0 * (a1x + 2.0 * a2x + 2.0 * a3x + a4x);
        z_plane += ds / 6.0 * (a1z + 2.0 * a2z + 2.0 * a3z + a4z);
        u_x_plane += ds / 6.0 * (b1x + 2.0 * b2x + 2.0 * b3x + b4x);
        u_z_plane += ds / 6.0 * (b1z + 2.0 * b2z + 2.0 * b3z + b4z);
        double const un = std::sqrt(u_x_plane * u_x_plane + u_z_plane * u_z_plane);
        u_x_plane /= un;
        u_z_plane /= un;

        // Phase 1: dSigma/ds = N(r) on the same RK4 stages (see the plane tracer).
        if (useIndexTable) {
          auto const NofStage = [&](double const xq, double const zq) {
            return refractiveIndexTable_->N(std::sqrt(xq * xq + zq * zq));
          };
          double const sg1 = NofStage(x_prev, z_prev);
          double const sg2 = NofStage(x_prev + 0.5 * ds * a1x, z_prev + 0.5 * ds * a1z);
          double const sg3 = NofStage(x_prev + 0.5 * ds * a2x, z_prev + 0.5 * ds * a2z);
          double const sg4 = NofStage(x_prev + ds * a3x, z_prev + ds * a3z);
          sigma_inc = ds / 6.0 * (sg1 + 2.0 * sg2 + 2.0 * sg3 + sg4);
        }
      }

      geometric_path += ds;
      double const op_inc = useIndexTable ? (ds + fGroup * sigma_inc) : (n_group * ds);
      optical_path += op_inc;

      // Dense output for everything that happens inside this step: the tau quadrature
      // and the crossing of the target radius (Phase 1; see HermiteStep).
      HermiteStep const seg{x_prev, z_prev, up_x, up_z, x_plane, z_plane,
                            u_x_plane, u_z_plane, ds};

      // --- Accumulate extinction optical depth along the curved ray ---
      // Step 3b (2g-h2k): the sub-intervals are fixed in ALTITUDE (10 m of radius)
      // and bounded below by the transverse length, so the quadrature no longer
      // depends on the geometric step size.  alpha is evaluated at the exact
      // radius of the interpolated position: Phase 1 takes that position from the
      // Hermite dense output (on the arc) instead of the chord, which removes the
      // sagitta-sized radius bias.
      double const r_new = std::sqrt(x_plane * x_plane + z_plane * z_plane);
      if (extinctionCoeffFunc_) {
        int const nByAltitude =
            static_cast<int>(std::ceil(std::abs(r_new - r_prev) / kTauSubStep_m));
        int const nByLength = static_cast<int>(std::ceil(ds / kTauSubStepTransverse_m));
        int const n_tau = std::max(1, std::max(nByAltitude, nByLength));
        double const ds_tau = ds / static_cast<double>(n_tau);
        for (int its = 0; its < n_tau; ++its) {
          double const fr = (static_cast<double>(its) + 0.5) / static_cast<double>(n_tau);
          double sx = 0.0, sz = 0.0;
          seg.pos(fr, sx, sz);
          accumulated_tau += extinctionCoeffFunc_(std::sqrt(sx * sx + sz * sz) - R_E, lambdaNm) *
                             ds_tau;
        }
      }

      // The position (and r_cur) have already been advanced by the RK4 block.
      r_cur = r_new;

      // Detect the crossing of the target radius in the direction of travel.
      // targetDir == 0 requires the ray to dip below the target first and then to
      // return to it (the same-altitude / horizontal case), otherwise the start
      // point itself would be taken as the hit.
      bool hit_target = false;
      if (targetDir < 0) {
        hit_target = (r_cur <= r_ground);
      } else if (targetDir > 0) {
        hit_target = (r_cur >= r_ground);
      } else {
        if (r_cur < r_ground - kSameAltitude_m) dipped_below = true;
        hit_target = dipped_below && (r_cur >= r_ground - kSameAltitude_m);
      }
      if (hit_target) {
        // Sub-step fraction of the crossing.  r(s) is far from linear over a step when
        // the ray grazes the target sphere (a 1 km same-altitude chord climbs 0.03 m
        // per 400 m step), so use the radial drift dr/ds = cos(psi) at BOTH ends of the
        // step and solve the resulting quadratic instead of interpolating r linearly.
        // Measured: linear interpolation cost 5.9e-7 in the n = 1 straight-ray probe
        // and 7e-4 on the 1 km horizontal cell; the quadratic is at round-off.
        double alpha = 0.0;
        {
          double const c0 = cos_theta_signed;  // dr/ds at the step start
          double const c1 = (u_x_plane * x_plane + u_z_plane * z_plane) / r_cur;  // at the end
          double const dang = r_ground - r_prev;
          double const kq = (c1 - c0) / (2.0 * ds);
          bool solved = false;
          if (std::abs(kq) > 1.0e-20 && std::abs(c0) > 1.0e-15) {
            double const disc = c0 * c0 + 4.0 * kq * dang;
            if (disc >= 0.0) {
              double const sq = std::sqrt(disc);
              double const den = (c0 >= 0.0) ? (c0 + sq) : (c0 - sq);
              if (std::abs(den) > 1.0e-15) {
                alpha = 2.0 * dang / (den * ds);
                solved = true;
              }
            }
          }
          if (!solved && std::abs(r_prev - r_cur) > 1.0e-12) {
            alpha = (r_prev - r_ground) / (r_prev - r_cur);
          }
          alpha = std::max(0.0, std::min(1.0, alpha));
        }

        // Phase 1: refine the crossing on the Hermite curve.  The quadratic above
        // treats r(s) as a parabola in the CHORD frame; Newton on F(t) = |P(t)| -
        // r_ground solves on the arc, which is what the photon follows (1-2 mm at the
        // production step sizes, measured; < 0.001 mm after).  Started from the
        // quadratic fraction, so 2 iterations reach round-off.
        double tc = alpha;
        for (int it = 0; it < 6; ++it) {
          double xq = 0.0, zq = 0.0, dxq = 0.0, dzq = 0.0;
          seg.pos(tc, xq, zq);
          seg.dpos(tc, dxq, dzq);
          double const rq = std::sqrt(xq * xq + zq * zq);
          if (!(rq > 0.0)) break;
          double const fq = rq - r_ground;
          double const fpq = (xq * dxq + zq * dzq) / rq;
          if (std::fabs(fpq) < 1.0e-300) break;
          double const dt = fq / fpq;
          double const tn = tc - dt;
          if (!(tn >= 0.0 && tn <= 1.0)) break;
          tc = tn;
          if (std::fabs(dt) <= 1.0e-13) break;
        }
        if (!(tc >= 0.0 && tc <= 1.0)) tc = alpha;

        // Partial step to the target (same step-3b quadrature: fixed in altitude,
        // evaluated at the exact radius of the interpolated position).
        // Step 2i (2g-h2k): the main quadrature above already added the FULL step, so
        // it must be dropped here -- the closing partial segment is the only part that
        // counts.  Resetting to the step start keeps this exact; adding the partial
        // step on top of the full one counted the last step (1 + alpha) times, a
        // first-order-in-ds tau bias (measured: 4.5e-2 on a 1 km vertical cell with a
        // 100 m cap, and all 9 non-zero step-halving violations).
        accumulated_tau = tau_prev;
        double const ds_partial = tc * ds;
        if (extinctionCoeffFunc_) {
          int const nByAltitude = static_cast<int>(
              std::ceil(std::abs(r_ground - r_prev) / kTauSubStep_m));
          int const nByLength = static_cast<int>(std::ceil(ds_partial / kTauSubStepTransverse_m));
          int const n_tau = std::max(1, std::max(nByAltitude, nByLength));
          double const ds_tau = ds_partial / static_cast<double>(n_tau);
          for (int its = 0; its < n_tau; ++its) {
            double const fr = (static_cast<double>(its) + 0.5) / static_cast<double>(n_tau);
            double sx = 0.0, sz = 0.0;
            seg.pos(tc * fr, sx, sz);
            accumulated_tau +=
                extinctionCoeffFunc_(std::sqrt(sx * sx + sz * sz) - R_E, lambdaNm) * ds_tau;
          }
        }

        seg.pos(tc, x_plane, z_plane);
        r_cur = r_ground;
        optical_path = optical_prev + tc * op_inc;
        geometric_path = geometric_prev + tc * ds;

        // Convert plane coordinates back to 3D world coordinates (Step 9)
        // mirror x_plane back to the physical transverse coordinate (see the
        // convention-repair note above)
        double const gx = -x_plane * t_hat_x + z_plane * r_hat_x;
        double const gy = -x_plane * t_hat_y + z_plane * r_hat_y;
        double const gz = -x_plane * t_hat_z + z_plane * r_hat_z;

        x_ground = gx;
        y_ground = gy;
        z_ground = gz;  // absolute z in Earth-centered coordinates
        return true;
      }

      // Safety: reject only when the ray has GENUINELY passed its tangent point.
      // The previous form compared r_cur against r_prev at the 1e-6 m level, which
      // fires on rounding for grazing rays (the radial change per 400 m step is
      // 0.4 m at |cos(theta)| = 1e-3, but the third derivative noise is not) and
      // rejected 11 otherwise fine cells once the near-ground shortcut was gone.
      // A 1 m margin above the running minimum is unambiguous.
      // Exact criterion, no tolerance: a ray that is rising while still above the
      // target can never reach it.  (A radius-margin test cannot be used: the dip of
      // a 1 km same-altitude chord is only 2 cm, so any margin above ~1e-3 m would
      // reject ordinary horizontal cells.)
      // Exact criterion using the LOCAL radial drift, no tolerance: a ray that is
      // rising away from the target radius while still above it can never reach it.
      if (cos_theta_signed > 0.0 && r_cur > r_ground) {
        return false;  // turned away above the target: unreachable
      }
    }

    return false;  // Max steps reached or ray escaped
  }

  // --- maximum step length for continuous effects ---
  template <typename TParticle, typename TTrack>
  inline corsika::units::si::LengthType
  CherenkovProcess::getMaxStepLength(TParticle const& particle,
                                      TTrack const& /*track*/) const {
    
    auto const E    = particle.getEnergy();
    auto const mass = particle.getMass();

    if (particle.getChargeNumber() == 0) {
      return std::numeric_limits<double>::infinity() * 1_m;
    }

    double const m_over_E = mass / E;      // dimensionless
    double const beta2    = 1. - m_over_E * m_over_E;

    if (beta2 <= 0.) {
      return std::numeric_limits<double>::infinity() * 1_m;
    }

    double const beta = std::sqrt(beta2);
    
    // Use refractive index for threshold check. For altitude-dependent case,
    // we use the constant value as a conservative estimate.
    // Actual per-point threshold check happens in doContinuous().
    double const n_threshold = refractiveIndex_;
    double const betaThreshold = 1.0 / n_threshold;

    if (beta < betaThreshold) {
      return std::numeric_limits<double>::infinity() * 1_m;
    }

    // For now: allow arbitrary step lengths when above threshold
    // Step will be limited by other processes (decay, interaction, etc.)
    return std::numeric_limits<double>::infinity() * 1_m;
  }

  namespace {
    /// Minimal scope timer used by the optional Cherenkov profiler.
    struct CherenkovProfScope {
      bool on_;
      std::chrono::steady_clock::time_point t0_;
      double* acc_;
      CherenkovProfScope(bool on, double* acc) : on_(on), acc_(acc) {
        if (on_) t0_ = std::chrono::steady_clock::now();
      }
      ~CherenkovProfScope() {
        if (on_) {
          *acc_ += std::chrono::duration<double>(std::chrono::steady_clock::now() - t0_)
                       .count();
        }
      }
    };
  } // namespace

  // --- apply continuous Cherenkov photon production ---
  template <typename TParticle>
  inline corsika::ProcessReturn
  CherenkovProcess::doContinuous(corsika::Step<TParticle>& step,
                                  bool const /*stepLimit*/) const {

    CherenkovProfScope profTotal(enableProfiling_, &profile_.total_s);

    auto const& projectile = step.getParticlePre();

    auto const E    = projectile.getEnergy();
    auto const mass = projectile.getMass();
    auto const q    = projectile.getChargeNumber();

    if (q == 0) {
      return corsika::ProcessReturn::Ok;
    }

    auto const posPre = step.getPositionPre();
    auto const dir = projectile.getDirection();

    double const pos_x_m = posPre.getX() / 1_m;
    double const pos_y_m = posPre.getY() / 1_m;
    double const pos_z_m = posPre.getZ() / 1_m;
    double const dir_x = dir.getX();
    double const dir_y = dir.getY();
    double const dir_z = dir.getZ();

    handleTelescopePositionCorrection(E / 1_GeV, pos_x_m, pos_y_m, pos_z_m,
                                      dir_x, dir_y, dir_z,
                                      static_cast<int>(projectile.getPID()));

    double const m_over_E = mass / E;
    double const beta2    = 1. - m_over_E * m_over_E;

    if (beta2 <= 0.) {
      return corsika::ProcessReturn::Ok;
    }

    double const beta          = std::sqrt(beta2);
    // Local refractive index at production start height (absolute z in meters)
    // Use reference wavelength 400nm for threshold check (phase index)
    double const n_pre = refractiveIndexFunc_ ?
      refractiveIndexFunc_(pos_z_m - earthRadiusM_, 400.0).first
      : refractiveIndex_;
    double const betaThreshold = 1.0 / n_pre;

    if (beta < betaThreshold) {
      return corsika::ProcessReturn::Ok;
    }

    // Calculate step length
    auto const posPost = step.getPositionPost();
    auto const displacement = posPost - posPre;
    double const stepLength_cm = displacement.getNorm() / 1_cm;

    if (stepLength_cm <= 0.) {
      return corsika::ProcessReturn::Ok;
    }

    double const alpha = 1.0 / 137.036;
    
    double const lambda_min_cm = fLambdaMin * 1e-7;
    double const lambda_max_cm = fLambdaMax * 1e-7;

    // Integrate photon production: dN/dxdλ = 2πα q² sin²θ(z,λ) / λ²
    // With dispersion, sin²θ = 1 - 1/(β² n(z,λ)²) depends on both altitude and wavelength
    double nPhotonsMean = 0.0;
    // Fix A: per-sub-interval photon yield of this step.  Its SUM is exactly
    // nPhotonsMean; it is reused below to draw the emission point of each bunch from the
    // yield-weighted distribution (see useYieldWeightedEmission).  Left empty when the
    // refractive index is constant: the yield is then uniform along the step and the
    // legacy uniform draw is already exact.
    std::vector<double> subIntervalYield;
    {
    CherenkovProfScope profProd(enableProfiling_, &profile_.production_s);
    if (refractiveIndexFunc_ && enableDispersion_) {
      // Full 2D integration over position and wavelength when dispersion is enabled
      int const nPosSamples = 10;      // spatial samples along step
      int const nLambdaSamples = 10;   // wavelength samples
      double const dLambda_cm = (lambda_max_cm - lambda_min_cm) / nLambdaSamples;
      subIntervalYield.assign(nPosSamples, 0.0);
      
      for (int i = 0; i < nPosSamples; ++i) {
        double const frac = (i + 0.5) / nPosSamples;
        auto const posIntegrate = posPre + displacement * frac;
        double const z_integrate = posIntegrate.getZ() / 1_m;
        
        // Wavelength integral: ∫ sin²θ(λ) / λ² dλ
        double wavelengthIntegral = 0.0;
        for (int j = 0; j < nLambdaSamples; ++j) {
          double const lambda_cm = lambda_min_cm + (j + 0.5) * dLambda_cm;
          double const lambda_nm = lambda_cm * 1e7;  // convert cm to nm
          
          // Use phase index for Cherenkov angle calculation (sin²θ)
          double const n_integrate = refractiveIndexFunc_(z_integrate - earthRadiusM_, lambda_nm).first;
          double const sinTheta2 = 1.0 - 1.0 / (beta2 * n_integrate * n_integrate);
          
          if (sinTheta2 > 0.) {
            wavelengthIntegral += sinTheta2 / (lambda_cm * lambda_cm) * dLambda_cm;
          }
        }
        
        if (wavelengthIntegral > 0.) {
          double const photonsPerCm = 2.0 * M_PI * alpha * q * q * wavelengthIntegral;
          double const photonsSub = photonsPerCm * stepLength_cm / nPosSamples;
          // Fix A: sub-interval i covers frac in [i/nPosSamples, (i+1)/nPosSamples).
          subIntervalYield[i] = photonsSub;
          nPhotonsMean += photonsSub;
        }
      }
    } else if (refractiveIndexFunc_) {
      // Altitude-dependent n but no dispersion: integrate over position only
      int const nSamples = 20;
      subIntervalYield.assign(nSamples, 0.0);
      for (int i = 0; i < nSamples; ++i) {
        double const frac = (i + 0.5) / nSamples;
        auto const posIntegrate = posPre + displacement * frac;
        double const z_integrate = posIntegrate.getZ() / 1_m;
        // When dispersion disabled, wavelength parameter is ignored; use phase index
        double const n_integrate = refractiveIndexFunc_(z_integrate - earthRadiusM_, 400.0).first;
        double const sinTheta2_integrate = 1.0 - 1.0 / (beta2 * n_integrate * n_integrate);
        
        if (sinTheta2_integrate > 0.) {
          double const photonsPerCm_integrate = 2.0 * M_PI * alpha * q * q * sinTheta2_integrate *
                                                 (1.0 / lambda_min_cm - 1.0 / lambda_max_cm);
          double const photonsSub = photonsPerCm_integrate * stepLength_cm / nSamples;
          // Fix A: sub-interval i covers frac in [i/nSamples, (i+1)/nSamples).
          subIntervalYield[i] = photonsSub;
          nPhotonsMean += photonsSub;
        }
      }
    } else {
      // Constant refractive index case (original code)
      double const sinTheta2 = 1.0 - 1.0 / (beta2 * refractiveIndex_ * refractiveIndex_);
      if (sinTheta2 > 0.) {
        double const photonsPerCm = 2.0 * M_PI * alpha * q * q * sinTheta2 *
                                     (1.0 / lambda_min_cm - 1.0 / lambda_max_cm);
        nPhotonsMean = photonsPerCm * stepLength_cm;
      }
    }
    } // production scope

    if (nPhotonsMean <= 0.) {
      return corsika::ProcessReturn::Ok;
    }

    // ---- Fix A: yield-weighted emission-point distribution ---------------------------
    // The quadrature above already answers "how much light is produced inside
    // sub-interval i of this step".  Reuse it as the sampling distribution for the
    // emission POINT of the bunches, so the light is emitted where it is produced
    // (dN/ds ∝ n(z)-1 ∝ air density) instead of uniformly along the step.  Without this,
    // a step that spans a large density range smears its photons over tens of km: the
    // TOTAL stays correct, but the altitude distribution - and with it any small-aperture
    // yield - becomes a lottery that changes with the random-number seed.  This is
    // exactly what happens in this application, where the muon can cross the whole
    // atmosphere in a single tracking step.
    // The sum of the weights IS nPhotonsMean, so the photon number, its Poisson draw and
    // the bunch weights are all untouched by this change.
    std::vector<double> emissionCdf;   // normalised cumulative sub-interval yields
    if (enableYieldWeightedEmission_ && subIntervalYield.size() > 1) {
      // A step whose yield profile is flat (constant density / constant refractive index)
      // is already sampled exactly by the uniform draw, so keep the legacy path there: the
      // fix must not change anything - not even the random-number stream - where it cannot
      // help.
      double const yieldMin =
          *std::min_element(subIntervalYield.begin(), subIntervalYield.end());
      double const yieldMax =
          *std::max_element(subIntervalYield.begin(), subIntervalYield.end());
      if (yieldMax > 0.0 && (yieldMax - yieldMin) > 1.0e-6 * yieldMax) {
        double acc = 0.0;
        emissionCdf.resize(subIntervalYield.size());
        for (std::size_t i = 0; i < subIntervalYield.size(); ++i) {
          acc += subIntervalYield[i];
          emissionCdf[i] = acc;
        }
        if (acc > 0.0) {
          for (auto& c : emissionCdf) { c /= acc; }
          emissionCdf.back() = 1.0;   // round-off guard for the inverse-CDF search
        } else {
          emissionCdf.clear();        // no light in this step: keep the uniform draw
        }
      }
    }
    bool const useYieldWeightedEmission = !emissionCdf.empty();

    auto& rng = RNGManager<>::getInstance().getRandomStream("cascade");
    std::poisson_distribution<int> poissonDist(nPhotonsMean);
    int nPhotons = poissonDist(rng);

    if (nPhotons <= 0) {
      return corsika::ProcessReturn::Ok;
    }

    int nBunches = std::max(1, static_cast<int>(nPhotons / fBunchSize));
    
    // Calculate weight per bunch (number of photons each bunch represents)
    double const weightPerBunch = static_cast<double>(nPhotons) / static_cast<double>(nBunches);

    // Telescope-mode acceptance counters.  These are process-level atomics, NOT function
    // locals: doContinuous() runs once per step, so a local would only ever describe the
    // last step, and -- more importantly -- the aperture cut below used to be counted
    // into a local that nobody ever printed, which is how the launch-and-continue bug
    // silently removed 43 % of the photons.  They are reported by the driver at the end
    // of the run (telescopeAcceptanceStats()).

    if (!recorder_) {
      return corsika::ProcessReturn::Ok;
    }

    double const px = dir.getX();
    double const py = dir.getY();
    double const pz = dir.getZ();
    
    // Pre-compute perpendicular vectors to particle direction (independent of emission point)
    double perp1_x, perp1_y, perp1_z;
    if (std::abs(px) < 0.9) {
      perp1_x = 0.0;
      perp1_y = pz;
      perp1_z = -py;
    } else {
      perp1_x = py;
      perp1_y = -px;
      perp1_z = 0.0;
    }
    double const pnorm1 = std::sqrt(perp1_x*perp1_x + perp1_y*perp1_y + perp1_z*perp1_z);
    perp1_x /= pnorm1;
    perp1_y /= pnorm1;
    perp1_z /= pnorm1;

    double const perp2_x = py*perp1_z - pz*perp1_y;
    double const perp2_y = pz*perp1_x - px*perp1_z;
    double const perp2_z = px*perp1_y - py*perp1_x;

    // Pre-compute shower coordinate basis vectors for ShowerAxis/Telescope modes
    double sa_x_n = 0, sa_y_n = 0, sa_z_n = 0;
    double b1_x = 0, b1_y = 0, b1_z = 0;
    double b2_x = 0, b2_y = 0, b2_z = 0;
    bool useShowerCoords = false;

    // Pre-compute telescope coordinate basis vectors for Telescope mode
    double tel_z_x = 0, tel_z_y = 0, tel_z_z = 0;  // Z-axis (pointing direction)
    double tel_x_x = 0, tel_x_y = 0, tel_x_z = 0;  // X-axis (parallel to ground)
    double tel_y_x = 0, tel_y_y = 0, tel_y_z = 0;  // Y-axis (perpendicular to both)
    bool useTelescopeCoords = false;

    if ((projectionMode_ == ProjectionMode::ShowerAxis || 
         projectionMode_ == ProjectionMode::Telescope) && primaryShowerAxis_) {
      
      auto const& showerDir = primaryShowerAxis_->getDirection();
      double const sa_x = showerDir.getX();
      double const sa_y = showerDir.getY();
      double const sa_z = showerDir.getZ();
      double const sa_norm = std::sqrt(sa_x*sa_x + sa_y*sa_y + sa_z*sa_z);
      
      if (sa_norm >= 1e-10) {
        useShowerCoords = true;
        sa_x_n = sa_x / sa_norm;
        sa_y_n = sa_y / sa_norm;
        sa_z_n = sa_z / sa_norm;

        // Create orthonormal basis on the shower plane
        if (std::abs(sa_x_n) < 0.9) {
          b1_x = 0.0;
          b1_y = sa_z_n;
          b1_z = -sa_y_n;
        } else {
          b1_x = -sa_z_n;
          b1_y = 0.0;
          b1_z = sa_x_n;
        }
        double const norm1 = std::sqrt(b1_x*b1_x + b1_y*b1_y + b1_z*b1_z);
        b1_x /= norm1;
        b1_y /= norm1;
        b1_z /= norm1;

        b2_x = sa_y_n * b1_z - sa_z_n * b1_y;
        b2_y = sa_z_n * b1_x - sa_x_n * b1_z;
        b2_z = sa_x_n * b1_y - sa_y_n * b1_x;
      }
    }

    // For Telescope mode: compute telescope coordinate system
    if (projectionMode_ == ProjectionMode::Telescope) {
      useTelescopeCoords = true;
      
      // Z-axis points in the telescope direction (azimuth, zenith)
      // azimuth: 0 = +x, pi/2 = +y, pi = -x, 3pi/2 = -y
      // zenith: 0 = -z (downward), pi/2 = horizontal, pi = +z (upward)
      double const cos_zen = std::cos(telescopeZenith_rad_);
      double const sin_zen = std::sin(telescopeZenith_rad_);
      double const cos_az = std::cos(telescopeAzimuth_rad_);
      double const sin_az = std::sin(telescopeAzimuth_rad_);
      
      tel_z_x = sin_zen * cos_az;
      tel_z_y = sin_zen * sin_az;
      tel_z_z = -cos_zen;  // Negative because zenith 0 points down
      
      // X-axis is parallel to ground and perpendicular to Z-axis
      // Ground is the xy-plane, so we need a horizontal vector perpendicular to Z
      // Take horizontal component of Z: (sin_zen*cos_az, sin_zen*sin_az, 0)
      // and rotate 90 degrees in xy-plane: (-sin_az, cos_az, 0)
      double const horiz_norm = std::sqrt(tel_z_x*tel_z_x + tel_z_y*tel_z_y);
      if (horiz_norm > 1e-10) {
        // Perpendicular to Z in xy-plane, pointing "right" when looking in telescope direction
        tel_x_x = -sin_az;
        tel_x_y = cos_az;
        tel_x_z = 0.0;
      } else {
        // Telescope pointing straight up or down: use x-axis direction
        tel_x_x = 1.0;
        tel_x_y = 0.0;
        tel_x_z = 0.0;
      }
      
      // Y-axis completes the right-handed system: Y = Z × X
      tel_y_x = tel_z_y * tel_x_z - tel_z_z * tel_x_y;
      tel_y_y = tel_z_z * tel_x_x - tel_z_x * tel_x_z;
      tel_y_z = tel_z_x * tel_x_y - tel_z_y * tel_x_x;
    }

    std::uniform_real_distribution<double> posDist(0., 1.);
    std::uniform_real_distribution<double> phiDist(0., 2.0 * M_PI);

    // Fix A: draw the emission fraction along the step.  The sub-interval is chosen with
    // probability proportional to the light produced inside it, then the position within
    // that sub-interval is uniform - so the emitted bunches follow the production profile
    // at the resolution of the quadrature (10 or 20 sub-intervals) whatever the step
    // length.  Falls back to the legacy uniform draw when the step carries no positional
    // information (constant refractive index) or when the fix is switched off
    // (--cherenkov-uniform-emission).
    auto const drawEmissionFraction = [&]() -> double {
      if (!useYieldWeightedEmission) { return posDist(rng); }
      double const u = posDist(rng);
      std::size_t const nSub = emissionCdf.size();
      std::size_t idx = 0;
      while (idx + 1 < nSub && emissionCdf[idx] < u) { ++idx; }
      double const within = posDist(rng);
      return (static_cast<double>(idx) + within) / static_cast<double>(nSub);
    };
    
    // Pre-compute constants for 1/λ² wavelength sampling (inverse transform method)
    double const lambda_min_inv = 1.0 / fLambdaMin;
    double const lambda_max_inv = 1.0 / fLambdaMax;
    double const lambda_inv_range = lambda_min_inv - lambda_max_inv;

    // Note: cosTheta_C and sinTheta_C will be recalculated per emission point
    // inside the bunch loop below to account for altitude variation

    if (enableProfiling_) { profile_.bunches += static_cast<std::size_t>(nBunches); }
    CherenkovProfScope profLoop(enableProfiling_, &profile_.bunchloop_s);
    for (int i = 0; i < nBunches; ++i) {
      double const frac = drawEmissionFraction();
      auto const posEmit = posPre + displacement * frac;

      double const x0 = posEmit.getX() / 1_m;
      double const y0 = posEmit.getY() / 1_m;
      double const z0 = posEmit.getZ() / 1_m;

      // Sample wavelength from 1/λ² distribution early (needed for ray tracing)
      // p(λ) ∝ 1/λ², so λ = 1 / (1/λ_min - u*(1/λ_min - 1/λ_max))
      double const u_wavelength = posDist(rng);
      double const lambdaNm = 1.0 / (lambda_min_inv - u_wavelength * lambda_inv_range);

      // Get altitude and wavelength-dependent refractive index at emission point
      // Use phase index for Cherenkov angle calculation
      double const n_local = refractiveIndexFunc_ ?
        refractiveIndexFunc_(z0 - earthRadiusM_, lambdaNm).first : refractiveIndex_;
      
      // Recalculate Cherenkov angle for this emission point
      double const cosTheta_C = 1.0 / (beta * n_local);
      
      // Check if particle is above Cherenkov threshold at this altitude
      if (cosTheta_C >= 1.0) {
        continue;  // Below threshold at this altitude
      }
      double const sinTheta_C = std::sqrt(1.0 - cosTheta_C * cosTheta_C);

      double const phi = phiDist(rng);

      // Photon direction in world coordinates
      double const dx = px * cosTheta_C + sinTheta_C * (perp1_x * std::cos(phi) + perp2_x * std::sin(phi));
      double const dy = py * cosTheta_C + sinTheta_C * (perp1_y * std::cos(phi) + perp2_y * std::sin(phi));
      double const dz = pz * cosTheta_C + sinTheta_C * (perp1_z * std::cos(phi) + perp2_z * std::sin(phi));

      // Direction to store (will be transformed for shower/telescope modes)
      double dx_out = dx;
      double dy_out = dy;
      double dz_out = dz;

      // Transform direction to shower coordinates if applicable
      if (useShowerCoords) {
        // Project direction onto shower coordinate basis
        // dx_shower = d · b1 (transverse component 1)
        // dy_shower = d · b2 (transverse component 2)  
        // dz_shower = d · sa (along shower axis, positive = towards ground)
        dx_out = dx * b1_x + dy * b1_y + dz * b1_z;
        dy_out = dx * b2_x + dy * b2_y + dz * b2_z;
        dz_out = dx * sa_x_n + dy * sa_y_n + dz * sa_z_n;
      }

      // Project to detection plane/surface
      double xg, yg, zg;
      double det_x_world = 0.0, det_y_world = 0.0, det_z_world = 0.0;  // world coords for travel time integration
      bool used_ray_trace = false;
      // Phase A provenance: did this photon take the REFUSED route (table hit, plane
      // continuation refused, exact re-trace from the emission)?  Set by the tracer call
      // below and read by the aperture test, which is where the yield is decided.
      bool routeRefused = false;
      double ray_optical_path = 0.0;   // only valid when used_ray_trace
      double ray_geom_path = 0.0;      // only valid when used_ray_trace

      double ray_accumulated_tau = 0.0;
      AbsorptionState absorptionState = AbsorptionState::NotEvaluated;
      if (projectionMode_ == ProjectionMode::Ground) {
        if (enableCurvature_ && refractiveIndexFunc_) {
          // Table by default for eligible curved-ground rays; the UNCHANGED legacy
          // tracer runs for ineligible rays and after a table rejection (accounted
          // separately, see traceCurvedGround).
          bool used_table_route = false;
          bool hit = traceCurvedGround(x0, y0, z0, dx, dy, dz, lambdaNm,
                                       xg, yg, zg,
                                       ray_optical_path, ray_geom_path,
                                       ray_accumulated_tau, used_table_route);
          if (hit) {
            used_ray_trace = true;
            // The ground tracer integrates tau along the CURVED ray and does not
            // sample absorption; the caller attenuates the weight by exp(-tau).
            absorptionState = AbsorptionState::OpticalDepthAvailable;
            det_x_world = xg;
            det_y_world = yg;
            det_z_world = zg;
          } else {
            // Curved ray tracing failed - skip this photon entirely
            continue;
          }
        } else if (enableCurvature_ && !refractiveIndexFunc_) {
          CORSIKA_LOGGER_WARN(logger_, "enableCurvature=true but refractiveIndexFunc is not set - using straight-line");
        }

        // Fallback: straight-line intersection with flat ground plane (only if curvature disabled)
        if (!used_ray_trace) {
          if (std::abs(dz) < 1e-10) {
            continue;
          }
          double const t_int = (groundZ_m_ - z0) / dz;
          if (t_int <= 0.) {
            continue;
          }
          xg = x0 + t_int * dx;
          yg = y0 + t_int * dy;
          zg = groundZ_m_;
          det_x_world = xg;
          det_y_world = yg;
          det_z_world = zg;
          ray_geom_path = 0.0;  // not used
          ray_optical_path = 0.0;
          ray_accumulated_tau = 0.0;
        }
      } else if (projectionMode_ == ProjectionMode::Telescope && useTelescopeCoords) {
        // For Telescope mode, project onto the telescope surface
        // The telescope surface is perpendicular to tel_z at distance 0 from telescopeX/Y/Z

        // Fast pre-check: does straight-line path come within 10x telescope radius?
        // This avoids expensive curved ray tracing for photons that will clearly miss
        bool passesPreCheck = false;
        if (enableCurvature_ && refractiveIndexFunc_) {
          // Straight-line intersection with telescope plane
          double const num_check =
              (telescopeX_m_ - x0) * tel_z_x +
              (telescopeY_m_ - y0) * tel_z_y +
              (telescopeZ_m_ - z0) * tel_z_z;

          double const den_check =
              dx * tel_z_x +
              dy * tel_z_y +
              dz * tel_z_z;

          if (std::abs(den_check) >= 1e-10) {
            double const t_check = num_check / den_check;
            if (t_check > 0.) {
              // Straight-line intersection point
              double const x_check = x0 + t_check * dx;
              double const y_check = y0 + t_check * dy;
              double const z_check = z0 + t_check * dz;

              // Distance from telescope center
              double const rx_check = x_check - telescopeX_m_;
              double const ry_check = y_check - telescopeY_m_;
              double const rz_check = z_check - telescopeZ_m_;

              // Project onto telescope plane
              double const xg_check = rx_check * tel_x_x + ry_check * tel_x_y + rz_check * tel_x_z;
              double const yg_check = rx_check * tel_y_x + ry_check * tel_y_y + rz_check * tel_y_z;

              // Gate: within 10x the radius, PLUS the refraction displacement the
              // straight line does not know about.  A ray bends by L^2/(2 R_eff) relative
              // to its vacuum chord (R_eff ~ 2.4e7 m for n' = -3.27e-4/8 km), i.e. 2 m at
              // 10 km but 208 m at 100 km and 833 m at 200 km: with the bare 10R margin the
              // gate was DROPPING photons that the curved trace would have put inside the
              // dish.  Measured cost of the wider gate: the acceptance fraction grows as
              // (margin/10R)^2, so the per-photon cost stays at the ~20 ns gate itself
              // (the 82 us curved trace still runs for <1e-4 of photons).
              double const dist_check = std::sqrt(xg_check*xg_check + yg_check*yg_check);
              constexpr double kCurvRadius_m = 2.4e7;
              constexpr double kMarginSafety = 1.5;  // L^2/(2R) is the MEAN displacement
              double const lCheck = std::abs(t_check);
              double const margin = 10.0 * telescopeRadius_m_ +
                                    kMarginSafety * lCheck * lCheck / (2.0 * kCurvRadius_m);
              if (dist_check <= margin) {
                passesPreCheck = true;
              }
            }
          }
        } else {
          // If curvature disabled, always do the check (will fall through to straight-line code)
          passesPreCheck = true;
        }

        // Skip expensive curved ray tracing if straight-line check failed
        if (!passesPreCheck) {
          ++gateRejected_;
          ++telMisses_;
          continue;
        }
        ++gatePassed_;

        // ---- Phase 2: provably unreachable photons, refused before any tracing ------
        // In a spherically symmetric medium whose n*r increases monotonically (checked
        // by the table's constructor; true for every real atmosphere) a photon emitted
        // with a non-negative radial direction cosine has a monotonically increasing
        // radius.  Its crossing X of the (infinite) dish plane therefore satisfies
        //     |X| >= r_emit   =>   |X - C| >= r_emit - r_obs   =>   sqrt(x^2+y^2) >= r_emit - r_obs
        // because the dish coordinates are the plane components of X - C.  So when the
        // emission is more than one aperture above the dish, no crossing can be inside
        // the dish and the photon can be refused exactly -- no trace, no hit lost.
        // Measured on the 43 km / 2944 m / 90 deg point: 65 033 of 199 315 gated photons,
        // 61 078 of which used to be traced across the plane tens of km above the dish
        // only to be discarded by the aperture.
        {
          double const rEmitCut = std::sqrt(x0 * x0 + y0 * y0 + z0 * z0);
          double const rObsCut =
              std::sqrt(telescopeX_m_ * telescopeX_m_ + telescopeY_m_ * telescopeY_m_ +
                        telescopeZ_m_ * telescopeZ_m_);
          // CHER_NO_UPGOING_CUT=1 is a DIAGNOSTIC switch (same pattern as
          // CHER_AB_PLANE_BACK): it disables the cut so the saving can be measured as
          // an A/B on the same binary instead of inferred from the counter.
          if (rEmitCut > 0.0 && getenv("CHER_NO_UPGOING_CUT") == nullptr) {
            double const cosRadial = (x0 * dx + y0 * dy + z0 * dz) / rEmitCut;
            if (cosRadial >= 0.0 && rEmitCut > rObsCut + telescopeRadius_m_) {
              ++upgoingPreCut_;
              ++telMisses_;
              continue;
            }
          }
        }

        // Curved tracing: the TABLE first (eligible rays), else the plane tracer.
        // traceCurvedGround now serves Telescope mode as well and dispatches its own
        // fallback to rayTraceSphericalToPlane; it also reports whether the tabulated
        // tau is available, which decides who owns the absorption draw.
        if (enableCurvature_ && refractiveIndexFunc_) {
          bool used_table_route = false;
          Route route = Route::None;
          bool const hit = traceCurvedGround(x0, y0, z0, dx, dy, dz, lambdaNm, det_x_world,
                                            det_y_world, det_z_world, ray_optical_path,
                                            ray_geom_path, ray_accumulated_tau, used_table_route,
                                            &route);
          // Phase A provenance: the refused population (table hit, plane continuation
          // refused, exact re-trace from the emission) is the only one whose accuracy a
          // better continuation could change, so every accept/cut below is attributed to it.
          routeRefused = (route == Route::RefusedLegacy);
          if (hit) {
            used_ray_trace = true;
            // The tracer always returns tau and NEVER samples (deterministic
            // absorption), whichever route answered -- table, continuation or legacy.
            absorptionState = AbsorptionState::OpticalDepthAvailable;
          } else {
            // Curved ray tracing failed - skip this photon entirely
            continue;
          }
        } else if (enableCurvature_ && !refractiveIndexFunc_) {
          CORSIKA_LOGGER_WARN(logger_, "enableCurvature=true but refractiveIndexFunc is not set - using straight-line");
        }
        
        // Fallback: straight-line ray-plane intersection (only if curvature disabled)
        if (!used_ray_trace) {
          double const num =
              (telescopeX_m_ - x0) * tel_z_x +
              (telescopeY_m_ - y0) * tel_z_y +
              (telescopeZ_m_ - z0) * tel_z_z;

          double const den =
              dx * tel_z_x +
              dy * tel_z_y +
              dz * tel_z_z;

          if (std::abs(den) < 1e-10) {
            ++telParallel_;
            continue;
          }

          double const t_int = num / den;
          if (t_int <= 0.) {
            ++telMisses_;
            continue;
          }

          // 3D intersection point in world coordinates
          det_x_world = x0 + t_int * dx;
          det_y_world = y0 + t_int * dy;
          det_z_world = z0 + t_int * dz;
          ray_geom_path = 0.0;
          ray_optical_path = 0.0;
        }

        // Vector from telescope center to intersection point
        double const rx = det_x_world - telescopeX_m_;
        double const ry = det_y_world - telescopeY_m_;
        double const rz = det_z_world - telescopeZ_m_;

        // Project onto telescope coordinate system
        xg = rx * tel_x_x + ry * tel_x_y + rz * tel_x_z;
        yg = rx * tel_y_x + ry * tel_y_y + rz * tel_y_z;
        zg = 0.0;  // On the telescope surface

        // Apply radius cut
        double const dist_from_center = std::sqrt(xg*xg + yg*yg);
        if (dist_from_center > telescopeRadius_m_) {
          ++telMisses_;
          ++telApertureCut_;  // the loss that used to be invisible (see the member comment)
          if (routeRefused) ++telApertureCutRefused_;
          continue;
        }
        
        ++telHits_;
        if (routeRefused) ++telHitsRefused_;  // the refused photons that ARE recorded
        
        // Transform photon direction from world to telescope coordinates
        dx_out = dx * tel_x_x + dy * tel_x_y + dz * tel_x_z;
        dy_out = dx * tel_y_x + dy * tel_y_y + dz * tel_y_z;
        dz_out = dx * tel_z_x + dy * tel_z_y + dz * tel_z_z;

      } else {
        // ShowerAxis mode

        if (!useShowerCoords) {
          // Fallback to ground projection
          if (std::abs(dz) < 1e-10) continue;
          double const t_int = (groundZ_m_ - z0) / dz;
          if (t_int <= 0.) continue;
          xg = x0 + t_int * dx;
          yg = y0 + t_int * dy;
          zg = groundZ_m_;
          det_x_world = xg;
          det_y_world = yg;
          det_z_world = zg;
        } else {
          // Reference point on the plane depends on mode
          double plane_x, plane_y, plane_z;
          plane_x = showerCoreX_m_;
          plane_y = showerCoreY_m_;
          plane_z = showerCoreZ_m_;

          // Ray-plane intersection
          double const num =
              (plane_x - x0) * sa_x_n +
              (plane_y - y0) * sa_y_n +
              (plane_z - z0) * sa_z_n;

          double const den =
              dx * sa_x_n +
              dy * sa_y_n +
              dz * sa_z_n;

          if (std::abs(den) < 1e-10) continue;

          double const t_int = num / den;
          if (t_int <= 0.) continue;

          // 3D intersection point
          double const xi = x0 + t_int * dx;
          double const yi = y0 + t_int * dy;
          double const zi = z0 + t_int * dz;
          det_x_world = xi;
          det_y_world = yi;
          det_z_world = zi;

          // Vector from plane reference point to intersection
          double const rx = xi - plane_x;
          double const ry = yi - plane_y;
          double const rz = zi - plane_z;

          // Project onto plane coordinates (centered at plane reference point)
          xg = rx * b1_x + ry * b1_y + rz * b1_z;
          yg = rx * b2_x + ry * b2_y + rz * b2_z;
          zg = 0.0;
        }
      }

      // Calculate photon time
      auto const timePre = step.getTimePre();
      auto const timePost = step.getTimePost();
      auto const timeEmit = timePre + (timePost - timePre) * frac;

      // Compute arrival time
      constexpr double c_light = 299792458.0; // m/s
      double totalTime_ns;

      // Variables needed for timing calculation (declared here for scope)
      double path_len = 0.0;    // geometric path length
      double delay_ns = 0.0;    // atmospheric delay

      if (used_ray_trace) {
        // Ray tracer computed actual curved paths through atmosphere
        // ray_optical_path = ∫ n(s) ds  (accounts for refractive index along curved ray)
        // ray_geom_path = ∫ ds          (physical path length along curved ray)
        //
        // Travel time = optical_path / c
        // This correctly accounts for both geometry (curved path) and refractive slowdown
        double const t_propagation_ns = (ray_optical_path / c_light) * 1e9;
        
        totalTime_ns = (timeEmit / 1_ns) + t_propagation_ns;
        
      } else {
        // Straight-line approximation with refractive index integration
        double const dx_path = det_x_world - x0;
        double const dy_path = det_y_world - y0;
        double const dz_path = det_z_world - z0;
        path_len = std::sqrt(dx_path*dx_path + dy_path*dy_path + dz_path*dz_path);

        double path_correction = 1.0;
        
        // Check if curvature correction is needed (large zenith angle)
        double const h_horiz = std::sqrt((det_x_world - x0)*(det_x_world - x0) + 
                                          (det_y_world - y0)*(det_y_world - y0));
        double const z_drop = std::abs(z0 - det_z_world);
        
        if (enableCurvature_ && z_drop > 100.0 && h_horiz > 0.1) {
          double const theta_rad = std::atan2(h_horiz, z_drop);
          double const theta_deg = theta_rad * 180.0 / M_PI;
          static constexpr double kCurvatureThresholdDeg = 60.0;
          
          if (theta_deg > kCurvatureThresholdDeg) {
            double const z_avg = 0.5 * (z0 + det_z_world);
            double const H = computeLocalScaleHeight(z_avg - earthRadiusM_);
            double const n_avg = refractiveIndexFunc_ ? refractiveIndexFunc_(z_avg - earthRadiusM_, lambdaNm).first : refractiveIndex_;
            double const N_avg = n_avg - 1.0;
            double const abs_dN_dz = N_avg / H;
            double const tan_theta = std::tan(theta_rad);
            double const delta_theta = abs_dN_dz * z_drop * tan_theta;
            path_correction = 1.0 + (delta_theta * delta_theta) / 24.0;
          }
        }
        
        // Geometric time: straight-line distance at vacuum speed of light
        double const t_geom_ns = (path_len / c_light) * 1e9;

        delay_ns = 0.0;  // atmospheric delay only

        // --- closed-form atmospheric delay (P1) -------------------------------
        // For a straight path the group-delay integral factorises as
        //   int (n_group-1) ds = f_group(lam) * int N(z) ds ,
        // and int N ds = (A(z_end) - A(z_start)) / u_z  (u_z = dz/ds), with A the
        // precomputed vertical column integral. This replaces the 10-100 segment
        // loop exactly. The branch threshold is on Delta z (not u_z): below it the
        // midpoint form is used (its relative error ~ (Delta z/H)^2/24 ~ 6.5e-8 at
        // Delta z = 10 m with H ~ 8 km), which also avoids the Delta-A cancellation
        // (~1e-13 relative) that would otherwise occur.
        bool delayComputed = false;
        CherenkovProfScope profTiming(enableProfiling_, &profile_.timing_s);
        if (enableFastTiming_ && path_len > 0.0) {
          constexpr double kSlantIntegralMinDeltaZ_m = 10.0;
          double const delta_z_fast = std::abs(det_z_world - z0);
          double const N0_fast = refractiveIndexTable_->N(z0);
          // f_group(lam) from the emission-point group index: n_group(z0,lam)-1 =
          // N(z0)*f_group(lam).
          double const n_group0 = refractiveIndexFunc_(z0 - earthRadiusM_, lambdaNm).second;
          double const f_group = (N0_fast > 1e-12) ? (n_group0 - 1.0) / N0_fast : 1.0;
          double delay_m;
          if (delta_z_fast >= kSlantIntegralMinDeltaZ_m) {
            double const uz = (det_z_world - z0) / path_len;
            delay_m = f_group * (refractiveIndexTable_->A(det_z_world) -
                                 refractiveIndexTable_->A(z0)) / uz;
          } else {
            double const z_mid = 0.5 * (z0 + det_z_world);
            delay_m = f_group * refractiveIndexTable_->N(z_mid) * path_len;
          }
          delay_ns = (delay_m * path_correction / c_light) * 1e9;
          delayComputed = true;
        }

        if (!delayComputed) {
        if (path_len < 1e-2) {
          // Very short path: single evaluation at emission altitude using group index
          auto const [n_phase_emit, n_group_emit] = refractiveIndexFunc_ ? 
              refractiveIndexFunc_(z0 - earthRadiusM_, lambdaNm) : std::make_pair(refractiveIndex_, refractiveIndex_);
          double const N_group = n_group_emit - 1.0;
          delay_ns = (path_len * path_correction * N_group / c_light) * 1e9;
        } else {
          double const uz_path = dz_path / path_len;
          double const delta_z = std::abs(dz_path);

          int segments = 10;
          if (timingSegmentsOverride_ > 0) {
            segments = timingSegmentsOverride_; // high-resolution validation reference
          } else if (delta_z < 100.0) {
            segments = 10;
          } else if (delta_z < 1000.0) {
            segments = 20;
          } else if (delta_z < 10000.0) {
            segments = 50;
          } else {
            segments = 100;
          }

          static constexpr double kNearHorizontalUz = 1e-2;  // |uz| threshold for near-horizontal treatment

          // Near-horizontal paths: use average altitude with single segment
          if (std::abs(uz_path) < kNearHorizontalUz) {
            double const z_avg = 0.5 * (z0 + det_z_world);
            auto const [n_phase_avg, n_group_avg] = refractiveIndexFunc_ ? 
                refractiveIndexFunc_(z_avg - earthRadiusM_, lambdaNm) : std::make_pair(refractiveIndex_, refractiveIndex_);
            double const N_group = n_group_avg - 1.0;
            delay_ns = (path_len * path_correction * N_group / c_light) * 1e9;
          } else {
            double const ds = path_len / static_cast<double>(segments);
            double delay_m = 0.0;  // integral of (n-1) ds in meters
            for (int si = 0; si < segments; ++si) {
              double const s_mid = (static_cast<double>(si) + 0.5) * ds;
              double const z_mid = z0 + s_mid * uz_path;
              // Use group index directly for timing
              auto const [n_phase_mid, n_group_mid] = refractiveIndexFunc_ ? 
                  refractiveIndexFunc_(z_mid - earthRadiusM_, lambdaNm) : std::make_pair(refractiveIndex_, refractiveIndex_);
              double const N_group = n_group_mid - 1.0;
              delay_m += N_group * ds;
            }
            // Apply curvature correction to delay path as well
            delay_ns = (delay_m * path_correction / c_light) * 1e9;
          }
        }
        } // if (!delayComputed)

        totalTime_ns = (timeEmit / 1_ns) + t_geom_ns + delay_ns;
      }

      // Convert production height from Earth-centered z to altitude above sea level
      // z0 is in Earth-centered coordinates (Earth radius + altitude)
      double const z0_above_sea_level = z0 - earthRadiusM_;

      // ---- atmospheric absorption: deterministic weight attenuation -----------------
      // The bunch weight is multiplied by exp(-tau); nothing is sampled.  This is
      // unbiased: exp(-tau) is exactly the expected fraction of the bunch's photons that
      // survive, and all photons of a bunch share one path (same lambda, same trajectory)
      // so a single factor is correct for the whole bunch.  What disappears is the
      // binomial noise of the old survival draw -- a variance reduction, not a bias.
      double survival = 1.0;
      if (enableAbsorption_) {
        double const h_det_m = det_z_world - earthRadiusM_;
        double const dx_path = det_x_world - x0;
        double const dy_path = det_y_world - y0;
        double const dz_path = det_z_world - z0;
        double const path_length =
            std::sqrt(dx_path * dx_path + dy_path * dy_path + dz_path * dz_path);
        double const cos_zenith = (path_length > 1e-6) ? std::abs(dz_path) / path_length : 1.0;
        survival = absorptionTransmission(absorptionState, ray_accumulated_tau,
                                          lambdaNm, z0_above_sea_level, h_det_m, path_length,
                                          cos_zenith);
        absorptionWeights_.emittedWeight += static_cast<long double>(weightPerBunch);
        ++absorptionWeights_.evaluatedBunches;
        // WAVE 5 instrument: record the tau that reached the weight and the survival.
        if (absorptionState == AbsorptionState::OpticalDepthAvailable) {
          double const t = std::max(0.0, ray_accumulated_tau);
          absorptionWeights_.tauSum += t;
          absorptionWeights_.tauSumSq += t * t;
          if (t > absorptionWeights_.tauMax) absorptionWeights_.tauMax = t;
          ++absorptionWeights_.tauCount;
        }
        absorptionWeights_.survSum += survival;
        if (survival < 0.1) {
          ++absorptionWeights_.bSurvLt01;
        } else if (survival < 0.5) {
          ++absorptionWeights_.bSurvLt05;
        } else if (survival < 0.9) {
          ++absorptionWeights_.bSurvLt09;
        } else {
          ++absorptionWeights_.bSurvHigh;
        }
        if (survival < kAbsorptionKeepFloor) {
          // Deeply absorbed bunch: dropped to keep the output small, and the weight it
          // would have carried is ADDED UP so the truncation bias is reported, never
          // silently lost.
          absorptionWeights_.cutWeight += static_cast<long double>(weightPerBunch) *
                                          static_cast<long double>(survival);
          ++absorptionWeights_.cutBunches;
          continue;
        }
      }
      double const weightOut = weightPerBunch * survival;
      absorptionWeights_.recordedWeight += static_cast<long double>(weightOut);

      // Record the bunch once with weight (number of photons it represents)
      // For Ground mode: directions are in world coordinates
      // For ShowerAxis/Telescope modes: directions are in shower coordinates
      // Pass optical_path for timing calculations (accounts for refractive index)
      double const pathLengthForRecording = used_ray_trace ? ray_optical_path : 
                                             (path_len + (delay_ns * c_light / 1e9));
      CherenkovProfScope profRec(enableProfiling_, &profile_.recorder_s);
      // ---- task 6 diagnostic: dump the INPUT ray of every recorded hit --------------
      // A CSV row contains outputs only.  With CHER_DUMP_RAYS=<path> each recorded hit gets
      // one line carrying the emission state that produced it, so a hit can be isolated and
      // replayed as a standalone regression case (phase4_plan.md, "rows 676/677").
      if (char const* dumpPath = std::getenv("CHER_DUMP_RAYS")) {
        static std::FILE* fp = std::fopen(dumpPath, "a");
        if (fp) {
          std::fprintf(fp,
                       "%.10g %.10g %.10g %.12g %.12g %.12g %.12g %.10g %.10g %.10g %.10g "
                       "%.10g %.10g %.12g %.12g %.12g %.12g %.12g %.12g\n",
                       xg, yg, zg, x0, y0, z0, dx, dy, dz, lambdaNm, pathLengthForRecording,
                       totalTime_ns, weightOut, telescopeX_m_, telescopeY_m_, telescopeZ_m_,
                       telescopeBasisZ_x_, telescopeBasisZ_y_, telescopeBasisZ_z_);
          std::fflush(fp);
        }
      }
      recorder_(xg, yg, zg, lambdaNm, z0_above_sea_level, dx_out, dy_out, dz_out,
            dx, dy, dz,
            totalTime_ns, weightOut, n_local, pathLengthForRecording,
            static_cast<int>(get_PDG(projectile.getPID())));
      if (enableProfiling_) { ++profile_.recorded; }
    }

    return corsika::ProcessReturn::Ok;
  }

} // namespace corsika::cherenkov

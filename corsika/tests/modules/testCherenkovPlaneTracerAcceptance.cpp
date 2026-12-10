/*
 * (c) Copyright 2025 CORSIKA Project, corsika8@kit.edu
 *
 * This software is distributed under the terms of the 3-clause BSD license.
 * See file LICENSE for a full version of the license.
 */

/**
 * \file testCherenkovPlaneTracerAcceptance.cpp
 *
 * Step 2l (2g-h2l): frozen acceptance set for the Telescope-mode curved tracer,
 * CherenkovProcess::rayTraceSphericalToPlane.
 *
 * Until this set existed the plane tracer had no test at all: no test in the tree
 * constructs a CherenkovProcess in ProjectionMode::Telescope.
 *
 * GEOMETRY (frozen): telescope at R + 3000 m, pointing exactly at zenith 90 deg,
 *   azimuth 0 -> the telescope plane is VERTICAL, normal = +x, in-plane axes
 *   X = +y (horizontal transverse) and Y = +z (vertical).  A horizon photon
 *   crosses the plane face-on (no tangency), but any refraction-induced ALTITUDE
 *   shift lands directly in the dish coordinate yg -- so impact position, not
 *   only transmission, is the IACT criterion.
 *
 * TRUTH (frozen, independent of the tracer): RK4 in the spherically symmetric
 *   medium, ds = 1 m, n(h) = 1 + 3.27e-4 exp(-h/8 km), stop at the sign change
 *   of the signed distance to the telescope plane (that distance is linear along
 *   a step, so the interpolation is exact), tau exact in altitude against the
 *   MODTRAN table.  Validated here by the analytic n = 1 probe and by a ds/2
 *   convergence check.
 *
 * METRIC: eps = |T_prod - T_ref| / T_ref, <= 1 % pass, 1-5 % flag, > 5 % fail;
 *   |dT| <= 1e-3 when T_ref < 0.01.  Geometry is gated separately (relative path
 *   length, impact position, arrival direction) because it feeds timing; since the
 *   Phase-1 fixes (stage-local kappa, Hermite crossing) the geometry gates are
 *   |dL|/L <= 1e-9 and impact <= 1 mm, against measured 1.7e-12 and 6.2e-07 m.
 *   CHER_TRUTH_STEP_M=<m> refines the truth so its own convergence can be shown;
 *   the default (1 m) keeps every archived number reproducible.
 */

#include <corsika/modules/cherenkov/Cherenkov.hpp>
#include <corsika/modules/cherenkov/AtmosphericAbsorption.hpp>
#include <corsika/modules/cherenkov/PlaneRayTable.hpp>

#include <corsika/framework/core/PhysicalConstants.hpp>
#include <corsika/framework/core/PhysicalUnits.hpp>

#include <catch2/catch_all.hpp>

#include <PhysicalUnitsCatch2.hpp>

#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstddef>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <limits>
#include <sstream>
#include <string>
#include <vector>

using namespace corsika;

namespace {

  constexpr double kEarthRadius_m = 6.371e6;
  constexpr double kTelescopeAltitude_m = 3000.0;
  constexpr double kRdet = kEarthRadius_m + kTelescopeAltitude_m;
  // Truth step.  Settable from the environment so the FROZEN truth's own convergence
  // can be demonstrated (CHER_TRUTH_STEP_M=0.25): an acceptance metric must not be
  // reference-limited.  The default keeps every archived number reproducible.
  double const kStepRef_m = std::getenv("CHER_TRUTH_STEP_M")
                                ? std::atof(std::getenv("CHER_TRUTH_STEP_M"))
                                : 1.0;
  constexpr double kRefrN0 = 3.27e-4;
  constexpr double kRefrH_m = 8000.0;
  constexpr double kLambda_nm = 400.0;
  constexpr double kTelescopeRadius_m = 12.0;   // primary dish radius
  constexpr double kTelescopeRadiusWide_m = 30.0;
  constexpr double kEpsPass = 0.01;
  constexpr double kEpsAccept = 0.05;
  constexpr double kFovHalf_deg = 5.0;

  constexpr double kEmissions_km[] = {0.5, 2.0, 2.9, 3.0, 3.1, 5.0, 10.0, 20.0};
  constexpr double kDistances_km[] = {1.0, 10.0, 50.0, 100.0, 200.0, 400.0};

  double refrIndex(double h_m) { return 1.0 + kRefrN0 * std::exp(-std::max(0.0, h_m) / kRefrH_m); }
  double refrDnDr(double h_m) {
    return -kRefrN0 / kRefrH_m * std::exp(-std::max(0.0, h_m) / kRefrH_m);
  }
  std::pair<double, double> refrFunc(double h_m, double) {
    double const n = refrIndex(h_m);
    return {n, n};
  }

  // ------------------------------------------------------------------ table
  struct Table {
    std::size_t nLambda{0}, nHeight{0};
    std::vector<double> lambda_nm, height_m;
    std::vector<std::vector<double>> tau;
    std::string path;
    bool loaded() const { return nLambda > 0 && nHeight > 0; }
    std::size_t rowOf(double lambdaNm) const {
      std::size_t best = 0;
      double bestD = 1.0e30;
      for (std::size_t i = 0; i < lambda_nm.size(); ++i) {
        double const d = std::fabs(lambda_nm[i] - lambdaNm);
        if (d < bestD) { bestD = d; best = i; }
      }
      return best;
    }
    std::size_t slab(double h_m) const {
      std::size_t ih = 0;
      while (ih + 1 < height_m.size() && height_m[ih + 1] <= h_m) ++ih;
      return ih;
    }
    double tauAt(double h_m, std::size_t row) const {
      std::size_t const ih = slab(h_m);
      if (ih + 1 >= height_m.size()) return tau[row][ih];
      double const dh = height_m[ih + 1] - height_m[ih];
      double const f = (h_m - height_m[ih]) / dh;
      return tau[row][ih] * (1.0 - f) + tau[row][ih + 1] * f;
    }
    double alpha(double h_m, std::size_t row) const {
      std::size_t const ih = slab(h_m);
      if (ih + 1 >= height_m.size()) return 0.0;
      return (tau[row][ih + 1] - tau[row][ih]) / (height_m[ih + 1] - height_m[ih]);
    }
  };

  Table loadTable() {
    std::vector<std::string> const candidates = {
        "/uufs/chpc.utah.edu/common/home/u1520754/corsika/modules/data/CHERENKOV/atmosphere/"
        "abstable_MODTRAN_bottomup.dat",
        "modules/data/CHERENKOV/atmosphere/abstable_MODTRAN_bottomup.dat",
        "../modules/data/CHERENKOV/atmosphere/abstable_MODTRAN_bottomup.dat",
        "../../modules/data/CHERENKOV/atmosphere/abstable_MODTRAN_bottomup.dat"};
    for (auto const& path : candidates) {
      std::ifstream in(path);
      if (!in.is_open()) continue;
      std::size_t nl = 0, nh = 0;
      if (!(in >> nl >> nh) || nl < 45 || nh == 0) continue;
      Table t;
      t.nLambda = nl;
      t.nHeight = nh;
      t.lambda_nm.resize(nl);
      t.height_m.resize(nh);
      bool ok = true;
      for (std::size_t i = 0; i < nl && ok; ++i) ok = static_cast<bool>(in >> t.lambda_nm[i]);
      for (std::size_t i = 0; i < nh && ok; ++i) ok = static_cast<bool>(in >> t.height_m[i]);
      t.tau.assign(nl, std::vector<double>(nh, 0.0));
      for (std::size_t i = 0; i < nl && ok; ++i)
        for (std::size_t j = 0; j < nh && ok; ++j) ok = static_cast<bool>(in >> t.tau[i][j]);
      if (!ok) continue;
      t.path = path;
      return t;
    }
    return Table{};
  }

}  // namespace

namespace {

  // ------------------------------------------------------- frozen truth
  struct Truth {
    bool ok{false};
    char const* why{""};
    double L{0.0};
    double optical{0.0};   // int n_group ds (n_group == n_phase here)
    double tau{0.0};
    std::array<double, 3> p{0.0, 0.0, 0.0};
    std::array<double, 3> u{0.0, 0.0, 1.0};
    double hMin{0.0};
  };

  /// RK4, ds = kStepRef_m, stop at the sign change of n.(p - c).
  Truth traceTruthPlane(Table const& tab, std::size_t const row, std::array<double, 3> const& p0,
                        std::array<double, 3> const& u0, std::array<double, 3> const& c,
                        std::array<double, 3> const& nrm) {
    Truth out;
    out.p = p0;
    out.u = u0;
    out.hMin = std::sqrt(p0[0] * p0[0] + p0[1] * p0[1] + p0[2] * p0[2]) - kEarthRadius_m;
    auto dist = [&](std::array<double, 3> const& q) {
      return (q[0] - c[0]) * nrm[0] + (q[1] - c[1]) * nrm[1] + (q[2] - c[2]) * nrm[2];
    };
    auto deriv = [](std::array<double, 3> const& q, std::array<double, 3> const& v,
                    std::array<double, 3>& dq, std::array<double, 3>& dv) {
      double const r = std::sqrt(q[0] * q[0] + q[1] * q[1] + q[2] * q[2]);
      double const k = refrDnDr(r - kEarthRadius_m) / refrIndex(r - kEarthRadius_m);
      double const rx = q[0] / r, ry = q[1] / r, rz = q[2] / r;
      double const ur = v[0] * rx + v[1] * ry + v[2] * rz;
      dq = v;
      dv = {k * (rx - ur * v[0]), k * (ry - ur * v[1]), k * (rz - ur * v[2])};
    };
    std::array<double, 3> q = p0, v = u0;
    double s = 0.0;
    double dPrev = dist(q);
    double hPrev = out.hMin;
    for (std::size_t it = 0; it < 3000000ULL; ++it) {
      std::array<double, 3> a1, b1, a2, b2, a3, b3, a4, b4, tq, tv;
      deriv(q, v, a1, b1);
      for (int i = 0; i < 3; ++i) { tq[i] = q[i] + 0.5 * kStepRef_m * a1[i]; tv[i] = v[i] + 0.5 * kStepRef_m * b1[i]; }
      deriv(tq, tv, a2, b2);
      for (int i = 0; i < 3; ++i) { tq[i] = q[i] + 0.5 * kStepRef_m * a2[i]; tv[i] = v[i] + 0.5 * kStepRef_m * b2[i]; }
      deriv(tq, tv, a3, b3);
      for (int i = 0; i < 3; ++i) { tq[i] = q[i] + kStepRef_m * a3[i]; tv[i] = v[i] + kStepRef_m * b3[i]; }
      deriv(tq, tv, a4, b4);
      for (int i = 0; i < 3; ++i) {
        q[i] += kStepRef_m / 6.0 * (a1[i] + 2.0 * a2[i] + 2.0 * a3[i] + a4[i]);
        v[i] += kStepRef_m / 6.0 * (b1[i] + 2.0 * b2[i] + 2.0 * b3[i] + b4[i]);
      }
      double const vn = std::sqrt(v[0] * v[0] + v[1] * v[1] + v[2] * v[2]);
      for (int i = 0; i < 3; ++i) v[i] /= vn;
      double const r = std::sqrt(q[0] * q[0] + q[1] * q[1] + q[2] * q[2]);
      double const h = r - kEarthRadius_m;
      out.hMin = std::min(out.hMin, h);
      if (h < -100.0) { out.why = "below sea level"; return out; }
      double const dh = h - hPrev;
      double const dt = (std::fabs(dh) > 1.0e-6)
                            ? std::fabs(tab.tauAt(h, row) - tab.tauAt(hPrev, row)) *
                                  kStepRef_m / std::fabs(dh)
                            : tab.alpha(0.5 * (h + hPrev), row) * kStepRef_m;
      out.tau += dt;
      out.optical += refrIndex(0.5 * (h + hPrev)) * kStepRef_m;
      s += kStepRef_m;
      double const dCur = dist(q);
      if (dPrev * dCur <= 0.0) {
        double const alpha = std::fabs(dPrev) / std::max(1e-300, std::fabs(dPrev) + std::fabs(dCur));
        out.ok = true;
        out.L = s - kStepRef_m + alpha * kStepRef_m;
        out.tau -= (1.0 - alpha) * dt;
        out.optical -= (1.0 - alpha) * refrIndex(0.5 * (h + hPrev)) * kStepRef_m;
        for (int i = 0; i < 3; ++i) out.p[i] = q[i] - (1.0 - alpha) * kStepRef_m * v[i];
        out.u = v;
        return out;
      }
      dPrev = dCur;
      hPrev = h;
      if (h > 100000.0) { out.why = "escaped"; return out; }
    }
    out.why = "step limit";
    return out;
  }

}  // namespace

TEST_CASE("Cherenkov plane tracer acceptance (telescope mode, 90 deg pointing)",
          "modules,cherenkov") {
  logging::set_level(logging::level::warn);
  Table const tab = loadTable();
  REQUIRE(tab.loaded());
  std::size_t const row = tab.rowOf(kLambda_nm);

  std::printf("\n[CherenkovPlaneTracerAcceptance] telescope at %.0f m, pointing zenith 90 deg, "
              "azimuth 0, dish r = %.0f m / %.0f m, lambda = %.0f nm\n",
              kTelescopeAltitude_m, kTelescopeRadius_m, kTelescopeRadiusWide_m, kLambda_nm);
  std::printf("  truth: RK4 ds = 1 m, plane stop, tau exact in altitude (no window)\n");
  std::printf("  telescope basis at zenith 90 deg: Z = +x (normal), X = +y, Y = +z (vertical)\n");

  // Telescope plane: point = telescope centre, normal = +x.  In-plane axes +y, +z.
  std::array<double, 3> const planePt{0.0, 0.0, kRdet};
  std::array<double, 3> const planeN{1.0, 0.0, 0.0};
  auto planeCoords = [&](std::array<double, 3> const& q, double& xg, double& yg) {
    xg = q[1] - planePt[1];
    yg = q[2] - planePt[2];
  };

  cherenkov::CherenkovProcess::HitRecorder const noRec{};
  // (a) absorption ON: needed because this tracer only accumulates tau when
  //     absorption is enabled; it then samples survival internally from a
  //     time-seeded thread-local RNG, so tau is taken from the first call that
  //     SURVIVES (the geometry and tau of a given ray are deterministic).
  cherenkov::CherenkovProcess const proc(
      1.0003, 399.0, 401.0, 1.0, kRdet, noRec, cherenkov::ProjectionMode::Telescope,
      std::shared_ptr<corsika::media::ShowerAxis const>{}, 0.0, 0.0, 0.0,
      planePt[0], planePt[1], planePt[2], kTelescopeRadius_m,
      std::function<std::pair<double, double>(double, double)>{refrFunc}, kEarthRadius_m,
      0.0 /*azimuth*/, M_PI / 2.0 /*zenith 90 deg*/, 0.0, 0.0, false /*dispersion*/,
      true /*curvature*/, tab.path, 0.0,
      std::shared_ptr<cherenkov::RefractiveIndexTable const>{}, false);
  // (b) absorption OFF: deterministic geometry probe for the large sweep sets.
  cherenkov::CherenkovProcess const geom(
      1.0003, 399.0, 401.0, 1.0, kRdet, noRec, cherenkov::ProjectionMode::Telescope,
      std::shared_ptr<corsika::media::ShowerAxis const>{}, 0.0, 0.0, 0.0,
      planePt[0], planePt[1], planePt[2], kTelescopeRadius_m,
      std::function<std::pair<double, double>(double, double)>{refrFunc}, kEarthRadius_m,
      0.0, M_PI / 2.0, 0.0, 0.0, false, true, std::string{}, 0.0,
      std::shared_ptr<cherenkov::RefractiveIndexTable const>{}, false);

  struct Row {
    double h{0.0}, d{0.0};
    double Lref{0.0}, Ltrc{0.0};
    double tauRef{0.0}, tauTrc{0.0};
    double eps{0.0};
    double xgRef{0.0}, ygRef{0.0}, xgTrc{0.0}, ygTrc{0.0};
    double offRef{0.0}, offTrc{0.0};
    double thetaArr{0.0};
    int calls{0};
    bool tauScored{false};
    bool ok{false};
    bool inDishRef{false}, inDishTrc{false};
    char const* status{""};
  };
  std::vector<Row> rows;

  double usSum = 0.0;
  int callCount = 0;

  for (double const hKm : kEmissions_km) {
    for (double const dKm : kDistances_km) {
      Row r;
      r.h = hKm * 1000.0;
      r.d = dKm * 1000.0;
      double const dPhi = r.d / kEarthRadius_m;
      double const rEm = kEarthRadius_m + r.h;
      std::array<double, 3> const p0{-rEm * std::sin(dPhi), 0.0, rEm * std::cos(dPhi)};
      double const chord = std::sqrt((planePt[0] - p0[0]) * (planePt[0] - p0[0]) +
                                     (planePt[1] - p0[1]) * (planePt[1] - p0[1]) +
                                     (planePt[2] - p0[2]) * (planePt[2] - p0[2]));
      std::array<double, 3> const u{(planePt[0] - p0[0]) / chord,
                                    (planePt[1] - p0[1]) / chord,
                                    (planePt[2] - p0[2]) / chord};
      Truth const tr = traceTruthPlane(tab, row, p0, u, planePt, planeN);
      if (!tr.ok) {
        r.status = tr.why;
        rows.push_back(r);
        continue;
      }
      r.Lref = tr.L;
      r.tauRef = tr.tau;
      planeCoords(tr.p, r.xgRef, r.ygRef);
      r.offRef = std::sqrt(r.xgRef * r.xgRef + r.ygRef * r.ygRef);
      r.thetaArr = std::acos(std::max(-1.0, std::min(1.0, -tr.u[2]))) * 180.0 / M_PI;
      r.inDishRef = r.offRef <= kTelescopeRadius_m;

      // Geometry + impact from the ABSORPTION-OFF instance: deterministic, one call.
      {
        double xi = 0.0, yi = 0.0, zi = 0.0, op = 0.0, gp = 0.0, tau = 0.0;
        double dhx = 0.0, dhy = 0.0, dhz = 0.0;  // arrival direction output
        auto const t0 = std::chrono::steady_clock::now();
        bool const ok = geom.rayTraceSphericalToPlane(
            p0[0], p0[1], p0[2], u[0], u[1], u[2], planePt[0], planePt[1], planePt[2],
            planeN[0], planeN[1], planeN[2], xi, yi, zi, op, gp, kLambda_nm, tau,
            dhx, dhy, dhz);
        auto const t1 = std::chrono::steady_clock::now();
        usSum += std::chrono::duration<double, std::micro>(t1 - t0).count();
        ++callCount;
        ++r.calls;
        if (ok) {
          r.ok = true;
          r.Ltrc = gp;
          std::array<double, 3> const qi{xi, yi, zi};
          planeCoords(qi, r.xgTrc, r.ygTrc);
          r.offTrc = std::sqrt(r.xgTrc * r.xgTrc + r.ygTrc * r.ygTrc);
          r.inDishTrc = r.offTrc <= kTelescopeRadius_m;
        }
      }
      if (!r.ok) {
        r.status = "tracer: no path";
        rows.push_back(r);
        continue;
      }
      // tau: this tracer only accumulates it when absorption is enabled, and it then
      // samples survival internally from a time-seeded thread-local RNG.  Retry until
      // a call SURVIVES (the geometry and tau of a given ray are deterministic), and
      // score it only where the truth is thick enough for an absolute |dT| gate.
      double const Tref = std::exp(-r.tauRef);
      if (Tref >= kEpsPass) {
        int const maxCalls = std::min(400, std::max(1, static_cast<int>(2.0 / Tref)));
        for (int k = 0; k < maxCalls; ++k) {
          double xi = 0.0, yi = 0.0, zi = 0.0, op = 0.0, gp = 0.0, tau = 0.0;
          double dhx = 0.0, dhy = 0.0, dhz = 0.0;  // arrival direction output
          auto const t0 = std::chrono::steady_clock::now();
          bool const ok = proc.rayTraceSphericalToPlane(
              p0[0], p0[1], p0[2], u[0], u[1], u[2], planePt[0], planePt[1], planePt[2],
              planeN[0], planeN[1], planeN[2], xi, yi, zi, op, gp, kLambda_nm, tau,
              dhx, dhy, dhz);
          auto const t1 = std::chrono::steady_clock::now();
          usSum += std::chrono::duration<double, std::micro>(t1 - t0).count();
          ++callCount;
          ++r.calls;
          if (ok) {
            r.tauTrc = tau;
            r.tauScored = true;
            break;
          }
        }
      }
      if (r.tauScored) {
        double const Ttrc = std::exp(-r.tauTrc);
        r.eps = (Tref >= kEpsPass) ? std::fabs(Ttrc - Tref) / Tref : std::fabs(Ttrc - Tref);
        r.status = "ok";
      } else {
        r.eps = std::numeric_limits<double>::quiet_NaN();
        r.status = "geometry ok, tau not scored (T_ref < 1e-2)";
      }
      rows.push_back(r);
    }
  }

  // ------------------------------------------------------------- report
  std::printf("\n  set A: forward/aim construction, %zu pairs (absorption on, tau scored)\n",
              rows.size());
  std::printf("  %7s %7s %8s %10s %10s %10s %10s %9s %9s %9s %6s\n", "h_em", "d_km",
              "arr_deg", "L_ref", "L_tracer", "dL/L", "y_off_ref", "y_off_trc", "eps", "tau_ref", "");
  int noPath = 0, fovTotal = 0, fovPass = 0, fovFlag = 0, fovFail = 0, dishBad = 0, guard = 0;
  double worstEps = 0.0, worstEpsH = 0.0, worstEpsD = 0.0;
  double maxDL = 0.0, maxImpact = 0.0, worstTauRel = 0.0;
  double worstImpactH = 0.0, worstImpactD = 0.0;
  for (auto const& r : rows) {
    if (!r.ok) { if (r.Lref > 0.0) ++noPath; std::printf("  %7.0f %7.0f %8.3f %10s %10s %10s %10s %9s %9s %9s %s\n", r.h, r.d / 1000.0, r.thetaArr, "-", "-", "-", "-", "-", "-", "-", r.status); continue; }
    double const dl = (r.Lref > 0.0) ? (r.Ltrc - r.Lref) / r.Lref : 0.0;
    maxDL = std::max(maxDL, std::fabs(dl));
    if (!std::isfinite(r.eps)) {
      std::printf("  %7.0f %7.0f %8.3f %10.2f %10.2f %10.2e %10.2f %9.2f %9s %9.4f %s\n", r.h,
                  r.d / 1000.0, r.thetaArr, r.Lref, r.Ltrc, dl, r.ygRef, r.ygTrc, "n/a", r.tauRef,
                  r.status);
      bool const inFov = std::fabs(r.thetaArr - 90.0) <= kFovHalf_deg;
      if (inFov) ++fovTotal;
      if (r.inDishRef != r.inDishTrc) {
        if (std::fabs(r.offRef - kTelescopeRadius_m) <= 0.5 ||
            std::fabs(r.offRef - kTelescopeRadiusWide_m) <= 0.5) ++guard;
        else ++dishBad;
      }
      continue;
    }
    double const dimp = std::sqrt((r.xgTrc - r.xgRef) * (r.xgTrc - r.xgRef) +
                                  (r.ygTrc - r.ygRef) * (r.ygTrc - r.ygRef));
    if (dimp > maxImpact) { maxImpact = dimp; worstImpactH = r.h; worstImpactD = r.d; }
    if (r.tauScored && r.tauRef > 1.0e-9)
      worstTauRel = std::max(worstTauRel, std::fabs(r.tauTrc - r.tauRef) / r.tauRef);
    std::printf("  %7.0f %7.0f %8.3f %10.2f %10.2f %10.2e %10.2f %9.2f %9.2e %9.4f %s\n",
                r.h, r.d / 1000.0, r.thetaArr, r.Lref, r.Ltrc, dl, r.ygRef, r.ygTrc, r.eps,
                r.tauRef, r.inDishRef != r.inDishTrc ? "DISH-MISMATCH" : "");
    bool const inFov = std::fabs(r.thetaArr - 90.0) <= kFovHalf_deg;
    if (inFov) {
      ++fovTotal;
      if (r.eps <= kEpsPass) ++fovPass;
      else if (r.eps <= kEpsAccept) ++fovFlag;
      else ++fovFail;
    }
    if (r.eps > worstEps) { worstEps = r.eps; worstEpsH = r.h; worstEpsD = r.d / 1000.0; }
    if (r.inDishRef != r.inDishTrc) {
      if (std::fabs(r.offRef - kTelescopeRadius_m) <= 0.5 ||
          std::fabs(r.offRef - kTelescopeRadiusWide_m) <= 0.5) ++guard;
      else ++dishBad;
    }
  }
  std::printf("    no path: %d | in-FoV %d: pass %d flagged %d fail %d | worst eps %.3e at %.0f m / "
              "%.0f km\n",
              noPath, fovTotal, fovPass, fovFlag, fovFail, worstEps, worstEpsH, worstEpsD);
  std::printf("    max |dL|/L = %.3e   max impact error = %.3e m (at %.0f m / %.0f km)   "
              "max |d tau|/tau = %.3e\n",
              maxDL, maxImpact, worstImpactH, worstImpactD / 1000.0, worstTauRel);
  std::printf("    dish verdict mismatches (r = %.0f m): %d (guard band 0.5 m: %d)\n",
              kTelescopeRadius_m, dishBad, guard);
  std::printf("    cost: %.1f us per call over %d calls\n",
              callCount > 0 ? usSum / callCount : 0.0, callCount);

  // ------------------------------------ n = 1 probe: analytic plane crossing
  std::printf("\n  diagnostic: n = 1 straight-ray probe (analytic plane crossing)\n");
  double worstOne = 0.0;
  {
    auto const refrOne = [](double, double) { return std::pair<double, double>{1.0, 1.0}; };
    cherenkov::CherenkovProcess const one(
        1.0, 399.0, 401.0, 1.0, kRdet, noRec, cherenkov::ProjectionMode::Telescope,
        std::shared_ptr<corsika::media::ShowerAxis const>{}, 0.0, 0.0, 0.0, planePt[0],
        planePt[1], planePt[2], kTelescopeRadius_m,
        std::function<std::pair<double, double>(double, double)>{refrOne}, kEarthRadius_m, 0.0,
        M_PI / 2.0, 0.0, 0.0, false, true, std::string{}, 0.0,
        std::shared_ptr<cherenkov::RefractiveIndexTable const>{}, false);
    std::printf("  %7s %7s %12s %12s %10s %14s\n", "h_em", "d_km", "t_analytic", "L_tracer",
                "dL/L", "|P_end-P_ref|");
    for (double const hKm : {2.0, 3.1, 5.0, 10.0, 20.0}) {
      for (double const dKm : {10.0, 100.0, 200.0}) {
        double const h = hKm * 1000.0, d = dKm * 1000.0;
        double const dPhi = d / kEarthRadius_m;
        double const rEm = kEarthRadius_m + h;
        std::array<double, 3> const p0{-rEm * std::sin(dPhi), 0.0, rEm * std::cos(dPhi)};
        double const chord = std::sqrt((planePt[0] - p0[0]) * (planePt[0] - p0[0]) +
                                       (planePt[2] - p0[2]) * (planePt[2] - p0[2]));
        std::array<double, 3> const u{(planePt[0] - p0[0]) / chord, 0.0,
                                      (planePt[2] - p0[2]) / chord};
        double const den = u[0] * planeN[0] + u[1] * planeN[1] + u[2] * planeN[2];
        double const num = (planePt[0] - p0[0]) * planeN[0] + (planePt[1] - p0[1]) * planeN[1] +
                           (planePt[2] - p0[2]) * planeN[2];
        double const tAna = num / den;
        double xi = 0.0, yi = 0.0, zi = 0.0, op = 0.0, gp = 0.0, tau = 0.0;
        double dhx = 0.0, dhy = 0.0, dhz = 0.0;  // arrival direction output
        bool const ok = one.rayTraceSphericalToPlane(p0[0], p0[1], p0[2], u[0], u[1], u[2],
                                                     planePt[0], planePt[1], planePt[2], planeN[0],
                                                     planeN[1], planeN[2], xi, yi, zi, op, gp,
                                                     kLambda_nm, tau, dhx, dhy, dhz);
        double const miss = std::sqrt((xi - (p0[0] + tAna * u[0])) * (xi - (p0[0] + tAna * u[0])) +
                                      (yi - (p0[1] + tAna * u[1])) * (yi - (p0[1] + tAna * u[1])) +
                                      (zi - (p0[2] + tAna * u[2])) * (zi - (p0[2] + tAna * u[2])));
        double const dl = (gp - tAna) / tAna;
        worstOne = std::max(worstOne, std::fabs(dl));
        std::printf("  %7.0f %7.0f %12.3f %12.3f %10.2e %14.2e %s\n", h, dKm, tAna, gp, dl, miss,
                    ok ? "ok" : "no path");
      }
    }
    std::printf("  worst |dL|/L with n = 1: %.3e (analytic answer is 0)\n", worstOne);
  }
  CHECK(worstOne <= 1.0e-9);

  // ------------------- set B: continuous sweep of the aim through 90 deg ----
  // A spurious reflection / branch switch hides between grid points; sweep the
  // aim in 0.5 deg steps across the pointing direction and watch for a jump.
  std::printf("\n  set B: aim sweep through the pointing direction (geometry only, absorption "
              "off)\n");
  std::printf("  %7s %8s %10s %10s %10s %10s\n", "h_em", "aim_deg", "L_ref", "L_tracer",
              "dL/L", "dL jump");
  double sweepMaxDL = 0.0, sweepMaxJump = 0.0;
  for (double const hKm : {0.5, 3.0, 10.0}) {
    double prevL = 0.0, prevLtrc = 0.0;
    for (int k = -10; k <= 10; ++k) {
      double const aimDeg = 0.5 * k;
      double const aim = aimDeg * M_PI / 180.0;
      double const h = hKm * 1000.0, d = 50000.0;
      double const dPhi = d / kEarthRadius_m;
      double const rEm = kEarthRadius_m + h;
      std::array<double, 3> const p0{-rEm * std::sin(dPhi), 0.0, rEm * std::cos(dPhi)};
      double const chord = std::sqrt((planePt[0] - p0[0]) * (planePt[0] - p0[0]) +
                                     (planePt[2] - p0[2]) * (planePt[2] - p0[2]));
      double const ux0 = (planePt[0] - p0[0]) / chord;
      double const uz0 = (planePt[2] - p0[2]) / chord;
      std::array<double, 3> const u{ux0 * std::cos(aim) + uz0 * std::sin(aim), 0.0,
                                    -ux0 * std::sin(aim) + uz0 * std::cos(aim)};
      Truth const tr = traceTruthPlane(tab, row, p0, u, planePt, planeN);
      double xi = 0.0, yi = 0.0, zi = 0.0, op = 0.0, gp = 0.0, tau = 0.0;
      double dhx = 0.0, dhy = 0.0, dhz = 0.0;  // arrival direction output
      bool const ok = geom.rayTraceSphericalToPlane(p0[0], p0[1], p0[2], u[0], u[1], u[2],
                                                    planePt[0], planePt[1], planePt[2], planeN[0],
                                                    planeN[1], planeN[2], xi, yi, zi, op, gp,
                                                    kLambda_nm, tau, dhx, dhy, dhz);
      if (!tr.ok || !ok) {
        std::printf("  %7.0f %8.2f %10s %10s %10s %10s  (truth %s / tracer %s)\n", hKm * 1000.0,
                    aimDeg, "-", "-", "-", "-", tr.ok ? "ok" : tr.why, ok ? "ok" : "no path");
        prevL = 0.0;
        prevLtrc = 0.0;
        continue;
      }
      double const dl = (tr.L > 0.0) ? (gp - tr.L) / tr.L : 0.0;
      sweepMaxDL = std::max(sweepMaxDL, std::fabs(dl));
      double jump = 0.0;
      if (prevL > 0.0) {
        jump = std::fabs((gp - prevLtrc) - (tr.L - prevL)) / tr.L;
        sweepMaxJump = std::max(sweepMaxJump, jump);
      }
      std::printf("  %7.0f %8.2f %10.2f %10.2f %10.2e %10.2e\n", hKm * 1000.0, aimDeg, tr.L, gp,
                  dl, jump);
      prevL = tr.L;
      prevLtrc = gp;
    }
  }
  std::printf("    sweep: max |dL|/L = %.3e   max step-to-step jump = %.3e\n", sweepMaxDL,
              sweepMaxJump);

  // ------------------- set C: off-plane azimuths (exercise the 3-D frame) ---
  std::printf("\n  set C: emission azimuth 37 deg and 137 deg off the telescope plane\n");
  std::printf("  %7s %7s %8s %10s %10s %10s %9s\n", "h_em", "d_km", "az_deg", "L_ref", "L_tracer",
              "dL/L", "x_off");
  double azMaxDL = 0.0, azMaxImpact = 0.0;
  int azBad = 0;
  for (double const azDeg : {37.0, 137.0}) {
    double const az = azDeg * M_PI / 180.0;
    for (double const hKm : {0.5, 3.1, 20.0}) {
      for (double const dKm : {10.0, 50.0, 200.0}) {
        double const h = hKm * 1000.0, d = dKm * 1000.0;
        double const dPhi = d / kEarthRadius_m;
        double const rEm = kEarthRadius_m + h;
        std::array<double, 3> const p0{-rEm * std::sin(dPhi) * std::cos(az),
                                       -rEm * std::sin(dPhi) * std::sin(az),
                                       rEm * std::cos(dPhi)};
        double const chord = std::sqrt((planePt[0] - p0[0]) * (planePt[0] - p0[0]) +
                                       (planePt[1] - p0[1]) * (planePt[1] - p0[1]) +
                                       (planePt[2] - p0[2]) * (planePt[2] - p0[2]));
        std::array<double, 3> const u{(planePt[0] - p0[0]) / chord, (planePt[1] - p0[1]) / chord,
                                      (planePt[2] - p0[2]) / chord};
        Truth const tr = traceTruthPlane(tab, row, p0, u, planePt, planeN);
        double xi = 0.0, yi = 0.0, zi = 0.0, op = 0.0, gp = 0.0, tau = 0.0;
        double dhx = 0.0, dhy = 0.0, dhz = 0.0;  // arrival direction output
        bool const ok = geom.rayTraceSphericalToPlane(p0[0], p0[1], p0[2], u[0], u[1], u[2],
                                                      planePt[0], planePt[1], planePt[2],
                                                      planeN[0], planeN[1], planeN[2], xi, yi, zi,
                                                      op, gp, kLambda_nm, tau, dhx, dhy, dhz);
        if (!tr.ok || !ok) {
          ++azBad;
          std::printf("  %7.0f %7.0f %8.0f %10s %10s %10s %9s  (truth %s / tracer %s)\n", h, dKm,
                      azDeg, "-", "-", "-", "-", tr.ok ? "ok" : tr.why, ok ? "ok" : "no path");
          continue;
        }
        double const dl = (tr.L > 0.0) ? (gp - tr.L) / tr.L : 0.0;
        double const dimp = std::sqrt((xi - tr.p[0]) * (xi - tr.p[0]) +
                                      (yi - tr.p[1]) * (yi - tr.p[1]) +
                                      (zi - tr.p[2]) * (zi - tr.p[2]));
        azMaxDL = std::max(azMaxDL, std::fabs(dl));
        azMaxImpact = std::max(azMaxImpact, dimp);
        std::printf("  %7.0f %7.0f %8.0f %10.2f %10.2f %10.2e %9.2f\n", h, dKm, azDeg, tr.L, gp, dl,
                    dimp);
      }
    }
  }
  std::printf("    off-plane: max |dL|/L = %.3e   max impact error = %.2f m   failures = %d\n",
              azMaxDL, azMaxImpact, azBad);

  // ------------------------------------------------------------ assertions
  CHECK(noPath == 0);
  CHECK(fovFail == 0);
  CHECK(dishBad == 0);
  // Phase 1 gates.  Measured after the stage-local-kappa RK4 + Hermite closure:
  //   max |dL|/L            = 1.701e-12
  //   max impact error      = 6.184e-07 m
  //   max step-to-step jump = 3.231e-11
  // Before, the same set gave 4.117e-07 / 3.695e-01 m / 4.819e-08, i.e. the impact
  // error was 370x above the 1 mm target because the bending integrand froze n'/n at
  // the step start (first order in ds/H) and the plane crossing was interpolated
  // linearly along the chord.  The gates below are set 1e3-1e6 above the measurement
  // so that they test the physics, not the platform.
  CHECK(maxDL <= 1.0e-9);
  CHECK(maxImpact <= 1.0e-3);
  CHECK(sweepMaxJump <= 1.0e-9);
  CHECK(azBad == 0);
}

// ============================================================================
// Fast path (2g-h2m): the curved-ray TABLE in Telescope mode, with the optical
// depth tabulated inside the same lookup.  Only the cells the table can serve
// (emission above the telescope, downgoing arrival) are exercised; the rest is
// the documented fallback (EmissionBelowObs / Upgoing).
// ============================================================================
TEST_CASE("Cherenkov curved-ray table in telescope mode (fast path)", "modules,cherenkov") {
  logging::set_level(logging::level::warn);
  Table const tab = loadTable();
  REQUIRE(tab.loaded());
  std::size_t const row = tab.rowOf(kLambda_nm);

  // Refractive-index table from the same analytic profile, 0..130 km on 100 m.
  std::vector<double> altKm, lnN;
  for (double h = 0.0; h <= 130000.0; h += 100.0) {
    altKm.push_back(h / 1000.0);
    lnN.push_back(std::log(kRefrN0) - h / kRefrH_m);
  }
  auto const ri = std::make_shared<cherenkov::RefractiveIndexTable>(altKm, lnN, kEarthRadius_m);
  REQUIRE(ri->valid());

  std::array<double, 3> const planePt{0.0, 0.0, kRdet};
  std::array<double, 3> const planeN{1.0, 0.0, 0.0};
  cherenkov::CherenkovProcess::HitRecorder const noRec{};
  cherenkov::CherenkovProcess const proc(
      1.0003, 399.0, 401.0, 1.0, kRdet, noRec, cherenkov::ProjectionMode::Telescope,
      std::shared_ptr<corsika::media::ShowerAxis const>{}, 0.0, 0.0, 0.0, planePt[0], planePt[1],
      planePt[2], kTelescopeRadius_m,
      std::function<std::pair<double, double>(double, double)>{refrFunc}, kEarthRadius_m, 0.0,
      M_PI / 2.0, 0.0, 0.0, false /*dispersion*/, true /*curvature*/, tab.path, 0.0, ri,
      true /*enableCurvedTable*/);

  std::printf("\n[fast path] curved-ray table in Telescope mode, 90 deg pointing\n");
  std::printf("  %7s %7s %10s %10s %9s %9s %10s %10s %4s %s\n", "h_em", "d_km", "L_table",
              "L_truth", "dL/L", "impact_m", "tau_tab", "tau_ref", "tau_", "path");

  int hits = 0, fallbacks = 0;
  int hitsBelow = 0, fallbacksBelow = 0, contFail = 0, legacyDrop = 0;
  double maxDL = 0.0, maxImpact = 0.0, maxTauRel = 0.0, worstEps = 0.0;
  double maxDLBelow = 0.0, maxImpactBelow = 0.0, maxTauRelBelow = 0.0, worstEpsBelow = 0.0;
  double usLookup = 0.0, usBelow = 0.0;
  std::vector<double> usAll;
  std::size_t const nCells = sizeof(kDistances_km) / sizeof(double);
  // 0.5 / 2.0 / 2.9 km are BELOW the 3000 m telescope: those photons rise to it and
  // are served by the inward block.  3.1 / 5 / 10 / 20 km are the downward cells.
  for (double const hKm : {0.5, 2.0, 2.9, 3.1, 5.0, 10.0, 20.0}) {
    bool const below = hKm * 1000.0 < kRdet - kEarthRadius_m;
    for (std::size_t kd = 0; kd < nCells; ++kd) {
      double const dKm = kDistances_km[kd];
      double const h = hKm * 1000.0, d = dKm * 1000.0;
      double const dPhi = d / kEarthRadius_m;
      double const rEm = kEarthRadius_m + h;
      std::array<double, 3> const p0{-rEm * std::sin(dPhi), 0.0, rEm * std::cos(dPhi)};
      double const chord = std::sqrt((planePt[0] - p0[0]) * (planePt[0] - p0[0]) +
                                     (planePt[2] - p0[2]) * (planePt[2] - p0[2]));
      std::array<double, 3> const u{(planePt[0] - p0[0]) / chord, 0.0,
                                    (planePt[2] - p0[2]) / chord};
      Truth const tr = traceTruthPlane(tab, row, p0, u, planePt, planeN);
      if (!tr.ok) continue;
      double xg = 0.0, yg = 0.0, zg = 0.0, op = 0.0, gp = 0.0, tau = 0.0;
      bool usedTable = false;
      // Wave 2c attribution (Step A): which source answered this row's tau.  The two
      // counters live on the process, so a before/after delta names the source per row
      // without any new API and without trusting the printed aggregate.
      auto const stBefore = proc.curvedTableStats();
      auto const t0 = std::chrono::steady_clock::now();
      bool const hit = proc.traceCurvedGround(p0[0], p0[1], p0[2], u[0], u[1], u[2], kLambda_nm, xg,
                                              yg, zg, op, gp, tau, usedTable);
      auto const t1 = std::chrono::steady_clock::now();
      auto const stAfter = proc.curvedTableStats();
      char const* tauSrc = (stAfter.absTableTau > stBefore.absTableTau)     ? "abs"
                           : (stAfter.absFallbackTau > stBefore.absFallbackTau) ? "chrd"
                                                                              : "-";
      double const us = std::chrono::duration<double, std::micro>(t1 - t0).count();
      if (!hit) {
        // Two very different outcomes.  usedTable=true means the TABLE found the
        // sphere crossing and the plane continuation failed: that is a tracer defect
        // and must be zero.  usedTable=false means the lookup rejected the photon
        // (documented: descending-emission branch or inside the apparent horizon) and
        // the LEGACY plane tracer took over, which samples survival itself -- with
        // tau = 4..22 on these cells it mostly absorbs the photon, which is a
        // legitimate outcome, not a missing path.
        if (usedTable) {
          ++contFail;
          std::printf("  %7.0f %7.0f %10s %10.2f %9s %9s %10s %10.4f %4s  TABLE HIT, NO PLANE%s\n",
                      h, dKm, "-", tr.L, "-", "-", "-", tr.tau, tauSrc,
                      below ? " (BELOW)" : "");
        } else {
          ++legacyDrop;
          std::printf("  %7.0f %7.0f %10s %10.2f %9s %9s %10s %10.4f %4s  legacy drop (table "
                      "rejected)%s\n",
                      h, dKm, "-", tr.L, "-", "-", "-", tr.tau, tauSrc,
                      below ? " (BELOW)" : "");
        }
        continue;
      }
      (usedTable ? hits : fallbacks)++;
      if (below) (usedTable ? hitsBelow : fallbacksBelow)++;
      if (usedTable) usLookup += us;
      if (usedTable && below) usBelow += us;
      if (usedTable) usAll.push_back(us);
      double const dl = (tr.L > 0.0) ? (gp - tr.L) / tr.L : 0.0;
      double const dimp = std::sqrt((xg - tr.p[0]) * (xg - tr.p[0]) +
                                    (yg - tr.p[1]) * (yg - tr.p[1]) +
                                    (zg - tr.p[2]) * (zg - tr.p[2]));
      maxDL = std::max(maxDL, std::fabs(dl));
      maxImpact = std::max(maxImpact, dimp);
      double const Tref = std::exp(-tr.tau);
      double const Ttab = std::exp(-tau);
      double const eps = (Tref >= kEpsPass) ? std::fabs(Ttab - Tref) / Tref : std::fabs(Ttab - Tref);
      if (tr.tau > 1.0e-9) maxTauRel = std::max(maxTauRel, std::fabs(tau - tr.tau) / tr.tau);
      worstEps = std::max(worstEps, eps);
      if (below && usedTable) {
        maxDLBelow = std::max(maxDLBelow, std::fabs(dl));
        maxImpactBelow = std::max(maxImpactBelow, dimp);
        if (tr.tau > 1.0e-9)
          maxTauRelBelow = std::max(maxTauRelBelow, std::fabs(tau - tr.tau) / tr.tau);
        worstEpsBelow = std::max(worstEpsBelow, eps);
      }
      std::printf("  %7.0f %7.0f %10.1f %10.1f %9.1e %9.2f %10.4f %10.4f %4s %s%s  %8.2f us\n", h,
                  dKm, gp, tr.L, dl, dimp, tau, tr.tau, tauSrc, usedTable ? "table" : "fallback",
                  below ? " (BELOW)" : "", us);
    }
  }
  {
    auto const st = proc.curvedTableStats();
    std::printf("    table: available=%d attempted=%d hits=%zu bypassed=%zu lookups=%zu "
                "legacyOK=%zu legacyFail=%zu reason='%s'\n",
                st.tableAvailable ? 1 : 0, st.tableAttempted ? 1 : 0, st.hits, st.bypassed,
                st.attempted, st.legacyFallbackSucceeded, st.legacyFallbackFailed,
                st.unavailableReason.c_str());
    std::printf("    gate: passed=%zu rejected=%zu   table hits above=%zu below=%zu\n",
                st.gatePassed, st.gateRejected, st.tableHitAbove, st.tableHitBelow);
    std::printf("    tau source: absorption table=%zu   exact chord (last resort)=%zu   "
                "missing (no abs table)=%zu\n",
                st.absTableTau, st.absFallbackTau, st.tauMissing);
    // Step A: attribute every ray the absorption table refused.  The buffer holds the
    // last 32 rejections in call order, so these ARE the acceptance set's rejects.
    auto const rej = proc.absorptionRejections();
    std::printf("    absorption-table rejections recorded: %zu\n", rej.size());
    for (std::size_t i = 0; i < rej.size() && i < 32; ++i) {
      std::printf("    abs-reject[%zu]: hA=%7.0f hB=%7.0f xi=%.7f mu=%.3e lam=%.0f  %s\n", i,
                  rej[i].hA, rej[i].hB, rej[i].xi,
                  std::sqrt(std::max(0.0, 1.0 - rej[i].xi * rej[i].xi)), rej[i].lambdaNm,
                  cherenkov::CurvedAbsorptionTable::statusName(rej[i].status));
    }
    for (int k = 0; k < 9; ++k) {
      if (st.rejected[k] > 0) {
        std::printf("    rejected[%d] = %zu\n", k, st.rejected[k]);
      }
    }
  }
  std::printf("    table hits %d, fallbacks %d\n", hits, fallbacks);
  std::printf("    below-observation rows (inward block): table %d, fallback %d, continuation "
              "failures %d, legacy drops %d\n",
              hitsBelow, fallbacksBelow, contFail, legacyDrop);
  std::printf("    max |dL|/L = %.3e   max impact error = %.2f m   max |dtau|/tau = %.3e   "
              "worst eps = %.3e\n",
              maxDL, maxImpact, maxTauRel, worstEps);
  std::printf("    below: max |dL|/L = %.3e   max impact = %.2f m   max |dtau|/tau = %.3e   "
              "worst eps = %.3e\n",
              maxDLBelow, maxImpactBelow, maxTauRelBelow, worstEpsBelow);
  // The first lookup carries the one-time table build (~40 s); report the median of
  // the whole route (table lookup + the short plane continuation) instead of a mean,
  // which a single outlier would dominate.
  std::sort(usAll.begin(), usAll.end());
  double const usMed = usAll.empty() ? 0.0 : usAll[usAll.size() / 2];
  double const usP90 = usAll.empty() ? 0.0 : usAll[(usAll.size() * 9) / 10];
  std::printf("    table-route cost: median %.0f ns, p90 %.0f ns, max %.0f ns over %zu lookups "
              "(mean %.0f) -- the first one builds the table (~40 s)\n",
              usMed * 1.0e3, usP90 * 1.0e3, usAll.empty() ? 0.0 : usAll.back() * 1.0e3,
              usAll.size(), usAll.empty() ? 0.0 : 1.0e3 * usLookup / double(usAll.size()));
  CHECK(hits > 0);
  CHECK(hitsBelow > 0);
  CHECK(contFail == 0);
  CHECK(maxDL <= 1.0e-3);
  CHECK(maxImpact <= 1.0);
  CHECK(maxTauRel <= 5.0e-2);
  CHECK(maxDLBelow <= 1.0e-3);
  CHECK(maxImpactBelow <= 1.0);
  CHECK(maxTauRelBelow <= 5.0e-2);
}

// ============================================================================
// 2g-h2n regression: the table's DISPERSION reconstruction (f_phase != 1).
//
// Every set above traces with refrFunc() = {n, n}, i.e. f_phase = f_group = 1, and the
// table is exact there -- which is exactly why the defect below survived the whole
// acceptance suite.  Production does not work at f = 1: --cherenkov-wavelength-range
// gives each photon its own f_phase = 0.967 + 0.033*(400/lambda)^2.5 (0.975..1.035 over
// 300-700 nm), and the OUTWARD block of the build filled only Lref[0]/Dref[0], leaving
// the four off-centre dispersion nodes with a zero reference.  Each stored delta then
// came out as (d_k - d_0) + vacuum reference instead of (d_k - d_0), and since the four
// off-centre Lagrange weights sum to (1 - L_0(t)) -- not zero -- the lookup added
//
//     d(f) += (1 - L_0(t)) * vacuumD(h, mu),   L(f) += (1 - L_0(t)) * vacuumL(h, mu),
//
// with t = (f - 1)/f_eps.  That term vanishes at f = 1 and grows with |f - 1|; because
// vacuumD is the ARC it is proportional to the photon's off-axis distance, so on the
// production E1e7_zen30 configuration it appeared as a pure anisotropic magnification of
// the telescope image -- "the table's impact is scaled by 0.73 in the tilt coordinate
// while x is exact" (diagnostics/b_table/README.md 26.2) -- with |dimpact| p50 7.3 m,
// p90 52 m, max 131 m.
//
// The referee is the plane tracer launched from the SAME emission state: it shares no
// table code with the lookup, and it is what --disable-cherenkov-curved-table runs.
// Only rows the table actually answers (usedTable) are compared: a fallback row runs the
// referee's own code and would pass vacuously.
// ============================================================================
TEST_CASE("curved-ray table dispersion: impact vs plane tracer at f_phase != 1",
          "modules,cherenkov") {
  logging::set_level(logging::level::warn);
  Table const tab = loadTable();
  REQUIRE(tab.loaded());

  std::vector<double> altKm, lnN;
  for (double h = 0.0; h <= 130000.0; h += 100.0) {
    altKm.push_back(h / 1000.0);
    lnN.push_back(std::log(kRefrN0) - h / kRefrH_m);
  }
  auto const ri = std::make_shared<cherenkov::RefractiveIndexTable>(altKm, lnN, kEarthRadius_m);
  REQUIRE(ri->valid());

  // The application's dispersive index (muon_cherenkov_3d): n_phase = 1 + (n-1) * f_phase.
  auto const refrFuncDisp = [](double h_m, double lambdaNm) -> std::pair<double, double> {
    double const nm1 = refrIndex(h_m) - 1.0;
    double const ratio = (lambdaNm > 0.0) ? 400.0 / lambdaNm : 1.0;
    double const fp = 0.967 + 0.033 * std::pow(ratio, 2.5);
    double const fg = 0.967 + 0.1155 * std::pow(ratio, 2.5);
    return {1.0 + nm1 * fp, 1.0 + nm1 * fg};
  };

  // 30 deg telescope pointing, azimuth 270: the production geometry.  The plane through
  // the dish is secant, so the sphere impact and the plane crossing separate by
  // ~0.5 * (off-axis distance), which is what makes an arc error visible in x/y.
  std::array<double, 3> const planePt{0.0, 0.0, kRdet};
  double const tilt = 30.0 * M_PI / 180.0;
  std::array<double, 3> const planeN{0.0, -std::sin(tilt), -std::cos(tilt)};
  std::array<double, 3> const planeX{1.0, 0.0, 0.0};  // in-plane, perpendicular to the tilt
  std::array<double, 3> const planeY{planeN[1] * planeX[2] - planeN[2] * planeX[1],
                                     planeN[2] * planeX[0] - planeN[0] * planeX[2],
                                     planeN[0] * planeX[1] - planeN[1] * planeX[0]};
  auto planeCoords = [&](std::array<double, 3> const& q, double& px, double& py) {
    px = (q[0] - planePt[0]) * planeX[0] + (q[1] - planePt[1]) * planeX[1] +
         (q[2] - planePt[2]) * planeX[2];
    py = (q[0] - planePt[0]) * planeY[0] + (q[1] - planePt[1]) * planeY[1] +
         (q[2] - planePt[2]) * planeY[2];
  };

  cherenkov::CherenkovProcess::HitRecorder const noRec{};
  auto const makeProc = [&](bool dispersion) {
    return cherenkov::CherenkovProcess(
        1.0003, 399.0, 401.0, 1.0, kRdet, noRec, cherenkov::ProjectionMode::Telescope,
        std::shared_ptr<corsika::media::ShowerAxis const>{}, 0.0, 0.0, 0.0, planePt[0],
        planePt[1], planePt[2], kTelescopeRadiusWide_m,
        dispersion ? std::function<std::pair<double, double>(double, double)>{refrFuncDisp}
                   : std::function<std::pair<double, double>(double, double)>{refrFunc},
        kEarthRadius_m, 270.0 * M_PI / 180.0, tilt, 0.0, 0.0, dispersion /*enableDispersion*/,
        true /*curvature*/, tab.path, 0.0, ri, true /*enableCurvedTable*/);
  };
  cherenkov::CherenkovProcess const dispProc = makeProc(true);
  cherenkov::CherenkovProcess const ctrlProc = makeProc(false);

  std::printf("\n[dispersion] curved-ray table vs plane tracer, f_phase != 1, "
              "30 deg pointing, off-axis emission\n");
  std::printf("  %7s %8s %7s %9s %10s %10s %12s %10s\n", "lam_nm", "f_phase", "h_km", "y_emit_m",
              "d_x_m", "d_tilt_m", "d_impact_m", "dL/L");

  struct Sweep {
    cherenkov::CherenkovProcess const& proc;
    char const* name;
  };
  for (Sweep const sw : {Sweep{dispProc, "disp"}, Sweep{ctrlProc, "ctrl"}}) {
    double maxImpact = 0.0, maxTilt = 0.0, maxX = 0.0, maxDL = 0.0, worstTiltRatio = 0.0;
    int tableRows = 0, fallbackRows = 0, missing = 0;
    for (double const lam : {300.0, 350.0, 400.0, 450.0, 500.0, 600.0, 700.0}) {
      double const fPhase = 0.967 + 0.033 * std::pow(400.0 / lam, 2.5);
      for (double const hKm : {4.0, 8.0, 15.0, 25.0, 30.0}) {
        double const rEm = kEarthRadius_m + hKm * 1000.0;
        // Emission placed so the photon lands within ~1 km of the dish axis: the
        // production population (emitted 0.5..15 km off-axis, arriving near the axis).  A
        // photon landing far off-axis meets the secant plane kilometres BELOW the
        // observation level, where the plane tracer refuses (below sea level) and the table
        // is not eligible -- only this family can be compared at all.
        double const hAbove = hKm * 1000.0 - kTelescopeAltitude_m;
        for (double const eps : {0.0, 30.0, 100.0, 300.0, 1000.0, -300.0, -1000.0}) {
          double const y0 = eps + std::tan(tilt) * hAbove;  // 0.577 * hAbove of lateral travel
          double const z0 = std::sqrt(std::max(0.0, rEm * rEm - y0 * y0));
          std::array<double, 3> const p0{0.0, y0, z0};
          std::array<double, 3> const rh{0.0, y0 / rEm, z0 / rEm};
          std::array<double, 3> const th{0.0, -z0 / rEm, y0 / rEm};  // in-plane, toward -y
          // 30 deg off the INWARD radial: the production arrival (mu_obs ~ cos 30 deg).
          std::array<double, 3> const u{-std::cos(tilt) * rh[0] + std::sin(tilt) * th[0],
                                        -std::cos(tilt) * rh[1] + std::sin(tilt) * th[1],
                                        -std::cos(tilt) * rh[2] + std::sin(tilt) * th[2]};
          double xg = 0.0, yg = 0.0, zg = 0.0, op = 0.0, gp = 0.0, tau = 0.0;
          bool usedTable = false;
          bool const hit = sw.proc.traceCurvedGround(p0[0], p0[1], p0[2], u[0], u[1], u[2], lam,
                                                     xg, yg, zg, op, gp, tau, usedTable);
          double xl = 0.0, yl = 0.0, zl = 0.0, opl = 0.0, gpl = 0.0, taul = 0.0;
          double dlx = 0.0, dly = 0.0, dlz = 0.0;
          bool const okL = sw.proc.rayTraceSphericalToPlane(
              p0[0], p0[1], p0[2], u[0], u[1], u[2], planePt[0], planePt[1], planePt[2],
              planeN[0], planeN[1], planeN[2], xl, yl, zl, opl, gpl, lam, taul, dlx, dly, dlz,
              100.0);
          if (!hit || !okL) { ++missing; continue; }
          if (!usedTable) { ++fallbackRows; continue; }
          ++tableRows;
          double txg = 0.0, tyg = 0.0, txl = 0.0, tyl = 0.0;
          planeCoords({xg, yg, zg}, txg, tyg);
          planeCoords({xl, yl, zl}, txl, tyl);
          double const dx = txg - txl, dt = tyg - tyl;
          double const dimp = std::sqrt(dx * dx + dt * dt);
          double const dL = (gpl > 0.0) ? std::fabs(gp - gpl) / gpl : 0.0;
          maxImpact = std::max(maxImpact, dimp);
          maxTilt = std::max(maxTilt, std::fabs(dt));
          maxX = std::max(maxX, std::fabs(dx));
          maxDL = std::max(maxDL, dL);
          if (std::fabs(tyl) > 1.0) {
            worstTiltRatio = std::max(worstTiltRatio, std::fabs(tyg / tyl - 1.0));
          }
          if (tableRows <= 10 && std::fabs(tyl) > 1.0) {
            std::printf("  %7.0f %8.5f %7.0f %9.0f %10.4f %10.4f %12.4f %10.2e\n", lam, fPhase,
                        hKm, y0, dx, dt, dimp, dL);
          }
        }
      }
    }
    std::printf("  [%s] table-served %d, fallback %d, missing %d | max |d_impact| %.4f m, "
                "max |d_tilt| %.4f m, max |d_x| %.4f m, max |dL|/L %.2e, worst |ratio-1| %.2e\n",
                sw.name, tableRows, fallbackRows, missing, maxImpact, maxTilt, maxX, maxDL,
                worstTiltRatio);
    // The table must actually answer these photons, or the case proves nothing ...
    CHECK(tableRows >= 50);
    // ... and it must answer them as well as the referee.  Pre-fix the dispersion term
    // put metres here (production: p50 7.3 m, p90 52 m, max 131 m).
    CHECK(maxImpact <= 1.0e-2);
    CHECK(maxX <= 1.0e-3);
    CHECK(maxDL <= 1.0e-5);
  }
}

// ============================================================================
// One-step plane propagation for the REFUSED backward continuations
// (--cherenkov-plane-back-step).
//
// The geometry table answers for the r = r_obs SPHERE; telescope mode needs the crossing of
// its PLANE, and at a horizon pointing the plane lies BEHIND the table's sphere impact for a
// large fraction of the gated photons (measured in production at 88 deg: 47 %, up to 205 km
// behind).  Those are re-traced exactly from their emission today, which is ~99 % of the
// tracer time.  This test measures the one-step, curvature-corrected propagation of the SAME
// launch state against the exact route (table disabled, i.e. exactly what
// --disable-cherenkov-curved-table produces) on a fan of grazing emissions, and reports where
// the step's own error estimate makes it refuse (the exact tracer then answers, unchanged).
// ============================================================================
TEST_CASE("one-step plane propagation for refused backward continuations", "modules,cherenkov") {
  logging::set_level(logging::level::warn);
  Table const tab = loadTable();
  REQUIRE(tab.loaded());
  std::vector<double> altKm, lnN;
  for (double h = 0.0; h <= 130000.0; h += 100.0) {
    altKm.push_back(h / 1000.0);
    lnN.push_back(std::log(kRefrN0) - h / kRefrH_m);
  }
  auto const ri = std::make_shared<cherenkov::RefractiveIndexTable>(altKm, lnN, kEarthRadius_m);
  REQUIRE(ri->valid());

  double const zenDeg = 88.0;  // grazing pointing: this is where the refusals live
  double const budget = 1.0e-3;
  cherenkov::CherenkovProcess::HitRecorder const noRec{};
  cherenkov::CherenkovProcess proc(
      1.0003, 399.0, 401.0, 1.0, kRdet, noRec, cherenkov::ProjectionMode::Telescope,
      std::shared_ptr<corsika::media::ShowerAxis const>{}, 0.0, 0.0, 0.0, 0.0, 0.0, kRdet,
      kTelescopeRadius_m, std::function<std::pair<double, double>(double, double)>{refrFunc},
      kEarthRadius_m, 0.0, zenDeg * M_PI / 180.0, 0.0, 0.0, false /*dispersion*/,
      true /*curvature*/, tab.path, 0.0, ri, true /*enableCurvedTable*/);
  proc.setPlaneBackStep(true);
  proc.setPlaneBackStepBudget(budget);

  int served = 0, contOk = 0, refused = 0, pairs = 0;
  double maxD = 0.0, maxDserved = 0.0;
  // Aim sweep: the ray is aimed at a point on the telescope PLANE offset by (rho along the
  // pointing direction, sigma sideways).  rho > 0 aims PAST the dish, which is what puts the
  // sphere impact behind the plane with |tPlane| ~ rho -- the served window (rho < ~1 km for
  // the 1 mm budget) and the over-budget tail in one sweep.  An aimed-at-the-dish ray
  // (rho = 0) never produces a backward crossing.
  double const zenRad = zenDeg * M_PI / 180.0;
  std::array<double, 3> const pDir{std::sin(zenRad), 0.0, std::cos(zenRad)};   // pointing
  std::array<double, 3> const tDir{std::cos(zenRad), 0.0, -std::sin(zenRad)};  // in-plane
  for (double const hKm : {10.0, 50.0, 120.0}) {
    for (double const dKm : {50.0, 200.0, 600.0}) {
      for (double const rho_m : {0.0, 10.0, 100.0, 300.0, 1000.0, 3000.0, 10000.0, 50000.0}) {
        for (double const sigma_m : {0.0, 100.0, 1000.0}) {
          double const h = hKm * 1000.0, d = dKm * 1000.0;
          double const dPhi = d / kEarthRadius_m;
          double const rEm = kEarthRadius_m + h;
          double const p0x = -rEm * std::sin(dPhi), p0z = rEm * std::cos(dPhi);
          // aim point on the plane through the dish
          double const ax = kRdet * pDir[0] + rho_m * tDir[0];
          double const az = kRdet * pDir[2] + rho_m * tDir[2];
          double const ay = sigma_m;
          double const ch = std::sqrt((ax - p0x) * (ax - p0x) + (ay - 0.0) * (ay - 0.0) +
                                      (az - p0z) * (az - p0z));
          double const ux = (ax - p0x) / ch, uy = ay / ch, uz = (az - p0z) / ch;
          // exact route: table disabled == the legacy plane tracer from the emission
          double xe = 0.0, ye = 0.0, ze = 0.0, ope = 0.0, gpe = 0.0, taue = 0.0;
          bool usedTableE = false;
          proc.setEnableCurvedTable(false);
          bool const hitE = proc.traceCurvedGround(p0x, 0.0, p0z, ux, uy, uz, kLambda_nm, xe, ye,
                                                   ze, ope, gpe, taue, usedTableE);
          auto const psB = proc.planeStepStats();
          auto const ctB = proc.curvedTableStats();
          double xs = 0.0, ys = 0.0, zs = 0.0, ops = 0.0, gps = 0.0, taus = 0.0;
          bool usedTableS = false;
          proc.setEnableCurvedTable(true);
          bool const hitS = proc.traceCurvedGround(p0x, 0.0, p0z, ux, uy, uz, kLambda_nm, xs, ys,
                                                   zs, ops, gps, taus, usedTableS);
          auto const psA = proc.planeStepStats();
          auto const ctA = proc.curvedTableStats();
          bool const stepServed = psA.served > psB.served;
          bool const stepRefused =
              (psA.overBudget + psA.noRoot + psA.degenerate) >
              (psB.overBudget + psB.noRoot + psB.degenerate);
          bool const tableCont =
              ctA.planeStepServed == ctB.planeStepServed &&
              (ctA.tableHitAbove + ctA.tableHitBelow) > (ctB.tableHitAbove + ctB.tableHitBelow);
          if (stepServed) {
            ++served;
          } else if (stepRefused) {
            ++refused;
          } else if (tableCont) {
            ++contOk;
          }
          if (!hitE || !hitS) continue;
          double const dd = std::sqrt((xs - xe) * (xs - xe) + (ys - ye) * (ys - ye) +
                                      (zs - ze) * (zs - ze));
          ++pairs;
          maxD = std::max(maxD, dd);
          if (stepServed) maxDserved = std::max(maxDserved, dd);
        }
      }
    }
  }
  auto const ps = proc.planeStepStats();
  std::printf("\n[plane-back step] %.0f deg pointing, budget %.1e m: one-step %d, table "
              "continuation %d, step refused %d, both-route pairs %d\n", zenDeg, budget, served,
              contOk, refused, pairs);
  std::printf("  calls=%zu served=%zu over-budget=%zu no-root=%zu degenerate=%zu worst served "
              "error estimate=%.3e m\n", ps.calls, ps.served, ps.overBudget, ps.noRoot,
              ps.degenerate, ps.maxErr_m);
  std::printf("  max |d impact| vs the exact route: all pairs %.4e cm, one-step pairs %.4e cm\n",
              maxD * 100.0, maxDserved * 100.0);
  CHECK(served + refused + contOk > 0);  // the grid exercises the route classification
  CHECK(maxDserved * 100.0 <= 5.0);      // every served step is inside the 5 cm requirement
  CHECK(ps.maxErr_m <= budget * (1.0 + 1.0e-9));  // the budget is enforced, not hoped for
  CHECK(ps.served + ps.overBudget + ps.noRoot + ps.degenerate == ps.calls);
  if (served == 0) {
    // The served window needs |tPlane| <= ~1 km, i.e. a sphere impact >= 15 km off-axis at
    // 88 deg (|tPlane| = rho^2 / (2 R mu)); an aim sweep reaches it only through the
    // over-budget tail, and a tracer failure for another reason is not a backward case at
    // all.  The served path is exercised, with the dump comparison against the exact route,
    // by the production-scale A/B recorded in README_CHERENKOV 13.2 (403 of 3037 refusals
    // served at 88 deg, 200 of 6046 at 89 deg, both yields bit-identical, max |d impact|
    // 0.000 cm / 2.602 cm and 0 photons above 5 cm).
    WARN("no one-step step was served on this grid (all refusals over-budget or not backward)");
  }
  CHECK(maxD * 100.0 <= 5.0);  // and the table route as a whole is never worse than 5 cm
}

// ===========================================================================
// Stage 1.2 (Plan B): the PLANE TABLE acceptance set.
// ===========================================================================
//
// The 71 REAL photons recorded by the 88 deg / 400 m band run, replayed through
// PlaneRayTable (corsika/modules/cherenkov/PlaneRayTable.hpp).
//
// Source: /scratch/general/vast/u1520754/band_rep/d88_b400/dump.txt
//   (`CHER_DUMP_RAYS`, one line per RECORDED hit; columns 4-10 are transcribed
//   verbatim below: x0 y0 z0 dx dy dz lambda_nm).  The dish (0, 0, 6373944) and
//   the axis (0, -0.999390827019, -0.0348994967025) are identical in all 71 rows:
//   that is the run's telescope (--observation-level 2944, --telescope-azimuth
//   270, --telescope-zenith 88, 15 m aperture).
//
// WHAT IS COMPARED.  For every photon, the table is asked for the crossing of
// the TELESCOPE PLANE, and the answer is compared with the EXACT tracer
// (rayTraceSphericalToPlane) on the SAME plane from the SAME emission state:
//   |d impact|  [m]   -- position of the crossing
//   |d path|    [m]   -- geometric path length (arrival time = optical path / c)
//   |d optical| [ns]  -- group optical path difference
// GATES (Stage 1.2): for the photons whose EXACT crossing lies inside the 15 m
// aperture, |d impact| <= 5 cm and |d path| <= 0.30 m (1 ns).
//
// The refusal split is PRINTED, never silent: a refusal is SAFE (the photon is
// routed to the exact tracer, so an answer is never invented), but it is the one
// number that decides whether lookup()'s search window needs widening -- see
// corsika_band_test/stage1_1/README.md, finding 2.

namespace {

  // The frozen replay set: 71 photons, dump columns 4-10 (header line skipped).
  char const* const kD88Photons = R"PHOTONS(
x0 y0 z0 dx dy dz lambda_nm
-0.00149547405017 349.650090147 6373956.20365 0.018044354174 -0.9995218449 -0.02510941566 398.0121746
-0.00149871098093 212.606228607 6373951.41797 0.0167465234521 -0.998765838 -0.04675847357 400.2746532
-0.00150218457497 65.5426132572 6373946.28238 0.0185256106246 -0.9994890195 -0.02604806324 401.8317626
-0.00150254800217 50.1559800269 6373945.74507 0.0152617246462 -0.9987007654 -0.04861955354 401.1973146
-0.00148874725813 634.446282481 6373966.14898 -0.00868264277337 -0.9985317256 -0.05346966155 398.7162866
-0.00149179357412 505.472591771 6373961.64511 0.0180684360462 -0.9995196684 -0.02517864301 400.8524743
-0.00149333808943 440.081529487 6373959.3616 0.013913092145 -0.9986540344 -0.04996544293 400.6401493
-0.0015007220891 127.460746925 6373948.44462 -0.00361517376536 -0.99988547 -0.0146961686 401.5261255
-0.00150331590918 17.6446445245 6373944.60975 0.0172849506491 -0.9995669074 -0.02381655174 401.7759983
-0.00149496607655 371.156471141 6373956.95468 0.00572658337924 -0.9984926188 -0.05458659656 400.8907789
-0.00149707851853 281.720759564 6373953.83151 -0.01869200781 -0.9994763738 -0.02641187463 399.4600141
-0.00149009154988 577.532203661 6373964.16149 -0.0183576143983 -0.9995003074 -0.02573195464 398.7359604
-0.00150112929928 110.220447534 6373947.84257 -0.00634476333873 -0.9998617151 -0.01537187745 398.1840197
-0.00149736837763 269.44882238 6373953.40296 -0.019108328647 -0.9989189656 -0.04237654971 401.7915713
-0.00148782742764 673.389692461 6373967.50891 -0.00737438034478 -0.9985124633 -0.05402295035 399.3965169
-0.00149952628491 178.088219592 6373950.21257 0.00107029764881 -0.9998956807 -0.01440424395 401.0213236
-0.0014969546008 286.96713799 6373954.01471 0.00621006030164 -0.9984974506 -0.05444516868 399.8791356
-0.00150165476215 87.9736135593 6373947.06569 0.00970946989668 -0.9998115403 -0.01681100763 400.4043046
-0.00149773669474 253.855162307 6373952.85842 -0.00295307402897 -0.9998892363 -0.01458747523 398.6664038
-0.0014883195054 652.556303857 6373966.78139 -0.00388602245367 -0.9998834321 -0.01476553301 401.3052538
-0.00149815043483 236.338402043 6373952.24672 -0.0175379721885 -0.999552671 -0.02422555396 399.0741178
-0.00149685202767 291.309837622 6373954.16636 0.0107829648441 -0.9997898683 -0.01743407301 398.8735807
-0.00149299625738 454.553875939 6373959.86698 -0.0145409860113 -0.9996856159 -0.02042618808 401.4736388
-0.00150154145782 92.7706462229 6373947.23321 0.0205251233264 -0.999198296 -0.03437273128 400.9082598
-0.00149337618449 438.468676028 6373959.30527 0.00535443923239 -0.9984891749 -0.05468727115 401.385411
-0.00148707630933 705.190234764 6373968.61941 0.0157654942832 -0.9996383604 -0.0217852605 401.845009
-0.00149819270186 234.548917521 6373952.18423 0.0204384575315 -0.9991146735 -0.03677143725 401.7446127
-0.00150225943355 62.3732812314 6373946.17171 -0.0199223776956 -0.9990063127 -0.03986835912 399.811266
-0.00148773267767 677.401178556 6373967.649 0.0202025513463 -0.9990570469 -0.03843011793 400.9010058
-0.00148912560417 618.428021123 6373965.5896 -0.0150862226062 -0.9996655976 -0.02100235563 400.9869414
-0.00150216615267 66.3225690612 6373946.30962 -0.0165140366855 -0.9987539933 -0.04709296603 399.0533773
-0.00149007464349 578.24797949 6373964.18648 0.019601558013 -0.9989694309 -0.04093720826 401.0878703
-0.0014963853314 311.068635161 6373954.85636 -0.0100984688781 -0.9998039566 -0.0170314197 399.169705
-0.00149176261798 506.783200296 6373961.69087 0.0202689910868 -0.9992912342 -0.03172061154 401.2188964
-0.00149139359156 522.406891139 6373962.23647 0.00230973349255 -0.9998919285 -0.01451883163 400.8116006
-0.00149808062778 239.293864708 6373952.34992 -0.0141768474056 -0.9996984628 -0.0200499515 398.4815328
-0.00148714385805 702.330384485 6373968.51954 0.00767798145617 -0.9998443774 -0.01588299455 399.6950846
-0.0014926426723 469.52381771 6373960.38975 -0.00958270199291 -0.9985471298 -0.05302642229 399.8515062
-0.00150353537418 8.35302430401 6373944.28528 0.019694074074 -0.9993833741 -0.02906914211 399.4305004
-0.00149412198565 406.893249001 6373958.20263 -0.0167651333594 -0.9995933025 -0.02306859109 401.4119216
-0.00150005630495 155.648446113 6373949.42896 -0.0205174916856 -0.9992038131 -0.03421655209 401.3025573
-0.00149336191274 439.072907476 6373959.32637 0.020387686491 -0.9992608155 -0.03259087063 401.7369717
-0.00148841468585 648.526592741 6373966.64067 0.00845769562666 -0.9998327549 -0.01621510692 400.0490512
-0.00149319178351 446.275769981 6373959.5779 -0.0149184971177 -0.9986883988 -0.04897877597 398.4678866
-0.00149138717257 522.678655668 6373962.24596 0.00993062227303 -0.9998070672 -0.01694730436 399.4887724
-0.00149024799393 570.908738913 6373963.93019 0.00787005964995 -0.9985194167 -0.05382412653 401.4026064
-0.00149903387943 198.935482981 6373950.94057 -0.0204735677547 -0.999125528 -0.03645562261 398.3765602
-0.00149692828362 288.081344278 6373954.05362 0.0199416568682 -0.9993505739 -0.03001267787 398.0371967
-0.00148654787827 727.562734918 6373969.40068 -0.00718292991277 -0.9998511067 -0.01568980278 398.8778342
-0.0015028397681 37.8033123572 6373945.3137 0.0136916596194 -0.998646055 -0.05018560892 400.8926731
-0.00149445709417 392.705560589 6373957.70719 -0.0188166502642 -0.998894562 -0.04307653281 400.5810171
-0.00150203184346 72.0088982532 6373946.50819 -0.017174099544 -0.9995728447 -0.02364695251 401.1892439
-0.00149595226693 329.403543008 6373955.49663 0.0143767470355 -0.9996915185 -0.02025282892 400.1282264
-0.00148898888346 624.216447329 6373965.79174 -0.0142326150802 -0.9986650003 -0.04965531002 400.6035542
-0.00149605047673 325.245576351 6373955.35143 -0.0180847089076 -0.9995188816 -0.02519818557 401.5897144
-0.00149248467507 476.213040121 6373960.62334 0.00100299634223 -0.9998957296 -0.01440569085 398.1720132
-0.00149551423124 347.948920014 6373956.14425 -0.0205277795344 -0.9991824657 -0.03482830053 398.3405494
-0.00149612854874 321.94019505 6373955.236 -0.0184483833377 -0.9994945255 -0.02589112976 398.0200769
-0.00149299974077 454.406397418 6373959.86183 0.0161729024221 -0.999621085 -0.02227383367 401.2369657
-0.00148840143095 649.087773243 6373966.66027 0.0029935113216 -0.9998888212 -0.01460767185 398.5178216
-0.00149121073093 530.148770639 6373962.50682 -0.0037913992836 -0.9998841436 -0.01474193489 400.8211736
-0.00150322171659 21.6325323416 6373944.74901 -0.0143379404276 -0.9996931583 -0.02019932506 400.2016029
-0.0014969073816 288.966285348 6373954.08453 -0.0201774286409 -0.9993117473 -0.03112720841 400.1836211
-0.00149280564681 462.623868915 6373960.14879 0.00272783774766 -0.9984706311 -0.05521736714 400.2174081
-0.00149297668574 455.382492083 6373959.89592 -0.0197892854797 -0.9993697952 -0.02946856959 400.229771
-0.0014883314734 652.049607696 6373966.7637 0.0195222589407 -0.9989601801 -0.04119999964 398.1215455
-0.00149957944917 175.837372556 6373950.13397 -4.66659080273e-05 -0.9984636291 -0.05541100185 399.6463404
-0.00149035074719 566.558413345 6373963.77827 -0.00805189595809 -0.9985221057 -0.05374729112 401.6245139
-0.00150185832801 79.3551249979 6373946.76473 0.0171998140469 -0.9995714956 -0.02368526165 400.7788744
-0.00149184157743 503.440247127 6373961.57414 -0.0120354140673 -0.999760435 -0.01828172415 399.072327
-0.00148691642287 711.959443075 6373968.8558 -0.020431183987 -0.9992452118 -0.03303896769 398.0690417
)PHOTONS";

  // The run's telescope, identical in every dump row.
  constexpr double kD88ObsLevel_m = 2944.0;
  constexpr double kD88Aperture_m = 15.0;
  constexpr double kD88Axis[3] = {0.0, -0.999390827019, -0.0348994967025};

  struct D88Photon {
    std::array<double, 3> p0{}, u{};
    double lambdaNm{0.0};
  };

  std::vector<D88Photon> d88Photons() {
    std::vector<D88Photon> out;
    std::istringstream in(kD88Photons);
    std::string line;
    while (std::getline(in, line)) {
      if (line.empty()) continue;
      std::istringstream ls(line);
      D88Photon p;
      if (!(ls >> p.p0[0] >> p.p0[1] >> p.p0[2] >> p.u[0] >> p.u[1] >> p.u[2] >>
            p.lambdaNm)) {
        continue;  // header
      }
      out.push_back(p);
    }
    return out;
  }

  // What one replay pass measured.
  struct PlaneTableAcceptance {
    std::size_t photons{};
    std::size_t built{}, nodes{};        // table build
    std::size_t servedHit{};             // lookup() answered Hit
    std::size_t refusedNoSolution{};     // ... NoSolution (search window / reconstruction)
    std::size_t refusedOutOfGrid{};      // ... OutOfGrid
    std::size_t servedOutside{};         // ... Outside (a sound rejection)
    std::size_t inWindow{};              // exact crossing within the aperture
    std::size_t inWindowRefused{};       // ... and the table could not answer (routed to exact)
    double maxImpact_m{}, maxPath_m{}, maxOpt_ns{};        // in-window maxima
    double maxImpactAll_m{}, maxPathAll_m{};               // over every served photon
  };

  /// Replay every photon of `photons` through `tab`, comparing with the exact
  /// referee `tracer` (a rayTraceSphericalToPlane callable).  `rObs` is the dish
  /// radius: the aperture plane passes through (0, 0, rObs) with normal kD88Axis.
  template <typename Tracer>
  PlaneTableAcceptance replayThroughPlaneTable(cherenkov::PlaneRayTable const& tab,
                                               double const rObs, double const earthRadius_m,
                                               std::vector<D88Photon> const& photons,
                                               Tracer&& tracer) {
    PlaneTableAcceptance a;
    a.photons = photons.size();
    for (D88Photon const& p : photons) {
      double const rEmit = std::sqrt(p.p0[0] * p.p0[0] + p.p0[1] * p.p0[1] + p.p0[2] * p.p0[2]);
      // TWO heights, and they are NOT the same quantity:
      //   hGrid_m = rEmit - rObs     : the table's h -- above the OBSERVER's level
      //                                (the shell table's convention, rEmit = r_obs + h)
      //   hSea_m  = rEmit - R_earth  : the height the refractive-index model is a
      //                                function of (refrFunc/RefractiveIndexTable)
      double const hGrid_m = rEmit - rObs;
      double const hSea_m = rEmit - earthRadius_m;
      // the grid coordinate, exactly as the shell table defines it (Bouguer)
      double const cRad = (p.p0[0] * p.u[0] + p.p0[1] * p.u[1] + p.p0[2] * p.u[2]) / rEmit;
      double const sinTh = std::sqrt(std::max(0.0, 1.0 - cRad * cRad));
      double const nEmit = 1.0 + kRefrN0 * std::exp(-hSea_m / kRefrH_m);
      double const nObs = 1.0 + kRefrN0 * std::exp(-(rObs - earthRadius_m) / kRefrH_m);
      double const pInv = nEmit * rEmit * sinTh;
      double const pCrit = nObs * rObs;
      double const mu = std::sqrt(std::max(0.0, 1.0 - (pInv / pCrit) * (pInv / pCrit)));

      cherenkov::PlaneRayTable::Photon ph;
      ph.p0 = p.p0;
      ph.u = p.u;
      ph.plane = {0.0, 0.0, rObs};
      ph.n = {kD88Axis[0], kD88Axis[1], kD88Axis[2]};
      ph.hEmission = hGrid_m;  // the table's h: above the observer's level
      ph.mu = mu;
      cherenkov::PlaneRayTable::Result const res = tab.lookup(ph);

      // the exact referee crossing of the same plane, from the same state
      double xe = 0.0, ye = 0.0, ze = 0.0, ope = 0.0, gpe = 0.0, taue = 0.0;
      double dxe = 0.0, dye = 0.0, dze = 0.0;
      bool const okE = tracer(p.p0[0], p.p0[1], p.p0[2], p.u[0], p.u[1], p.u[2], 0.0, 0.0,
                              rObs, kD88Axis[0], kD88Axis[1], kD88Axis[2], xe, ye, ze, ope,
                              gpe, p.lambdaNm, taue, dxe, dye, dze);
      if (!okE) continue;
      double const ddx = xe - 0.0, ddy = ye - 0.0, ddz = ze - rObs;
      double const dn = ddx * kD88Axis[0] + ddy * kD88Axis[1] + ddz * kD88Axis[2];
      double const qx = ddx - dn * kD88Axis[0], qy = ddy - dn * kD88Axis[1],
                   qz = ddz - dn * kD88Axis[2];
      bool const inWindow = std::sqrt(qx * qx + qy * qy + qz * qz) <= kD88Aperture_m;
      if (inWindow) ++a.inWindow;

      if (res.status == cherenkov::PlaneLookupStatus::Hit) {
        ++a.servedHit;
        double const ex = res.point[0] - xe, ey = res.point[1] - ye, ez = res.point[2] - ze;
        double const dImpact = std::sqrt(ex * ex + ey * ey + ez * ez);
        double const dPath = std::fabs(res.geoPath - gpe);
        double const dOptNs = std::fabs(res.optPath - ope) / 299792458.0 * 1.0e9;
        a.maxImpactAll_m = std::max(a.maxImpactAll_m, dImpact);
        a.maxPathAll_m = std::max(a.maxPathAll_m, dPath);
        if (inWindow) {
          a.maxImpact_m = std::max(a.maxImpact_m, dImpact);
          a.maxPath_m = std::max(a.maxPath_m, dPath);
          a.maxOpt_ns = std::max(a.maxOpt_ns, dOptNs);
        }
      } else if (res.status == cherenkov::PlaneLookupStatus::Outside) {
        ++a.servedOutside;
        if (inWindow) ++a.inWindowRefused;
      } else if (res.status == cherenkov::PlaneLookupStatus::OutOfGrid) {
        ++a.refusedOutOfGrid;
        if (inWindow) ++a.inWindowRefused;
      } else {
        ++a.refusedNoSolution;
        if (inWindow) ++a.inWindowRefused;
      }
    }
    return a;
  }

}  // namespace

TEST_CASE("plane table acceptance: the 71 real 88 deg photons (Plan B)", "modules,cherenkov") {
  logging::set_level(logging::level::warn);

  std::vector<D88Photon> const photons = d88Photons();
  REQUIRE(photons.size() == 71);

  constexpr double kRObs = kEarthRadius_m + kD88ObsLevel_m;
  std::array<double, 3> const dish{0.0, 0.0, kRObs};

  // ---- the referee: the real CherenkovProcess plane tracer -------------------
  std::vector<double> altKm, lnN;
  for (double h = 0.0; h <= 130000.0; h += 100.0) {
    altKm.push_back(h / 1000.0);
    lnN.push_back(std::log(kRefrN0) - h / kRefrH_m);
  }
  auto const ri = std::make_shared<cherenkov::RefractiveIndexTable>(altKm, lnN, kEarthRadius_m);
  REQUIRE(ri->valid());
  cherenkov::CherenkovProcess::HitRecorder const noRec{};
  cherenkov::CherenkovProcess const proc(
      1.0003, 399.0, 401.0, 1.0, kRObs, noRec, cherenkov::ProjectionMode::Telescope,
      std::shared_ptr<corsika::media::ShowerAxis const>{}, 0.0, 0.0, 0.0, 0.0, 0.0, kRObs,
      kD88Aperture_m, std::function<std::pair<double, double>(double, double)>{refrFunc},
      kEarthRadius_m, 270.0 * M_PI / 180.0, 88.0 * M_PI / 180.0, 0.0, 0.0, false /*dispersion*/,
      true /*curvature*/, "", 0.0, ri, true /*enableCurvedTable*/);
  auto const tracer = [&proc](double x0, double y0, double z0, double ux, double uy, double uz,
                              double px, double py, double pz, double nx, double ny, double nz,
                              double& xh, double& yh, double& zh, double& opt, double& geo,
                              double lam, double& tau, double& dxh, double& dyh, double& dzh) {
    return proc.rayTraceSphericalToPlane(x0, y0, z0, ux, uy, uz, px, py, pz, nx, ny, nz, xh, yh,
                                         zh, opt, geo, lam, tau, dxh, dyh, dzh, 100.0);
  };

  // ---- the table: uniform (h, mu) grids over the replay population -----------
  // The 71 photons sit 0.29-25.4 m above the dish and span mu 0.0143-0.0554.
  // h starts ABOVE 0: the h = 0 row is degenerate (emission ON the level plane)
  // and is refused by the builder, and a refused node must not be interpolated
  // into -- that is exactly the case lookup()'s OutOfGrid/no-node path covers.
  auto const buildTable = [&](std::size_t nH, std::size_t nMu) {
    auto tab = std::make_shared<cherenkov::PlaneRayTable>(nH, nMu);
    for (std::size_t i = 0; i < nH; ++i) {
      for (std::size_t j = 0; j < nMu; ++j) {
        tab->setCoord(i, j, {0.2 + 31.8 * double(i) / double(nH - 1),
                             0.010 + 0.052 * double(j) / double(nMu - 1)});
      }
    }
    cherenkov::PlaneRayBuildStats const st = cherenkov::buildPlaneRayTable(
        *tab, cherenkov::makePlaneObserverGeometry(dish), 400.0, tracer,
        [&ri](double r) { return 1.0 + ri->N(r); });
    tab->setApertureRadius(kD88Aperture_m);
    return std::make_pair(tab, st);
  };

  auto const report = [](char const* label, PlaneTableAcceptance const& a,
                         cherenkov::PlaneRayBuildStats const& b) {
    std::printf(
        "  %-18s nodes %zu (%zu built)  |  Hit %zu  Outside %zu  NoSolution %zu  OutOfGrid %zu"
        "  |  in-window %zu (refused %zu)\n"
        "  %-18s in-window maxima: |d impact| %.4g m  |d geo| %.4g m  |d opt| %.4g ns"
        "  ||  ALL served: |d impact| %.4g m  |d path| %.4g m\n",
        label, b.nodes, b.built, a.servedHit, a.servedOutside, a.refusedNoSolution,
        a.refusedOutOfGrid, a.inWindow, a.inWindowRefused, "", a.maxImpact_m, a.maxPath_m,
        a.maxOpt_ns, a.maxImpactAll_m, a.maxPathAll_m);
  };

  std::printf("\nStage 1.2 -- plane table vs the exact tracer, 71 real 88 deg photons\n");
  // Resolution sweep in mu (h does not matter: the in-window map is linear in h,
  // measured in stage1_2/pb_replay_diag.cpp: 32 vs 256 h-nodes agree to 3 digits).
  std::size_t const kMus[4] = {16, 32, 64, 128};
  std::array<PlaneTableAcceptance, 4> ev{};
  for (int k = 0; k < 4; ++k) {
    auto const t = buildTable(32, kMus[k]);
    ev[std::size_t(k)] =
        replayThroughPlaneTable(*t.first, kRObs, kEarthRadius_m, photons, tracer);
    char label[32];
    std::snprintf(label, sizeof label, "32x%zu", kMus[k]);
    report(label, ev[std::size_t(k)], t.second);
  }
  PlaneTableAcceptance const& a = ev[2];  // 32 x 64 = the frozen configuration

  // ---- gates ---------------------------------------------------------------
  CHECK(a.photons == 71);
  CHECK(a.refusedOutOfGrid == 0);  // the grid covers the replay population
  CHECK(a.inWindow == 71);         // every recorded hit crosses inside the 15 m dish
  CHECK(a.servedHit + a.servedOutside + a.refusedNoSolution + a.refusedOutOfGrid ==
        71);  // every photon is accounted for (no silent drop, no referee failure)
  // With PlaneObserverGeometry::nodeDepthFactor = 2 the WHOLE population is
  // served: the tabulated curve then covers 3 x h/mu, i.e. more than any
  // photon's own range.  Before the factor existed this was 46 served / 25
  // refused -- those 25 crossings sit at 1.05-1.59 x the tabulated path
  // (ratio = mu / sin(axis elevation)) and fell outside lookup()'s [0, LB].
  CHECK(a.refusedNoSolution == 0);
  CHECK(a.inWindowRefused == 0);
  CHECK(a.maxImpact_m <= 0.05);  // 5 cm        (Stage 1.2 gate)
  CHECK(a.maxPath_m <= 0.30);    // 0.30 m = 1 ns (Stage 1.2 gate)
  CHECK(a.maxOpt_ns <= 1.0);
  // Second-order convergence in the mu spacing -- the error is the grid, not the method.
  CHECK(ev[3].maxImpact_m < ev[2].maxImpact_m);
  CHECK(ev[2].maxImpact_m < ev[1].maxImpact_m);
  CHECK(ev[1].maxImpact_m < ev[0].maxImpact_m);
}

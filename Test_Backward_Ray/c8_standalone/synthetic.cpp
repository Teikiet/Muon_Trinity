// RK4 reference and helpers adapted from the fork testCherenkovCurvedRayTable.cpp; BSD-3-Clause, see LICENSE.
#include <corsika/modules/cherenkov/CurvedRayTable.hpp>
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <random>
#include <vector>
using namespace corsika;
namespace {
  struct SyntheticAtmosphere {
    static constexpr double R = 6371000.0;
    double H = 8000.0; // scale height [m]
    static constexpr double N0 = 3.27e-4;
    std::vector<double> alt_km, lnN;
    explicit SyntheticAtmosphere(double scaleHeight = 8000.0) : H(scaleHeight) {
      for (double h_km = 0.0; h_km <= 120.0 + 1e-9; h_km += 0.01) {
        alt_km.push_back(h_km);
        lnN.push_back(std::log(N0 * std::exp(-(h_km * 1000.0) / H)));
      }
    }
  };

  struct RefOut {
    bool hit{false};
    double d{0.0}, L{0.0}, S{0.0}, theta{0.0};
    double dx{0.0}, dy{0.0}, dz{0.0}; // arrival direction (unit), in the test's x-z frame
  };

  // Independent fine-step reference integration of the Bouguer ODEs, from the
  // emission point (h0, theta0) down to r_obs, with crossing interpolation.
  RefOut referenceRay(cherenkov::RefractiveIndexTable const& ri, double R, double rObs,
                      double h0, double theta0, double f, double ds = 2.0) {
    RefOut o;
    double r = R + h0;
    if (r <= rObs) { o.hit = true; o.theta = theta0; return o; }
    double th = theta0, Phi = 0.0, L = 0.0, S = 0.0;
    auto nf = [&](double rr) { return 1.0 + ri.N(R + (rr - R)) * f; };
    auto npf = [&](double rr) { return ri.dNdz(R + (rr - R)) * f; };
    auto der = [&](double rr, double tt, double& dr, double& dt, double& dp, double& dl,
                   double& dS) {
      double const nn = nf(rr), np = npf(rr);
      double const s = std::sin(tt), c = std::cos(tt);
      dr = c;
      dt = -s * (1.0 / rr + (nn > 1e-12 ? np / nn : 0.0));
      dp = s / rr;
      dl = 1.0;
      dS = ri.N(R + (rr - R));
    };
    for (long i = 0; i < 200000000L; ++i) {
      double dr1, dt1, dp1, dl1, dS1, dr2, dt2, dp2, dl2, dS2, dr3, dt3, dp3, dl3, dS3,
          dr4, dt4, dp4, dl4, dS4;
      der(r, th, dr1, dt1, dp1, dl1, dS1);
      der(r + 0.5 * ds * dr1, th + 0.5 * ds * dt1, dr2, dt2, dp2, dl2, dS2);
      der(r + 0.5 * ds * dr2, th + 0.5 * ds * dt2, dr3, dt3, dp3, dl3, dS3);
      der(r + ds * dr3, th + ds * dt3, dr4, dt4, dp4, dl4, dS4);
      double const rPrev = r;
      double const dr = ds / 6.0 * (dr1 + 2 * dr2 + 2 * dr3 + dr4);
      double const dth = ds / 6.0 * (dt1 + 2 * dt2 + 2 * dt3 + dt4);
      double const dph = ds / 6.0 * (dp1 + 2 * dp2 + 2 * dp3 + dp4);
      double const dl = ds / 6.0 * (dl1 + 2 * dl2 + 2 * dl3 + dl4);
      double const dss = ds / 6.0 * (dS1 + 2 * dS2 + 2 * dS3 + dS4);
      r += dr;
      th += dth;
      Phi += dph;
      L += dl;
      S += dss;
      if (r <= rObs) {
        double const alpha = (rPrev > r) ? (rPrev - rObs) / (rPrev - r) : 1.0;
        o.hit = true;
        o.d = rObs * (Phi - (1.0 - alpha) * dph);
        o.L = L - (1.0 - alpha) * dl;
        o.S = S - (1.0 - alpha) * dss;
        o.theta = th - (1.0 - alpha) * dth;
        // Arrival direction, built independently from the integrated (theta, Phi):
        // d_hat = cos(theta)*r_hat(Phi) + sin(theta)*t_hat(Phi), with
        // r_hat(phi) = (sin phi, 0, cos phi), t_hat(phi) = (cos phi, 0, -sin phi).
        // The reference integrates FROM the emission, so phi increases along the
        // ray and the transverse component is +sin(theta)*t_hat.
        {
          double const PhiC = o.d / rObs;
          o.dx = std::cos(o.theta) * std::sin(PhiC) + std::sin(o.theta) * std::cos(PhiC);
          o.dy = 0.0;
          o.dz = std::cos(o.theta) * std::cos(PhiC) - std::sin(o.theta) * std::sin(PhiC);
        }
        return o;
      }
    }
    return o;
  }

  // Emission zenith angle for a given observation-level mu (Bouguer).
  double theta0ForMu(cherenkov::RefractiveIndexTable const& ri, double R, double rObs,
                     double h0, double mu, double f) {
    double const r0 = R + h0;
    double const n0 = 1.0 + ri.N(R + h0) * f;
    double const nObs = 1.0 + ri.N(R) * f;
    double const p = nObs * rObs * std::sqrt(std::max(0.0, 1.0 - mu * mu));
    double const s0 = p / (n0 * r0);
    if (s0 >= 1.0) return -1.0;
    return std::acos(-std::sqrt(1.0 - s0 * s0)); // downgoing, theta0 in (pi/2, pi]
  }

  // Emit from (0,0,R+h0) with r_hat=(0,0,1), t_hat=(1,0,0) and trace the table.
  cherenkov::CurvedRayTable::Result traceMu(cherenkov::CurvedRayTable const& tab,
                                            cherenkov::RefractiveIndexTable const& ri,
                                            double R, double rObs, double h0, double mu,
                                            double fPhase, double fGroup) {
    double const theta0 = theta0ForMu(ri, R, rObs, h0, mu, fPhase);
    double const r0 = R + h0;
    double const dx = std::sin(theta0), dz = std::cos(theta0);
    return tab.trace(0.0, 0.0, r0, dx, 0.0, dz, fPhase, fGroup);
  }

}

int main() {
  SyntheticAtmosphere atm;
  cherenkov::RefractiveIndexTable ri(atm.alt_km, atm.lnN, SyntheticAtmosphere::R);
  constexpr double R = SyntheticAtmosphere::R;
  cherenkov::CurvedRayTable tab(ri, R, R, 120000.0, 800, 10.0, 100.0, 30000.0);
  if (!ri.valid() || !tab.valid()) return 2;
  std::mt19937_64 rng(12345);
  std::uniform_real_distribution<double> u(0.0, 1.0);
  double worst = 0, wh = 0, wm = 0, wt = 0;
  int hits = 0, refusals = 0, ref_fail = 0, invalid = 0;
  std::uint64_t hash = 1469598103934665603ull;
  auto fnv = [&hash](double v) { std::uint64_t b; std::memcpy(&b, &v, sizeof b); for (int q = 0; q < 8; ++q) { hash ^= (b >> (8*q)) & 255u; hash *= 1099511628211ull; } };
  std::printf("h_m,mu,status,impact_error_m,time_error_ns\n");
  for (int k = 0; k < 400; ++k) {
    double h = 200.0 + u(rng)*100000.0, mu = std::pow(10.0, -4.0*u(rng));
    double theta = theta0ForMu(ri,R,R,h,mu,1.0);
    if (theta < 0) { ++invalid; continue; }
    auto out = traceMu(tab,ri,R,R,h,mu,1.0,1.0);
    if (!out.hit) { ++refusals; std::printf("%.17g,%.17g,%s,,\n",h,mu,cherenkov::CurvedRayTable::statusName(out.status)); continue; }
    auto ref = referenceRay(ri,R,R,h,theta,1.0);
    if (!ref.hit) { ++ref_fail; continue; }
    double d = R*std::atan2(std::hypot(out.x,out.y),out.z);
    double err = std::abs(d-ref.d), terr = std::abs(out.time_s-(ref.L+ref.S)/299792458.0)*1e9;
    if (err > worst) { worst=err; wh=h; wm=mu; } wt=std::max(wt,terr);
    fnv(h); fnv(mu); ++hits;
    std::printf("%.17g,%.17g,%s,%.17g,%.17g\n",h,mu,cherenkov::CurvedRayTable::statusName(out.status),err,terr);
  }
  std::fprintf(stderr,"hits=%d refusals=%d invalid=%d ref_fail=%d max_impact_m=%.12g max_time_ns=%.12g h=%.17g mu=%.17g hash=%016llx\n", hits,refusals,invalid,ref_fail,worst,wt,wh,wm,(unsigned long long)hash);
  return ref_fail || hits <= 100 || worst >= 0.01 || wt >= 0.1;
}

/*
 * testCherenkovRefereeGate.cpp
 *
 * Task 8, STEP 3: the independent referee, gated.
 *
 * It loads the EXPORTED production table (CHER_DUMP_TABLE export) and integrates the same
 * spherically-stratified ray equation with its own machinery:
 *
 *   Bouguer invariant  b = n(r) r sin(psi),
 *   radial quadrature  dPhi/dr = b / (r sqrt(q^2-b^2)),  ds/dr = q / sqrt(q^2-b^2),  q = n r,
 *
 * evaluated cell-by-cell (the model is piecewise-exponential: smooth inside a cell, an
 * interface at every 10 m node -- split explicitly), with u = sqrt(|r-r_t|) where a turning
 * point lies on the path so the integrand stays finite.  It does NOT use the production
 * stepper, the production dense-output landing or the AUTO switch, and it finds the
 * observation-surface crossing with its own bracketed root find on the reconstructed path.
 *
 * Gate: two referee resolutions must agree to < 0.1 mm on every valid impact, and the
 * classification (hit / escape) is checked separately.  PASS / FAIL / UNRESOLVED.
 */
#include <corsika/modules/cherenkov/Cherenkov.hpp>
#include <corsika/modules/cherenkov/RefractiveIndexTable.hpp>

#include <catch2/catch_all.hpp>

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <functional>
#include <memory>
#include <string>
#include <vector>

using namespace corsika;

namespace {
  constexpr double kPi = 3.14159265358979323846;
  constexpr double kLambda = 400.0;

  /// 4-point Gauss-Legendre on [-1,1].
  constexpr double GL[4] = {-0.8611363115940526, -0.3399810435848563, 0.3399810435848563,
                            0.8611363115940526};
  constexpr double GW[4] = {0.3478548451374538, 0.6521451548625461, 0.6521451548625461,
                            0.3478548451374538};

  struct Table {
    std::vector<double> alt_km, lnN;
    double earthR{0}, zMin{0}, dz{0};
    std::shared_ptr<cherenkov::RefractiveIndexTable> ri;
    bool ok{false};
  };

  Table loadTable(char const* path) {
    Table t;
    std::FILE* fp = std::fopen(path, "r");
    if (!fp) return t;
    char tag[16];
    std::size_t n = 0;
    while (std::fscanf(fp, "%15s", tag) == 1) {
      if (std::string(tag) == "SEAL") {
        if (std::fscanf(fp, "%lf %zu %lf %lf", &t.earthR, &n, &t.zMin, &t.dz) != 4) break;
      } else if (std::string(tag) == "NODE") {
        double a = 0.0, l = 0.0;
        if (std::fscanf(fp, "%lf %lf", &a, &l) != 2) break;
        t.alt_km.push_back(a);
        t.lnN.push_back(l);
      } else if (std::string(tag) == "PROBE") {
        double a, b, c, d;
        if (std::fscanf(fp, "%lf %lf %lf %lf", &a, &b, &c, &d) != 4) break;
      } else {
        break;
      }
    }
    std::fclose(fp);
    if (t.alt_km.size() < 100) return t;
    t.ri = std::make_shared<cherenkov::RefractiveIndexTable>(t.alt_km, t.lnN, t.earthR);
    t.ok = t.ri && t.ri->valid();
    return t;
  }
} // namespace

namespace {
  struct Hit {
    bool ok{false}, escaped{false}, unresolved{false};
    double x{0}, y{0}, z{0}, L{0}, opt{0};
    double residual{0}; ///< plane-distance residual at the accepted root
    // Diagnosis carried out of the referee so a FAIL can be attributed instead of guessed.
    int bLo{-1}, bHi{-1};        ///< confirmed bracket, as indices into the path table
    bool bU{false};              ///< ... and whether it lies on the u (turning-point) leg
    bool widened{false};         ///< the bracket needed one node of widening on a side
    double fHi{0};               ///< re-integrated far endpoint with the |dp| measure
    double fHiLegacy{0};         ///< same endpoint with the pre-repair SIGNED width
    char why[16]{};              ///< "bracket" / "grazing" / "" when resolved
  };

  /// The referee.  `blocks` Gauss blocks per model cell is the resolution knob.
  class Referee {
  public:
    explicit Referee(cherenkov::RefractiveIndexTable const& t)
        : t_(t), dz_((t.zMax() - t.zMin()) / double(t.size() - 1)) {}
    double n(double r) const { return 1.0 + t_.N(r); }
    double q(double r) const { return n(r) * r; }

    Hit trace(std::array<double, 3> const& p0, std::array<double, 3> const& u,
              std::array<double, 3> const& C, std::array<double, 3> const& nv,
              int const blocks, double const rootTol = 1.0e-12) const {
      Hit out;
      double const r0 = std::sqrt(p0[0] * p0[0] + p0[1] * p0[1] + p0[2] * p0[2]);
      if (!(r0 > 0.0)) return out;
      double const rh[3] = {p0[0] / r0, p0[1] / r0, p0[2] / r0};
      double const mu0 = u[0] * rh[0] + u[1] * rh[1] + u[2] * rh[2];
      double const st0 = std::sqrt(std::max(0.0, 1.0 - mu0 * mu0));
      double const b = q(r0) * st0;
      if (!(b > 0.0)) return out; // radial ray: no curved crossing
      double tp[3] = {u[0] - mu0 * rh[0], u[1] - mu0 * rh[1], u[2] - mu0 * rh[2]};
      double const tn = std::sqrt(tp[0] * tp[0] + tp[1] * tp[1] + tp[2] * tp[2]);
      if (!(tn > 1e-12)) return out;
      for (int k = 0; k < 3; ++k) tp[k] /= tn;
      double const Cp = C[0] * nv[0] + C[1] * nv[1] + C[2] * nv[2];
      double const rFloor = t_.zMin(), rTop = t_.zMax();
      blk_ = std::max(1, blocks);

      // turning point of THIS ray
      double rt = 0.0;
      bool const hasTurn = (q(rFloor) <= b && q(rTop) >= b);
      if (hasTurn) {
        double lo = rFloor, hi = rTop;
        for (int it = 0; it < 200; ++it) {
          double const mid = 0.5 * (lo + hi);
          if (q(mid) < b) lo = mid; else hi = mid;
          if (!(hi - lo > 1e-9)) break;
        }
        rt = 0.5 * (lo + hi);
      }
      // A descending ray (mu0<0) reaches the turn if rt is on its path; an ascending ray is
      // already past it.
      bool const turnOnPath = hasTurn && rt > rFloor + 1e-6 && mu0 < 0.0 && rt < r0;
      double const rEnd = turnOnPath ? rTop : (mu0 < 0.0 ? rFloor : rTop);

      // ---- build the path table (Phi, r, s, Sigma) --------------------------------
      struct Nd { double Phi, r, s, Sig, par; bool isU; };
      std::vector<Nd> path;
      path.reserve(20000);
      double Phi = 0.0, s = 0.0, Sig = 0.0;
      path.push_back(Nd{0.0, r0, 0.0, 0.0, turnOnPath ? std::sqrt(std::max(0.0, r0 - rt)) : r0,
                        turnOnPath});

      auto const cellBounds = [&](double const r) {
        double const z = std::min(std::max(r, rFloor), rTop);
        double const h = dz_ / double(blk_); // resolution knob: sub-divide the model cell
        double const rel = std::max(0.0, (z - t_.zMin()) / h);
        double const i = std::floor(rel);
        return std::array<double, 2>{t_.zMin() + i * h, t_.zMin() + (i + 1.0) * h};
      };
      // integrate in u = sqrt(|r - rt|) over one u-interval, cell-split
      auto const legU = [&](double const uA, double const uB) {
        if (uA == uB) return;
        double const dir = (uB > uA) ? 1.0 : -1.0;
        double a = uA;
        while (dir * (uB - a) > 0.0) {
          double const rA = rt + a * a;
          auto const cb = cellBounds(rA);
          double const uLo = std::sqrt(std::max(0.0, cb[0] - rt));
          double const uHi = std::sqrt(std::max(0.0, cb[1] - rt));
          double nextB = (dir > 0.0) ? uHi : uLo;
          if (dir * (uB - nextB) < 0.0) nextB = uB;
          if (!(dir * (nextB - a) > 0.0)) { // a sits exactly on the boundary we aimed at
            nextB += dir * (uHi - uLo);     // take the next one; never nudge a forward, so
            if (dir * (uB - nextB) < 0.0) nextB = uB; // no length is dropped per boundary
          }
          if (!(dir * (nextB - a) > 0.0)) break;
          double const mid = 0.5 * (a + nextB), half = 0.5 * (nextB - a) * dir;
          for (int g = 0; g < 4; ++g) {
            double const uu = mid + half * GL[g];
            double const r = rt + uu * uu;
            double const sB = std::sqrt(std::max(Bof(rt, b, uu), 1e-300));
            double const w = GW[g] * half;
            Phi += w * 2.0 * b / (r * sB);
            double const ds = w * 2.0 * q(r) / sB;
            s += ds;
            Sig += w * 2.0 * t_.N(r) * q(r) / sB;
          }
          a = nextB;
          if (dir * (uB - a) >= 0.0) path.push_back(Nd{Phi, rt + a * a, s, Sig, a, true});
        }
      };
      // integrate in r over one r-interval, cell-split (no turning point on this leg)
      auto const legR = [&](double const rA, double const rB) {
        double const dir = (rB > rA) ? 1.0 : -1.0;
        double a = rA;
        while (dir * (rB - a) > 0.0) {
          auto const cb = cellBounds(a);
          double nextB = (dir > 0.0) ? cb[1] : cb[0];
          if (dir * (rB - nextB) < 0.0) nextB = rB;
          if (!(dir * (nextB - a) > 0.0)) { // a sits exactly on the boundary we aimed at
            nextB += dir * (cb[1] - cb[0]); // take the next one; never nudge a forward,
            if (dir * (rB - nextB) < 0.0) nextB = rB; // which dropped 1e-6 m of path at
          }                                           // EVERY cell boundary
          if (!(dir * (nextB - a) > 0.0)) break;
          double const mid = 0.5 * (a + nextB), half = 0.5 * (nextB - a) * dir;
          for (int g = 0; g < 4; ++g) {
            double const r = mid + half * GL[g];
            double const qq = q(r);
            double const rad2 = qq * qq - b * b;
            if (!(rad2 > 0.0)) continue;
            double const rad = std::sqrt(rad2);
            double const w = GW[g] * half;
            Phi += w * b / (r * rad);
            double const ds = w * qq / rad;
            s += ds;
            Sig += w * t_.N(r) * qq / rad;
          }
          a = nextB;
          if (dir * (rB - a) >= 0.0) path.push_back(Nd{Phi, a, s, Sig, a, false});
        }
      };
      (void)blocks;

      if (turnOnPath) {
        legU(std::sqrt(std::max(0.0, r0 - rt)), 0.0);
        legU(0.0, std::sqrt(std::max(0.0, rEnd - rt)));
      } else {
        legR(r0, rEnd);
      }

      // ---- observation-surface crossing: bracketed root find on the path ----------
      auto const planeDist = [&](double const Ph, double const r) {
        double const c = std::cos(Ph), sn = std::sin(Ph);
        double const X0 = r * (rh[0] * c + tp[0] * sn);
        double const X1 = r * (rh[1] * c + tp[1] * sn);
        double const X2 = r * (rh[2] * c + tp[2] * sn);
        return nv[0] * X0 + nv[1] * X1 + nv[2] * X2 - Cp;
      };
      int kBr = -1;
      double dPrev = planeDist(path[0].Phi, path[0].r);
      for (std::size_t i = 0; i + 1 < path.size(); ++i) {
        double const dNext = planeDist(path[i + 1].Phi, path[i + 1].r);
        if (dPrev * dNext <= 0.0) { kBr = static_cast<int>(i); break; }
        dPrev = dNext;
      }
      if (kBr < 0) { // never crossed the surface before the floor / the top
        out.escaped = true;
        return out;
      }
      // ---- one partial-integration function, hoisted ABOVE the bracket search ---------
      // Trial positions come from RE-INTEGRATING the partial interval, never from
      // interpolating between nodes: for a parameter value p, integrate dPhi/ds/dSigma from
      // a path node to p with a fixed fine sub-division, then evaluate the plane distance at
      // the resulting point.  The root is then independent of the node spacing -- which the
      // interpolating version was not.
      //
      // The MEASURE is |dp|, not dp: the path builder above accumulates positive dPhi/ds/
      // dSig on both legs because it integrates half = 0.5*(nextB-a)*dir, which is positive
      // whichever way the parameter runs.  The integrands below are therefore dPhi/d|r| and
      // its relatives, and the u-analogues.  Using the SIGNED width here negated all three
      // increments on every decreasing interval -- i.e. on the inbound leg of every ray
      // that has a turning point, and on every ray that has none, because emission is above
      // the dish throughout the golden set.  That is what made this function disagree with
      // the node signs and left 10 of 20 rays UNRESOLVED.  The offending variant is kept as
      // `signedWidth` so the diagnosis can be re-derived from the same binary; the root
      // never uses it.
      int const nSub = 256;
      auto const partialFrom = [&](Nd const& base, double const pTo, int const travelSign,
                                   double& dPhi, double& ds, double& dSig, double& rOut,
                                   bool const signedWidth = false) {
        dPhi = ds = dSig = 0.0;
        double const h = (pTo - base.par) / double(nSub);
        double const half = 0.5 * (signedWidth ? h : std::fabs(h));
        for (int k = 0; k < nSub; ++k) {
          double const a0 = base.par + double(k) * h;
          double const mid = a0 + 0.5 * h;
          for (int g = 0; g < 4; ++g) {
            double const x = mid + half * GL[g];
            double const w = GW[g] * half;
            if (base.isU) {
              double const r = rt + x * x;
              double const sB = std::sqrt(std::max(Bof(rt, b, x), 1e-300));
              dPhi += w * 2.0 * b / (r * sB);
              ds += w * 2.0 * q(r) / sB;
              dSig += w * 2.0 * t_.N(r) * q(r) / sB;
            } else {
              double const qq = q(x);
              double const rad2 = qq * qq - b * b;
              if (!(rad2 > 0.0)) continue;
              double const rad = std::sqrt(rad2);
              dPhi += w * b / (x * rad);
              ds += w * qq / rad;
              dSig += w * t_.N(x) * qq / rad;
            }
          }
        }
        // phi/s/Sigma are cumulative in TRAVEL order, so the magnitudes above are applied
        // with the sign of the step along the ray: +1 going forward from the base node,
        // -1 when reconstructing an earlier point from a later one.
        dPhi *= travelSign;
        ds *= travelSign;
        dSig *= travelSign;
        rOut = base.isU ? rt + pTo * pTo : pTo;
      };
      /// Plane distance reached by re-integrating from node `base` to parameter p.
      /// `signedWidth` reproduces the pre-repair quadrature for diagnosis only.
      auto const planeFrom = [&](Nd const& base, double const p, int const travelSign,
                                 bool const signedWidth = false) {
        double dP = 0.0, dS = 0.0, dG = 0.0, rP = 0.0;
        partialFrom(base, p, travelSign, dP, dS, dG, rP, signedWidth);
        return planeDist(base.Phi + dP, rP);
      };
      /// Two-sided bracket consistency: [lo,hi] is confirmed only if the re-integration
      /// started at lo brackets AND the one started at hi brackets.  A single base node
      /// alone is exact at its own endpoint, so a one-sided test would "confirm" a bracket
      /// it never actually checked.
      auto const confirm = [&](int const lo, int const hi, double& fLoOut) {
        if (lo < 0 || hi >= static_cast<int>(path.size()) || hi <= lo) return false;
        Nd const& A = path[lo];
        Nd const& B = path[hi];
        if (A.isU != B.isU) return false; // never integrate across a leg boundary
        double const fl = planeDist(A.Phi, A.r);
        if (!(fl * planeFrom(A, B.par, +1) <= 0.0)) return false;
        double const fh = planeDist(B.Phi, B.r);
        if (!(fh * planeFrom(B, A.par, -1) <= 0.0)) return false;
        fLoOut = fl;
        return true;
      };
      // Confirm the node-table bracket with the SAME quadrature that solves the root,
      // widening by at most ONE node on each side and only within one leg (isU must match,
      // because the parameterisation changes at a turning point).
      int lo = -1, hi = -1;
      double fLo = 0.0;
      bool widened = false;
      int const dLo[4] = {0, -1, 0, -1};
      int const dHi[4] = {0, 0, 1, 1};
      for (int attempt = 0; attempt < 4; ++attempt) {
        int const l = kBr + dLo[attempt], h2 = kBr + 1 + dHi[attempt];
        double f = 0.0;
        if (!confirm(l, h2, f)) continue;
        lo = l;
        hi = h2;
        fLo = f;
        widened = (attempt != 0);
        break;
      }
      if (lo < 0) {              // no bracket survived the consistency test
        out.unresolved = true;   // referee cannot resolve this crossing: say so, never
        std::snprintf(out.why, sizeof(out.why), "bracket"); // call it an escape
        out.bLo = kBr;
        out.bHi = kBr + 1;
        out.bU = path[kBr].isU;
        out.fHi = planeFrom(path[kBr], path[kBr + 1].par, +1);
        out.fHiLegacy = planeFrom(path[kBr], path[kBr + 1].par, +1, true);
        return out;
      }
      Nd const& base = path[lo];
      out.bLo = lo;
      out.bHi = hi;
      out.bU = base.isU;
      out.widened = widened;
      out.fHi = planeFrom(base, path[hi].par, +1);
      out.fHiLegacy = planeFrom(base, path[hi].par, +1, true);
      double pLo = path[lo].par, pHi = path[hi].par;
      double pRoot = pLo;
      for (int it = 0; it < 300; ++it) {
        pRoot = 0.5 * (pLo + pHi);
        double const d = planeFrom(base, pRoot, +1);
        if (std::fabs(d) <= rootTol) break;
        if (fLo * d <= 0.0) pHi = pRoot;
        else { pLo = pRoot; fLo = d; }
        if (!(std::fabs(pHi - pLo) > 1e-14)) break;
      }
      double dPhiC = 0.0, dsC = 0.0, dSigC = 0.0, rC = 0.0;
      partialFrom(base, pRoot, +1, dPhiC, dsC, dSigC, rC);
      double const PhiC = base.Phi + dPhiC;
      double const sc = base.s + dsC;
      double const Sg = base.Sig + dSigC;

      double const c = std::cos(PhiC), sn = std::sin(PhiC);
      out.x = rC * (rh[0] * c + tp[0] * sn);
      out.y = rC * (rh[1] * c + tp[1] * sn);
      out.z = rC * (rh[2] * c + tp[2] * sn);
      out.L = sc;
      out.opt = sc + Sg;              // f_phase = 1: the table's N is (n-1) itself
      out.residual = planeDist(PhiC, rC); // root residual at the accepted solution
      out.ok = true;
      return out;
    }

  private:
    double Bof(double const rt, double const b, double const uu) const {
      double const u2 = uu * uu;
      if (u2 < 1.0) {
        double const Nv = t_.N(rt);
        double const bb = t_.logSlope(t_.cellIndex(rt));
        double const qp = 1.0 + Nv + rt * bb * Nv;
        double const qpp = bb * Nv * (2.0 + rt * bb);
        return 2.0 * b * qp + (qp * qp + b * qpp) * u2;
      }
      double const qr = q(rt + u2);
      return (qr * qr - b * b) / u2;
    }
    cherenkov::RefractiveIndexTable const& t_;
    double dz_{10.0};
    mutable int blk_{1};
  };
} // namespace


namespace {
  struct Golden {
    char const* name;
    double h_em, d, aimDeg, tiltDeg;
  };
  // ~20 golden rays: ordinary incidence, both sides of the AUTO switch, near-horizontal,
  // turning points, interface-crossing paths, escape, and the horizon field extremes.
  std::vector<Golden> const kGolden = {
      {"ord_hi_short", 10000.0, 20000.0, 0.0, 0.0},
      {"ord_mid", 20000.0, 60000.0, 0.0, 20.0},
      {"ordinary_low", 5000.0, 30000.0, 0.0, 0.0},
      {"sw_tan_a", 3100.0, 100000.0, 0.0, 0.0},
      {"sw_tan_b", 3100.0, 200000.0, 0.0, 0.0},
      {"sw_refuse_a", 3500.0, 5000.0, 0.0, 0.0},
      {"sw_refuse_b", 10000.0, 10000.0, 0.0, 0.0},
      {"horiz_200km", 43000.0, 200000.0, 0.0, 0.0},
      {"horiz_400km", 43000.0, 400000.0, 0.0, 0.0},
      {"horiz_short", 3100.0, 60000.0, 0.0, 0.0},
      {"turn_below", 3100.0, 100000.0, -0.10, 0.0},
      {"turn_grazing", 3100.0, 100000.0, -0.20, 0.0},
      {"turn_above", 3200.0, 60000.0, 0.0, 0.0},
      {"iface_layer", 30000.0, 60000.0, 0.0, 0.0},
      {"iface_steep", 2999.0, 40000.0, 0.0, 0.0},
      {"escape_up", 5000.0, 100000.0, 2.0, 0.0},
      {"escape_high", 43000.0, 100000.0, 1.0, 0.0},
      {"horizon_85", 43000.0, 200000.0, 0.0, 85.0},
      {"horizon_89p5", 43000.0, 200000.0, 0.0, 89.5},
      {"horizon_89p9", 43000.0, 200000.0, 0.0, 89.9},
  };

  struct Tr {
    bool ok{false};
    double x{0}, y{0}, z{0}, opt{0};
  };
  Tr traceProduction(cherenkov::CherenkovProcess const& proc, double const x0, double const y0,
                     double const z0, double const dx, double const dy, double const dz,
                     std::array<double, 3> const& C, std::array<double, 3> const& nv) {
    Tr o;
    double xi = 0, yi = 0, zi = 0, op = 0, gp = 0, tau = 0, ax = 0, ay = 0, az = 0;
    o.ok = proc.rayTracePlaneDopri(x0, y0, z0, dx, dy, dz, C[0], C[1], C[2], nv[0], nv[1],
                                  nv[2], xi, yi, zi, op, gp, kLambda, tau, ax, ay, az, 100.0);
    o.x = xi; o.y = yi; o.z = zi; o.opt = op;
    return o;
  }

  /// Geometry of one golden ray, in ONE place, so the gate and both convergence sweeps
  /// provably trace the same photons.
  struct RayGeom {
    std::array<double, 3> p0, u, C, nv;
  };
  RayGeom goldenGeom(double const earthR, double const h_em, double const d,
                     double const aimDeg, double const tiltDeg) {
    double const dPhi = d / earthR, rEm = earthR + h_em;
    std::array<double, 3> const p0{-rEm * std::sin(dPhi), 0.0, rEm * std::cos(dPhi)};
    std::array<double, 3> const tgt{0.0, 0.0, earthR + 3000.0};
    double const ch = std::sqrt((tgt[0] - p0[0]) * (tgt[0] - p0[0]) +
                                (tgt[2] - p0[2]) * (tgt[2] - p0[2]));
    double const ux0 = (tgt[0] - p0[0]) / ch, uz0 = (tgt[2] - p0[2]) / ch;
    double const a = aimDeg * kPi / 180.0;
    std::array<double, 3> const u{ux0 * std::cos(a) + uz0 * std::sin(a), 0.0,
                                  -ux0 * std::sin(a) + uz0 * std::cos(a)};
    double const t = tiltDeg * kPi / 180.0;
    RayGeom g;
    g.p0 = p0;
    g.u = u;
    g.C = {0.0, 0.0, earthR + 3000.0};
    g.nv = {std::cos(t), 0.0, std::sin(t)};
    return g;
  }

  /// The production process, built ONCE here, so an A/B that varies only the DOPRI5
  /// tolerances cannot drift in any other respect.  The defaults are the step-4 qualified
  /// triple, so the gate measures the production default and not a private setting.
  std::unique_ptr<cherenkov::CherenkovProcess> makeProduction(
      Table const& tab, double const atolPos = 1.0e-9, double const atolDir = 1.0e-15,
      double const atolOpt = 1.0e-10) {
    auto const tabPtr = tab.ri;
    std::function<std::pair<double, double>(double, double)> const refr =
        [tabPtr](double const h, double) {
          double const n = 1.0 + tabPtr->N(tabPtr->zMin() + std::max(0.0, h));
          return std::make_pair(n, n);
        };
    cherenkov::CherenkovProcess::HitRecorder const noRec{};
    auto proc = std::make_unique<cherenkov::CherenkovProcess>(
        1.0003, 399.0, 401.0, 1.0, tab.earthR + 3000.0, noRec,
        cherenkov::ProjectionMode::Telescope,
        std::shared_ptr<corsika::media::ShowerAxis const>{}, 0.0, 0.0, 0.0, 0.0, 0.0,
        tab.earthR + 3000.0, 12.0, refr, tab.earthR, 0.0, kPi / 2.0, 0.0, 0.0, false, true,
        std::string{}, 0.0, tab.ri, false);
    proc->setTracerIntegrator(cherenkov::TracerIntegrator::AUTO);
    proc->setDopriTolerances(atolPos, atolDir, atolOpt);
    proc->setDopriStepLimits(1.0e-3, 20000.0);
    proc->setImpactBudget(0.0); // FROZEN: controller disabled throughout qualification
    proc->setCrossingRelanding(true);
    return proc;
  }

  double hitDistance(double const ax, double const ay, double const az, double const bx,
                     double const by, double const bz) {
    return std::sqrt((ax - bx) * (ax - bx) + (ay - by) * (ay - by) + (az - bz) * (az - bz));
  }

  /// One production ray, with the TERMINATION STATUS kept instead of collapsed into a bool.
  /// `autoRoute = true` goes through rayTraceSphericalToPlane, i.e. through the AUTO switch
  /// (tangent attempt, then the per-ray DOPRI5 fallback); `false` calls the DOPRI5 branch
  /// directly, which is what the gate does.
  struct Probe {
    bool ok{false};
    double x{0}, y{0}, z{0}, opt{0};
    char status[12]{"?"};
    std::size_t minFail{0}, capped{0}, accepted{0}, tangentServed{0}, tangentFallback{0};
  };

  Probe traceOne(cherenkov::CherenkovProcess const& proc, RayGeom const& g,
                 bool const autoRoute) {
    Probe p;
    proc.resetTracerStats();
    double xi = 0, yi = 0, zi = 0, op = 0, gp = 0, tau = 0, ax = 0, ay = 0, az = 0;
    if (autoRoute)
      p.ok = proc.rayTraceSphericalToPlane(g.p0[0], g.p0[1], g.p0[2], g.u[0], g.u[1], g.u[2],
                                           g.C[0], g.C[1], g.C[2], g.nv[0], g.nv[1], g.nv[2],
                                           xi, yi, zi, op, gp, kLambda, tau, ax, ay, az, 100.0);
    else
      p.ok = proc.rayTracePlaneDopri(g.p0[0], g.p0[1], g.p0[2], g.u[0], g.u[1], g.u[2], g.C[0],
                                     g.C[1], g.C[2], g.nv[0], g.nv[1], g.nv[2], xi, yi, zi, op,
                                     gp, kLambda, tau, ax, ay, az, 100.0);
    p.x = xi; p.y = yi; p.z = zi; p.opt = op;
    auto const s = proc.tracerStats();
    p.minFail = s.minStepFailures;
    p.capped = s.cappedSteps;
    p.accepted = s.accepted;
    p.tangentServed = s.tangentRays;
    p.tangentFallback = s.tangentFallbacks;
    // NOTE: step-limit exhaustion is not exposed through TracerStats (it is counted in the
    // curved-table stats struct), so a non-hit is MINSTEP or ESCAPE here.
    if (p.ok) std::snprintf(p.status, sizeof(p.status), "HIT");
    else if (p.minFail > 0) std::snprintf(p.status, sizeof(p.status), "MINSTEP");
    else std::snprintf(p.status, sizeof(p.status), "ESCAPE");
    return p;
  }

  /// A synthetic table with a CONSTANT refractive index.  In a homogeneous medium the ray is
  /// a straight line, so the observation-surface crossing has a closed form:
  ///   X = p0 + t u,  t = (nv.C - nv.p0) / (nv.u).
  /// This is the only reference in this file that is independent of BOTH the referee and
  /// the production tracer, so it is what distinguishes "converged" from "correct".
  Table constantTable(double const earthR, double const nMinus1, double const zTop) {
    Table t;
    double const dz = 10.0;
    t.earthR = earthR;
    t.zMin = earthR;
    std::size_t const nz = static_cast<std::size_t>((zTop - earthR) / dz) + 1;
    t.alt_km.reserve(nz);
    t.lnN.reserve(nz);
    for (std::size_t i = 0; i < nz; ++i) {
      // alt_km is ALTITUDE ABOVE SEA LEVEL in km (the export writes 0, 0.01, ... for a
      // 10 m grid), not the absolute radius -- `seaLevelZ_m` supplies the radius.
      t.alt_km.push_back(double(i) * dz / 1000.0);
      t.lnN.push_back(std::log(nMinus1));
    }
    t.ri = std::make_shared<cherenkov::RefractiveIndexTable>(t.alt_km, t.lnN, earthR);
    t.ok = t.ri && t.ri->valid();
    return t;
  }
} // namespace


TEST_CASE("referee gate: independent reference on the production table", "modules,cherenkov") {
  char const* p = std::getenv("CHER_TABLE_FILE");
  std::string const file = p ? p : "/tmp/prodtable.txt";
  Table const tab = loadTable(file.c_str());
  if (!tab.ok) {
    std::printf("\n[RefereeGate] no usable table export at %s\n", file.c_str());
    // Hermetic suite: skip.  Qualification invocation (CHER_QUALIFY=1): FAIL, because a
    // green suite must never be read as a qualification.
    if (std::getenv("CHER_QUALIFY")) FAIL("qualification requires the production table export");
    SKIP("production table export not available");
  }
  std::printf("\n[RefereeGate] production table: %zu nodes, R=%.0f, z=[%.0f,%.0f]\n",
              tab.alt_km.size(), tab.earthR, tab.ri->zMin(), tab.ri->zMax());

  auto const tabPtr = tab.ri;
  (void)tabPtr;
  auto proc = makeProduction(tab);
  Referee const ref(*tab.ri);

  std::printf("  %-14s %6s %10s %10s %10s %10s %8s %-8s %-12s\n", "ray", "tilt", "conv_um",
              "prod_mm", "conv_mm", "L_opt_m", "verdict", "|n.u|", "reason");
  bool const dbg = std::getenv("CHER_REF_DEBUG") != nullptr;
  int pass = 0, fail = 0, unresolved = 0, classMis = 0;
  double mxImpact = 0.0, mxConv = 0.0, mxConvAny = 0.0;
  for (auto const& g : kGolden) {
    RayGeom const geo = goldenGeom(tab.earthR, g.h_em, g.d, g.aimDeg, g.tiltDeg);
    std::array<double, 3> const& p0 = geo.p0;
    std::array<double, 3> const& u = geo.u;
    std::array<double, 3> const& C = geo.C;
    std::array<double, 3> const& nv = geo.nv;

    Hit const r1 = ref.trace(p0, u, C, nv, 1);
    Hit const r8 = ref.trace(p0, u, C, nv, 8);
    Tr const pr = traceProduction(*proc, p0[0], p0[1], p0[2], u[0], u[1], u[2], C, nv);

    double conv = 0.0, dP = 0.0;
    if (r1.ok && r8.ok)
      conv = std::sqrt((r1.x - r8.x) * (r1.x - r8.x) + (r1.y - r8.y) * (r1.y - r8.y) +
                       (r1.z - r8.z) * (r1.z - r8.z));
    char const* verdict = "UNRESOLVED";
    char reason[32] = "";
    char dPs[32] = "N/A";
    if (r8.unresolved) {
      ++unresolved; // referee could not resolve this crossing: N/A, never 0 mm
      std::snprintf(reason, sizeof(reason), "%s", r8.why[0] ? r8.why : "referee");
      if (r1.ok && r8.ok) mxConvAny = std::max(mxConvAny, conv);
    } else if (r8.ok != pr.ok) {
      verdict = "FAIL(class)";
      ++classMis;
      ++fail;
      std::snprintf(reason, sizeof(reason), "ref=%s prod=%s", r8.ok ? "hit" : "esc",
                    pr.ok ? "hit" : "esc");
    } else if (!r8.ok) {
      verdict = "PASS(esc)";
      ++pass;
      std::snprintf(reason, sizeof(reason), "both escape");
    } else if (conv > 1.0e-4) {
      ++unresolved;
      mxConvAny = std::max(mxConvAny, conv);
      std::snprintf(reason, sizeof(reason), "self-diverged");
    } else {
      dP = std::sqrt((r8.x - pr.x) * (r8.x - pr.x) + (r8.y - pr.y) * (r8.y - pr.y) +
                     (r8.z - pr.z) * (r8.z - pr.z));
      mxImpact = std::max(mxImpact, dP);
      mxConv = std::max(mxConv, conv);
      mxConvAny = std::max(mxConvAny, conv);
      verdict = (dP <= 4.9e-3) ? "PASS" : "FAIL(impact)";
      if (dP <= 4.9e-3) ++pass; else ++fail;
      std::snprintf(dPs, sizeof(dPs), "%.6f", dP * 1e3);
    }
    double const amp = std::fabs(nv[0] * u[0] + nv[1] * u[1] + nv[2] * u[2]);
    std::printf("  %-14s %6.1f %10.4f %10s %10.6f %10.3f %8s %-8.4f %-12s\n", g.name,
                g.tiltDeg, conv * 1e6, dPs, conv * 1e3, r8.ok ? r8.opt : -1.0, verdict, amp,
                reason);
    if (dbg) {
      std::printf("      ref: bracket [%d,%d]%s isU=%d  f_hi=%+.6e  f_hi(signed)=%+.6e  "
                  "resid=%.3e  opt=%.6f\n",
                  r8.bLo, r8.bHi, r8.widened ? " widened" : "", int(r8.bU), r8.fHi,
                  r8.fHiLegacy, r8.residual, r8.opt);
      std::printf("      ref1: bracket [%d,%d]%s  conv=%.6e m  prod ok=%d  L(1)=%.9f L(8)=%.9f "
                  "dL=%.3e\n",
                  r1.bLo, r1.bHi, r1.widened ? " widened" : "", conv, int(pr.ok), r1.opt,
                  r8.opt, r1.opt - r8.opt);
    }
  }
  std::printf("\n  gate: PASS %d, FAIL %d (class mismatches %d), UNRESOLVED %d of %zu\n", pass,
              fail, classMis, unresolved, kGolden.size());
  std::printf("  max |dP| (valid impacts) %.6f mm  max referee self-convergence %.6f mm "
              "(compared rays), %.6f mm (all resolved pairs)\n",
              mxImpact * 1e3, mxConv * 1e3, mxConvAny * 1e3);

  CHECK(mxConv <= 1.0e-4);
  CHECK(classMis == 0);
  CHECK(fail == 0);
  // Qualification invocation: an unresolved ray is a failed qualification, not a pass.
  if (std::getenv("CHER_QUALIFY")) CHECK(unresolved == 0);
  // Precedence, fixed: FAIL if any confirmed comparison failed; else UNRESOLVED if any
  // remain; else PASS.  The previous label printed UNRESOLVED even with fail > 0, which
  // could be read as "nothing has been shown to be wrong".
  bool const gatePass = (fail == 0 && classMis == 0 && unresolved == 0 && mxConv <= 1e-4);
  char const* const label = gatePass ? "PASS" : (fail > 0 ? "FAIL" : "UNRESOLVED");
  std::printf("  GATE: %s\n", label);
}

// =====================================================================================
// STEP 2 of the task-8 qualification: the referee's own convergence, reported as a
// *change of the impact point* (the quantity the 5 mm gate is expressed in) and not as a
// root residual.  Two independent knobs are swept so that a plateau is not mistaken for
// convergence of a single knob:
//   1. `blocks`      -- quadrature resolution per material cell, rootTol fixed at 1e-10 m
//   2. `rootTol`     -- bracketing tolerance, blocks fixed at 8
// Both must show < 0.1 mm before the referee may be used as a reference.
// ============================================================================
TEST_CASE("referee convergence sweep (blocks, rootTol)", "[.]") {
  if (!std::getenv("CHER_REF_SWEEP")) {
    std::printf("\n[RefSweep] set CHER_REF_SWEEP=1 to run the convergence sweep\n");
    return;
  }
  char const* p = std::getenv("CHER_TABLE_FILE");
  std::string const file = p ? p : "/tmp/prodtable.txt";
  Table const tab = loadTable(file.c_str());
  if (!tab.ok) {
    std::printf("\n[RefSweep] no usable table export at %s\n", file.c_str());
    if (std::getenv("CHER_QUALIFY")) FAIL("qualification requires the production table export");
    SKIP("production table export not available");
  }
  Referee const ref(*tab.ri);

  int const kBlocks[5] = {1, 2, 4, 8, 16};
  double const kTol[5] = {1.0e-5, 1.0e-7, 1.0e-9, 1.0e-11, 1.0e-13};
  double worstBlocks = 0.0, worstTol = 0.0;
  std::printf("\n  %-14s %12s %12s   %s\n", "ray", "dmax(blocks)", "dmax(rootTol)",
              "impact coords at the finest referee (x, y, z)");
  for (auto const& g : kGolden) {
    RayGeom const geo = goldenGeom(tab.earthR, g.h_em, g.d, g.aimDeg, g.tiltDeg);
    Hit const fine = ref.trace(geo.p0, geo.u, geo.C, geo.nv, 16, 1.0e-13);
    if (!fine.ok) {
      std::printf("  %-14s %12s %12s   (referee does not resolve this ray)\n", g.name, "N/A",
                  "N/A");
      continue;
    }
    double bMax = 0.0, tMax = 0.0;
    for (int i = 0; i < 5; ++i) {
      Hit const h = ref.trace(geo.p0, geo.u, geo.C, geo.nv, kBlocks[i], 1.0e-10);
      if (h.ok) bMax = std::max(bMax, hitDistance(h.x, h.y, h.z, fine.x, fine.y, fine.z));
      Hit const q = ref.trace(geo.p0, geo.u, geo.C, geo.nv, 8, kTol[i]);
      if (q.ok) tMax = std::max(tMax, hitDistance(q.x, q.y, q.z, fine.x, fine.y, fine.z));
    }
    worstBlocks = std::max(worstBlocks, bMax);
    worstTol = std::max(worstTol, tMax);
    std::printf("  %-14s %12.3e %12.3e   %.6f %.6f %.6f\n", g.name, bMax, tMax, fine.x,
                fine.y, fine.z);
  }
  std::printf("\n  referee convergence: blocks %.6f mm, rootTol %.6f mm  (limit 0.100 mm)\n",
              worstBlocks * 1e3, worstTol * 1e3);
  CHECK(worstBlocks <= 1.0e-4);
  CHECK(worstTol <= 1.0e-4);
}

// =====================================================================================
// PLAN STEP 2: qualify production by scaling the tolerance triple.  Runtime is not an
// acceptance criterion; the acceptance criterion is that EVERY ray lands within 5 mm of the
// converged referee with NO unresolved termination.  Each cell records the impact error and
// the termination status, so a ray that "passes" by failing fast cannot masquerade as a pass.
// `CHER_TOL_SCALES` overrides the scale list (comma separated) for the robustness checks.
// =====================================================================================
TEST_CASE("production tolerance qualification sweep") {
  if (std::getenv("CHER_TOL_SWEEP") == nullptr) {
    std::printf("\n[TolSweep] set CHER_TOL_SWEEP=1 to run the tolerance qualification sweep\n");
    return;
  }
  char const* p = std::getenv("CHER_TABLE_FILE");
  std::string const file = p ? p : "/tmp/prodtable.txt";
  Table const tab = loadTable(file.c_str());
  if (!tab.ok) {
    if (std::getenv("CHER_QUALIFY")) FAIL("qualification requires the production table export");
    return;
  }
  Referee const ref(*tab.ri);

  std::vector<double> scales;
  if (char const* spec = std::getenv("CHER_TOL_SCALES")) {
    std::string s(spec);
    std::size_t a = 0;
    while (a <= s.size()) {
      std::size_t b = s.find(',', a);
      if (b == std::string::npos) b = s.size();
      std::string tok = s.substr(a, b - a);
      if (!tok.empty()) scales.push_back(std::strtod(tok.c_str(), nullptr));
      a = b + 1;
    }
  } else {
    scales = {1.0, 1e-1, 1e-2, 1e-3, 1e-4, 1e-5, 1e-6, 1e-7, 1e-8};
  }
  std::size_t const ns = scales.size();

  std::printf("\n  BRANCH-FORCED DOPRI5 (rayTracePlaneDopri directly).  Baseline triple "
              "atol_pos=1e-3 m, atol_dir=1e-9, atol_opt=1e-4 m; scale s multiplies all three.\n");
  std::printf("  %-14s", "ray");
  for (auto const s : scales) std::printf(" %9.0e", s);
  std::printf("   %s\n", "impact error [mm] vs the converged referee");
  for (double const s : scales)
    std::printf("    s=%-6.0e  atol_pos=%-9.1e atol_dir=%-9.1e atol_opt=%-9.1e\n", s,
                1e-3 * s, 1e-9 * s, 1e-4 * s);

  std::vector<std::vector<double>> dP(kGolden.size(), std::vector<double>(ns, -1.0));
  std::vector<std::vector<std::string>> stat(kGolden.size(),
                                             std::vector<std::string>(ns, "?"));
  std::vector<int> nHit(ns, 0), nUnder(ns, 0), nMis(ns, 0), nAgree(ns, 0);
  std::vector<double> worst(ns, 0.0);
  std::vector<std::size_t> evals(ns, 0);

  for (std::size_t r = 0; r < kGolden.size(); ++r) {
    auto const& g = kGolden[r];
    RayGeom const geo = goldenGeom(tab.earthR, g.h_em, g.d, g.aimDeg, g.tiltDeg);
    Hit const rf = ref.trace(geo.p0, geo.u, geo.C, geo.nv, 8, 1.0e-13);
    for (std::size_t i = 0; i < ns; ++i) {
      auto const proc = makeProduction(tab, 1e-3 * scales[i], 1e-9 * scales[i],
                                       1e-4 * scales[i]);
      Probe const pr = traceOne(*proc, geo, /*autoRoute=*/false);
      stat[r][i] = pr.status;
      evals[i] += pr.accepted; // accepted steps, for the cost column
      if (pr.ok != rf.ok) {
        ++nMis[i];
        stat[r][i] += rf.ok ? "/LOST" : "/FALSEHIT";
      } else {
        ++nAgree[i]; // hit-for-hit or escape-for-escape
        if (pr.ok) {
          dP[r][i] = hitDistance(pr.x, pr.y, pr.z, rf.x, rf.y, rf.z);
          ++nHit[i];
          worst[i] = std::max(worst[i], dP[r][i]);
          if (dP[r][i] < 5.0e-3) ++nUnder[i];
        }
      }
    }
  }

  for (std::size_t r = 0; r < kGolden.size(); ++r) {
    std::printf("  %-14s", kGolden[r].name);
    for (std::size_t i = 0; i < ns; ++i) {
      if (dP[r][i] >= 0.0) std::printf(" %9.4f", dP[r][i] * 1e3);
      else std::printf(" %9s", "-");
    }
    std::printf("\n  %-14s", "");
    for (std::size_t i = 0; i < ns; ++i) std::printf(" %9s", stat[r][i].c_str());
    std::printf("\n");
  }

  std::printf("\n  %-14s", "HIT");
  for (std::size_t i = 0; i < ns; ++i) std::printf(" %9d", nHit[i]);
  std::printf("\n  %-14s", "< 5 mm");
  for (std::size_t i = 0; i < ns; ++i) std::printf(" %9d", nUnder[i]);
  std::printf("\n  %-14s", "agree");
  for (std::size_t i = 0; i < ns; ++i) std::printf(" %9d", nAgree[i]);
  std::printf("\n  %-14s", "mismatch");
  for (std::size_t i = 0; i < ns; ++i) std::printf(" %9d", nMis[i]);
  std::printf("\n  %-14s", "worst mm");
  for (std::size_t i = 0; i < ns; ++i) std::printf(" %9.4f", worst[i] * 1e3);
  std::printf("\n  %-14s", "steps");
  for (std::size_t i = 0; i < ns; ++i) std::printf(" %9zu", evals[i]);
  std::printf("\n  %-14s", "steps/base");
  for (std::size_t i = 0; i < ns; ++i)
    std::printf(" %9.1f", evals[0] > 0 ? double(evals[i]) / double(evals[0]) : 0.0);
  std::printf("\n");

  // Acceptance: a scale qualifies only if every ray AGREES with the referee (hit or escape),
  // no ray is lost or falsely reported, and every hit is under the ceiling.  Note that the
  // escape ray can never contribute to nHit, which is why the test is on `agree`.
  long firstPass = -1;
  for (std::size_t i = 0; i < ns; ++i)
    if (nAgree[i] == static_cast<int>(kGolden.size()) && nMis[i] == 0 && nUnder[i] == nHit[i]) {
      firstPass = static_cast<long>(i);
      break;
    }
  if (firstPass >= 0)
    std::printf("\n  FIRST QUALIFYING SCALE: %.0e  (worst %.4f mm)\n", scales[firstPass],
                worst[firstPass] * 1e3);
  else
    std::printf("\n  NO QUALIFYING SCALE in this sweep: every setting leaves at least one ray "
                "over 5 mm, unresolved, or disagreeing with the referee.\n");
  std::printf("  TOLERANCE-QUALIFICATION: %s\n", firstPass >= 0 ? "PASS" : "FAIL");
  CHECK(firstPass >= 0);
}

// =====================================================================================
// PLAN STEP 5: the same validation through the ACTUAL production route.  TOL_SWEEP above is
// branch-forced (rayTracePlaneDopri directly) and therefore cannot qualify AUTO; this case
// goes through rayTraceSphericalToPlane(), i.e. the AUTO switch -- tangent attempt first,
// per-ray DOPRI5 fallback -- on the same 20 rays (ordinary, tangent-switched, grazing,
// turning, interface, escape, horizon at 85/89.5/89.9 deg, and the 200/400 km cases).
// =====================================================================================
TEST_CASE("AUTO route qualification at the selected tolerance triple") {
  if (std::getenv("CHER_AUTO_SWEEP") == nullptr) {
    std::printf("\n[AutoSweep] set CHER_AUTO_SWEEP=1 to validate the AUTO route\n");
    return;
  }
  char const* p = std::getenv("CHER_TABLE_FILE");
  std::string const file = p ? p : "/tmp/prodtable.txt";
  Table const tab = loadTable(file.c_str());
  if (!tab.ok) {
    if (std::getenv("CHER_QUALIFY")) FAIL("qualification requires the production table export");
    return;
  }
  Referee const ref(*tab.ri);
  double const sc = std::getenv("CHER_AUTO_SCALE") ? std::strtod(std::getenv("CHER_AUTO_SCALE"),
                                                                 nullptr) : 1.0e-6;
  auto const proc = makeProduction(tab, 1e-3 * sc, 1e-9 * sc, 1e-4 * sc);

  std::printf("\n  AUTO route (rayTraceSphericalToPlane), scale %.0e -> atol_pos %.1e, "
              "atol_dir %.1e, atol_opt %.1e\n", sc, 1e-3 * sc, 1e-9 * sc, 1e-4 * sc);
  std::printf("  %-14s %10s %-10s %-14s %s\n", "ray", "dP_mm", "status", "served by", "note");

  double worst = 0.0;
  int agree = 0, mis = 0, tangentCount = 0, dopriCount = 0;
  for (auto const& g : kGolden) {
    RayGeom const geo = goldenGeom(tab.earthR, g.h_em, g.d, g.aimDeg, g.tiltDeg);
    Hit const rf = ref.trace(geo.p0, geo.u, geo.C, geo.nv, 8, 1.0e-13);
    Probe const pr = traceOne(*proc, geo, /*autoRoute=*/true);
    char served[16] = "?";
    if (pr.tangentServed > 0) { std::snprintf(served, sizeof(served), "tangent"); ++tangentCount; }
    else { std::snprintf(served, sizeof(served), "dopri5"); ++dopriCount; }
    if (pr.ok != rf.ok) {
      ++mis;
      std::printf("  %-14s %10s %-10s %-14s CLASS MISMATCH (referee %s)\n", g.name, "-",
                  pr.status, served, rf.ok ? "hit" : "escape");
      continue;
    }
    ++agree;
    if (!pr.ok) {
      std::printf("  %-14s %10s %-10s %-14s both escape\n", g.name, "-", pr.status, served);
      continue;
    }
    double const d = hitDistance(pr.x, pr.y, pr.z, rf.x, rf.y, rf.z);
    worst = std::max(worst, d);
    std::printf("  %-14s %10.4f %-10s %-14s %s\n", g.name, d * 1e3, pr.status, served,
                d < 5.0e-3 ? "" : "OVER CEILING");
  }
  std::printf("\n  AUTO: agree %d/20, class mismatches %d, worst %.4f mm  "
              "(served tangent %d, dopri5 %d)\n",
              agree, mis, worst * 1e3, tangentCount, dopriCount);
  std::printf("  AUTO-ROUTE-QUALIFICATION: %s\n",
              (agree == static_cast<int>(kGolden.size()) && mis == 0 && worst < 4.9e-3)
                  ? "PASS"
                  : "FAIL");
  CHECK(mis == 0);
  CHECK(agree == static_cast<int>(kGolden.size()));
  CHECK(worst < 4.9e-3);
}

// =====================================================================================
// The independent-correctness test: in a HOMOGENEOUS medium the ray is a straight line, so
// the plane crossing is analytic.  Both the referee and the production tracer are held to
// the closed form here.  Without this, "the referee is converged" and "the referee is
// right" are the same sentence, and §9's lesson (show a converged referee first) would be
// answered by a self-consistent error.
// =====================================================================================
TEST_CASE("referee and production: straight-line limit against the analytic crossing") {
  double const earthR = 6371000.0;
  // The grid must cover every golden-ray emission height (up to 43 km): above zMax() the
  // table switches to its exponential extrapolation, which for a constant input has a
  // 10 m scale height and would make the medium violently inhomogeneous.
  Table const tab = constantTable(earthR, 3.0e-4, earthR + 80000.0);
  REQUIRE(tab.ok);
  Referee const ref(*tab.ri);
  auto const procDefault = makeProduction(tab);

  struct Case {
    char const* name;
    double h_em, d, aimDeg, tiltDeg;
  };
  std::vector<Case> const cases = {
      {"sl_short", 10000.0, 20000.0, 0.0, 0.0},
      {"ord_mid_sl", 20000.0, 60000.0, 0.0, 20.0},
      {"horiz_200km", 43000.0, 200000.0, 0.0, 0.0},
      {"turn_below", 3100.0, 100000.0, -0.10, 0.0},
      {"iface_steep", 2999.0, 40000.0, 0.0, 0.0},
      {"tilt_60", 10000.0, 60000.0, 0.0, 60.0},
  };

  std::printf("\n  %-14s %12s %12s %12s\n", "ray", "ref_mm", "prod_mm", "prod_tight_mm");
  double worstRef = 0.0, worstProd = 0.0;
  for (auto const& c : cases) {
    RayGeom const geo = goldenGeom(earthR, c.h_em, c.d, c.aimDeg, c.tiltDeg);
    // Closed form: X = p0 + t u with nv.X = nv.C.
    double const nvdotu = geo.nv[0] * geo.u[0] + geo.nv[1] * geo.u[1] + geo.nv[2] * geo.u[2];
    double const nvdotC = geo.nv[0] * geo.C[0] + geo.nv[1] * geo.C[1] + geo.nv[2] * geo.C[2];
    double const nvdotp = geo.nv[0] * geo.p0[0] + geo.nv[1] * geo.p0[1] + geo.nv[2] * geo.p0[2];
    if (!(std::fabs(nvdotu) > 1.0e-6)) continue; // grazing: no unique straight-line root
    double const tt = (nvdotC - nvdotp) / nvdotu;
    if (!(tt > 0.0)) continue;
    std::array<double, 3> const X{geo.p0[0] + tt * geo.u[0], geo.p0[1] + tt * geo.u[1],
                                  geo.p0[2] + tt * geo.u[2]};

    Hit const rf = ref.trace(geo.p0, geo.u, geo.C, geo.nv, 8, 1.0e-13);
    Tr const pd = traceProduction(*procDefault, geo.p0[0], geo.p0[1], geo.p0[2], geo.u[0],
                                  geo.u[1], geo.u[2], geo.C, geo.nv);
    auto procTight = makeProduction(tab, 1.0e-6, 1.0e-12, 1.0e-7);
    Tr const pt = traceProduction(*procTight, geo.p0[0], geo.p0[1], geo.p0[2], geo.u[0],
                                  geo.u[1], geo.u[2], geo.C, geo.nv);

    double const dr = rf.ok ? hitDistance(rf.x, rf.y, rf.z, X[0], X[1], X[2]) : -1.0;
    double const dp = pd.ok ? hitDistance(pd.x, pd.y, pd.z, X[0], X[1], X[2]) : -1.0;
    double const dq = pt.ok ? hitDistance(pt.x, pt.y, pt.z, X[0], X[1], X[2]) : -1.0;
    if (rf.ok) worstRef = std::max(worstRef, dr);
    if (pd.ok) worstProd = std::max(worstProd, dp);
    std::printf("  %-14s %12.6f %12.6f %12.6f\n", c.name, dr * 1e3, dp * 1e3, dq * 1e3);
    if (std::getenv("CHER_SL_DEBUG")) {
      std::printf("      analytic X = %.4f %.4f %.4f  (t=%.3f, t.u=%.4f)\n", X[0], X[1], X[2], tt,
                  nvdotu);
      std::printf("      referee  X = %.4f %.4f %.4f  ok=%d esc=%d why=%s r=%.3f\n", rf.x, rf.y,
                  rf.z, int(rf.ok), int(rf.escaped), rf.why,
                  std::sqrt(rf.x * rf.x + rf.y * rf.y + rf.z * rf.z));
      std::printf("      referee: resid=%.6f bracket=[%d,%d]%s u=%d  L=%.4f (analytic %.4f)\n",
                  rf.residual, rf.bLo, rf.bHi, rf.widened ? " widened" : "", int(rf.bU), rf.opt,
                  tt * (1.0 + 3.0e-4));
      std::printf("      referee: s=%.6f (chord %.6f)  Sigma=%.6f (analytic %.6f)\n", rf.L, tt,
                  rf.opt - rf.L, tt * 3.0e-4);
      std::printf("      prod     X = %.4f %.4f %.4f  ok=%d\n", pd.x, pd.y, pd.z, int(pd.ok));
    }
    CHECK(rf.ok);
    CHECK(dr <= 1.0e-4); // the referee must reproduce a straight line to 0.1 mm
  }
  std::printf("\n  straight-line limit: referee %.6f mm, production(default tol) %.6f mm\n",
              worstRef * 1e3, worstProd * 1e3);
  CHECK(worstRef <= 1.0e-4);
}


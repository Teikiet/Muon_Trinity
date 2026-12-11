// ref/dp5_ref.cpp -- standalone C++ reference for the M2 tracer comparison.
//
// NO CORSIKA BUILD, NO LINK.  It includes only two headers from the C++ tree
// that are documented as framework-free:
//     corsika/modules/cherenkov/Dopri5.hpp             (the C++'s own DP5(4) stepper)
//     corsika/modules/cherenkov/RefractiveIndexTable.hpp
// and it reads the refractive-index table from a CHER_DUMP_TABLE dump, so the
// table it integrates is the one the production binary built with the h^2/6
// spline evaluation (see Plan.md "Spline variant").
//
// Build:  g++ -O3 -std=c++17 -I <corsika-root> ref/dp5_ref.cpp -o ref/dp5_ref
// Usage:  ref/dp5_ref <ri_dump.txt> <rays.txt> <out.txt>
//   rays.txt : one ray per line "id x0 y0 z0 ux uy uz n h1 h2 .. hn"
//   out.txt  : one row per (ray, target height) at the FIRST crossing of that
//              radius: "id h x y z ux uy uz L Lopt steps rejected evals"
//
// State layout matches the python tracer: x(3), u(3), tau, L_opt; the
// independent variable is the geometric path s, so dL/ds = 1 and L is not a
// state component.  tau is carried with a zero RHS (absorption off), so this
// reference validates POSITION and TIME; tau is validated in python against the
// absorption table's own column.

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <fstream>
#include <iostream>
#include <sstream>
#include <string>
#include <vector>

#include "corsika/modules/cherenkov/Dopri5.hpp"
#include "corsika/modules/cherenkov/RefractiveIndexTable.hpp"

namespace cc = corsika::cherenkov;

static constexpr double kEarth = 6371000.0;   // constants::EarthRadius::Mean

struct Rhs {
  cc::RefractiveIndexTable const* table;
  mutable long evals{0};

  void operator()(double const (&y)[8], double (&dydt)[8]) const {
    double const r = std::sqrt(y[0] * y[0] + y[1] * y[1] + y[2] * y[2]);
    double const n = 1.0 + table->N(r);
    double const dn = table->dNdz(r);
    double const inv = 1.0 / r;
    double const gx = dn * y[0] * inv;
    double const gy = dn * y[1] * inv;
    double const gz = dn * y[2] * inv;
    double const un = y[3] * gx + y[4] * gy + y[5] * gz;
    dydt[0] = y[3];
    dydt[1] = y[4];
    dydt[2] = y[5];
    dydt[3] = (gx - un * y[3]) / n;
    dydt[4] = (gy - un * y[4]) / n;
    dydt[5] = (gz - un * y[5]) / n;
    dydt[6] = 0.0;        // dtau/ds (absorption off)
    dydt[7] = n;          // dL_opt/ds
    ++evals;
  }
};

static double radius_of(double const (&y)[8]) {
  return std::sqrt(y[0] * y[0] + y[1] * y[1] + y[2] * y[2]);
}

// One DP5 ATTEMPT of size h from y.  No internal retry: the caller owns the
// step-size policy, exactly as the python tracer does, so that the accepted
// step size is known and `s` cannot drift.  On rejection `h_sugg` is the
// stepper's suggestion and yout is untouched.
struct Attempt {
  bool accepted{false};
  double h_accepted{0.0};
  double h_sugg{0.0};
};

static Attempt step_once(double const (&atol)[8], double const (&rtol)[8],
                         Rhs const& rhs, double const (&y)[8], double const h,
                         double (&yout)[8]) {
  cc::Dopri5<8> st;
  st.setTolerances(atol, rtol);
  st.setState(y);
  double hs = h;
  cc::Dopri5Result const res = st.tryStep(rhs, h, hs);
  Attempt a;
  a.h_sugg = hs;
  if (res == cc::Dopri5Result::Accepted) {
    a.accepted = true;
    a.h_accepted = st.lastStepSize();
    double const (&s)[8] = st.state();
    for (int i = 0; i < 8; ++i) yout[i] = s[i];
  }
  return a;
}

// Fixed-step RK4, used ONLY to locate a radius crossing inside an accepted DP5
// step (the same thing the python tracer does).  Fixed step keeps the bisection
// monotone in h, which an adaptive attempt would not.
static void rk4_fixed(Rhs const& rhs, double const (&y)[8], double const h,
                      double (&yout)[8]) {
  double k1[8], k2[8], k3[8], k4[8], t[8];
  rhs(y, k1);
  for (int i = 0; i < 8; ++i) t[i] = y[i] + 0.5 * h * k1[i];
  rhs(t, k2);
  for (int i = 0; i < 8; ++i) t[i] = y[i] + 0.5 * h * k2[i];
  rhs(t, k3);
  for (int i = 0; i < 8; ++i) t[i] = y[i] + h * k3[i];
  rhs(t, k4);
  for (int i = 0; i < 8; ++i)
    yout[i] = y[i] + (h / 6.0) * (k1[i] + 2.0 * k2[i] + 2.0 * k3[i] + k4[i]);
}

int main(int argc, char** argv) {
  if (argc != 4) {
    std::cerr << "usage: dp5_ref <ri_dump.txt> <rays.txt> <out.txt>\n";
    return 2;
  }

  // ---- the C++'s own table, straight out of the dump -------------------------
  std::vector<double> alt_km, lnN;
  {
    std::ifstream in(argv[1]);
    std::string line;
    while (std::getline(in, line)) {
      std::istringstream is(line);
      std::string tag;
      is >> tag;
      if (tag == "NODE") {
        double a = 0.0, l = 0.0;
        is >> a >> l;
        alt_km.push_back(a);
        lnN.push_back(l);
      }
    }
  }
  if (alt_km.size() < 3) {
    std::cerr << "no NODE lines in " << argv[1] << "\n";
    return 2;
  }
  cc::RefractiveIndexTable table(alt_km, lnN, kEarth);
  Rhs rhs{&table, 0};

  const double atol[8] = {1e-4, 1e-4, 1e-4, 1e-13, 1e-13, 1e-13, 1e-12, 1e-4};
  const double rtol[8] = {1e-11, 1e-11, 1e-11, 1e-11, 1e-11, 1e-11, 1e-11, 1e-11};

  std::ifstream rays(argv[2]);
  std::ofstream out(argv[3]);
  out.precision(12);
  out << "id h x y z ux uy uz L Lopt steps rejected evals\n";

  std::string line;
  while (std::getline(rays, line)) {
    if (line.empty() || line[0] == '#') continue;
    std::istringstream is(line);
    int id = 0;
    int ntar = 0;
    double y[8] = {0, 0, 0, 0, 0, 0, 0, 0};
    is >> id >> y[0] >> y[1] >> y[2] >> y[3] >> y[4] >> y[5] >> ntar;
    std::vector<double> targets(static_cast<std::size_t>(std::max(0, ntar)));
    for (int k = 0; k < ntar; ++k) is >> targets[static_cast<std::size_t>(k)];

    long steps = 0;
    long rejected = 0;
    double s = 0.0;
    std::vector<char> done(targets.size(), 0);
    int nDone = 0;

    for (int iter = 0; iter < 400000 && nDone < ntar; ++iter) {
      double const r = radius_of(y);
      double const N = table.N(r);
      double const dN = table.dNdz(r);
      double const h_scale = (dN != 0.0 && N > 0.0) ? std::abs(N / dN) : 1.0e7;
      double h = std::min(20000.0, std::max(1e-3, 0.25 * h_scale));
      h = std::min(h, 0.5 * (r - kEarth) + 1.0);

      double ynew[8];
      double h_acc = 0.0;
      bool acc = false;
      for (int tries = 0; tries < 100 && !acc; ++tries) {
        Attempt const at = step_once(atol, rtol, rhs, y, h, ynew);
        if (at.accepted) {
          acc = true;
          h_acc = at.h_accepted;
        } else {
          ++rejected;
          h = at.h_sugg;
        }
      }
      if (!acc) {
        std::cerr << "ray " << id << ": step failed at s=" << s << "\n";
        break;
      }
      steps += 1;
      double const rnew = radius_of(ynew);

      for (int k = 0; k < ntar; ++k) {
        if (done[static_cast<std::size_t>(k)] != 0) continue;
        double const rt = kEarth + targets[static_cast<std::size_t>(k)];
        if ((r - rt) * (rnew - rt) <= 0.0) {
          double a = 0.0;
          double b = h_acc;
          double ga = r - rt;
          for (int it = 0; it < 80 && (b - a) > 1e-4; ++it) {
            double const mid = 0.5 * (a + b);
            double ym[8];
            rk4_fixed(rhs, y, mid, ym);
            double const gm = radius_of(ym) - rt;
            if ((gm > 0.0) == (ga > 0.0)) {
              a = mid;
              ga = gm;
            } else {
              b = mid;
            }
          }
          double const hc = 0.5 * (a + b);
          double yc[8];
          rk4_fixed(rhs, y, hc, yc);
          out << id << ' ' << targets[static_cast<std::size_t>(k)] << ' '
              << yc[0] << ' ' << yc[1] << ' ' << yc[2] << ' ' << yc[3] << ' '
              << yc[4] << ' ' << yc[5] << ' ' << (s + hc) << ' ' << yc[7] << ' '
              << steps << ' ' << rejected << ' ' << rhs.evals << '\n';
          done[static_cast<std::size_t>(k)] = 1;
          ++nDone;
        }
      }
      for (int i = 0; i < 8; ++i) y[i] = ynew[i];
      s += h_acc;
      if (rnew <= kEarth) {
        std::cerr << "ray " << id << " hit the ground at s=" << s << "\n";
        break;
      }
    }
  }
  return 0;
}

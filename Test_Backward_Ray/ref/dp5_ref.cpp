// ref/dp5_ref.cpp -- standalone C++ reference for the M2 / M2b tracer comparison.
//
// NO CORSIKA BUILD, NO LINK.  It includes only two headers from the C++ tree
// that are documented as framework-free:
//     corsika/modules/cherenkov/Dopri5.hpp             (the C++'s own DP5(4) stepper)
//     corsika/modules/cherenkov/RefractiveIndexTable.hpp
// and evaluates ONE of two atmosphere models:
//
//   --model spline      DEFAULT, the M2b PRIMARY reference.  The 50-node natural
//       cubic spline of ln(n-1), read from ref/spline50.txt and evaluated with
//       the CORRECTED denominator 3 (a true natural cubic) and an ANALYTIC
//       derivative.  This is the same model as tbr/model.py::AtmosphereModel, so
//       the comparison is *one model, two integrators* (python RK4 / C++ DP5) -
//       which is what the 1 cm / 0.01 ns gate is about.
//   --model production  SECONDARY, measurement only.  The C++ as built: the
//       0.01 km grid from the CHER_DUMP_TABLE dump through
//       cc::RefractiveIndexTable, i.e. the h^2/6 spline evaluation with a
//       derivative that is constant inside each 10 m cell.  Used to measure how
//       far the current production C++ is from the primary reference.
//
// Build:  g++ -O3 -std=c++17 -I <corsika-root> ref/dp5_ref.cpp -o ref/dp5_ref
//         (on CHPC: the spack gcc-13.3.0 below; /usr/bin/g++ is 8.5)
//         /uufs/chpc.utah.edu/sys/spack/v019/linux-rocky8-nehalem/gcc-8.5.0/\
//             gcc-13.3.0-7km3tumc7bhyfmhbb4pmymhhuqr362et/bin/g++
//
// Usage:  ref/dp5_ref <model-input> <rays.txt> <out.txt>
//                     [--model spline|production] [--tol-scale S]
//   model-input : ref/spline50.txt for --model spline
//                 the CHER_DUMP_TABLE dump for --model production
//   rays.txt    : one ray per line "id x0 y0 z0 ux uy uz n h1 h2 .. hn"
//   out.txt     : one row per (ray, target height) at the FIRST crossing of that
//                 radius: "id h x y z ux uy uz L Lopt steps rejected evals"
//   --tol-scale : multiplies the tolerances exactly as the python tracer's
//                 `scale` does, so both integrators can be walked along the same
//                 convergence sequence (default 1.0 = shipped settings).
//
// State layout matches the python tracer: x(3), u(3), tau, L_opt; the
// independent variable is the geometric path s, so dL/ds = 1 and L is not a
// state component.  tau is carried with a zero RHS (absorption off), so this
// reference validates POSITION and TIME; tau is validated in python against the
// absorption table's own column.

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <memory>
#include <sstream>
#include <string>
#include <utility>
#include <vector>

#include "corsika/modules/cherenkov/Dopri5.hpp"
#include "corsika/modules/cherenkov/RefractiveIndexTable.hpp"

namespace cc = corsika::cherenkov;

static constexpr double kEarth = 6371000.0;   // constants::EarthRadius::Mean
static constexpr double kDenominator = 3.0;   // the corrected spline evaluation

// ---- the model interface ----------------------------------------------------
// Everything the ray equation needs: N = n-1 and dN/d(absolute z).  Both models
// implement the python tracer's above/below policy, so the two tracers see the
// same function (Plan.md "Above-grid policy": n-1 = 0 above the model top).
struct Model {
  virtual ~Model() = default;
  virtual double N(double abs_z_m) const = 0;
  virtual double dNdz(double abs_z_m) const = 0;
};

// The C++ as built: the uniform 0.01 km grid, linear-in-ln interpolation and a
// piecewise-constant log slope.  A thin adapter on purpose - no arithmetic is
// duplicated here, so the production numbers cannot drift from the binary's.
struct ProductionModel final : Model {
  explicit ProductionModel(cc::RefractiveIndexTable t) : table(std::move(t)) {}
  double N(double z) const override { return table.N(z); }
  double dNdz(double z) const override { return table.dNdz(z); }
  cc::RefractiveIndexTable table;
};

// The M2b primary model: S(x) = natural cubic spline of ln(n-1) over the file's
// own nodes, evaluated with denominator 3 (the true natural cubic), N = exp(S)
// and dN/dh = N * S' with S' analytic from the same coefficients:
//
//   S (x) = A y1 + B y2 + ((A^3-A) c1 + (B^3-B) c2) h^2 / 3
//   S'(x) = (y2-y1)/h + h/3 * (-(3A^2-1) c1 + (3B^2-1) c2),  A = (x2-x)/h, B = (x-x1)/h
//
// Identical, term for term, to tbr/model.py::AtmosphereModel.S_and_dS.  There is
// no 10 m grid here at all, so dN/dh is continuous everywhere: that is the
// property the M2 finding asked for.
struct SplineModel final : Model {
  std::vector<double> alt_km;  // the file's nodes [km]
  std::vector<double> y;       // ln(n-1) at those nodes
  std::vector<double> c;       // spline coefficients c_j (= M_j / 2)
  double top_m{0.0};           // alt_km.back() * 1000
  double n0{0.0};              // exp(y.front())

  bool valid() const {
    return alt_km.size() >= 3 && alt_km.size() == y.size() && y.size() == c.size();
  }

  void S_and_dS(double h_m, double& S, double& dS_dm) const {
    double const x = h_m * 1.0e-3;
    std::size_t i2 = static_cast<std::size_t>(
        std::upper_bound(alt_km.begin(), alt_km.end(), x) - alt_km.begin());
    if (i2 < 1) i2 = 1;                                    // == python's clip(.., 1, n-1)
    if (i2 > alt_km.size() - 1) i2 = alt_km.size() - 1;
    std::size_t const i1 = i2 - 1;
    double const x1 = alt_km[i1];
    double const x2 = alt_km[i2];
    double const hw = x2 - x1;
    double const A = (x2 - x) / hw;
    double const B = (x - x1) / hw;
    double const y1 = y[i1], y2 = y[i2], c1 = c[i1], c2 = c[i2];
    S = A * y1 + B * y2 +
        ((A * A * A - A) * c1 + (B * B * B - B) * c2) * (hw * hw) / kDenominator;
    double const dS_km = (y2 - y1) / hw +
                         hw / kDenominator *
                             (-(3.0 * A * A - 1.0) * c1 + (3.0 * B * B - 1.0) * c2);
    dS_dm = dS_km * 1.0e-3;
  }

  double N(double abs_z_m) const override {
    double const h = abs_z_m - kEarth;
    if (h <= 0.0) return n0;
    if (h >= top_m) return 0.0;
    double S = 0.0, dS = 0.0;
    S_and_dS(h, S, dS);
    return std::exp(S);
  }

  double dNdz(double abs_z_m) const override {
    double const h = abs_z_m - kEarth;
    if (h <= 0.0 || h >= top_m) return 0.0;
    double S = 0.0, dS = 0.0;
    S_and_dS(h, S, dS);
    return std::exp(S) * dS;
  }
};

// ---- file readers ------------------------------------------------------------
static bool read_spline50(std::string const& path, SplineModel& m) {
  std::ifstream in(path);
  if (!in) return false;
  std::string line;
  while (std::getline(in, line)) {
    std::size_t const first = line.find_first_not_of(" \t\r");
    if (first == std::string::npos || line[first] == '#') continue;
    std::istringstream is(line);
    double a = 0.0, yy = 0.0, cc = 0.0;
    if (!(is >> a >> yy >> cc)) continue;
    m.alt_km.push_back(a);
    m.y.push_back(yy);
    m.c.push_back(cc);
  }
  if (!m.valid()) return false;
  m.top_m = m.alt_km.back() * 1000.0;
  m.n0 = std::exp(m.y.front());
  return true;
}

// The production dump: SEAL / NODE <alt_km> <lnN> / PROBE ... lines.
static bool read_dump_nodes(std::string const& path, std::vector<double>& alt_km,
                            std::vector<double>& lnN) {
  std::ifstream in(path);
  if (!in) return false;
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
  return alt_km.size() >= 3;
}

struct Rhs {
  Model const* model;
  mutable long evals{0};

  void operator()(double const (&y)[8], double (&dydt)[8]) const {
    double const r = std::sqrt(y[0] * y[0] + y[1] * y[1] + y[2] * y[2]);
    double const n = 1.0 + model->N(r);
    double const dn = model->dNdz(r);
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
// step size is known and `s` cannot drift.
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
  std::string model_kind = "spline";
  double tol_scale = 1.0;
  std::vector<std::string> pos;
  for (int i = 1; i < argc; ++i) {
    std::string const a(argv[i]);
    auto const eq = a.find('=');
    std::string const key = (eq == std::string::npos) ? a : a.substr(0, eq);
    if (key == "--model") {
      if (eq != std::string::npos) {
        model_kind = a.substr(eq + 1);
      } else if (i + 1 < argc) {
        model_kind = argv[++i];
      }
    } else if (key == "--tol-scale") {
      if (eq != std::string::npos) {
        tol_scale = std::atof(a.substr(eq + 1).c_str());
      } else if (i + 1 < argc) {
        tol_scale = std::atof(argv[++i]);
      }
    } else {
      pos.push_back(a);
    }
  }
  if (pos.size() != 3) {
    std::cerr << "usage: dp5_ref <model-input> <rays.txt> <out.txt>"
                 " [--model spline|production] [--tol-scale S]\n";
    return 2;
  }

  // ---- the model -------------------------------------------------------------
  std::unique_ptr<Model> model;
  if (model_kind == "spline") {
    auto m = std::make_unique<SplineModel>();
    if (!read_spline50(pos[0], *m)) {
      std::cerr << "cannot read the 50-node spline from " << pos[0]
                << " (need 'alt_km lnN c' rows)\n";
      return 2;
    }
    std::cout << "model spline: " << m->alt_km.size() << " nodes, 0.."
              << m->top_m << " m, denominator " << kDenominator << "\n";
    model = std::move(m);
  } else if (model_kind == "production") {
    std::vector<double> alt_km, lnN;
    if (!read_dump_nodes(pos[0], alt_km, lnN)) {
      std::cerr << "no NODE lines in " << pos[0] << "\n";
      return 2;
    }
    std::cout << "model production: " << alt_km.size() << " nodes, h^2/6 spline\n";
    model = std::make_unique<ProductionModel>(
        cc::RefractiveIndexTable(alt_km, lnN, kEarth));
  } else {
    std::cerr << "unknown --model " << model_kind << " (spline|production)\n";
    return 2;
  }
  Rhs rhs{model.get(), 0};

  const double sc = (tol_scale > 0.0) ? tol_scale : 1.0;
  const double atol[8] = {1e-4 * sc, 1e-4 * sc, 1e-4 * sc, 1e-13 * sc, 1e-13 * sc,
                          1e-13 * sc, 1e-12 * sc, 1e-4 * sc};
  const double rtol[8] = {1e-11 * sc, 1e-11 * sc, 1e-11 * sc, 1e-11 * sc,
                          1e-11 * sc, 1e-11 * sc, 1e-11 * sc, 1e-11 * sc};

  std::ifstream rays(pos[1]);
  std::ofstream out(pos[2]);
  if (!rays || !out) {
    std::cerr << "cannot open " << pos[1] << " or " << pos[2] << "\n";
    return 2;
  }
  out.precision(12);
  out << "# model " << model_kind << "  tol_scale " << sc << "\n";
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
    double path = 0.0;
    std::vector<char> done(targets.size(), 0);
    int nDone = 0;

    for (int iter = 0; iter < 400000 && nDone < ntar; ++iter) {
      double const r = radius_of(y);
      double const N = model->N(r);
      double const dN = model->dNdz(r);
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
        std::cerr << "ray " << id << ": step failed at s=" << path << "\n";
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
              << yc[4] << ' ' << yc[5] << ' ' << (path + hc) << ' ' << yc[7] << ' '
              << steps << ' ' << rejected << ' ' << rhs.evals << '\n';
          done[static_cast<std::size_t>(k)] = 1;
          ++nDone;
        }
      }
      for (int i = 0; i < 8; ++i) y[i] = ynew[i];
      path += h_acc;
      if (rnew <= kEarth) {
        std::cerr << "ray " << id << " hit the ground at s=" << path << "\n";
        break;
      }
    }
  }
  return 0;
}

// ref/dp5_plane_ref.cpp -- forward DOPRI5(4) plane-crossing reference.
//
// Standalone (no CORSIKA framework build): uses the fork's framework-free
// Dopri5.hpp and the primary 50-node spline (ref/spline50.txt).  One ray per
// input line:
//   row_id x y z dx dy dz f_phase f_group cx cy cz nx ny nz ground top
// Output (CSV, header first): first forward plane crossing, with the group
// optical path int(1 + N f_group) ds, plus the number of observation-sphere
// crossings before it.  Converged settings: rtol=1e-12, atol=1e-11, max step
// 1 m (the M7a gate settings).
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <memory>
#include <sstream>
#include <string>
#include <vector>

#include "corsika/modules/cherenkov/Dopri5.hpp"

namespace cc = corsika::cherenkov;
static constexpr double kEarth = 6371000.0;

struct SplineModel {
  std::vector<double> alt_km, y, c;
  double top_m{0.0}, n0{0.0};
  bool valid() const {
    return alt_km.size() >= 3 && y.size() == alt_km.size() && c.size() == alt_km.size();
  }
  void S_and_dS(double h_m, double& S, double& dS_m) const {
    double const x = h_m * 1.0e-3;
    std::size_t i2 = static_cast<std::size_t>(
        std::upper_bound(alt_km.begin(), alt_km.end(), x) - alt_km.begin());
    if (i2 < 1) i2 = 1;
    if (i2 > alt_km.size() - 1) i2 = alt_km.size() - 1;
    std::size_t const i1 = i2 - 1;
    double const x1 = alt_km[i1], x2 = alt_km[i2], hw = x2 - x1;
    double const A = (x2 - x) / hw, B = (x - x1) / hw;
    double const y1 = y[i1], y2 = y[i2], c1 = c[i1], c2 = c[i2];
    S = A * y1 + B * y2 +
        ((A * A * A - A) * c1 + (B * B * B - B) * c2) * (hw * hw) / 3.0;
    double const dS_km = (y2 - y1) / hw +
        hw / 3.0 * (-(3.0 * A * A - 1.0) * c1 + (3.0 * B * B - 1.0) * c2);
    dS_m = dS_km * 1.0e-3;
  }
  double N(double r) const {
    double const h = r - kEarth;
    if (h <= 0.0) return n0;
    if (h >= top_m) return 0.0;
    double S, dS;
    S_and_dS(h, S, dS);
    return std::exp(S);
  }
  double dNdz(double r) const {
    double const h = r - kEarth;
    if (h <= 0.0 || h >= top_m) return 0.0;
    double S, dS;
    S_and_dS(h, S, dS);
    return std::exp(S) * dS;
  }
};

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

struct Rhs {
  SplineModel const* model;
  double f_phase{1.0}, f_group{1.0};
  mutable long evals{0};
  void operator()(double const (&y)[8], double (&dydt)[8]) const {
    double const r = std::sqrt(y[0] * y[0] + y[1] * y[1] + y[2] * y[2]);
    double const N = model->N(r);
    double const dN = model->dNdz(r);
    double const n = 1.0 + f_phase * N;
    double const dn = f_phase * dN;
    double const inv = 1.0 / r;
    double const gx = dn * y[0] * inv, gy = dn * y[1] * inv, gz = dn * y[2] * inv;
    double const un = y[3] * gx + y[4] * gy + y[5] * gz;
    dydt[0] = y[3]; dydt[1] = y[4]; dydt[2] = y[5];
    dydt[3] = (gx - un * y[3]) / n;
    dydt[4] = (gy - un * y[4]) / n;
    dydt[5] = (gz - un * y[5]) / n;
    dydt[6] = 0.0;
    dydt[7] = 1.0 + f_group * N;
    ++evals;
  }
};

static double radius_of(double const (&y)[8]) {
  return std::sqrt(y[0] * y[0] + y[1] * y[1] + y[2] * y[2]);
}

static void rk4_fixed(Rhs const& rhs, double const (&y)[8], double h, double (&yout)[8]) {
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

static double plane_value(double const (&y)[8],
                          double const (&center)[3], double const (&normal)[3]) {
  double v = 0.0;
  for (int i = 0; i < 3; ++i) v += (y[i] - center[i]) * normal[i];
  return v;
}

int main(int argc, char** argv) {
  if (argc < 2) {
    std::cerr << "usage: dp5_plane_ref <spline50.txt> < rays.txt > out.csv\n";
    return 2;
  }
  SplineModel model;
  if (!read_spline50(argv[1], model)) {
    std::cerr << "cannot read " << argv[1] << "\n";
    return 2;
  }
  std::cout << std::setprecision(17);
  std::cout << "row_id,status,x_m,y_m,z_m,dx,dy,dz,L_m,Lopt_group_m,"
               "sphere_crossings,steps,rejected,evals\n";
  double const atol[8] = {1e-11, 1e-11, 1e-11, 1e-11, 1e-11, 1e-11, 1e-11, 1e-11};
  double const rtol[8] = {1e-12, 1e-12, 1e-12, 1e-12, 1e-12, 1e-12, 1e-12, 1e-12};
  double const max_step = 1.0;
  std::string line;
  while (std::getline(std::cin, line)) {
    if (line.empty() || line[0] == '#') continue;
    std::istringstream is(line);
    long row_id = 0;
    double x0[3], u0[3], center[3], normal[3], fp = 1.0, fg = 1.0;
    double ground = 0.0, top = 120000.0;
    if (!(is >> row_id >> x0[0] >> x0[1] >> x0[2] >> u0[0] >> u0[1] >> u0[2]
             >> fp >> fg >> center[0] >> center[1] >> center[2]
             >> normal[0] >> normal[1] >> normal[2] >> ground >> top)) continue;
    double un = std::sqrt(u0[0] * u0[0] + u0[1] * u0[1] + u0[2] * u0[2]);
    for (int i = 0; i < 3; ++i) u0[i] /= un;
    double nn = std::sqrt(normal[0] * normal[0] + normal[1] * normal[1] +
                          normal[2] * normal[2]);
    for (int i = 0; i < 3; ++i) normal[i] /= nn;
    Rhs rhs{&model, fp, fg, 0};
    double y[8] = {x0[0], x0[1], x0[2], u0[0], u0[1], u0[2], 0.0, 0.0};
    double path = 0.0;
    long steps = 0, rejected = 0;
    int sphere_cross = 0;
    std::string status = "max_path";
    double hit_y[8] = {0, 0, 0, 0, 0, 0, 0, 0};
    double hit_path = 0.0;
    for (int iter = 0; iter < 30000000; ++iter) {
      double const r = radius_of(y);
      double const N = model.N(r);
      double const dN = model.dNdz(r);
      double const h_scale = (dN != 0.0 && N > 0.0) ? std::abs(N / dN) : 1.0e7;
      double h = std::min(20000.0, std::max(1e-3, 0.25 * h_scale));
      h = std::min(h, 0.5 * (r - kEarth) + 1.0);
      h = std::min(h, max_step);
      double ynew[8] = {0, 0, 0, 0, 0, 0, 0, 0};
      double h_acc = 0.0;
      bool acc = false;
      for (int tries = 0; tries < 200 && !acc; ++tries) {
        cc::Dopri5<8> st;
        st.setTolerances(atol, rtol);
        st.setState(y);
        double hs = h;
        cc::Dopri5Result const res = st.tryStep(rhs, h, hs);
        if (res == cc::Dopri5Result::Accepted) {
          acc = true;
          h_acc = st.lastStepSize();
          double const (&s)[8] = st.state();
          for (int i = 0; i < 8; ++i) ynew[i] = s[i];
        } else {
          ++rejected;
          h = hs;
        }
      }
      if (!acc) { status = "step-fail"; break; }
      ++steps;
      double const rnew = radius_of(ynew);
      double const f0 = plane_value(y, center, normal);
      double const f1 = plane_value(ynew, center, normal);
      double const r_obs = kEarth + 2944.0;
      if ((r - r_obs) * (rnew - r_obs) <= 0.0) ++sphere_cross;
      bool stop = false;
      if (f0 * f1 <= 0.0) {
        double a = 0.0, b = h_acc, ga = f0;
        for (int it = 0; it < 80 && (b - a) > 1e-9; ++it) {
          double const mid = 0.5 * (a + b);
          double ym[8];
          rk4_fixed(rhs, y, mid, ym);
          double const gm = plane_value(ym, center, normal);
          if ((gm > 0.0) == (ga > 0.0)) { a = mid; ga = gm; } else { b = mid; }
        }
        double const hc = 0.5 * (a + b);
        rk4_fixed(rhs, y, hc, hit_y);
        hit_path = path + hc;
        status = "hit";
        stop = true;
      }
      if (!stop && rnew <= kEarth + ground) { status = "ground"; stop = true; }
      if (!stop && rnew >= kEarth + top) { status = "top"; stop = true; }
      if (stop) break;
      for (int i = 0; i < 8; ++i) y[i] = ynew[i];
      path += h_acc;
    }
    std::cout << row_id << ',' << status << ',';
    for (int i = 0; i < 3; ++i) std::cout << hit_y[i] << ',';
    for (int i = 3; i < 6; ++i) std::cout << hit_y[i] << ',';
    std::cout << hit_path << ',' << hit_y[7] << ',' << sphere_cross << ','
              << steps << ',' << rejected << ',' << rhs.evals << '\n';
  }
  return 0;
}


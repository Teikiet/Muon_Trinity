// M4 launch-only route and C8 route for the M7 production comparison.
//
// Both routes receive only the emission position, unit direction, wavelength
// (through the table's dispersion factors) and the exact detector geometry.
// M4 solves the arrival angle from the invariant and selects the branch; the
// C8 route uses the copied fork CurvedRayTable.  Both use the same straight
// sphere-to-plane projection for the timed route.  The M4 table lookup
// reproduces tbr/backward_table.py (stored rows and between-height correction,
// legacy Gauss-Legendre panels split at the extinction slabs).
#include <corsika/modules/cherenkov/CurvedRayTable.hpp>
#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <limits>
#include <memory>
#include <vector>

using namespace corsika::cherenkov;

namespace {

constexpr double R_E = 6371000.0;
constexpr double PI = 3.14159265358979323846;
constexpr int N_GAUSS = 8;
// 8-point Gauss-Legendre on [-1, 1] (numpy.polynomial.legendre.leggauss(8)).
constexpr double GX[N_GAUSS] = {
    -0.96028985649753618, -0.79666647741362673, -0.52553240991632899,
    -0.18343464249564978,  0.18343464249564978,  0.52553240991632899,
     0.79666647741362673,  0.96028985649753618};
constexpr double GW[N_GAUSS] = {
     0.10122853629037706,  0.22238103445337443,  0.31370664587788688,
     0.36268378337836166,  0.36268378337836166,  0.31370664587788688,
     0.22238103445337443,  0.10122853629037706};

// Straight-projection validity budget [m]: the sagitta 0.5*kappa*step^2 of the
// curved ray above the straight chord.  Steps whose curvature error exceeds
// this are reported ambiguous and routed to the exact fallback.
constexpr double STRAIGHT_BUDGET_M = 0.01;
// Path-length margin around the perigee / ground / top used to flag a crossing
// whose branch or validity is marginal.
constexpr double TURN_MARGIN_M = 100.0;
constexpr double EDGE_MARGIN_M = 100.0;

struct Vec3 {
  double x{0}, y{0}, z{0};
};
inline Vec3 operator+(Vec3 a, Vec3 b) { return {a.x + b.x, a.y + b.y, a.z + b.z}; }
inline Vec3 operator-(Vec3 a, Vec3 b) { return {a.x - b.x, a.y - b.y, a.z - b.z}; }
inline Vec3 operator*(double s, Vec3 a) { return {s * a.x, s * a.y, s * a.z}; }
inline double dot(Vec3 a, Vec3 b) { return a.x * b.x + a.y * b.y + a.z * b.z; }
inline Vec3 cross(Vec3 a, Vec3 b) {
  return {a.y * b.z - a.z * b.y, a.z * b.x - a.x * b.z, a.x * b.y - a.y * b.x};
}
inline double norm(Vec3 a) { return std::sqrt(dot(a, a)); }
inline Vec3 unit(Vec3 a) { double n = norm(a); return n > 0 ? (1.0 / n) * a : Vec3{}; }
inline Vec3 read3(const double* p) { return {p[0], p[1], p[2]}; }

// Smooth primary atmosphere: natural cubic spline of ln(n-1) with denominator 3
// and analytic derivatives, exactly tbr/model.py::AtmosphereModel.
struct SplineModel {
  std::vector<double> alt_km, y, c;
  double top_m{120000.0}, N0{0.0};
  bool valid() const { return alt_km.size() >= 3 && y.size() == alt_km.size() &&
                              c.size() == alt_km.size(); }
  void S_dS_d2S(double h_m, double& S, double& dS, double& d2S) const {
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
    double const dS_km = (y2 - y1) / hw + hw / 3.0 *
        (-(3.0 * A * A - 1.0) * c1 + (3.0 * B * B - 1.0) * c2);
    double const d2S_km2 = 2.0 * (A * c1 + B * c2);
    dS = dS_km * 1.0e-3;
    d2S = d2S_km2 * 1.0e-6;
  }
  void N_and_derivs(double h_m, double& N, double& dN, double& d2N) const {
    if (h_m <= 0.0) { N = N0; dN = 0.0; d2N = 0.0; return; }
    if (h_m >= top_m) { N = 0.0; dN = 0.0; d2N = 0.0; return; }
    double S, dS, d2S;
    S_dS_d2S(h_m, S, dS, d2S);
    N = std::exp(S);
    dN = N * dS;
    d2N = N * (d2S + dS * dS);
  }
  double N_of_r(double r) const {
    double N, dN, d2N;
    N_and_derivs(r - R_E, N, dN, d2N);
    return N;
  }
};

// One M4 table set (stored upper + downward rows, one wavelength, one n_p).
struct M4Table {
  SplineModel model;
  double f_phase{1.0}, f_group{1.0};
  double r_obs{0}, r_ground{0}, r_top{0}, q_obs{0}, q_ground{0};
  double cos_limit{0}, theta_max_deg{150.0};
  int n_p{0}, n_up{0}, n_down{0};
  std::vector<double> heights_up, u_nodes, w_nodes, direct, grazing;
  std::vector<double> heights_down, cos_critical, xi_nodes, values_down;
  std::vector<double> ext_heights, ext_alpha;

  struct Row {
    bool valid{false};
    int status{0};          // 0 ok, 1 ground-blocked, 2 outside-table, 3 unreachable
    int piece{0};           // 0 direct, 1 grazing, 2 downward
    int height_method{0};   // 0 stored node, 1 between-height correction
    double Phi{0}, L{0}, Lopt{0}, tau{0};
    double r_t{0}, p{0}, theta_deg{0}, h{0};
  };

  double n_of(double r) const {
    double N, dN, d2N;
    model.N_and_derivs(r - R_E, N, dN, d2N);
    return 1.0 + f_phase * N;
  }
  double q(double r) const {
    double N, dN, d2N;
    model.N_and_derivs(r - R_E, N, dN, d2N);
    return (1.0 + f_phase * N) * r;
  }
  double qp(double r) const {
    double N, dN, d2N;
    model.N_and_derivs(r - R_E, N, dN, d2N);
    return 1.0 + f_phase * (N + r * dN);
  }
  double qpp(double r) const {
    double N, dN, d2N;
    model.N_and_derivs(r - R_E, N, dN, d2N);
    return f_phase * (2.0 * dN + r * d2N);
  }
  double alpha(double r) const {
    if (ext_alpha.empty()) return 0.0;
    double const h = r - R_E;
    std::size_t k = static_cast<std::size_t>(
        std::upper_bound(ext_heights.begin(), ext_heights.end(), h) - ext_heights.begin());
    int idx = (k == 0) ? 0 : static_cast<int>(k - 1);
    if (idx < 0) idx = 0;
    if (idx >= static_cast<int>(ext_alpha.size())) idx = static_cast<int>(ext_alpha.size()) - 1;
    return ext_alpha[idx];
  }
  double turning_radius(double p) const {
    if (p <= q_ground) return p / n_of(r_ground);
    double lo = r_ground, hi = r_top;
    for (int i = 0; i < 200; ++i) {
      double const mid = 0.5 * (lo + hi);
      if (q(mid) < p) lo = mid; else hi = mid;
      if (hi - lo <= 2.0e-9) break;
    }
    return 0.5 * (lo + hi);
  }
  double B(double v, double r_t, double p) const {
    double const v2 = v * v;
    if (v2 < 1.0 && (r_t + v2) >= r_ground) {
      double const qp0 = qp(r_t), qpp0 = qpp(r_t);
      return 2.0 * p * qp0 + (qp0 * qp0 + p * qpp0) * v2;
    }
    double const qr = q(r_t + v2);
    return (qr * qr - p * p) / v2;
  }
  void panel(double v_a, double v_b, double r_t, double p, double out[4]) const {
    double acc[4] = {0.0, 0.0, 0.0, 0.0};
    double const mid = 0.5 * (v_a + v_b), half = 0.5 * (v_b - v_a);
    for (int n = 0; n < N_GAUSS; ++n) {
      double const v = mid + half * GX[n];
      double const r = r_t + v * v;
      double const sq = std::sqrt(std::max(0.0, B(v, r_t, p)));
      double const qr = q(r), nr = n_of(r), ar = alpha(r);
      double const w = half * GW[n];
      if (sq > 0.0) {
        acc[0] += w * 2.0 * p / (r * sq);
        acc[1] += w * 2.0 * qr / sq;
        acc[2] += w * 2.0 * nr * qr / sq;
        acc[3] += w * 2.0 * ar * qr / sq;
      }
    }
    for (int m = 0; m < 4; ++m) out[m] = acc[m];
  }
  std::vector<double> slab_v(double v_lo, double v_hi, double r_t) const {
    std::vector<double> out;
    for (double h : ext_heights) {
      double const r = R_E + h;
      if (r_t < r && r < r_top) {
        double const v = std::sqrt(r - r_t);
        if (v_lo < v && v < v_hi) out.push_back(v);
      }
    }
    std::sort(out.begin(), out.end());
    return out;
  }
  void integrate(double r_t, double p, double v_a, double v_b, double out[4]) const {
    for (int m = 0; m < 4; ++m) out[m] = 0.0;
    if (!(v_b > v_a)) return;
    std::vector<double> edges;
    edges.push_back(v_a);
    for (double v : slab_v(v_a, v_b, r_t)) edges.push_back(v);
    edges.push_back(v_b);
    for (std::size_t i = 0; i + 1 < edges.size(); ++i) {
      if (edges[i + 1] > edges[i]) {
        double inc[4];
        panel(edges[i], edges[i + 1], r_t, p, inc);
        for (int m = 0; m < 4; ++m) out[m] += inc[m];
      }
    }
  }
};

static double lagrange4(const double* xs, int xs_stride, const double* ys,
                        int ys_stride, int n, double x) {
  if (n < 4) return ys[0];
  int lo = 0, hi = n;
  while (lo < hi) {
    int const mid = (lo + hi) / 2;
    if (xs[mid * xs_stride] < x) lo = mid + 1; else hi = mid;
  }
  int i = lo - 1;
  if (i < 0) i = 0;
  if (i > n - 4) i = n - 4;
  double out = 0.0;
  for (int k = 0; k < 4; ++k) {
    double w = 1.0;
    for (int m = 0; m < 4; ++m) {
      if (m != k)
        w *= (x - xs[(i + m) * xs_stride]) /
             (xs[(i + k) * xs_stride] - xs[(i + m) * xs_stride]);
    }
    out += w * ys[(i + k) * ys_stride];
  }
  return out;
}

static M4Table::Row lookup_up_stored(const M4Table& t, double theta_deg, double h, int j) {
  M4Table::Row out;
  out.theta_deg = theta_deg; out.h = h; out.piece = theta_deg <= 90.0 ? 0 : 1;
  double const th = theta_deg * PI / 180.0;
  double const p = t.q_obs * std::sin(th);
  double const sigma = std::cos(th) < 0.0 ? 1.0 : -1.0;
  double const r_h = R_E + h;
  bool const valid = (sigma < 0.0 || p > t.q_ground) && (r_h <= t.r_top);
  out.p = p;
  out.r_t = t.turning_radius(p);
  if (!valid) { out.status = 1; return out; }
  const double* xs;
  const double* ys;
  int ys_stride;
  double x;
  if (theta_deg <= 90.0) {
    xs = t.u_nodes.data();
    ys = t.direct.data() + j * 4;
    ys_stride = t.n_up * 4;
    x = (theta_deg == 90.0) ? 0.0 : std::cos(th);
  } else {
    double const delta = std::cos(th) - t.cos_limit;
    if (delta < 0.0) { out.status = 2; return out; }
    xs = t.w_nodes.data();
    ys = t.grazing.data() + j * 4;
    ys_stride = t.n_up * 4;
    x = std::sqrt(delta);
  }
  if (!(xs[0] <= x && x <= xs[t.n_p - 1])) { out.status = 2; return out; }
  double vals[4];
  if (x == xs[0]) {
    for (int m = 0; m < 4; ++m) vals[m] = ys[m];
  } else if (x == xs[t.n_p - 1]) {
    for (int m = 0; m < 4; ++m) vals[m] = ys[(t.n_p - 1) * ys_stride + m];
  } else {
    for (int m = 0; m < 4; ++m)
      vals[m] = lagrange4(xs, 1, ys + m, ys_stride, t.n_p, x);
  }
  out.valid = true; out.status = 0; out.height_method = 0;
  out.Phi = vals[0]; out.L = vals[1]; out.Lopt = vals[2]; out.tau = vals[3];
  return out;
}

static M4Table::Row lookup_up(const M4Table& t, double theta_deg, double h) {
  M4Table::Row out;
  out.theta_deg = theta_deg; out.h = h;
  if (h < t.heights_up.front() || h > t.heights_up.back()) { out.status = 2; return out; }
  int j = 0;
  for (int k = 1; k < t.n_up; ++k)
    if (std::abs(t.heights_up[k] - h) < std::abs(t.heights_up[j] - h)) j = k;
  if (std::abs(t.heights_up[j] - h) <= 1e-6) return lookup_up_stored(t, theta_deg, h, j);
  double const th = theta_deg * PI / 180.0;
  double const p = t.q_obs * std::sin(th);
  if (!(std::cos(th) > 0.0 || p > t.q_ground)) { out.status = 1; return out; }
  int i = static_cast<int>(std::lower_bound(t.heights_up.begin(), t.heights_up.end(), h)
                           - t.heights_up.begin()) - 1;
  if (i < 0 || i >= t.n_up - 1) { out.status = 2; return out; }
  std::vector<M4Table::Row> sample(t.n_up);
  for (int k = 0; k < t.n_up; ++k)
    sample[k] = lookup_up_stored(t, theta_deg, t.heights_up[k], k);
  int anchor = -1;
  double best = std::numeric_limits<double>::infinity();
  for (int k = 0; k < t.n_up; ++k) {
    if (sample[k].valid && std::abs(t.heights_up[k] - h) < best) {
      best = std::abs(t.heights_up[k] - h);
      anchor = k;
    }
  }
  if (anchor < 0) { out.status = 2; return out; }
  double const rt = t.turning_radius(p);
  double const v0 = std::sqrt(std::max(0.0, R_E + std::min(h, t.heights_up[anchor]) - rt));
  double const v1 = std::sqrt(std::max(0.0, R_E + std::max(h, t.heights_up[anchor]) - rt));
  double delta[4];
  t.integrate(rt, p, v0, v1, delta);
  double const sign = (h > t.heights_up[anchor]) ? 1.0 : -1.0;
  out.valid = true; out.status = 0; out.piece = theta_deg <= 90.0 ? 0 : 1;
  out.height_method = 1; out.r_t = rt; out.p = p;
  out.Phi = sample[anchor].Phi + sign * delta[0];
  out.L = sample[anchor].L + sign * delta[1];
  out.Lopt = sample[anchor].Lopt + sign * delta[2];
  out.tau = sample[anchor].tau + sign * delta[3];
  return out;
}

static M4Table::Row lookup_down_stored(const M4Table& t, double theta_deg, double h, int j) {
  M4Table::Row out;
  out.theta_deg = theta_deg; out.h = h; out.piece = 2;
  if (h < t.r_ground - R_E) { out.status = 1; return out; }
  if (h < t.heights_down.front() || h > t.heights_down.back()) { out.status = 2; return out; }
  double const th = theta_deg * PI / 180.0;
  double const cos_theta = std::cos(th);
  double const delta = t.cos_critical[j] - cos_theta;
  double const p = t.q_obs * std::sin(th);
  out.p = p;
  if (theta_deg <= 90.0 || delta < 0.0) { out.status = 3; return out; }
  double const xi = std::sqrt(delta);
  const double* xs = t.xi_nodes.data() + j * t.n_p;
  const double* ys = t.values_down.data() + j * t.n_p * 4;
  if (!(xs[0] <= xi && xi <= xs[t.n_p - 1])) { out.status = 2; return out; }
  double vals[4];
  if (xi == xs[0]) {
    for (int m = 0; m < 4; ++m) vals[m] = ys[m];
  } else if (xi == xs[t.n_p - 1]) {
    for (int m = 0; m < 4; ++m) vals[m] = ys[(t.n_p - 1) * 4 + m];
  } else {
    for (int m = 0; m < 4; ++m)
      vals[m] = lagrange4(xs, 1, ys + m, 4, t.n_p, xi);
  }
  out.valid = true; out.status = 0; out.height_method = 0;
  out.Phi = vals[0]; out.L = vals[1]; out.Lopt = vals[2]; out.tau = vals[3];
  out.r_t = t.turning_radius(p);
  return out;
}

static M4Table::Row lookup_down(const M4Table& t, double theta_deg, double h) {
  M4Table::Row out;
  out.theta_deg = theta_deg; out.h = h; out.piece = 2;
  if (h < t.r_ground - R_E) { out.status = 1; return out; }
  if (h < t.heights_down.front() || h > t.heights_down.back()) { out.status = 2; return out; }
  int j = 0;
  for (int k = 1; k < t.n_down; ++k)
    if (std::abs(t.heights_down[k] - h) < std::abs(t.heights_down[j] - h)) j = k;
  if (std::abs(t.heights_down[j] - h) <= 1e-6)
    return lookup_down_stored(t, theta_deg, h, j);
  double const th = theta_deg * PI / 180.0;
  double const p = t.q_obs * std::sin(th);
  if (theta_deg <= 90.0 || p > t.q(R_E + h)) { out.status = 3; return out; }
  if (theta_deg > t.theta_max_deg) { out.status = 2; return out; }
  int i = static_cast<int>(std::lower_bound(t.heights_down.begin(), t.heights_down.end(), h)
                           - t.heights_down.begin()) - 1;
  if (i < 0 || i >= t.n_down - 1) { out.status = 2; return out; }
  std::vector<M4Table::Row> sample(t.n_down);
  for (int k = 0; k < t.n_down; ++k)
    sample[k] = lookup_down_stored(t, theta_deg, t.heights_down[k], k);
  int anchor = -1;
  double best = std::numeric_limits<double>::infinity();
  for (int k = 0; k < t.n_down; ++k) {
    if (sample[k].valid && std::abs(t.heights_down[k] - h) < best) {
      best = std::abs(t.heights_down[k] - h);
      anchor = k;
    }
  }
  if (anchor < 0) { out.status = 2; return out; }
  double const rt = t.turning_radius(p);
  double const v0 = std::sqrt(std::max(0.0, R_E + std::min(h, t.heights_down[anchor]) - rt));
  double const v1 = std::sqrt(std::max(0.0, R_E + std::max(h, t.heights_down[anchor]) - rt));
  double delta[4];
  t.integrate(rt, p, v0, v1, delta);
  double const sign = (h < t.heights_down[anchor]) ? 1.0 : -1.0;
  out.valid = true; out.status = 0; out.piece = 2; out.height_method = 1;
  out.r_t = rt; out.p = p;
  out.Phi = sample[anchor].Phi + sign * delta[0];
  out.L = sample[anchor].L + sign * delta[1];
  out.Lopt = sample[anchor].Lopt + sign * delta[2];
  out.tau = sample[anchor].tau + sign * delta[3];
  return out;
}

static M4Table::Row lookup_m4(const M4Table& t, double theta_deg, double h) {
  M4Table::Row out;
  out.theta_deg = theta_deg; out.h = h;
  if (h < t.r_ground - R_E) { out.status = 1; return out; }
  if (h < t.r_obs - R_E) return lookup_down(t, theta_deg, h);
  return lookup_up(t, theta_deg, h);
}

struct PlaneGeom {
  Vec3 center, normal, ex, ey;
  double radius{0};
};

static double aperture_radius(const PlaneGeom& pl, Vec3 pos) {
  Vec3 d = pos - pl.center;
  return std::hypot(dot(d, pl.ex), dot(d, pl.ey));
}

static void sphere_state(Vec3 launch, Vec3 direction, double r_obs, double phi,
                         double sin_at_obs, double radial_sign,
                         Vec3& point, Vec3& arrival) {
  Vec3 const radial = unit(launch);
  Vec3 transverse = direction - dot(direction, radial) * radial;
  double n = norm(transverse);
  if (n > 0.0) {
    transverse = (1.0 / n) * transverse;
  } else {
    int idx = 0;
    double best = std::fabs(radial.x);
    if (std::fabs(radial.y) < best) { best = std::fabs(radial.y); idx = 1; }
    if (std::fabs(radial.z) < best) { idx = 2; }
    Vec3 const eye = idx == 0 ? Vec3{1, 0, 0} : (idx == 1 ? Vec3{0, 1, 0} : Vec3{0, 0, 1});
    transverse = unit(cross(radial, eye));
  }
  double const s = std::sin(phi), c = std::cos(phi);
  Vec3 const at_obs = c * radial + s * transverse;
  Vec3 const tangent = -s * radial + c * transverse;
  double const cos_at_obs = std::sqrt(std::max(0.0, 1.0 - sin_at_obs * sin_at_obs));
  point = r_obs * at_obs;
  arrival = radial_sign * cos_at_obs * at_obs + sin_at_obs * tangent;
}

struct M4Candidate {
  bool exists{false};
  bool valid{false};
  int branch{0};       // 0 direct, 1 returning, 2 down, 3 below-returning
  int reason{0};       // 0 ok; 1 table; 2 parallel; 3 behind; 4 turn/ground/top;
                       // 5 near turn/edge; 6 curvature budget; 7 below ground/top;
                       // 8 radial range
  int row_status{0};
  M4Table::Row row;
  Vec3 point, arrival, pred;
  double step{0}, total{0}, r_ap{0}, sag{0};
};

static void fill_nan(double* out, int n) {
  for (int i = 0; i < n; ++i) out[i] = std::numeric_limits<double>::quiet_NaN();
}

static int m4_route_impl(const M4Table& t, const double* q, const double* basis,
                         double radius, double* out, int* info) {
  fill_nan(out, 24);
  for (int i = 0; i < 8; ++i) info[i] = 0;
  info[2] = -1;
  PlaneGeom pl;
  pl.center = read3(q + 6);
  pl.normal = unit(read3(q + 9));
  pl.ex = unit(read3(basis));
  pl.ey = unit(read3(basis + 3));
  pl.radius = radius;
  Vec3 const x = read3(q);
  Vec3 const u = unit(read3(q + 3));
  double const r = norm(x);
  double const h = r - R_E;
  double const rad = dot(x, u);
  double const p = t.n_of(r) * norm(cross(x, u));
  double const sin_obs = p / t.q_obs;
  double const obs_h = t.r_obs - R_E;
  if (sin_obs > 1.0) { info[0] = 1; return info[0]; }
  double const theta_inv = std::asin(std::min(1.0, std::max(0.0, sin_obs))) * 180.0 / PI;
  out[15] = theta_inv;
  if (h >= obs_h && rad >= 0.0) { info[0] = 1; return info[0]; }
  // Snap to a stored height within 1e-6 m, as telescope_hybrid_scan._cached_sphere does.
  double h_lookup = h;
  {
    auto const& hs = (h >= obs_h) ? t.heights_up : t.heights_down;
    int j = 0;
    for (int k = 1; k < static_cast<int>(hs.size()); ++k)
      if (std::abs(hs[k] - h) < std::abs(hs[j] - h)) j = k;
    if (std::abs(hs[j] - h) <= 1e-6) h_lookup = hs[j];
  }

  std::vector<M4Candidate> cands;
  auto add = [&](int branch, double theta_deg) {
    M4Candidate c;
    c.exists = true;
    c.branch = branch;
    c.row = lookup_m4(t, theta_deg, h_lookup);
    cands.push_back(c);
  };
  if (h >= obs_h) {
    add(0, theta_inv);
    if (p > t.q_ground && theta_inv < 90.0) add(1, 180.0 - theta_inv);
  } else if (rad >= 0.0) {
    add(2, 180.0 - theta_inv);
  } else if (p > t.q_ground) {
    add(3, 180.0 - theta_inv);
  }
  info[5] = static_cast<int>(cands.size());
  if (cands.empty()) { info[0] = 2; info[3] = 1; return info[0]; }
  double const rt0 = t.turning_radius(p);
  double const v_obs = std::sqrt(std::max(0.0, t.r_obs - rt0));
  (void)v_obs;
  for (auto& c : cands) {
    c.row_status = c.row.status;
    if (!c.row.valid) { c.reason = 1; continue; }
    double const sigma = (c.branch == 0) ? -1.0 : 1.0;
    sphere_state(x, u, t.r_obs, c.row.Phi, sin_obs, sigma, c.point, c.arrival);
    double const denom = dot(c.arrival, pl.normal);
    if (std::fabs(denom) < 1e-12) { c.reason = 2; continue; }
    c.step = dot(pl.center - c.point, pl.normal) / denom;
    c.total = c.row.L + c.step;
    if (!(c.total > 0.0)) { c.reason = 3; continue; }
    c.pred = c.point + c.step * c.arrival;
    c.r_ap = aperture_radius(pl, c.pred);
    double const r_pred = norm(c.pred);
    double const h_pred = r_pred - R_E;
    if (h_pred < 0.0 || h_pred > t.r_top - R_E) { c.reason = 7; continue; }
    double const rt = c.row.r_t;
    if (c.branch == 0 || c.branch == 1) {
      if (c.branch == 1 && !(p > t.q_ground)) { c.reason = 4; continue; }
      if (p > t.q_ground) {
        double const vo = std::sqrt(std::max(0.0, t.r_obs - rt));
        M4Table::Row const rd = lookup_m4(t, theta_inv, h_lookup);
        M4Table::Row const rg = lookup_m4(t, 180.0 - theta_inv, h_lookup);
        double turn_path;
        if (rd.valid && rg.valid) {
          turn_path = 0.5 * (rd.L + rg.L);
        } else {
          double delta[4];
          t.integrate(rt, p, 0.0, vo, delta);
          turn_path = (c.branch == 0) ? (c.row.L + delta[1]) : (c.row.L - delta[1]);
        }
        if (c.branch == 0) {
          if (c.total > turn_path) { c.reason = 4; continue; }
          if (turn_path - c.total < TURN_MARGIN_M) { c.reason = 5; continue; }
        } else {
          if (c.total < turn_path) { c.reason = 4; continue; }
          if (c.total - turn_path < TURN_MARGIN_M) { c.reason = 5; continue; }
        }
      } else {
        if (c.branch == 1) { c.reason = 4; continue; }
        double const vg = std::sqrt(std::max(0.0, t.r_ground - rt));
        double const vo = std::sqrt(std::max(0.0, t.r_obs - rt));
        double delta[4];
        t.integrate(rt, p, vg, vo, delta);
        double const ground_path = c.row.L + delta[1];
        if (c.total > ground_path) { c.reason = 4; continue; }
        if (ground_path - c.total < TURN_MARGIN_M) { c.reason = 5; continue; }
      }
      if (c.step < 0.0 && h_pred > h + 1e-6) { c.reason = 8; continue; }
    } else if (c.branch == 2) {
      if (h_pred < h) { c.reason = 8; continue; }
      if (h_pred > t.r_top - R_E - EDGE_MARGIN_M) { c.reason = 5; continue; }
    } else {
      double const vo = std::sqrt(std::max(0.0, t.r_obs - rt));
      double delta[4];
      t.integrate(rt, p, 0.0, vo, delta);
      double const turn_path = c.row.L - delta[1];
      if (c.total < turn_path) { c.reason = 4; continue; }
      if (c.total - turn_path < TURN_MARGIN_M) { c.reason = 5; continue; }
    }
    double const r_point = norm(c.point);
    double const h_point = r_point - R_E;
    double Nv, dNv, d2Nv;
    t.model.N_and_derivs(h_point, Nv, dNv, d2Nv);
    double const kappa = t.f_phase * std::fabs(dNv) / t.n_of(r_point);
    c.sag = 0.5 * kappa * c.step * c.step;
    if (c.sag > STRAIGHT_BUDGET_M) { c.reason = 6; continue; }
    c.valid = true;
    c.reason = 0;
  }
  std::vector<int> valid;
  for (int i = 0; i < static_cast<int>(cands.size()); ++i)
    if (cands[i].valid) valid.push_back(i);
  info[4] = static_cast<int>(valid.size());
  if (valid.empty()) {
    int reason = 1;
    for (auto const& c : cands) if (c.reason != 1) reason = c.reason;
    info[0] = 5;
    info[3] = reason;
    info[6] = cands[0].row_status;
    info[7] = cands[0].row.height_method;
    return info[0];
  }
  int chosen = valid[0];
  for (int i : valid)
    if (cands[i].total < cands[chosen].total) chosen = i;
  for (int i : valid) {
    if (i == chosen) continue;
    if (std::fabs(cands[i].total - cands[chosen].total) < TURN_MARGIN_M ||
        norm(cands[i].pred - cands[chosen].pred) < 1.0) {
      info[0] = 6;
      info[3] = 9;
      info[2] = cands[chosen].branch;
      return info[0];
    }
  }
  auto const& c = cands[chosen];
  double const r_point = norm(c.point);
  double const r_pred = norm(c.pred);
  double const n_mid = 1.0 + t.f_group * 0.5 *
      (t.model.N_of_r(r_point) + t.model.N_of_r(r_pred));
  double const Lopt_group_sphere = c.row.L + (t.f_group / t.f_phase) * (c.row.Lopt - c.row.L);
  double const L_pred = c.row.L + c.step;
  double const Lopt_pred = Lopt_group_sphere + c.step * n_mid;
  double const h_mid = 0.5 * ((r_point - R_E) + (r_pred - R_E));
  double const tau_pred = c.row.tau + t.alpha(R_E + h_mid) * c.step;
  double const theta_sight = std::acos(std::max(-1.0, std::min(1.0,
      -dot(unit(c.point), c.arrival)))) * 180.0 / PI;
  out[0] = c.pred.x; out[1] = c.pred.y; out[2] = c.pred.z;
  out[3] = c.arrival.x; out[4] = c.arrival.y; out[5] = c.arrival.z;
  out[6] = L_pred; out[7] = Lopt_pred; out[8] = tau_pred; out[9] = c.step;
  out[10] = c.row.L; out[11] = Lopt_group_sphere; out[12] = c.row.tau;
  out[13] = c.r_ap;
  out[14] = theta_sight; out[15] = theta_inv; out[16] = c.branch;
  out[17] = c.point.x; out[18] = c.point.y; out[19] = c.point.z;
  out[20] = c.row.Lopt; out[21] = static_cast<double>(valid.size());
  out[22] = c.sag; out[23] = c.row.r_t;
  info[0] = 0;
  info[1] = c.r_ap <= pl.radius ? 1 : 0;
  info[2] = c.branch;
  info[3] = 0;
  info[6] = c.row_status;
  info[7] = c.row.height_method;
  return info[0];
}

struct C8Table {
  RefractiveIndexTable index;
  CurvedRayTable c8;
  double r_obs{0};
  C8Table(const double* alt, const double* ln, int n, double obs, double top)
      : index({alt, alt + n}, {ln, ln + n}, R_E),
        c8(index, R_E, R_E + obs, top - obs), r_obs(R_E + obs) {}
  C8Table(const double* alt, const double* ln, int n, double obs, double top,
          const char* cache_path)
      : index({alt, alt + n}, {ln, ln + n}, R_E), r_obs(R_E + obs) {
    double const h_top = top - obs;
    auto const key = CurvedRayTable::buildKey(index, R_E, R_E + obs, h_top,
                                              800, 10.0, 100.0, 30000.0, 0.02);
    bool loaded = cache_path && cache_path[0] &&
                  c8.loadFromFile(cache_path, index, key);
    if (!loaded) {
      c8 = CurvedRayTable(index, R_E, R_E + obs, h_top);
      if (c8.valid() && cache_path && cache_path[0]) c8.saveToFile(cache_path, key);
    }
  }
};

static int c8_route_impl(const C8Table& t, const double* q, const double* basis,
                         double radius, double* out, int* info) {
  fill_nan(out, 24);
  for (int i = 0; i < 8; ++i) info[i] = 0;
  info[2] = -1;
  Vec3 const center = read3(q + 6);
  Vec3 const normal = unit(read3(q + 9));
  Vec3 const ex = unit(read3(basis));
  Vec3 const ey = unit(read3(basis + 3));
  auto const v = t.c8.trace(q[0], q[1], q[2], q[3], q[4], q[5], q[12], q[13]);
  if (v.status != CurvedRayTable::Status::Hit) {
    info[0] = static_cast<int>(v.status);
    return info[0];
  }
  Vec3 const pos{v.x, v.y, v.z};
  Vec3 const dir = unit(Vec3{v.dx, v.dy, v.dz});
  double const denom = dot(dir, normal);
  if (std::fabs(denom) < 1e-12) { info[0] = 20; return 20; }
  double const step = dot(center - pos, normal) / denom;
  if (v.geometric_path_m + step <= 0.0) { info[0] = 21; return 21; }
  Vec3 const pred = pos + step * dir;
  double const n_mid = 1.0 + q[13] * 0.5 *
      (t.index.N(norm(pos)) + t.index.N(norm(pred)));
  double const L_pred = v.geometric_path_m + step;
  double const Lopt_pred = v.optical_path_m + step * n_mid;
  double const r_ap = std::hypot(dot(pred - center, ex), dot(pred - center, ey));
  double const theta_sight = std::acos(std::max(-1.0, std::min(1.0,
      -dot(unit(pos), dir)))) * 180.0 / PI;
  out[0] = pred.x; out[1] = pred.y; out[2] = pred.z;
  out[3] = dir.x; out[4] = dir.y; out[5] = dir.z;
  out[6] = L_pred; out[7] = Lopt_pred; out[9] = step;
  out[10] = v.geometric_path_m; out[11] = v.optical_path_m;
  out[13] = r_ap;
  out[14] = theta_sight; out[15] = v.theta_obs * 180.0 / PI; out[16] = -1;
  out[17] = pos.x; out[18] = pos.y; out[19] = pos.z;
  out[20] = v.optical_path_m; out[21] = 0.0; out[22] = 0.0; out[23] = 0.0;
  info[0] = 0;
  info[1] = r_ap <= radius ? 1 : 0;
  info[2] = -1;
  return info[0];
}

}  // namespace

extern "C" {

void* m4_create(const double* alt, const double* lnN, const double* c, int n_nodes,
                double f_phase, double f_group, double r_obs, double r_ground,
                double r_top, double q_obs, double q_ground,
                const double* heights_up, int n_up, const double* u_nodes,
                const double* w_nodes, const double* direct, const double* grazing,
                double cos_limit,
                const double* heights_down, int n_down, const double* xi_nodes,
                const double* cos_critical, const double* values_down,
                double theta_max_deg,
                const double* ext_heights, int n_ext, const double* ext_alpha,
                int n_alpha, int n_p) {
  auto t = std::make_unique<M4Table>();
  t->model.alt_km.assign(alt, alt + n_nodes);
  t->model.y.assign(lnN, lnN + n_nodes);
  t->model.c.assign(c, c + n_nodes);
  t->model.top_m = t->model.alt_km.back() * 1000.0;
  t->model.N0 = std::exp(t->model.y.front());
  if (!t->model.valid()) return nullptr;
  t->f_phase = f_phase; t->f_group = f_group;
  t->r_obs = r_obs; t->r_ground = r_ground; t->r_top = r_top;
  t->q_obs = q_obs; t->q_ground = q_ground;
  t->cos_limit = cos_limit; t->theta_max_deg = theta_max_deg;
  t->n_p = n_p; t->n_up = n_up; t->n_down = n_down;
  t->heights_up.assign(heights_up, heights_up + n_up);
  t->u_nodes.assign(u_nodes, u_nodes + n_p);
  t->w_nodes.assign(w_nodes, w_nodes + n_p);
  t->direct.assign(direct, direct + static_cast<std::size_t>(n_p) * n_up * 4);
  t->grazing.assign(grazing, grazing + static_cast<std::size_t>(n_p) * n_up * 4);
  t->heights_down.assign(heights_down, heights_down + n_down);
  t->xi_nodes.assign(xi_nodes, xi_nodes + static_cast<std::size_t>(n_down) * n_p);
  t->cos_critical.assign(cos_critical, cos_critical + n_down);
  t->values_down.assign(values_down,
                        values_down + static_cast<std::size_t>(n_down) * n_p * 4);
  t->ext_heights.assign(ext_heights, ext_heights + n_ext);
  t->ext_alpha.assign(ext_alpha, ext_alpha + n_alpha);
  return t.release();
}

void m4_free(void* raw) { delete static_cast<M4Table*>(raw); }

int m4_lookup(void* raw, double theta_deg, double h, double* out, int* info) {
  auto const& t = *static_cast<M4Table*>(raw);
  auto const r = lookup_m4(t, theta_deg, h);
  for (int i = 0; i < 8; ++i) info[i] = 0;
  out[0] = r.Phi; out[1] = r.L; out[2] = r.Lopt; out[3] = r.tau;
  out[4] = r.r_t; out[5] = r.p; out[6] = r.theta_deg; out[7] = r.h;
  info[0] = r.status; info[1] = r.piece; info[2] = r.height_method;
  info[3] = r.valid ? 1 : 0;
  return r.status;
}

int m4_route(void* raw, const double* q, const double* basis, double radius,
             double* out, int* info) {
  return m4_route_impl(*static_cast<M4Table*>(raw), q, basis, radius, out, info);
}

int m4_route_timed(void* raw, const double* q, const double* basis, double radius,
                   double* out, int* info, double* ns, int reps) {
  auto const& t = *static_cast<M4Table*>(raw);
  int status = m4_route_impl(t, q, basis, radius, out, info);
  if (reps < 1) return status;
  volatile double sink = 0.0;
  double scratch[24];
  int scratch_info[8];
  using Clock = std::chrono::steady_clock;
  auto const start = Clock::now();
  for (int i = 0; i < reps; ++i) {
    asm volatile("" ::: "memory");
    m4_route_impl(t, q, basis, radius, scratch, scratch_info);
    sink = sink + scratch[7];
  }
  *ns = std::chrono::duration<double, std::nano>(Clock::now() - start).count() / reps;
  return status;
}

void* c8_create(const double* alt, const double* ln, int n, double obs, double top) {
  auto t = std::make_unique<C8Table>(alt, ln, n, obs, top);
  return t->c8.valid() ? t.release() : nullptr;
}

void* c8_create_cached(const double* alt, const double* ln, int n, double obs,
                       double top, const char* cache_path) {
  auto t = std::make_unique<C8Table>(alt, ln, n, obs, top, cache_path);
  return t->c8.valid() ? t.release() : nullptr;
}

void c8_free(void* raw) { delete static_cast<C8Table*>(raw); }

int c8_route(void* raw, const double* q, const double* basis, double radius,
             double* out, int* info) {
  return c8_route_impl(*static_cast<C8Table*>(raw), q, basis, radius, out, info);
}

int c8_route_timed(void* raw, const double* q, const double* basis, double radius,
                   double* out, int* info, double* ns, int reps) {
  auto const& t = *static_cast<C8Table*>(raw);
  int status = c8_route_impl(t, q, basis, radius, out, info);
  if (reps < 1) return status;
  volatile double sink = 0.0;
  double scratch[24];
  int scratch_info[8];
  using Clock = std::chrono::steady_clock;
  auto const start = Clock::now();
  for (int i = 0; i < reps; ++i) {
    asm volatile("" ::: "memory");
    c8_route_impl(t, q, basis, radius, scratch, scratch_info);
    sink = sink + scratch[7];
  }
  *ns = std::chrono::duration<double, std::nano>(Clock::now() - start).count() / reps;
  return status;
}

}  // extern "C"


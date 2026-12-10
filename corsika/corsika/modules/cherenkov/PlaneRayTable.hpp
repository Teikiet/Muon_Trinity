// PlaneRayTable.hpp -- Plan B, Stage 1: a telescope-PLANE table.
//
// WHY THIS EXISTS
// ---------------
// The shell table (CurvedRayTable) answers where a ray crosses the r = r_obs SPHERE.  Telescope
// mode needs the crossing of the flat APERTURE PLANE, and for the grazing photons that matter the
// plane crossing lies up to 205 km *behind* the shell crossing.  Everything downstream of that
// mismatch was measured and closed in December 2026 (corsika_band_test/results.md):
//   * continuing from the shell state fixed the POSITION (4.9 cm) but not the TIME (up to 62 us):
//     the leg inherits a state that is centimetres / 1e-7 rad off, and for a ray that skims the
//     sphere the PATH LENGTH amplifies that by dL/dDelta = sqrt(2R/Delta).
//   * the leg integrator was exonerated: launched from the EXACT state it lands on the exact
//     crossing to 0.2-2.5 mm; the two legs differ only by the state (18.7 km worst).
//   * the table's stored geometric path is a CHORD, not the arc (within 1.2 m of the straight
//     line), wrong by up to 499 km for a skimming ray.
// So the answer is not to propagate better but to TABULATE THE ANSWER.  This is that table's
// design, fixed by measurement:
//   S0.1b  in-window map GENTLE: 0.7 mm/urad impact, 0.05 ps/urad time        (gates 5 cm / 1 ns)
//   S0.3   a TWO-NODE cubic Hermite reproduces the in-window crossing to 30-133 nm and the path
//          to 0.6-2.2 nm                                                     (gates 5 cm / 0.30 m)
//   cell   the in-window map is LINEAR across a full 1.2e-3 rad grid cell: interpolating STATES
//          between nodes is benign
//   rej    rejecting anything outside the aperture (+1 m) never lost an in-dish photon over
//          2293 + 1037 real photons; worst in-dish headroom 3.2-6.5 km
//
// WHAT A NODE STORES
// The atmosphere is spherically symmetric, so a ray's trajectory is planar.  Its SHAPE depends
// only on (emission radius, transverse parameter) -- the same (h, mu) pair the shell table already
// grids -- while the frame is built EXACTLY from each photon's own emission point and direction.
// Per node we therefore store the smallest thing S0.3 proved sufficient: state + tangent at ONE
// far node (the shell crossing) in that ray's orbital frame, plus the integrals to it.  The near
// node is the emission point, which every photon knows exactly.
//
// This header is dependency-light on purpose: the builder is handed a callable that integrates one
// ray and returns the node data, so the EXACT tracer can be plugged in unchanged and reused as the
// referee and the fallback.
#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstring>
#include <fstream>
#include <limits>
#include <stdexcept>
#include <string>
#include <vector>

namespace corsika::cherenkov {

/// Outcome of a plane-table lookup.  A rejection is an ANSWER (the photon cannot be in the
/// aperture), not a failure -- but it is always counted, and the exact tracer stays the referee.
enum class PlaneLookupStatus {
  Hit,        ///< crossing returned, inside the aperture (with margin)
  Outside,    ///< crossing solved but provably outside -> drop without tracing
  NoSolution, ///< the reconstructed curve does not reach the plane, or the root is ambiguous
  OutOfGrid,  ///< photon outside the tabulated (h, mu) domain -> exact tracer
};

/// The shape of one ray in its own orbital frame, as the far node (the shell crossing) sees it.
/// Frame: x^ = unit(P0), y^ = normalise(u - (u.x^) x^), z^ = x^ cross y^.
/// The emission node is (r0, 0) with tangent (cos psi, sin psi), cos psi = u.x^.
struct PlaneRayNode {
  double xB{};    ///< far-node position, frame x (= radius at the crossing) [m]
  double yB{};    ///< far-node position, frame y [m]
  double uxB{};   ///< far-node unit tangent, frame x
  double uyB{};   ///< far-node unit tangent, frame y
  double geoB{};  ///< geometric path emission -> far node [m]
  double optB{};  ///< group optical path emission -> far node [m] (sets the arrival time)
  double tauB{};  ///< atmospheric depth emission -> far node [m]
};

/// The plane table for ONE observer geometry (position, pointing) and ONE atmosphere.
/// The cache key must include the pointing: the plane is part of the table's definition.
class PlaneRayTable {
 public:
  /// Design constants, each traceable to a measurement (see the header comment).
  static constexpr double kApertureMargin_m = 1.0;  ///< rejection margin (0 false rejects measured)
  static constexpr double kImpactGate_m = 0.05;     ///< served impact vs the exact route [m]
  static constexpr double kTimeGate_m = 0.30;       ///< served path vs the exact route [m] (= 1 ns)
  static constexpr int kRootScanCells = 64;         ///< coarse scan before bisection (S0.3)
  static constexpr int kBisectIters = 50;           ///< bisection iterations (S0.3)
  /// Cache-file magic (8 bytes, NUL-padded) and value layout version.
  static constexpr char kCacheMagic[8] = {'P', 'L', 'R', 'T', 'B', '1', '\0', '\0'};

  PlaneRayTable(std::size_t const nH, std::size_t const nMu)
      : nH_(nH), nMu_(nMu), nodes_(nH * nMu), coords_(nH * nMu) {
    if (nH < 2 || nMu < 2) throw std::invalid_argument("PlaneRayTable: need at least 2x2 nodes");
  }

  std::size_t nH() const { return nH_; }
  std::size_t nMu() const { return nMu_; }
  PlaneRayNode& at(std::size_t const ih, std::size_t const imu) {
    return nodes_[ih * nMu_ + imu];
  }
  PlaneRayNode const& at(std::size_t const ih, std::size_t const imu) const {
    return nodes_[ih * nMu_ + imu];
  }

  /// The grid's two coordinates, in the shell table's convention so the builder can reuse its
  /// parametrisation: h = the emission radius above the OBSERVER's level, r_emit = r_obs + h
  /// [m] -- NOT above sea level; the refractive index is a function of that other height --
  /// and mu = |cos theta_arrival|, the transverse parameter, from the Bouguer invariant.
  struct Coords {
    double h{};
    double mu{};
  };
  void setCoord(std::size_t const ih, std::size_t const imu, Coords const& c) {
    coords_[ih * nMu_ + imu] = c;
  }
  Coords coord(std::size_t const ih, std::size_t const imu) const {
    return coords_[ih * nMu_ + imu];
  }

  /// A located point: the enclosing cell and the cell's own local weights.  This exists
  /// because Stage 2b (2026-12) makes the h axis GRADED -- fine near the dish and coarse
  /// out to ~120 km -- so the row index can no longer be computed from the two end nodes.
  struct Location {
    std::size_t i0{0};  ///< lower h row of the enclosing cell
    std::size_t j0{0};  ///< lower mu column of the enclosing cell
    double th{0.0};     ///< position inside that cell, in h, [0, 1]
    double tm{0.0};     ///< position inside that cell, in mu, [0, 1]
    bool in{false};     ///< false -> outside the tabulated domain (caller keeps its tracer)
  };

  /// Locate `c` by BINARY SEARCH on the stored node coordinates, so the axis may be
  /// graded.  The axes must be monotone in h (by row) and mu (by column); a
  /// non-monotone axis returns `in = false` rather than indexing nonsense.
  Location locateCell(Coords const& c) const {
    Location loc;
    if (nH_ < 2 || nMu_ < 2) return loc;
    double const h0 = coord(0, 0).h, h1 = coord(nH_ - 1, 0).h;
    double const m0 = coord(0, 0).mu, m1 = coord(0, nMu_ - 1).mu;
    if (!(h1 > h0) || !(m1 > m0)) return loc;
    if (c.h < h0 || c.h > h1 || c.mu < m0 || c.mu > m1) return loc;
    std::size_t lo = 0, hi = nH_ - 1;
    while (hi - lo > 1) {
      std::size_t const mid = lo + (hi - lo) / 2;
      if (coord(mid, 0).h <= c.h) {
        lo = mid;
      } else {
        hi = mid;
      }
    }
    loc.i0 = lo;
    std::size_t mlo = 0, mhi = nMu_ - 1;
    while (mhi - mlo > 1) {
      std::size_t const mid = mlo + (mhi - mlo) / 2;
      if (coord(lo, mid).mu <= c.mu) {
        mlo = mid;
      } else {
        mhi = mid;
      }
    }
    loc.j0 = mlo;
    double const dh = coord(loc.i0 + 1, 0).h - coord(loc.i0, 0).h;
    double const dm = coord(lo, loc.j0 + 1).mu - coord(lo, loc.j0).mu;
    if (!(dh > 0.0) || !(dm > 0.0)) return loc;  // degenerate cell: refuse, never guess
    loc.th = (c.h - coord(loc.i0, 0).h) / dh;
    loc.tm = (c.mu - coord(lo, loc.j0).mu) / dm;
    loc.in = (loc.th >= 0.0 && loc.th <= 1.0 && loc.tm >= 0.0 && loc.tm <= 1.0);
    return loc;
  }

  /// Bilinear mix inside one located cell.  Cell linearity was measured (secant ==
  /// tangent across a full cell), so interpolating STATES between nodes is benign.
  PlaneRayNode interpolate(Location const& loc) const {
    PlaneRayNode const& a = at(loc.i0, loc.j0);
    PlaneRayNode const& b = at(loc.i0 + 1, loc.j0);
    PlaneRayNode const& c = at(loc.i0, loc.j0 + 1);
    PlaneRayNode const& d = at(loc.i0 + 1, loc.j0 + 1);
    double const th = loc.th, tm = loc.tm;
    auto const mix = [&](double const aa, double const bb, double const cc, double const dd) {
      return (1.0 - th) * ((1.0 - tm) * aa + tm * cc) + th * ((1.0 - tm) * bb + tm * dd);
    };
    PlaneRayNode out;
    out.xB = mix(a.xB, b.xB, c.xB, d.xB);
    out.yB = mix(a.yB, b.yB, c.yB, d.yB);
    out.uxB = mix(a.uxB, b.uxB, c.uxB, d.uxB);
    out.uyB = mix(a.uyB, b.uyB, c.uyB, d.uyB);
    out.geoB = mix(a.geoB, b.geoB, c.geoB, d.geoB);
    out.optB = mix(a.optB, b.optB, c.optB, d.optB);
    out.tauB = mix(a.tauB, b.tauB, c.tauB, d.tauB);
    return out;
  }

  /// The axes must be strictly monotone for locateCell() to mean anything.  The builder
  /// calls this and throws, so a malformed axis can never be indexed silently.
  bool axisMonotone() const {
    if (nH_ < 2 || nMu_ < 2) return false;
    for (std::size_t i = 1; i < nH_; ++i) {
      if (!(coord(i, 0).h > coord(i - 1, 0).h)) return false;
    }
    for (std::size_t j = 1; j < nMu_; ++j) {
      if (!(coord(0, j).mu > coord(0, j - 1).mu)) return false;
    }
    return true;
  }

  /// Map a photon to fractional grid indices.  Kept for the Stage-1.1/1.2 diagnostics:
  /// it assumes a UNIFORM axis (its output is a fractional index, not a physical
  /// fraction).  lookup() uses locateCell() instead, which works on any monotone axis.
  bool locate(Coords const& c, double& fh, double& fmu) const {
    double const h0 = coord(0, 0).h, h1 = coord(nH_ - 1, 0).h;
    double const m0 = coord(0, 0).mu, m1 = coord(0, nMu_ - 1).mu;
    if (!(h1 > h0) || !(m1 > m0)) return false;
    fh = (c.h - h0) / (h1 - h0);
    fmu = (c.mu - m0) / (m1 - m0);
    return fh >= 0.0 && fh <= 1.0 && fmu >= 0.0 && fmu <= 1.0;
  }

  /// Bilinear interpolation of the node data (cell linearity was measured: secant == tangent
  /// across a full cell, so the second-order remainder is sub-millimetre).
  PlaneRayNode interpolate(double const fh, double const fmu) const {
    double const gh = fh * double(nH_ - 1), gm = fmu * double(nMu_ - 1);
    std::size_t const i0 = std::min<std::size_t>(std::size_t(gh), nH_ - 2);
    std::size_t const j0 = std::min<std::size_t>(std::size_t(gm), nMu_ - 2);
    double const th = gh - double(i0), tm = gm - double(j0);
    PlaneRayNode const& a = at(i0, j0);
    PlaneRayNode const& b = at(i0 + 1, j0);
    PlaneRayNode const& c = at(i0, j0 + 1);
    PlaneRayNode const& d = at(i0 + 1, j0 + 1);
    auto const mix = [&](double const aa, double const bb, double const cc, double const dd) {
      return (1.0 - th) * ((1.0 - tm) * aa + tm * cc) + th * ((1.0 - tm) * bb + tm * dd);
    };
    PlaneRayNode out;
    out.xB = mix(a.xB, b.xB, c.xB, d.xB);
    out.yB = mix(a.yB, b.yB, c.yB, d.yB);
    out.uxB = mix(a.uxB, b.uxB, c.uxB, d.uxB);
    out.uyB = mix(a.uyB, b.uyB, c.uyB, d.uyB);
    out.geoB = mix(a.geoB, b.geoB, c.geoB, d.geoB);
    out.optB = mix(a.optB, b.optB, c.optB, d.optB);
    out.tauB = mix(a.tauB, b.tauB, c.tauB, d.tauB);
    return out;
  }

  /// Everything the lookup needs about THIS photon: all of it known exactly (the emission state
  /// and the telescope plane's point + unit normal).
  struct Photon {
    std::array<double, 3> p0{};     ///< emission position [m], root frame
    std::array<double, 3> u{};      ///< emission direction (unit)
    std::array<double, 3> plane{};  ///< a point on the telescope plane (the dish)
    std::array<double, 3> n{};      ///< the plane's unit normal (the telescope axis)
    double hEmission{};             ///< |p0| - R_earth: the grid's h coordinate
    double mu{};                    ///< transverse parameter: the grid's mu coordinate
  };

  struct Result {
    PlaneLookupStatus status{PlaneLookupStatus::NoSolution};
    std::array<double, 3> point{};  ///< crossing position
    std::array<double, 3> dir{};    ///< propagation direction at the crossing
    double geoPath{};               ///< geometric path emission -> crossing [m]
    double optPath{};               ///< group optical path (sets the arrival time) [m]
    double tau{};                   ///< atmospheric depth [m]
    double inPlaneDist{};           ///< in-plane distance from the dish [m]
    double sRoot{};                 ///< reconstructed path length at the crossing [m]
    // ---- Stage 2b diagnostics ------------------------------------------------------
    // "The curve does not reach the plane" has three very different causes, and they
    // need different fixes: a cell that mixes a refused (zeroed) node, a crossing that
    // lies outside the tabulated path, or a mistake in the status decision.  These
    // fields are filled whenever the photon was LOCATED, so a caller can tell them
    // apart without re-deriving anything (see corsika_band_test/stage2b/README.md).
    int gridRow{-1};                 ///< the located h row (-1 when not located)
    int gridCol{-1};                 ///< the located mu column (-1 when not located)
    bool cellHasRefusedNode{false};  ///< the located cell mixes an all-zero node
    double tabulatedPath_m{};        ///< LB: the interpolated far-node path [m]
    double planeDistStart_m{};       ///< plane distance at s = 0 [m]
    double planeDistEnd_m{};         ///< plane distance at s = LB [m]
  };

  /// The lookup exactly as S0.3 validated it: two nodes (the emission, exact, and the interpolated
  /// far node), a cubic Hermite in the path length, the plane crossing SOLVED (coarse scan for the
  /// first sign change, then bisection), then the rejection test.
  Result lookup(Photon const& ph) const {
    Result r;
    double const r0 = length(ph.p0);
    if (!(r0 > 1.0)) return r;
    // ---- the photon's own orbital frame: exact, no table involved ----------------------
    std::array<double, 3> const ex = scale(ph.p0, 1.0 / r0);
    double const cosp = dot(ph.u, ex);
    std::array<double, 3> ey = sub(ph.u, scale(ex, cosp));
    double const sy = length(ey);
    if (!(sy > 1.0e-9)) return r;  // radial ray: nothing to place
    ey = scale(ey, 1.0 / sy);
    std::array<double, 3> const ez = cross(ex, ey);
    (void)ez;  // the ray never leaves the (ex, ey) plane
    // ---- grid + far node ---------------------------------------------------------------
    Location const loc = locateCell(Coords{ph.hEmission, ph.mu});
    if (!loc.in) {
      r.status = PlaneLookupStatus::OutOfGrid;
      return r;
    }
    PlaneRayNode const nd = interpolate(loc);
    r.gridRow = int(loc.i0);
    r.gridCol = int(loc.j0);
    r.tabulatedPath_m = nd.geoB;
    for (int di = 0; di < 2; ++di) {
      for (int dj = 0; dj < 2; ++dj) {
        if (at(loc.i0 + std::size_t(di), loc.j0 + std::size_t(dj)).geoB <= 1.0) {
          r.cellHasRefusedNode = true;
        }
      }
    }
    double const LB = nd.geoB;
    if (!(LB > 1.0)) return r;
    // The stored node lives in ITS OWN frame built the same way, so its (x, y) transfer directly
    // onto this photon's (ex, ey).
    auto const toSpace = [&](double const x, double const y) {
      return add(scale(ex, x), scale(ey, y));
    };
    // ---- two-node cubic Hermite in the path length s -----------------------------------
    // A: the emission, s = 0, position r0*ex, in-frame tangent (cosp, sy).
    // B: the far node, s = LB, position (nd.xB, nd.yB), tangent (nd.uxB, nd.uyB).
    auto const posAt = [&](double const s) {
      double const t = s / LB;
      double const t2 = t * t, t3 = t2 * t;
      double const h00 = 2.0 * t3 - 3.0 * t2 + 1.0;
      double const h10 = t3 - 2.0 * t2 + t;
      double const h01 = -2.0 * t3 + 3.0 * t2;
      double const h11 = t3 - t2;
      double const px = h00 * r0 + h10 * (cosp * LB) + h01 * nd.xB + h11 * (nd.uxB * LB);
      double const py = h01 * nd.yB + h11 * (nd.uyB * LB) + h10 * (sy * LB);
      return toSpace(px, py);
    };
    auto const planeDist = [&](double const s) {
      return dot(sub(posAt(s), ph.plane), ph.n);
    };
    // first root along the photon
    // ---- the scan window ---------------------------------------------------------------
    // For a row ABOVE serveMaxH the crossing can lie beyond the tabulated path: a grazing
    // photon arrives on the ASCENDING branch of its own trajectory (it dips below the
    // observer's level, by the arc's sagitta, and comes back up to the dish), while the
    // builder's tracer returns the FIRST -- descending -- crossing, 210-316 km earlier
    // (measured 2026-12-09, corsika_band_test/stage2b/README.md).  Such rows are
    // REJECT-ONLY, and anything that is not clearly outside falls through to the exact
    // tracer, so an extrapolated crossing can never cost a recorded photon -- the diag
    // run's falseReject counter is the proof, and it is checked, not assumed.
    // Near rows keep exactly the window they always had (scanWindowFactor defaults to 1).
    double const sScan = (ph.hEmission > serveMaxH_m_) ? LB * scanWindowFactor_m_ : LB;
    double sRoot = -1.0;
    double const fStart = planeDist(0.0);
    r.planeDistStart_m = fStart;
    r.planeDistEnd_m = planeDist(LB);
    for (int i = 1; i <= kRootScanCells; ++i) {
      double const sa = sScan * double(i - 1) / double(kRootScanCells);
      double const sb = sScan * double(i) / double(kRootScanCells);
      double const fa = (i == 1) ? fStart : planeDist(sa);
      if (fa * planeDist(sb) <= 0.0) {
        double lo = sa, hi = sb;
        for (int k = 0; k < kBisectIters; ++k) {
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
    if (!(sRoot >= 0.0)) {
      r.status = PlaneLookupStatus::NoSolution;
      return r;
    }
    // ---- outputs, then the rejection ---------------------------------------------------
    r.sRoot = sRoot;
    r.point = posAt(sRoot);
    {  // direction: the Hermite's analytic derivative, normalised
      double const t = sRoot / LB;
      double const d00 = 6.0 * t * t - 6.0 * t, d10 = 3.0 * t * t - 4.0 * t + 1.0;
      double const d01 = -6.0 * t * t + 6.0 * t, d11 = 3.0 * t * t - 2.0 * t;
      double const dx = (d00 * r0 + d10 * cosp * LB + d01 * nd.xB + d11 * nd.uxB * LB) / LB;
      double const dy = (d10 * sy * LB + d01 * nd.yB + d11 * nd.uyB * LB) / LB;
      std::array<double, 3> dir = toSpace(dx, dy);
      double const nn = length(dir);
      r.dir = (nn > 0.0) ? scale(dir, 1.0 / nn) : ph.u;
    }
    // The integrals ride the same parametrisation; both are exact at the nodes and the in-window
    // mapping is linear (S0.3 and the cell test), so the interpolation between them is benign.
    double const w = sRoot / LB;
    r.geoPath = w * nd.geoB;
    r.optPath = w * nd.optB;
    r.tau = w * nd.tauB;
    {  // in-plane distance from the dish
      std::array<double, 3> const d = sub(r.point, ph.plane);
      r.inPlaneDist = length(sub(d, scale(ph.n, dot(d, ph.n))));
    }
    double const margin = apertureRadius_m_ + kApertureMargin_m;
    if (ph.hEmission > serveMaxH_m_) {
      // Stage 2b: a FAR row's two-node Hermite is NOT centimetre-accurate.  Its residual
      // grows like L^4 / (384 R^3): ~1 mm at a 100 km path but ~0.3-0.6 m over the
      // 400-500 km paths of the h = 120 km rows.  A far row therefore answers ONLY a
      // conservative rejection -- anything that is not CLEARLY outside falls through to
      // the exact tracer, which keeps falseReject at exactly zero by construction
      // instead of hoping that a residual stays small.
      r.status = (r.inPlaneDist > margin + rejectGate_m_) ? PlaneLookupStatus::Outside
                                                          : PlaneLookupStatus::NoSolution;
      return r;
    }
    r.status = (r.inPlaneDist <= margin) ? PlaneLookupStatus::Hit : PlaneLookupStatus::Outside;
    return r;
  }

  void setApertureRadius(double const m) { apertureRadius_m_ = m; }
  double apertureRadius() const { return apertureRadius_m_; }

  /// Stage 2b serving policy: above `serveMaxH` the table only REJECTS (see lookup()).
  /// The default (1e30) means "serve every row", i.e. the Stage-2 behaviour.
  void setServeMaxH(double const m) { serveMaxH_m_ = m; }
  double serveMaxH() const { return serveMaxH_m_; }
  /// How far beyond (aperture + margin) an answer must lie before a far row may say
  /// "Outside".  It must exceed that row's measured residual; the diag run's
  /// falseReject counter is the proof that it does.
  void setRejectGate(double const m) { rejectGate_m_ = (m > 0.0) ? m : 0.0; }
  double rejectGate() const { return rejectGate_m_; }

  /// Stage 2b: how far past the tabulated path a REJECT-ONLY row (h > serveMaxH) may look
  /// for the plane crossing, in units of that row's tabulated path.  1 = the Stage-2
  /// window; the Stage-2b measurement needs up to ~2.5 because a grazing photon arrives on
  /// the ascending branch, hundreds of km beyond the descending crossing the builder
  /// stored.  Near rows are unaffected by this value (they keep window 1).
  void setScanWindowFactor(double const f) { scanWindowFactor_m_ = (f >= 1.0) ? f : 1.0; }
  double scanWindowFactor() const { return scanWindowFactor_m_; }

  // ---- on-disk cache (Stage 2b) ----------------------------------------------------
  // The graded axis costs ~3.7 s to build (the far rows integrate 100-500 km paths) and a
  // campaign rebuilds the SAME pointing and atmosphere run after run, so the table is
  // cached the way the shell table already is: an atomic little-endian block whose header
  // carries a build KEY -- computed by the caller from the pointing, the grid, the depth
  // policy and the refractive-index profile -- plus a payload checksum.  A file whose key
  // does not match THIS configuration, or that is truncated/corrupt/from an older layout,
  // is REFUSED and the caller rebuilds; silently reusing a stale table is impossible.
  /// Fingerprint helper (FNV-1a) -- exposed so the caller can mix in whatever it knows
  /// (the pointing, the telescope axis, the RI profile) without this header depending on
  /// any of those types.
  static std::uint64_t mixKey(std::uint64_t h, void const* p, std::size_t n) {
    auto const* c = static_cast<unsigned char const*>(p);
    for (std::size_t i = 0; i < n; ++i) h = (h ^ c[i]) * 1099511628211ull;
    return h;
  }
  static std::uint64_t mixKey(std::uint64_t h, double const v) { return mixKey(h, &v, sizeof v); }
  static constexpr std::uint64_t kKeySeed = 1469598103934665603ull;

  /// Write the table atomically (tmp file + rename).  False on any I/O failure; the
  /// in-memory table is never modified.
  bool saveToFile(std::string const& path, std::uint64_t const key) const {
    std::string const tmp = path + ".tmp." + std::to_string(key);
    std::ofstream f(tmp, std::ios::binary | std::ios::trunc);
    if (!f) return false;
    std::uint64_t sum = kKeySeed;
    auto put = [&](void const* p, std::size_t n) {
      f.write(static_cast<char const*>(p), static_cast<std::streamsize>(n));
      sum = mixKey(sum, p, n);
    };
    auto putD = [&](double v) { put(&v, sizeof v); };
    auto putU = [&](std::uint64_t v) { put(&v, sizeof v); };
    char magic[8] = {};
    std::memcpy(magic, kCacheMagic, 8);
    std::uint32_t const ver = 1u;
    put(magic, sizeof magic);
    put(&ver, sizeof ver);
    putU(key);
    putD(apertureRadius_m_);
    putD(serveMaxH_m_);
    putD(rejectGate_m_);
    putD(scanWindowFactor_m_);
    putU(std::uint64_t(nH_));
    putU(std::uint64_t(nMu_));
    for (Coords const& c : coords_) {
      putD(c.h);
      putD(c.mu);
    }
    for (PlaneRayNode const& nd : nodes_) {
      putD(nd.xB);
      putD(nd.yB);
      putD(nd.uxB);
      putD(nd.uyB);
      putD(nd.geoB);
      putD(nd.optB);
      putD(nd.tauB);
    }
    f.write(reinterpret_cast<char const*>(&sum), sizeof sum);  // trailing checksum
    f.flush();
    if (!f) {
      std::remove(tmp.c_str());
      return false;
    }
    f.close();
    if (std::rename(tmp.c_str(), path.c_str()) != 0) {  // atomic on POSIX
      std::remove(tmp.c_str());
      return false;
    }
    return true;
  }

  /// Load a table written by saveToFile() for THIS key.  On any mismatch the object is
  /// left untouched and `why` says what happened (the caller rebuilds and says so).
  bool loadFromFile(std::string const& path, std::uint64_t const key, std::string* why) {
    auto fail = [why](char const* m) {
      if (why) *why = m;
      return false;
    };
    std::ifstream f(path, std::ios::binary);
    if (!f) return fail("cannot open");
    std::uint64_t sum = kKeySeed;
    auto get = [&](void* p, std::size_t n) -> bool {
      f.read(static_cast<char*>(p), static_cast<std::streamsize>(n));
      if (!f) return false;
      sum = mixKey(sum, p, n);
      return true;
    };
    auto getD = [&](double& v) { return get(&v, sizeof v); };
    auto getU = [&](std::uint64_t& v) { return get(&v, sizeof v); };
    char magic[8] = {};
    std::uint32_t ver = 0;
    std::uint64_t fileKey = 0;
    if (!get(magic, sizeof magic)) return fail("truncated header");
    if (std::memcmp(magic, kCacheMagic, 7) != 0) return fail("wrong magic (older cache format?)");
    if (!get(&ver, sizeof ver)) return fail("truncated version");
    if (ver != 1u) return fail("version mismatch");
    if (!getU(fileKey)) return fail("truncated key");
    if (fileKey != key) return fail("build key mismatch (pointing, grid or atmosphere changed)");
    PlaneRayTable t(2, 2);  // scratch: a rejected file can never leave a half-built object
    if (!getD(t.apertureRadius_m_) || !getD(t.serveMaxH_m_) || !getD(t.rejectGate_m_) ||
        !getD(t.scanWindowFactor_m_)) {
      return fail("truncated scalars");
    }
    std::uint64_t nh = 0, nmu = 0;
    if (!getU(nh) || !getU(nmu)) return fail("truncated sizes");
    if (nh < 2 || nh > 1000000 || nmu < 2 || nmu > 1000000) return fail("implausible sizes");
    t.nH_ = std::size_t(nh);
    t.nMu_ = std::size_t(nmu);
    t.nodes_.assign(t.nH_ * t.nMu_, PlaneRayNode{});
    t.coords_.assign(t.nH_ * t.nMu_, Coords{});
    for (Coords& c : t.coords_) {
      if (!getD(c.h) || !getD(c.mu)) return fail("truncated coordinates");
    }
    for (PlaneRayNode& nd : t.nodes_) {
      if (!getD(nd.xB) || !getD(nd.yB) || !getD(nd.uxB) || !getD(nd.uyB) || !getD(nd.geoB) ||
          !getD(nd.optB) || !getD(nd.tauB)) {
        return fail("truncated nodes");
      }
    }
    std::uint64_t fileSum = 0;
    if (!f.read(reinterpret_cast<char*>(&fileSum), sizeof fileSum))
      return fail("truncated checksum");
    if (fileSum != sum) return fail("checksum mismatch (corrupt or partially written file)");
    if (!t.axisMonotone()) return fail("loaded axis is not monotone");
    *this = std::move(t);  // commit
    return true;
  }

  // ---- small vector helpers ---------------------------------------------------------
  // Public because the free BUILDER below (which keeps this header free of
  // CherenkovProcess) works in exactly the same frame arithmetic as lookup().
  static double dot(std::array<double, 3> const& a, std::array<double, 3> const& b) {
    return a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
  }
  static double length(std::array<double, 3> const& a) { return std::sqrt(dot(a, a)); }
  static std::array<double, 3> add(std::array<double, 3> const& a,
                                   std::array<double, 3> const& b) {
    return {a[0] + b[0], a[1] + b[1], a[2] + b[2]};
  }
  static std::array<double, 3> sub(std::array<double, 3> const& a,
                                   std::array<double, 3> const& b) {
    return {a[0] - b[0], a[1] - b[1], a[2] - b[2]};
  }
  static std::array<double, 3> scale(std::array<double, 3> const& a, double const f) {
    return {a[0] * f, a[1] * f, a[2] * f};
  }
  static std::array<double, 3> cross(std::array<double, 3> const& a,
                                     std::array<double, 3> const& b) {
    return {a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]};
  }

 private:
  std::size_t nH_{0};
  std::size_t nMu_{0};
  std::vector<PlaneRayNode> nodes_;
  std::vector<Coords> coords_;
  double apertureRadius_m_{15.0};
  double serveMaxH_m_{1.0e30};  ///< above this h the table only rejects (Stage 2b)
  double rejectGate_m_{0.0};    ///< extra distance required for a far row's "Outside"
  double scanWindowFactor_m_{1.0};  ///< reject-only rows may scan this far past LB
};

// =============================================================================
// Stage 1.1 -- THE BUILDER
// =============================================================================
//
// A node is one ray's state where it crosses the observer's LEVEL, written in
// that ray's own orbital frame (the frame convention at the top of this file).
// The ray is the CANONICAL representative of the grid point (h, mu): the
// trajectory that arrives at the observer's level with transverse parameter mu,
// launched from radius r_obs + h.  Two facts make this well defined:
//
//   * the atmosphere is spherically symmetric, so the trajectory SHAPE depends
//     only on (r_emit, mu) -- not on the azimuth, not on the pointing;
//   * mu = |cos theta_arrival| = sqrt(1 - (p/p_crit)^2), with the Bouguer
//     invariant p = n r sin(theta) and p_crit = n(r_obs) r_obs -- the SAME
//     definition the shell table grids (CurvedRayTable::trace), so a photon
//     mapped to (h, mu) there maps to the same node here.
//
// The tracer is a CALLABLE with the rayTraceSphericalToPlane signature (its
// twenty-two arguments, i.e. without the step cap), and n(r) is a callable
// returning the phase index at absolute radius r (1.0 in vacuum).  Nothing
// here knows about CherenkovProcess, so the exact tracer stays both the referee
// and the fallback: a node the tracer cannot produce is REFUSED (left at its
// default, all-zero state) and lookup() then answers NoSolution for the photons
// in its cell, which routes them to the exact tracer.
//
// The tracer ADDS to the path/tau it is handed (its own documented contract:
// it snapshots the caller's values and integrates), so the builder launches it
// from zeros and stores the totals directly.

/// The observer geometry a table is built for (one table per pointing).
struct PlaneObserverGeometry {
  std::array<double, 3> position{}; ///< dish centre, root frame [m]
  std::array<double, 3> radial{};   ///< unit(position): the local vertical
  double radius{};                  ///< |position| = R_earth + h_obs [m]
  /// Where the far node sits along the ray: the crossing of the plane parallel to
  /// the observer's level at `radius - nodeDepthFactor * h`.  WHY IT IS NOT 0:
  /// the (h, mu) grid fixes the ray's SHAPE, not its RANGE -- a photon that
  /// arrives at shallower elevation than the pointing has its own aperture
  /// crossing FARTHER along the curve than the canonical level crossing at h/mu.
  /// Measured on the 71 real 88 deg photons (stage1_2): with factor 0, 25 of 71
  /// crossings sit at 1.05-1.59 x the tabulated path and fall OUTSIDE the
  /// lookup's [0, LB] search window (refused, not served); the ratio is exactly
  /// mu / sin(axis elevation).  A factor of 2 tabulates 3 x h/mu of curve, which
  /// brackets the whole population (ratio <= 1/3) with no change to lookup().
  double nodeDepthFactor{2.0};
  /// Hard cap on that offset [m]: without it a large h (a 120 km shell-table row)
  /// would push the plane far below the ground, where no ray can reach it and
  /// every node would be refused.  500 m leaves the 88 deg population (h < 30 m)
  /// uncapped -- measured 71/71 served at 2.7 mm -- and keeps large-h rows
  /// reachable.
  double nodeDepthMax_m{500.0};
};

/// Build the geometry from a dish position (the atmosphere is spherically
/// symmetric about the origin, so the local vertical IS the radial).
inline PlaneObserverGeometry makePlaneObserverGeometry(std::array<double, 3> const& dish) {
  PlaneObserverGeometry g;
  g.position = dish;
  g.radius = PlaneRayTable::length(dish);
  if (g.radius > 0.0) g.radial = PlaneRayTable::scale(dish, 1.0 / g.radius);
  return g;
}

/// Counts of one build pass (see buildPlaneRayTable).
struct PlaneRayBuildStats {
  std::size_t nodes{};   ///< grid points offered to the builder
  std::size_t built{};   ///< nodes the exact tracer produced and the table stored
  std::size_t refused{}; ///< refused (left at their default state -> NoSolution)
};

/// Fill ONE node: the exact ray for grid point (h, mu) is traced to the plane
/// through the observer's position perpendicular to the observer's radial (the
/// observer's LEVEL -- tangent to the observation sphere at the dish, so the
/// far node sits within the sagitta rho^2/(2 r_obs) of the shell crossing),
/// and its state there is stored in the ray's own frame.
///
/// `nObs` and `nEmit` are the PHASE INDEX n = 1 + N (not the refractivity N)
/// at r_obs and at r_obs + h; they enter only the (h, mu) -> launch-state
/// inversion.  Pass 1.0/1.0 for vacuum.
///
/// Returns false (and resets the node) when the grid point has no ray --
/// mu = 1 (radial), the invariant does not reach the launch radius, the tracer
/// refuses (escaped atmosphere, step limit, plane behind), or the crossing is
/// degenerate.  A refusal is an ANSWER for the caller to count, never a silent
/// gap: the node is left zeroed, which lookup() maps to NoSolution.
template <typename Tracer>
bool buildPlaneRayNode(PlaneRayTable& tab, std::size_t const ih, std::size_t const imu,
                       double const h, double const mu, PlaneObserverGeometry const& obs,
                       double const nObs, double const nEmit, double const lambdaNm,
                       Tracer&& tracer) {
  tab.at(ih, imu) = PlaneRayNode{};  // refused unless proven otherwise
  if (!(obs.radius > 0.0) || !(mu > 0.0) || !(mu < 1.0)) return false;
  double const rEmit = obs.radius + h;
  if (!(rEmit > 0.0) || !(nObs > 0.0) || !(nEmit > 0.0)) return false;

  // ---- the canonical launch state for (h, mu) -------------------------------
  // h is measured above the OBSERVER's level (r_emit = obs.radius + h), the shell
  // table's convention -- not above sea level.
  // p = n(r_obs) r_obs sin(theta_arrival) is the photon's Bouguer invariant;
  // sin(theta_emit) = p / (n(r_emit) r_emit).  h > 0 launches INWARD (the ray
  // descends to the level), h < 0 outward (it rises to it).
  double const sinArr = std::sqrt(std::max(0.0, 1.0 - mu * mu));
  double const pInv = nObs * obs.radius * sinArr;
  double const sinEmit = pInv / (nEmit * rEmit);
  if (!(sinEmit < 1.0)) return false;  // p above the launch radius: no such ray
  double const cosEmit = std::sqrt(std::max(0.0, 1.0 - sinEmit * sinEmit));
  double const cE = (h >= 0.0) ? -cosEmit : cosEmit;

  // The transverse direction: any unit vector perpendicular to the radial works
  // (the atmosphere is spherically symmetric, so the azimuth is a gauge).
  std::array<double, 3> ref{0.0, 0.0, 1.0};
  if (std::abs(obs.radial[2]) > 0.9) ref = {1.0, 0.0, 0.0};
  std::array<double, 3> tHat = PlaneRayTable::cross(ref, obs.radial);
  double const tn = PlaneRayTable::length(tHat);
  if (!(tn > 1.0e-12)) return false;
  tHat = PlaneRayTable::scale(tHat, 1.0 / tn);

  std::array<double, 3> const p0 = PlaneRayTable::scale(obs.radial, rEmit);
  std::array<double, 3> const u0 = PlaneRayTable::add(PlaneRayTable::scale(obs.radial, cE),
                                                      PlaneRayTable::scale(tHat, sinEmit));

  // ---- the ray's own orbital frame (IDENTICAL arithmetic to lookup()) -------
  double const r0 = PlaneRayTable::length(p0);
  if (!(r0 > 0.0)) return false;
  std::array<double, 3> const ex = PlaneRayTable::scale(p0, 1.0 / r0);
  double const cosp = PlaneRayTable::dot(u0, ex);
  std::array<double, 3> ey = PlaneRayTable::sub(u0, PlaneRayTable::scale(ex, cosp));
  double const sy = PlaneRayTable::length(ey);
  if (!(sy > 1.0e-9)) return false;  // radial launch: nothing to place (mu = 1)
  ey = PlaneRayTable::scale(ey, 1.0 / sy);

  // ---- the exact trace to the far node's plane ------------------------------
  // The plane is the observer's LEVEL pushed downstream by nodeDepthFactor*h
  // (capped at nodeDepthMax_m), so the tabulated curve covers more than the
  // canonical h/mu crossing (see PlaneObserverGeometry).  For h < 0 (rising
  // emission) the offset flips sign automatically, i.e. the plane moves UP:
  // always downstream of the ray.
  double const depth = std::min(obs.nodeDepthFactor * std::abs(h), obs.nodeDepthMax_m);
  std::array<double, 3> const planePoint =
      PlaneRayTable::scale(obs.radial, obs.radius - ((h >= 0.0) ? depth : -depth));
  double hx = 0.0, hy = 0.0, hz = 0.0, opt = 0.0, geo = 0.0, tau = 0.0;
  double ux = 0.0, uy = 0.0, uz = 0.0;
  bool const ok = tracer(p0[0], p0[1], p0[2], u0[0], u0[1], u0[2], planePoint[0],
                         planePoint[1], planePoint[2], obs.radial[0], obs.radial[1],
                         obs.radial[2], hx, hy, hz, opt, geo, lambdaNm, tau, ux, uy, uz);
  if (!ok) return false;
  if (!(geo > 1.0)) return false;  // degenerate crossing (h ~ 0): no usable node

  // ---- store the far-node state in the frame --------------------------------
  // The frame's origin is the Earth's centre (ex, ey are unit vectors drawn from
  // it), and lookup() builds the emission end at the ABSOLUTE (r0, 0): the node
  // must therefore store the far node's position in the same absolute frame,
  // not its displacement from the emission.
  std::array<double, 3> const XB{hx, hy, hz};
  PlaneRayNode nd;
  nd.xB = PlaneRayTable::dot(XB, ex);
  nd.yB = PlaneRayTable::dot(XB, ey);
  if (!(nd.yB > 0.0)) return false;  // sin(theta) = p/(n r) > 0: y grows along the ray
  double const un = PlaneRayTable::length({ux, uy, uz});
  if (!(un > 0.0)) return false;
  nd.uxB = PlaneRayTable::dot({ux, uy, uz}, ex) / un;
  nd.uyB = PlaneRayTable::dot({ux, uy, uz}, ey) / un;
  nd.geoB = geo;
  nd.optB = opt;
  nd.tauB = tau;
  tab.at(ih, imu) = nd;
  tab.setCoord(ih, imu, PlaneRayTable::Coords{h, mu});
  return true;
}

/// Build every node of `tab`.  The grid (the Coords of each node) must already
/// be set; each node is then built for the coords it carries, so the table can
/// never disagree with the geometry it was filled for.  `nAtR(r)` returns the
/// phase index at absolute radius r (return 1.0 for vacuum).
template <typename Tracer, typename IndexAtR>
PlaneRayBuildStats buildPlaneRayTable(PlaneRayTable& tab, PlaneObserverGeometry const& obs,
                                      double const lambdaNm, Tracer&& tracer, IndexAtR&& nAtR) {
  PlaneRayBuildStats st;
  if (!tab.axisMonotone()) {
    throw std::invalid_argument("PlaneRayTable: the h and mu axes must be strictly monotone");
  }
  double const nObs = nAtR(obs.radius);
  for (std::size_t ih = 0; ih < tab.nH(); ++ih) {
    for (std::size_t imu = 0; imu < tab.nMu(); ++imu) {
      PlaneRayTable::Coords const c = tab.coord(ih, imu);
      ++st.nodes;
      if (buildPlaneRayNode(tab, ih, imu, c.h, c.mu, obs, nObs, nAtR(obs.radius + c.h),
                            lambdaNm, tracer)) {
        ++st.built;
      } else {
        ++st.refused;
      }
    }
  }
  return st;
}

}  // namespace corsika::cherenkov

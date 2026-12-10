/*
 * testCherenkovRefereeFixtures.cpp
 *
 * Task 8: preserves the two rays where the (pre-repair) referee reported the frozen
 * production tracer above the 5 mm ceiling, so the numbers are reproducible and cannot drift
 * while the referee is being repaired.
 *
 * FIXTURES, not a qualification: nothing here asserts that the tracer passes. Pinned:
 * table identity (nodes, z range, spacing), emission state, observation surface, frozen
 * tracer configuration, and the provisional reference convergence at time of record.
 */
#include <corsika/modules/cherenkov/Cherenkov.hpp>
#include <corsika/modules/cherenkov/RefractiveIndexTable.hpp>

#include <catch2/catch_all.hpp>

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
  constexpr double kDetAlt = 3000.0;

  struct Fixture {
    char const* name;
    double h_em, d, aimDeg, tiltDeg;
    double provisionalProd_mm;    ///< PROVISIONAL: pre-repair referee comparison
    double provisionalRefConv_mm; ///< PROVISIONAL: pre-repair referee self-convergence
    double postRepairProd_mm;     ///< after the bracket/measure + step-trim repair
    double postRepairRefConv_mm;  ///< after the repair: the referee converges to nm
    double qualifiedProd_mm;      ///< at the step-4 qualified tolerance triple
  };

  // RECORD, not assertion: what this file checks is reproducibility of the production
  // trace and the identity of the table.  The two rows are the same two rays.
  std::vector<Fixture> const kFixtures = {
      {"sw_tan_b", 3100.0, 200000.0, 0.0, 0.0, 36.018925, 0.027266, 36.050105, 2.8e-6, 1.3291},
      {"turn_grazing", 3100.0, 100000.0, -0.20, 0.0, 13.047535, 0.002354, 13.050199, 3.7e-6,
       0.0337},
  };

  struct TraceOut {
    bool ok{false};
    double x{0}, y{0}, z{0}, opt{0};
  };
} // namespace

TEST_CASE("frozen fixtures: the two provisional above-ceiling rays", "modules,cherenkov") {
  char const* p = std::getenv("CHER_TABLE_FILE");
  std::string const file = p ? p : "/tmp/prodtable.txt";
  std::FILE* fp = std::fopen(file.c_str(), "r");
  if (!fp) {
    std::printf("\n[Fixtures] no table export at %s\n", file.c_str());
    if (std::getenv("CHER_QUALIFY")) FAIL("fixtures require the production table export");
    SKIP("no table export");
  }
  double R = 0.0, zMin = 0.0, dz = 0.0;
  std::size_t n = 0;
  std::vector<double> alt_km, lnN;
  char tag[16];
  while (std::fscanf(fp, "%15s", tag) == 1) {
    if (std::string(tag) == "SEAL") {
      if (std::fscanf(fp, "%lf %zu %lf %lf", &R, &n, &zMin, &dz) != 4) break;
    } else if (std::string(tag) == "NODE") {
      double a, l;
      if (std::fscanf(fp, "%lf %lf", &a, &l) != 2) break;
      alt_km.push_back(a);
      lnN.push_back(l);
    } else if (std::string(tag) == "PROBE") {
      double a, b, c, d;
      if (std::fscanf(fp, "%lf %lf %lf %lf", &a, &b, &c, &d) != 4) break;
    } else {
      break;
    }
  }
  std::fclose(fp);
  REQUIRE(alt_km.size() == n);
  std::printf("\n[Fixtures] table: %zu nodes, R=%.0f, zMin_alt=%.0f, dz=%.0f\n", n, R, zMin,
              dz);
  // Table identity is PART of the fixture: a different table invalidates the record.
  CHECK(n == 12000);
  CHECK(R == 6371000.0);
  CHECK(dz == 10.0);
  CHECK(zMin == 0.0);

  auto const ri = std::make_shared<cherenkov::RefractiveIndexTable>(alt_km, lnN, R);
  REQUIRE(ri->valid());
  std::function<std::pair<double, double>(double, double)> const refr =
      [ri](double const h, double) {
        double const v = 1.0 + ri->N(ri->zMin() + std::max(0.0, h));
        return std::make_pair(v, v);
      };
  cherenkov::CherenkovProcess::HitRecorder const noRec{};
  auto proc = std::make_unique<cherenkov::CherenkovProcess>(
      1.0003, 399.0, 401.0, 1.0, R + kDetAlt, noRec, cherenkov::ProjectionMode::Telescope,
      std::shared_ptr<corsika::media::ShowerAxis const>{}, 0.0, 0.0, 0.0, 0.0, 0.0,
      R + kDetAlt, 12.0, refr, R, 0.0, kPi / 2.0, 0.0, 0.0, false, true, std::string{}, 0.0,
      ri, false);
  // Production configuration as of task 8, step 4 (the qualified triple).
  proc->setTracerIntegrator(cherenkov::TracerIntegrator::AUTO);
  proc->setDopriTolerances(1.0e-9, 1.0e-15, 1.0e-10);
  proc->setDopriStepLimits(1.0e-3, 20000.0);
  proc->setImpactBudget(0.0);
  proc->setCrossingRelanding(true);


  std::printf("  %-13s %-40s %-36s %s\n", "fixture", "emission (x,y,z) [m]", "direction",
              "opt [m]");
  for (auto const& f : kFixtures) {
    double const dPhi = f.d / R, rEm = R + f.h_em;
    std::array<double, 3> const p0{-rEm * std::sin(dPhi), 0.0, rEm * std::cos(dPhi)};
    std::array<double, 3> const tgt{0.0, 0.0, R + kDetAlt};
    double const ch = std::sqrt((tgt[0] - p0[0]) * (tgt[0] - p0[0]) +
                                (tgt[2] - p0[2]) * (tgt[2] - p0[2]));
    double const ux0 = (tgt[0] - p0[0]) / ch, uz0 = (tgt[2] - p0[2]) / ch;
    double const a = f.aimDeg * kPi / 180.0;
    std::array<double, 3> const u{ux0 * std::cos(a) + uz0 * std::sin(a), 0.0,
                                  -ux0 * std::sin(a) + uz0 * std::cos(a)};
    double const tl = f.tiltDeg * kPi / 180.0;
    std::array<double, 3> const nv{std::cos(tl), 0.0, std::sin(tl)};
    std::array<double, 3> const C{0.0, 0.0, R + kDetAlt};
    auto const run = [&](TraceOut& o) {
      double xi = 0, yi = 0, zi = 0, op = 0, gp = 0, tau = 0, ax = 0, ay = 0, az = 0;
      o.ok = proc->rayTracePlaneDopri(p0[0], p0[1], p0[2], u[0], u[1], u[2], C[0], C[1], C[2],
                                      nv[0], nv[1], nv[2], xi, yi, zi, op, gp, kLambda, tau,
                                      ax, ay, az, 100.0);
      o.x = xi;
      o.y = yi;
      o.z = zi;
      o.opt = op;
    };
    TraceOut t1, t2;
    run(t1);
    run(t2);
    std::printf("  %-13s (%12.6f,%11.1f,%12.3f) (%8.5f,%8.5f,%8.5f) %.6f\n", f.name, p0[0],
                p0[1], p0[2], u[0], u[1], u[2], t1.opt);
    // The only property a fixture can assert before qualification: reproducibility.
    CHECK(t1.ok);
    CHECK(t1.x == t2.x);
    CHECK(t1.y == t2.y);
    CHECK(t1.z == t2.z);
    CHECK(t1.opt == t2.opt);
    std::printf("     RECORD: pre-repair referee -> production-referee %.6f mm, referee "
                "self-convergence %.6f mm\n",
                f.provisionalProd_mm, f.provisionalRefConv_mm);
    std::printf("     RECORD: post-repair referee -> production-referee %.6f mm, referee "
                "self-convergence %.6f mm\n",
                f.postRepairProd_mm, f.postRepairRefConv_mm);
    std::printf("     RECORD: at the step-4 qualified tolerance triple -> %.6f mm\n",
                f.qualifiedProd_mm);
  }
}

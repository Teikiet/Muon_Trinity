/*
 * testCherenkovProdTable.cpp
 *
 * Task 8, step 1: give the qualification harness the EXACT production refractive-index
 * table, and PROVE it is the same one the application used.
 *
 * The application exports (env `CHER_DUMP_TABLE=<path>`)
 *    SEAL  <earthRadius_m> <nNodes> <zMin_m> <dz_m>
 *    NODE  <alt_km> <lnN>              (the constructor inputs, 17 significant digits)
 *    PROBE <zAbs> <N> <A> <dNdz>       (what the application's own table returned)
 * The harness rebuilds RefractiveIndexTable from NODE with the same constructor and
 * re-evaluates at every PROBE radius.  Equality at nodes, between nodes and at cell
 * boundaries (the PROBE set includes nodes, mid-cells and +/-1 nm around boundaries) is
 * therefore demonstrated, not assumed.
 *
 * Skips (with a printed notice) when the export file is absent, so the suite stays
 * hermetic in CI: the file is a per-run artifact.
 */
#include <corsika/modules/cherenkov/RefractiveIndexTable.hpp>

#include <catch2/catch_all.hpp>

#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <string>
#include <vector>

using namespace corsika;

TEST_CASE("production refractive-index table handoff is exact", "modules,cherenkov") {
  char const* path = std::getenv("CHER_TABLE_FILE");
  std::string const file = path ? path : "/tmp/prodtable.txt";
  std::FILE* fp = std::fopen(file.c_str(), "r");
  if (!fp) {
    std::printf("\n[ProdTable] no export at %s -- set CHER_TABLE_FILE to qualify\n",
                file.c_str());
    SKIP("no table export available");
  }

  double earthR = 0.0, zMin = 0.0, dz = 0.0;
  std::size_t nNodes = 0;
  std::vector<double> alt_km, lnN;
  struct Probe {
    double z, N, A, dNdz;
  };
  std::vector<Probe> probes;
  char tag[16];
  while (std::fscanf(fp, "%15s", tag) == 1) {
    if (std::string(tag) == "SEAL") {
      if (std::fscanf(fp, "%lf %zu %lf %lf", &earthR, &nNodes, &zMin, &dz) != 4) break;
    } else if (std::string(tag) == "NODE") {
      double a = 0.0, l = 0.0;
      if (std::fscanf(fp, "%lf %lf", &a, &l) != 2) break;
      alt_km.push_back(a);
      lnN.push_back(l);
    } else if (std::string(tag) == "PROBE") {
      Probe p{};
      if (std::fscanf(fp, "%lf %lf %lf %lf", &p.z, &p.N, &p.A, &p.dNdz) != 4) break;
      probes.push_back(p);
    } else {
      break;
    }
  }
  std::fclose(fp);

  std::printf("\n[ProdTable] loaded %zu nodes, %zu probes, R=%.0f zMin=%.0f dz=%.0f\n",
              alt_km.size(), probes.size(), earthR, zMin, dz);

  REQUIRE(alt_km.size() == nNodes);
  REQUIRE(alt_km.size() > 100);
  REQUIRE(lnN.size() == alt_km.size());
  REQUIRE(probes.size() >= 10);

  // Rebuild with the SAME constructor the application used.
  cherenkov::RefractiveIndexTable const tab(alt_km, lnN, earthR);
  REQUIRE(tab.valid());
  CHECK(tab.size() == nNodes);
  // SEAL carries the first node's ALTITUDE above sea level; zMin() is absolute z.
  CHECK(std::fabs((tab.zMin() - earthR) - zMin) < 1e-6);
  double const dzRebuilt = (tab.zMax() - tab.zMin()) / double(tab.size() - 1);
  CHECK(std::fabs(dzRebuilt - dz) < 1e-6);

  // Re-evaluate at every probe radius.  "Exact" is taken as identical to the last bit,
  // which is what a deterministic rebuild of the same object must give.
  double mxN = 0.0, mxA = 0.0, mxD = 0.0;
  int exactN = 0, exactA = 0, exactD = 0;
  for (auto const& p : probes) {
    double const n = tab.N(p.z), a = tab.A(p.z), d = tab.dNdz(p.z);
    double const eN = std::fabs(n - p.N), eA = std::fabs(a - p.A), eD = std::fabs(d - p.dNdz);
    mxN = std::max(mxN, eN);
    mxA = std::max(mxA, eA);
    mxD = std::max(mxD, eD);
    if (eN == 0.0) ++exactN;
    if (eA == 0.0) ++exactA;
    if (eD == 0.0) ++exactD;
  }
  std::printf("[ProdTable] bit-exact probes: N %d/%zu, A %d/%zu, dNdz %d/%zu\n", exactN,
              probes.size(), exactA, probes.size(), exactD, probes.size());
  std::printf("[ProdTable] max |dN| %.3e  |dA| %.3e  |dNdz| %.3e\n", mxN, mxA, mxD);

  CHECK(exactN == static_cast<int>(probes.size())); // nodes, mid-cells, boundaries (+/-1 nm)
  CHECK(exactA == static_cast<int>(probes.size()));
  CHECK(exactD == static_cast<int>(probes.size()));
}

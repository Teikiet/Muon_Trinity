// Standalone C8 sphere lookup. See README.md for the input and profile contract.
#include <corsika/modules/cherenkov/CurvedRayTable.hpp>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <string>
#include <sstream>
#include <vector>

int main(int argc, char** argv) {
  if (argc != 3) {
    std::cerr << "usage: driver PROFILE_TABLE OBSERVATION_ALTITUDE_M < queries.txt\n";
    return 2;
  }
  constexpr double R = 6371000.0;
  double obs;
  try { obs = std::stod(argv[2]); } catch (...) { return 2; }
  if (!std::isfinite(obs) || obs < 0 || obs >= 120000) return 2;
  std::ifstream file(argv[1]);
  std::vector<double> altitude, log_n;
  double a, n;
  while (file >> a >> n) { altitude.push_back(a); log_n.push_back(n); }
  if (!file.eof() || altitude.size() < 2) { std::cerr << "invalid profile\n"; return 2; }
  corsika::cherenkov::RefractiveIndexTable ri(altitude, log_n, R + 1000 * altitude.front());
  if (!ri.valid()) { std::cerr << "invalid refractive index table\n"; return 2; }
  corsika::cherenkov::CurvedRayTable table(ri, R, R + obs, 120000 - obs);
  if (!table.valid()) { std::cerr << "invalid curved ray table\n"; return 2; }
  std::cerr << "table h_nodes=" << table.hNodes() << " mu_nodes=" << table.muNodes()
            << " memory_MB=" << table.memoryMB() << '\n';
  std::cout << "status,hit,x_m,y_m,z_m,dx,dy,dz,time_s,theta_obs_rad,geometric_path_m,optical_path_m,sigma_m\n" << std::setprecision(17);
  double x,y,z,dx,dy,dz,fp,fg;
  std::string line;
  while (std::getline(std::cin, line)) {
    if (line.empty()) continue;
    std::istringstream input(line);
    std::string extra;
    if (!(input >> x >> y >> z >> dx >> dy >> dz >> fp >> fg) || input >> extra) {
      std::cerr << "malformed query\n"; return 2;
    }
    auto out = table.trace(x,y,z,dx,dy,dz,fp,fg);
    std::cout << table.statusName(out.status) << ',' << out.hit << ',' << out.x << ',' << out.y << ',' << out.z << ','
              << out.dx << ',' << out.dy << ',' << out.dz << ',' << out.time_s << ',' << out.theta_obs << ','
              << out.geometric_path_m << ',' << out.optical_path_m << ',' << out.sigma_m << '\n';
  }
  if (std::cin.bad()) { std::cerr << "query read failed\n"; return 2; }
}

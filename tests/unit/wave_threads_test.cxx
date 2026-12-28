/*---------------------------------------------------------------------------*\
   S  yn                |
   T  ectonic           |  STDSA: Syn-Tectonic Deformation and
   D  eformation        |         Sedimentation Architecture
   S  edimentation      |  Diffusion, channel, wave, growth and fault
   A  rchitecture       |  driven forward modelling of sedimentary basins
-------------------------------------------------------------------------------
Copyright (C) 2026 Prashant Dhote
-------------------------------------------------------------------------------
License
    This file is part of STDSA.

    STDSA is free software: you can redistribute it and/or modify it under
    the terms of the GNU General Public License as published by the Free
    Software Foundation, either version 3 of the License, or (at your
    option) any later version. It is distributed WITHOUT ANY WARRANTY; see
    <https://www.gnu.org/licenses/> for details.

Description
    Threads:
    wave field, current, diffusion by the waves and the routing of their
    sediment on 200 x 200 nodes give the same bytes on 1, 4 and 18 threads
\*---------------------------------------------------------------------------*/

#include <cstdio>
#include <cstring>
#include <string>
#include <vector>

#ifdef _OPENMP
#include <omp.h>
#endif

#include "core/bed_diffusion.h"
#include "processes/longshore_current.h"
#include "processes/wave_field.h"
#include "processes/wave_routing.h"
#include "processes/wave_transport.h"
#include "wave_test_support.h"

using namespace stdsa;
using namespace stdsa::test;

namespace {

/// FNV-1a hash of bytes, to compare builds by other compilers
unsigned long long fnv(const unsigned char* p, std::size_t n) {
  unsigned long long hash = 14695981039346656037ULL;  // FNV offset basis
  for (std::size_t i = 0; i < n; ++i) {
    hash ^= p[i];
    hash *= 1099511628211ULL;  // FNV prime of 64 bits
  }
  return hash;
}

void add(std::vector<unsigned char>& all, const Grid& g,
         const char* name = nullptr) {
  const unsigned char* c = reinterpret_cast<const unsigned char*>(g.memptr());
  all.insert(all.end(), c, c + g.n_elem * sizeof(double));
  if (name) {
    std::printf("  %-10s %016llx\n", name,
                fnv(c, g.n_elem * sizeof(double)));
  }
}

/// All outputs of one step of waves, as bytes
bool step(std::vector<unsigned char>& all, Checks& check) {
  const int nx = 200, ny = 200, classes = 3, sources = 2;
  const double dx = 25.0;
  Random random(42);
  Grid top = randomBed(nx, ny, dx, random, 25);
  Grid deposit(nx, ny);
  for (arma::uword i = 0; i < deposit.n_elem; ++i)
    deposit[i] = random.uniform() < 0.1 ? 0.0 : random.range(0.0, 2.0);
  Strata strata;
  std::string error;
  if (!check(makeLayers(nx, ny, classes, sources, 0.2, deposit, strata,
                        random, error), error))
    return false;
  const std::vector<double> diameter{0.03e-3, 0.2e-3, 1.0e-3};
  std::vector<double> settle, porosity(classes, 0.4);
  for (double d : diameter) settle.push_back(settlingSpeed(d, 0.0));
  Grid ks;
  bedRoughness(strata, diameter, {0.0, 0.0, 0.16}, ks);
  std::vector<WaveCondition> conditions(2);
  conditions[0] = {250.0, 2.0, 9.0, 0.6};
  conditions[1] = {300.0, 3.5, 12.0, 0.3};
  std::vector<WaveFieldResult> fields(2);
  WaveFieldSettings ws;
  ws.cellside = dx;
  for (int c = 0; c < 2; ++c) {
    if (!check(waveField(top, ks, conditions[c], ws, fields[c], error), error))
      return false;
    const WaveFieldResult& f = fields[c];
    const Grid* grids[] = {&f.energy, &f.hrms, &f.orbital, &f.friction,
                           &f.breaking, &f.bed_loss, &f.dir_x, &f.dir_y,
                           &f.celerity, &f.normal_x, &f.normal_y};
    const char* names[] = {"energy", "hrms", "orbital", "friction",
                           "breaking", "bed_loss", "dir_x", "dir_y",
                           "celerity", "normal_x", "normal_y"};
    for (int g = 0; g < 11; ++g) add(all, *grids[g], names[g]);
  }
  const DiffusivityAt k = [&](double, const Grid& h, double* d) {
    waveDiffusivity(conditions, fields, settle, porosity, ks, 0.0, h, classes,
                    d);
  };
  DiffusionSettings ds;
  ds.cellside = dx;
  DiffusionReport dr;
  if (!check(diffuse(top, strata, 0.0, 1.0e-4, k, ds, dr, error), error))
    return false;
  CurrentSettings cs;
  cs.cellside = dx;
  Grid vx, vy;
  if (!check(longshoreCurrent(top, conditions, fields, cs, vx, vy, error),
             error))
    return false;
  add(all, top, "diffused");
  add(all, ks, "roughness");
  add(all, vx, "vx");
  add(all, vy, "vy");
  // Routing of waves and current, with its control
  RoutingSettings rs;
  rs.waves = ws;
  rs.diameter = diameter;
  rs.class_roughness = {0.0, 0.0, 0.16};
  rs.settling = settle;
  rs.porosity = porosity;
  RoutingReport report;
  if (!check(routeByWaves(top, strata, 0.0, 1.0e-3, conditions, rs, report,
                          error), error))
    return false;
  const std::vector<unsigned char> b = bytes(top, strata);
  all.insert(all.end(), b.begin(), b.end());
  std::printf("  %-10s %016llx\n", "routed", fnv(b.data(), b.size()));
  std::printf("  current up to %.3f m/s; %d sub-steps, %d rejected, "
              "largest difference %.3e m, out %.6e m3, in %.6e m3\n",
              std::max(arma::abs(vx).max(), arma::abs(vy).max()),
              report.substeps, report.rejected, report.largest_difference,
              report.out, report.in);
  return true;
}

}  // namespace

int main(int argc, char** argv) {
  const std::string name = argc > 1 ? argv[1] : "";
  if (name != "threads") {
    std::printf("unknown case '%s'\n", name.c_str());
    return 2;
  }
  Checks check;
  std::vector<unsigned char> first;
  for (int threads : {1, 4, 18}) {
#ifdef _OPENMP
    omp_set_num_threads(threads);
#endif
    std::printf("%d threads:\n", threads);
    std::vector<unsigned char> all;
    if (!step(all, check)) return 1;
    if (first.empty()) {
      first = all;
    } else {
      check(all.size() == first.size() &&
                std::memcmp(all.data(), first.data(), all.size()) == 0,
            std::to_string(threads) + " threads: same bytes as 1 thread");
    }
  }
  std::printf("compared %zu bytes; hash %016llx\n", first.size(),
              fnv(first.data(), first.size()));
  return check.result();
}

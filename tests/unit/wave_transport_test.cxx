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
    Tests of the sediment moved by waves and by the longshore current:
    one case per run
\*---------------------------------------------------------------------------*/

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <string>
#include <vector>

#include "core/bed_diffusion.h"
#include "processes/longshore_current.h"
#include "processes/wave_field.h"
#include "processes/wave_routing.h"
#include "processes/wave_transport.h"
#include "wave_test_support.h"

using namespace stdsa;
using namespace stdsa::test;

namespace {

int reef() {
  Checks check;
  const double fw = swartFriction(0.27, 2.0 * kPi / 1.00, 0.16);
  std::printf("reef flat: f_w = %.4f (Lowe et al. 2005: 0.28 +- 0.04)\n", fw);
  check(std::fabs(fw - 0.28) <= 0.04, "f_w within 0.28 +- 0.04");
  return check.result();
}

int settling() {
  Checks check;
  const double d = 0.2e-3;
  const double s = kRhoS / kRho;
  const double dstar = d * std::pow(kG * (s - 1.0) / (kNu * kNu), 1.0 / 3.0);
  const double hand = kNu / d *
                      (std::sqrt(10.36 * 10.36 + 1.049 * std::pow(dstar, 3)) -
                       10.36);
  const double w = settlingSpeed(d, 0.0);
  std::printf("settling of 0.2 mm: W = %.5f m/s (required 0.02019 +- 1 %%); "
              "by hand D* = %.3f, W = %.5f m/s\n",
              w, dstar, hand);
  check(std::fabs(dstar - 4.06) < 0.005, "D* = 4.06");
  check(std::fabs(w - 0.02019) <= 0.01 * 0.02019, "W = 0.02019 m/s +- 1 %");
  check(std::fabs(w - hand) <= 1e-14 * hand, "W equals eq. 102 by hand");
  // Finer than 0.0625 mm: the speed of 0.0625 mm; a class's own speed
  check(settlingSpeed(0.01e-3, 0.0) == settlingSpeed(0.0625e-3, 0.0),
        "silt uses the speed of 0.0625 mm");
  check(settlingSpeed(0.01e-3, 0.001) == 0.001, "a class's own speed");
  return check.result();
}

int bailard() {
  Checks check;
  const double d = 0.2e-3, ub = 0.5, T = 8.0, ks = 2.5 * d, p = 0.4;
  const double w = settlingSpeed(d, 0.0);
  const double fw = swartFriction(ub, T, ks);
  // By hand
  const double a = ub * T / (2.0 * kPi);
  // Swart (1974), eq. 6.73
  const double fwHand = std::exp(5.213 * std::pow(a / ks, -0.194) - 5.977);
  const double cf = fwHand / 2.0;
  const double u3 = 4.0 * std::pow(ub, 3) / (3.0 * kPi);
  const double u5 = 16.0 * std::pow(ub, 5) / (15.0 * kPi);
  const double hand = kKa * kRho * cf *
                      (0.21 * u3 / (0.63 * 0.63) + 0.025 * 0.025 * u5 / (w * w)) /
                      ((kRhoS - kRho) * kG * (1.0 - p));
  const double k = bailardDiffusivity(ub, fw, w, p);
  std::printf("Bailard: f_w %.6f, K = %.10e m2/ka, by hand %.10e, relative "
              "difference %.2e (1e-12)\n", fw, k, hand,
              std::fabs(k - hand) / hand);
  check(std::fabs(k - hand) <= 1e-12 * hand, "K by hand");
  return check.result();
}

/// One step of waves on a random bed with land: diffusion by the waves,
/// then the longshore current
struct World {
  int nx = 30, ny = 30;
  double dx = 50.0, sea = 0.0, duration = 1.0e-4;  // ka, about a month
  int classes = 3, sources = 1;
  std::vector<double> diameter{0.03e-3, 0.2e-3, 1.0e-3};
  std::vector<double> settle, porosity;
  Grid top;
  Strata strata;
  std::vector<WaveCondition> conditions;
  std::vector<WaveFieldResult> fields;
  Grid ks, vx, vy;

  bool make(std::uint64_t seed, Checks& check) {
    Random random(seed);
    sources = 1 + static_cast<int>(seed % 2);
    top = randomBed(nx, ny, dx, random, 5);
    Grid deposit(nx, ny);
    for (arma::uword i = 0; i < deposit.n_elem; ++i)
      deposit[i] = random.uniform() < 0.15 ? 0.0 : random.range(0.0, 2.0);
    std::string error;
    if (!check(makeLayers(nx, ny, classes, sources, 0.2, deposit, strata,
                          random, error), error))
      return false;
    for (int k = 0; k < classes; ++k) {
      settle.push_back(settlingSpeed(diameter[k], 0.0));
      porosity.push_back(0.4);
    }
    const int count = 1 + static_cast<int>(seed % 2);
    for (int c = 0; c < count; ++c) {
      WaveCondition w;
      w.azimuth = random.range(0.0, 360.0);
      w.height = random.range(0.5, 3.0);
      w.period = random.range(5.0, 12.0);
      w.share = 1.0 / count;
      conditions.push_back(w);
    }
    bedRoughness(strata, diameter, std::vector<double>(classes, 0.0), ks);
    fields.resize(conditions.size());
    WaveFieldSettings s;
    s.cellside = dx;
    s.sea_level = sea;
    for (std::size_t c = 0; c < conditions.size(); ++c) {
      if (!check(waveField(top, ks, conditions[c], s, fields[c], error),
                 error))
        return false;
    }
    return true;
  }

  bool diffuseStep(Checks& check) {
    const DiffusivityAt k = [&](double, const Grid& h, double* d) {
      waveDiffusivity(conditions, fields, settle, porosity, ks, sea, h,
                      classes, d);
    };
    DiffusionSettings ds;
    ds.cellside = dx;
    DiffusionReport report;
    std::string error;
    return check(diffuse(top, strata, 0.0, duration, k, ds, report, error),
                 "diffuse: " + error);
  }

  /// Waves and current together
  bool routeStep(Checks& check, RoutingReport& report) {
    RoutingSettings rs;
    rs.waves.cellside = dx;
    rs.waves.sea_level = sea;
    rs.diameter = diameter;
    rs.class_roughness.assign(classes, 0.0);
    rs.settling = settle;
    rs.porosity = porosity;
    std::string error;
    if (!check(routeByWaves(top, strata, 0.0, duration, conditions, rs,
                            report, error),
               "routeByWaves: " + error))
      return false;
    return check(report.unbalanced == 0.0 && report.above_sea == 0.0,
                 "routing: nothing unbalanced or left above the sea");
  }
};

int noBuilding() {
  Checks check;
  double highest = -1e300;
  int dryNodes = 0;
  bool laid = false;
  for (int bed = 0; bed < 50; ++bed) {
    World w;
    if (!w.make(100 + bed, check)) return 1;
    const Grid before = w.top;
    std::vector<std::vector<double>> columns;
    const long n = static_cast<long>(w.nx) * w.ny;
    for (long i = 0; i < n; ++i) columns.push_back(column(w.strata, i));
    if (!w.diffuseStep(check)) return 1;
    RoutingReport report;
    if (!w.routeStep(check, report)) return 1;
    for (long i = 0; i < n; ++i) {
      if (before[i] >= w.sea) {
        ++dryNodes;
        if (w.top[i] != before[i] || column(w.strata, i) != columns[i])
          laid = true;
      } else {
        highest = std::max(highest, w.top[i] - w.sea);
      }
    }
  }
  std::printf("no building above the sea: highest wet node %.3e m above sea "
              "(1e-9); %d dry nodes %s\n", highest, dryNodes,
              laid ? "changed" : "unchanged");
  check(highest <= 1e-9, "no node raised above sea level");
  check(!laid, "nothing laid on dry nodes");
  return check.result();
}

int volumes() {
  Checks check;
  double worstDiffusion = 0.0, worstCurrent = 0.0;
  for (int bed = 0; bed < 20; ++bed) {
    World w;
    if (!w.make(300 + bed, check)) return 1;
    // Diffusion: closed edges
    {
      const std::vector<double> before = budget(w.strata);
      const std::vector<double> lost = rockLost(w.strata);
      const Grid top0 = w.top;
      if (!w.diffuseStep(check)) return 1;
      worstDiffusion = std::max(
          worstDiffusion, checkVolume(check, "diffusion " + std::to_string(bed),
                                      before, w.strata, top0, w.top, lost, true));
    }
    // Waves and current: what crossed the edges counts
    {
      const std::vector<double> before = budget(w.strata);
      const std::vector<double> lost = rockLost(w.strata);
      const Grid top0 = w.top;
      RoutingReport report;
      if (!w.routeStep(check, report)) return 1;
      const std::vector<double> after = budget(w.strata);
      const double area = w.dx * w.dx;
      Sum moved;
      for (arma::uword i = 0; i < w.top.n_elem; ++i) {
        moved.add(std::fabs(w.top[i] - top0[i]) / 2.0);
        moved.add(w.strata.rockLost(i) - lost[i]);
      }
      moved.add((report.in + report.out) / area);
      const double scale = std::max(moved.value(), 1e-300);
      for (int t = 0; t < w.strata.types(); ++t) {
        const double change = after[t] - before[t];
        const double edges = (report.type_in[t] - report.type_out[t]) / area;
        worstCurrent = std::max(worstCurrent, std::fabs(change - edges) / scale);
      }
    }
  }
  std::printf("volumes of each type: diffusion closes to %.2e, routing to "
              "%.2e of the volume moved (1e-12)\n", worstDiffusion,
              worstCurrent);
  check(worstCurrent <= 1e-12, "routing: each type closes");
  return check.result();
}

}  // namespace

int main(int argc, char** argv) {
  const std::string name = argc > 1 ? argv[1] : "";
  if (name == "reef") return reef();
  if (name == "settling") return settling();
  if (name == "bailard") return bailard();
  if (name == "no_building") return noBuilding();
  if (name == "volumes") return volumes();
  std::printf("unknown case '%s'\n", name.c_str());
  return 2;
}

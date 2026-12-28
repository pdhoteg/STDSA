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
    Surfaces, strata and rivers for the tests of the river process
\*---------------------------------------------------------------------------*/

#pragma once

#include <algorithm>
#include <cstring>

#include "river_check.h"
#include "processes/river_run.h"

namespace world {

using namespace stdsa;

const double kSecondsPerKa = 3.15576e10;
const double kPorosity = 0.4;
const double kSand = 0.3e-3;          // m
const double kSandSpeed = 0.0388;     // m/s, settling of 0.3 mm (Soulsby)
const double kMud = 0.01e-3;
const double kMudSpeed = 1.0e-4;
const double kGrains = 0.0179;        // m³/s of sand grains, the test river

struct World {
  double cell = 100.0;
  Grid top, first;
  Strata strata;
  RiverSettings settings;
  std::vector<RiverSource> sources;
  RiverState state;
  RiverLimits limits;
  RiverTrace trace;
  // Sums over all steps, per type
  std::vector<double> in, out, laid, taken;
  long increments = 0, stepsForward = 0, breakouts = 0, lakes = 0;
  std::string notes, error;

  long nx() const { return static_cast<long>(top.n_rows); }
  long ny() const { return static_cast<long>(top.n_cols); }

  /// Classes, and the ground: rock that sheds `ground` and wears freely
  void start(const std::vector<double>& diameter,
             const std::vector<double>& settling,
             const std::vector<double>& ground) {
    first = top;
    settings.cellside = cell;
    settings.diameter = diameter;
    settings.settling = settling;
    settings.porosity.assign(diameter.size(), kPorosity);
    const int types = static_cast<int>(diameter.size());
    Strata::make(static_cast<int>(nx()), static_cast<int>(ny()), types, 1,
                 0.1, strata, error);
    for (long i = 0; i < nx() * ny(); ++i) {
      strata.setRock(i, ground.data(), error);
    }
    in.assign(types, 0.0);
    out = laid = taken = in;
  }

  bool step(double ka, double seaBegin, double seaEnd) {
    strata.beginLayer();
    RiverReport report;
    RiverRun run(top, strata, sources, settings, limits, &trace);
    if (!run.run(ka, seaBegin, seaEnd, state, report, error)) {
      std::printf("      %s\n", error.c_str());
      return false;
    }
    for (std::size_t k = 0; k < in.size(); ++k) {
      in[k] += report.in[k];
      out[k] += report.out[k];
      laid[k] += report.laid[k];
      taken[k] += report.taken[k];
    }
    increments += report.increments;
    stepsForward += report.steps_forward;
    breakouts += report.breakouts;
    lakes = report.lakes;
    notes += report.notes;
    return true;
  }

  /// Ground above the sea now that was under it at the start, km²
  double gained(double sea) const {
    long count = 0;
    for (long i = 0; i < nx() * ny(); ++i) {
      if (top[i] >= sea - 1.0e-3) ++count;
      if (first[i] >= sea - 1.0e-3) --count;
    }
    return static_cast<double>(count) * cell * cell / 1.0e6;
  }

  /// Largest error of the volumes of a type, as a part of what moved:
  /// in = laid - taken + out, the same in the strata, and the heights
  double volumeError() const {
    double worst = 0.0;
    const std::vector<double> held = strata.totals();
    double moved = 0.0;
    for (std::size_t k = 0; k < in.size(); ++k) {
      moved += in[k] + laid[k] + taken[k];
    }
    if (!(moved > 0.0)) return 0.0;
    double all = 0.0;
    for (std::size_t k = 0; k < in.size(); ++k) {
      const double own = in[k] + laid[k] + taken[k];
      if (!(own > 0.0)) continue;
      worst = std::max(worst, std::fabs(in[k] - laid[k] + taken[k] - out[k]) /
                                own);
      double lost = 0.0;
      for (long i = 0; i < nx() * ny(); ++i) {
        lost += strata.rockLost(i) * strata.rock(i)[k];
      }
      const double change = (held[k] - lost) * cell * cell;
      worst = std::max(worst, std::fabs(change - laid[k] + taken[k]) / own);
      all += laid[k] - taken[k];
    }
    double height = 0.0;
    for (long i = 0; i < nx() * ny(); ++i) height += top[i] - first[i];
    return std::max(worst, std::fabs(height * cell * cell - all) / moved);
  }

  /// Nodes of the courses under the sea or used twice, but for the mouths
  long badNodes(double sea) const {
    long bad = 0;
    for (const std::vector<long>& course : state.courses) {
      std::vector<long> sorted;
      for (std::size_t i = 0; i < course.size(); ++i) {
        if (course[i] < 0) continue;
        sorted.push_back(course[i]);
        if (i + 1 < course.size() && top[course[i]] < sea - 1.0e-3) ++bad;
      }
      std::sort(sorted.begin(), sorted.end());
      for (std::size_t i = 1; i < sorted.size(); ++i) {
        if (sorted[i] == sorted[i - 1]) ++bad;
      }
    }
    return bad;
  }

  /// A number that differs if any byte of the results differs
  unsigned long long hash() const {
    unsigned long long h = 1469598103934665603ULL;   // FNV-1a, 64 bits
    const auto add = [&](const void* data, std::size_t size) {
      const unsigned char* bytes = static_cast<const unsigned char*>(data);
      for (std::size_t i = 0; i < size; ++i) {
        h = (h ^ bytes[i]) * 1099511628211ULL;
      }
    };
    add(top.memptr(), top.n_elem * sizeof(double));
    strata.visit(add);
    const std::vector<double> numbers = state.pack();
    add(numbers.data(), numbers.size() * sizeof(double));
    return h;
  }
};

/// The delta of the tests: 10 x 10 km, land 1:1000 for 2 km, sea floor 1:100
/// down to 60 m, a river of 300 m³/s. The coast is turned by `angle` degrees
/// about its middle. The floor has noise of up to 5 cm to each side.
inline World delta(double cell, int seed, double angle = 0.0,
                   double mud = 1.0) {
  World w;
  w.cell = cell;
  const int n = static_cast<int>(std::lround(10000.0 / cell)) + 1;
  w.top.set_size(n, n);
  check::Random random(static_cast<unsigned long long>(seed) * 1000003ULL);
  const double turn = angle * std::acos(-1.0) / 180.0;
  const double halfWay = 5000.0;
  const double land = 2000.0;
  for (int y = 0; y < n; ++y) {
    for (int x = 0; x < n; ++x) {
      const double px = x * cell - land;
      const double py = y * cell - halfWay;
      // Distance seawards of the coast
      const double d = px * std::cos(turn) + py * std::sin(turn);
      const double z = d < 0.0 ? -d / 1000.0 : std::max(-60.0, -d / 100.0);
      w.top(x, y) = z + random.between(-0.05, 0.05);
    }
  }
  w.start({kSand, kMud}, {kSandSpeed, kMudSpeed}, {1.0, 0.0});
  const double supply = kGrains / (1.0 - kPorosity);
  w.sources.push_back({0.0, halfWay, 300.0, {supply, mud * supply}});
  return w;
}

} // namespace world

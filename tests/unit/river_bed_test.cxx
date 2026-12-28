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
    Tests of the bed of one reach
\*---------------------------------------------------------------------------*/

#include "processes/river_bed.h"

#include <algorithm>
#include <limits>

#include "river_check.h"

using namespace stdsa;

namespace {

const double kFree = std::numeric_limits<double>::infinity();

RiverChannel sandRiver() {
  RiverChannel river;
  std::string error;
  RiverChannel::make(300.0, 0.3e-3, river, error);
  return river;
}

ReachProblem straight(int nodes, double cell, double slope) {
  ReachProblem p;
  for (int s = 0; s < nodes; ++s) p.bed.push_back(slope * cell * (nodes - s));
  p.distance.assign(nodes, cell);
  p.ridge.assign(nodes, {});
  p.fall_area.assign(nodes, cell * cell);
  p.mobility.assign(nodes, 1.0);
  p.max_fall.assign(nodes, kFree);
  p.mud_factor.assign(nodes, 1.0);
  p.cell_area = cell * cell;
  p.porosity = 0.4;
  p.flood_share = 0.1;
  return p;
}

/// Slope on which the river carries a load, by halving
double slopeFor(const RiverChannel& river, double load) {
  double low = 0.0;
  double high = 1.0;
  double derivative = 0.0;
  for (int i = 0; i < 200; ++i) {
    const double middle = (low + high) / 2.0;
    if (river.transport(middle, derivative) < load) low = middle;
    else high = middle;
  }
  return high;
}

void steady(check::Report& report) {
  const RiverChannel river = sandRiver();
  ReachProblem p = straight(40, 100.0, 1.0e-4);
  p.load_in = 0.03;
  p.duration = 1.0e9;
  ReachResult r;
  std::string error;
  bool good = true;
  for (int i = 0; i < 400 && good; ++i) {
    good = solveReach(p, river, r, error);
    p.bed = r.bed;
  }
  report.isTrue("solved " + error, good);
  const double slope = slopeFor(river, p.load_in / p.flood_share);
  double worst = 0.0;
  double loads = 0.0;
  for (int s = 0; s < 40; ++s) {
    const double below = s < 39 ? r.bed[s + 1] : p.level_below;
    worst = std::max(worst,
                     std::fabs((r.bed[s] - below) / 100.0 / slope - 1.0));
    loads = std::max(loads, std::fabs(r.load[s] / p.load_in - 1.0));
  }
  report.atMost("slope against the slope that carries the supply", worst,
                1.0e-6);
  report.atMost("load against the supply at all nodes", loads, 1.0e-6);
}

/// Heights at the centres of `nodes` coarse cells of 100 m after a time.
/// Each coarse cell is cut into `parts`, the time into `steps`.
std::vector<double> fill(int nodes, int parts, int steps, double time) {
  const RiverChannel river = sandRiver();
  const double coarse = 100.0;
  const double cell = coarse / parts;
  const int n = nodes * parts;
  ReachProblem p = straight(n, cell, 0.0);
  const double slope = 1.0e-4;
  const double end = coarse * (nodes - 0.5);  // of the last cell
  for (int s = 0; s < n; ++s) {
    p.bed[s] = slope * (end + 0.5 * coarse - (s + 0.5) * cell);
  }
  // The level below stands half a coarse cell after the end of the last one
  p.level_below = slope * (0.5 * coarse - 0.5 * coarse);
  for (int s = 0; s < n; ++s) p.bed[s] -= slope * 0.5 * coarse;
  p.distance[n - 1] = 0.5 * coarse + 0.5 * cell;
  p.cell_area = coarse * cell;
  p.fall_area.assign(n, p.cell_area);
  p.load_in = 0.03;
  p.duration = time / steps;
  ReachResult r;
  std::string error;
  for (int i = 0; i < steps; ++i) {
    if (!solveReach(p, river, r, error)) return {};
    p.bed = r.bed;
  }
  std::vector<double> mean(nodes, 0.0);
  for (int s = 0; s < n; ++s) mean[s / parts] += r.bed[s] / parts;
  return mean;
}

void filling(check::Report& report) {
  const int nodes = 40;
  const double time = 2.0e7;  // the wave of fill is half way down the reach
  const int steps = 200;
  const std::vector<double> exact = fill(nodes, 8, 8 * steps, time);
  const std::vector<double> found = fill(nodes, 1, steps, time);
  report.isTrue("solved", !exact.empty() && !found.empty());
  if (exact.empty() || found.empty()) return;
  double rise = 0.0;
  double error = 0.0;
  for (int s = 0; s < nodes; ++s) {
    const double before = 1.0e-4 * 100.0 * (nodes - s - 0.5);
    rise = std::max(rise, exact[s] - before);
    error = std::max(error, std::fabs(found[s] - exact[s]));
  }
  std::printf("      largest rise %.3f m\n", rise);
  report.atMost("error as a part of the rise", error / rise, 0.01);

  // Order in time: the same grid against very short increments
  const std::vector<double> best = fill(nodes, 1, 12800, time);
  std::vector<double> errors;
  for (int count : {50, 100, 200}) {
    const std::vector<double> some = fill(nodes, 1, count, time);
    double worst = 0.0;
    for (int s = 0; s < nodes; ++s) {
      worst = std::max(worst, std::fabs(some[s] - best[s]));
    }
    errors.push_back(worst);
  }
  report.within("error with half the increment", errors[0] / errors[1], 1.7,
                2.3);
  report.within("error with half of that", errors[1] / errors[2], 1.7, 2.3);
}

void rock(check::Report& report) {
  const RiverChannel river = sandRiver();
  int solved = 0;
  int rounds = 0;
  int solves = 0;
  double fall = 0.0;
  double least = 0.0;
  double volume = 0.0;
  for (int seed = 0; seed < 400; ++seed) {
    check::Random random(seed);
    const int n = 5 + static_cast<int>(random.between(0, 60));
    ReachProblem p = straight(n, 100.0, 0.0);
    p.duration = std::pow(10.0, random.between(4.0, 11.0));
    p.load_in = random.next() < 0.2 ? 0.0 : random.between(0.0, 0.04);
    p.porosity = 0.4;
    double z = 0.0;
    for (int s = n - 1; s >= 0; --s) {
      z += random.between(-0.2, 0.4);
      if (random.next() < 0.1) z += random.between(0.0, 200.0);  // scarp
      p.bed[s] = z;
      p.distance[s] = random.next() < 0.5 ? 100.0 : 141.42135623730951;
      const int sides = static_cast<int>(random.between(0, 6));
      for (int i = 0; i < sides; ++i) {
        p.ridge[s].push_back(z + random.between(-2.0, 3.0));
      }
      p.fall_area[s] = 1.0e4 * (1 + static_cast<int>(random.between(0, 3)));
      p.mobility[s] = random.between(0.5, 2.0);
      p.mud_factor[s] = random.between(1.0, 2.0);
      p.max_fall[s] =
        random.next() < 0.3 ? kFree : random.between(0.0, 100.0) *
                                        p.duration / 3.15576e10;
      if (random.next() < 0.1) p.max_fall[s] = 0.0;
    }
    ReachResult r;
    std::string error;
    if (!solveReach(p, river, r, error)) {
      std::printf("      bed %d: %s\n", seed, error.c_str());
      continue;
    }
    ++solved;
    rounds = std::max(rounds, r.rounds);
    solves = std::max(solves, r.solves);
    double laid = 0.0;
    double moved = p.load_in * p.duration;
    for (int s = 0; s < n; ++s) {
      fall = std::max(fall, p.bed[s] - r.bed[s] - p.max_fall[s]);
      least = std::min(least, r.load[s]);
      double part = 0.0;
      if (r.bed[s] < p.bed[s]) {
        part = (r.bed[s] - p.bed[s]) * p.fall_area[s] * 0.6;
      } else {
        part = r.bed[s] - p.bed[s];
        for (double side : p.ridge[s]) {
          part += std::max(0.0, r.bed[s] - std::max(side, p.bed[s]));
        }
        part *= 1.0e4 * 0.6 / p.mud_factor[s];
      }
      laid += part;
      moved += std::fabs(part);
    }
    volume = std::max(volume, std::fabs(p.load_in * p.duration - laid -
                                        r.load[n - 1] * p.duration) / moved);
  }
  std::printf("      at most %d rounds, %d Newton steps in all\n", rounds,
              solves);
  report.near("beds solved", solved, 400, 0.0);
  report.atMost("fall beyond the limit, m", fall, 1.0e-9);
  report.atMost("load below zero", -least, 0.0);
  report.atMost("volumes, part of what moved", volume, 1.0e-12);
}

} // namespace

int main(int argc, char** argv) {
  return check::run(argc, argv, {{"steady", steady},
                                 {"filling", filling},
                                 {"rock", rock}});
}

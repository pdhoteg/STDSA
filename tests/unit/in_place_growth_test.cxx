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
    Tests of the growth on the grid
\*---------------------------------------------------------------------------*/

#include <algorithm>
#include <chrono>

#include "growth_check.h"
#include "processes/in_place_growth.h"

using namespace stdsa;

namespace {

constexpr int kNx = 160;
constexpr int kNy = 100;

/// A bed that falls from land to the depth, with hills
Grid slope(int nx, int ny) {
  Grid top(nx, ny);
  for (int j = 0; j < ny; ++j) {
    for (int i = 0; i < nx; ++i) {
      top(i, j) = 10 - 90.0 * i / nx + 4 * std::sin(i * 0.4) *
                                         std::cos(j * 0.3);
    }
  }
  return top;
}

Strata bareRock(int nx, int ny, int classes, int sources) {
  Strata strata;
  std::string error;
  Strata::make(nx, ny, classes, sources, 0.5, strata, error);
  std::vector<double> rock(strata.types(), 0.0);
  rock[0] = 1;
  for (long i = 0; i < static_cast<long>(nx) * ny; ++i) {
    strata.setRock(i, rock.data(), error);
  }
  return strata;
}

std::vector<GrowthGroup> twoGroups() {
  GrowthSettings s;
  GrowthFactors factors;
  std::vector<std::string> notes;
  std::string error;
  s.factor = 4;
  s.factory = "tropical";
  completeGrowth(s, true, factors, notes, error);
  std::vector<GrowthGroup> groups(2);
  groups[0].rate = 4;
  groups[0].type = 2;
  groups[0].depth = factors.depth;
  groups[0].time = check::curve({{0, 1}, {3, 0.2}, {7, 1.5}, {12, 0.6}});
  s.factory = "cool_water";
  completeGrowth(s, true, factors, notes, error);
  groups[1].rate = 0.5;
  groups[1].type = 1;
  groups[1].depth = factors.depth;
  return groups;
}

std::vector<Grid> twoShares() {
  std::vector<Grid> share(2, Grid(kNx, kNy, arma::fill::ones));
  check::Random random(5);
  for (double& value : share[0]) value = random.from(0, 1);
  share[1].cols(0, 9).zeros();
  return share;
}

VerticalMotion tilt() {
  Movement m;
  m.rate = -1;
  m.map = Grid(kNx, kNy);
  for (int i = 0; i < kNx; ++i) m.map.row(i).fill(2.0 * i / kNx - 0.5);
  m.time = check::curve({{0, 1}, {5, 1}, {8, 0}});
  VerticalMotion motion;
  std::string error;
  VerticalMotion::make(kNx, kNy, {m}, motion, error);
  Grid even(kNx, kNy);
  even.fill(-0.1);
  motion.setEvenRate(even, error);
  return motion;
}

const PiecewiseCurve& sea() {
  static const PiecewiseCurve curve =
    check::curve({{0, 0}, {4, 6}, {9, -2}, {12, 3}});
  return curve;
}

/// Three steps with everything that varies
struct Run {
  Grid top = slope(kNx, kNy);
  Strata strata = bareRock(kNx, kNy, 3, 1);
  std::vector<GrowthReport> reports;

  explicit Run(bool motion_done) {
    const std::vector<GrowthGroup> groups = twoGroups();
    const std::vector<Grid> share = twoShares();
    const VerticalMotion motion = tilt();
    for (int step = 0; step < 3; ++step) {
      const double begin = 4 * step, end = begin + 4;
      const Grid moved = motion.moved(begin, end);
      strata.beginLayer();
      if (motion_done) top += moved;
      GrowthReport report;
      std::string error;
      const bool ok = growInPlace(top, strata, begin, end, sea(), groups,
                                  share, &motion, motion_done, 1e4, report,
                                  error);
      if (!ok) check::isTrue("growth: " + error, false);
      if (!motion_done) top += moved;
      reports.push_back(report);
    }
  }
};

/// Report, strata and surface agree
void balance() {
  for (const bool motion_done : {true, false}) {
    const Run run(motion_done);
    std::vector<double> volume(3, 0.0);
    long divisions = 0, unresolved = 0;
    for (const GrowthReport& r : run.reports) {
      for (int t = 0; t < 3; ++t) volume[t] += r.volume[t];
      divisions = std::max(divisions, r.divisions);
      unresolved += r.unresolved;
    }
    const std::vector<double> totals = run.strata.totals();
    for (int t = 0; t < 3; ++t) {
      check::near("volume of sediment " + std::to_string(t),
                  volume[t], totals[t] * 1e4, 1e-12 * volume[t]);
    }
    check::isTrue("something grew of two sediments",
                  volume[0] == 0 && volume[1] > 0 && volume[2] > 0);
    const Grid moved = tilt().moved(0, 12);
    const Grid start = slope(kNx, kNy);
    double worst = 0;
    for (long i = 0; i < static_cast<long>(kNx) * kNy; ++i) {
      worst = std::max(worst, std::abs(run.top[i] - start[i] - moved[i] -
                                       run.strata.deposits(i)));
    }
    check::atMost("surface - motion - deposits, m", worst, 1e-12);
    check::isTrue("greatest number of divisions " + std::to_string(divisions),
                  divisions >= 1 && divisions <= 20);
    check::isTrue("no node unresolved", unresolved == 0);
  }
}

void threads() {
  std::uint64_t first = 0;
  for (const int count : {1, 4, 18}) {
    check::setThreads(count);
    check::Hash hash;
    for (const bool motion_done : {true, false}) {
      const Run run(motion_done);
      hash.add(run.top);
      for (const GrowthReport& r : run.reports) {
        hash.add(r.volume.data(), r.volume.size());
        hash.add(&r.thickest, 1);
      }
      run.strata.visit([&](const void* data, size_t bytes) {
        hash.add(static_cast<const double*>(data), bytes / sizeof(double));
      });
    }
    std::printf("        %d threads: %016llx\n", count,
                static_cast<unsigned long long>(hash.value()));
    if (count == 1) first = hash.value();
    check::isTrue("same bytes", hash.value() == first);
  }
}

void refusals() {
  const std::vector<GrowthGroup> groups = twoGroups();
  const std::vector<Grid> share = twoShares();
  const Grid start = slope(kNx, kNy);
  const auto refuse = [&](const std::string& what,
                          const std::vector<GrowthGroup>& g,
                          const std::vector<Grid>& s, double end, int layers,
                          const std::string& part) {
    Grid top = start;
    Strata strata = bareRock(kNx, kNy, 3, 1);
    for (int i = 0; i < layers; ++i) strata.beginLayer();
    GrowthReport report;
    std::string error;
    const bool ok = growInPlace(top, strata, 0, end, sea(), g, s, nullptr,
                                true, 1e4, report, error);
    check::isTrue(what + " is refused, nothing changed",
                  !ok && arma::approx_equal(top, start, "absdiff", 0.0));
    check::contains("message", error, part);
  };
  auto bad = groups;
  bad[1].rate = -1;
  refuse("negative factor", bad, share, 1, 1, "[karst]");
  bad = groups;
  bad[0].depth = check::curve({{-5, -1}, {0, 0}});
  refuse("negative depth curve", bad, share, 1, 1, "[karst]");
  bad = groups;
  bad[0].time = check::curve({{0, 1}, {5, -1}});
  refuse("negative time curve", bad, share, 1, 1, "[karst]");
  bad = groups;
  bad[0].type = 3;
  refuse("unknown sediment", bad, share, 1, 1, "3 types");
  auto share_bad = share;
  share_bad[1](5, 5) = -0.1;
  refuse("negative factor of a node", groups, share_bad, 1, 1, "[karst]");
  share_bad.pop_back();
  refuse("missing factors", groups, share_bad, 1, 1, "per group");
  refuse("empty step", groups, share, 0, 1, "ends after it begins");
  refuse("strata without a layer", groups, share, 1, 0, "layer");
}

/// The product of the factors of a node
void share() {
  GrowthSettings s;
  s.factor = 1;
  s.factory = "tropical";
  s.water_motion = WaterMotionSettings();
  s.orbital_curve = check::curve({{0, 1}, {1, 1}, {2, 0}});
  s.energy_curve = check::curve({{0, 1}, {100, 0.5}});
  s.map = Grid(2, 1);
  s.map(0, 0) = 2;
  s.map(1, 0) = 0.5;
  GrowthFactors factors;
  std::vector<std::string> notes;
  std::string error;
  check::isTrue("settings", completeGrowth(s, true, factors, notes, error));
  std::vector<GrowthWaves> waves(2);
  const double shares[] = {0.75, 0.25}, orbital[] = {0.1, 1.5};
  for (int i = 0; i < 2; ++i) {
    waves[i].time_share = shares[i];
    waves[i].period = 10;
    waves[i].orbital = Grid(2, 1);
    waves[i].orbital.fill(orbital[i]);
    waves[i].power = Grid(2, 1);
    waves[i].power.fill(50);
  }
  Grid suspended(2, 1), result;
  suspended(0, 0) = 0;
  suspended(1, 0) = 0.02;
  check::isTrue("share", growthShare(2, 1, factors, waves, suspended, result,
                                     error));
  const double calm = waterMotionFactor(0.1, 10, WaterMotionSettings());
  const double by_waves = 0.75 * (0.75 * calm + 0.25 * 0.5);
  check::near("node 0", result(0, 0), 2 * by_waves, 1e-15);
  check::near("node 1", result(1, 0), 0.5 * 0.7 * by_waves, 1e-15);
  check::isTrue("without waves it is refused",
                !growthShare(2, 1, factors, {}, suspended, result, error));
  check::contains("message", error, "need waves");
}

/// One step of 16 000 nodes on one thread
void speed() {
  check::setThreads(1);
  GrowthGroup group = twoGroups()[0];
  group.time = PiecewiseCurve();
  const std::vector<Grid> share(1, Grid(kNx, kNy, arma::fill::ones));
  double shortest = 1e300;
  for (int i = 0; i < 20; ++i) {
    Grid top = slope(kNx, kNy);
    Strata strata = bareRock(kNx, kNy, 3, 1);
    strata.beginLayer();
    GrowthReport report;
    std::string error;
    const auto begin = std::chrono::steady_clock::now();
    growInPlace(top, strata, 0, 1, sea(), {group}, share, nullptr, true, 1e4,
                report, error);
    const std::chrono::duration<double, std::milli> time =
      std::chrono::steady_clock::now() - begin;
    shortest = std::min(shortest, time.count());
  }
  check::atMost("shortest time of 20, ms", shortest, 20);
}

} // namespace

int main(int count, char** arguments) {
  return check::runCase(count, arguments,
                        {{"balance", balance},
                         {"threads", threads},
                         {"refusals", refusals},
                         {"share", share},
                         {"speed", speed}});
}

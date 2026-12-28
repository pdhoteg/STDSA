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
    Tests of the events of turbidity currents and their exchange with the
    strata
\*---------------------------------------------------------------------------*/

#include "turbidity_check.h"
#include "turbidity_fan.h"
#include "processes/turbidity_currents.h"

#include <cstdint>
#include <cstring>
#include <random>

#ifdef _OPENMP
#include <omp.h>
#endif

using namespace stdsa;

namespace {

/// What a bed holds of each type, and what its rock has shed, as one number:
/// deposits less shed rock (m, summed over the nodes). Its change is the net
/// gain of the bed.
std::vector<double> content(const Strata& strata) {
  std::vector<double> sums = strata.totals();
  const long nodes = static_cast<long>(strata.nx()) * strata.ny();
  for (long node = 0; node < nodes; ++node) {
    for (std::size_t k = 0; k < sums.size(); ++k) {
      sums[k] -= strata.rockLost(node) * strata.rock(node)[k];
    }
  }
  return sums;
}

/// in = laid - taken + out, and the strata and the floor have gained what
/// the report says
void checkVolumes(const std::string& name, const TurbidityReport& report,
                  const std::vector<double>& before, const Strata& strata,
                  const Grid& topBefore, const Grid& top, double side) {
  const std::vector<double> after = content(strata);
  double worst = 0.0, worstBed = 0.0, gain = 0.0, all = 0.0;
  for (std::size_t k = 0; k < after.size(); ++k) {
    const double moved =
      report.in[k] + report.laid[k] + report.taken[k] + report.out[k];
    const double net = report.laid[k] - report.taken[k];
    gain += net;
    all += moved;
    if (!(moved > 0.0)) continue;
    worst = std::max(worst,
                     std::fabs(report.in[k] - net - report.out[k]) / moved);
    // The totals of a thick bed are rounded themselves
    const double rounding =
      1.0e-15 * std::fabs(before[k]) * side * side;
    worstBed = std::max(
      worstBed, (std::fabs((after[k] - before[k]) * side * side - net) -
                 rounding) / moved);
  }
  check::below(name + ": volumes of each type", worst, 1.0e-11);
  check::below(name + ": change of the strata", worstBed, 1.0e-11);
  const double rise = arma::accu(top - topBefore) * side * side;
  if (all > 0.0) {
    check::below(name + ": change of the floor",
                 std::fabs(rise - gain) / all, 1.0e-10);
  }
}

void checkVolumes(const std::string& name, Fan& fan,
                  const std::vector<double>& before) {
  checkVolumes(name, fan.report, before, fan.strata, fan.before, fan.top,
               fan.side);
}

void tell(const std::string& name, const Fan& fan) {
  const Fan::Shape s = fan.shape();
  check::tell(name + ": centre (km)", s.centre);
  check::tell(name + ": spread (km)", s.spread);
  check::tell(name + ": area (km2)", s.area);
  check::tell(name + ": thickest (m)", s.thickest);
  check::tell(name + ": deepest cut (m)", s.cut);
}

/// Runs a fan and checks its volumes
Fan runFan(const std::string& name, double side, double degrees, int events,
           const TurbidityMethod& method = TurbidityMethod()) {
  Fan fan(side, degrees);
  const std::vector<double> before = content(fan.strata);
  check::that(name + ": runs", fan.run(events, method));
  checkVolumes(name, fan, before);
  tell(name, fan);
  return fan;
}

/// The way in which grains go between a current and the strata, for one cell
/// with more types than sizes
void exchangeWithStrata() {
  const int classes = 3, origins = 2, types = classes * origins;
  TurbiditySettings settings;
  settings.cellside = 100.0;
  settings.diameter = {0.25e-3, 0.25e-3, 0.12e-3, 0.12e-3, 0.02e-3, 0.02e-3};
  settings.settling = {0.03578, 0.03578, 0.01109, 0.01109, 3.0e-4, 3.0e-4};
  settings.porosity = {0.38, 0.38, 0.42, 0.42, 0.65, 0.65};
  Strata strata;
  std::string error;
  Strata::make(1, 1, classes, origins, 0.1, strata, error);
  strata.beginLayer();
  const double bed[] = {0.5, 0.0, 1.0, 0.5, 0.2, 0.1};
  strata.layDown(0, bed);
  strata.beginLayer();
  Grid top(1, 1);
  top(0, 0) = -100.0;

  TurbidityFlow flow(1, 1, types, 100.0, settings.drag, origins);
  flow.setFloor(top, 0.0);
  TurbidityExchange exchange(flow, strata, settings, 0.0, nullptr);
  std::vector<double> before = content(strata);
  const double grains[] = {0.0, 0.01, 0.02, 0.0, 0.03, 0.01};
  flow.touch(0, 0);
  flow.thickness(0, 0) = 5.0;
  for (int k = 0; k < types; ++k) flow.grains(0, 0, k) = grains[k];
  double worst = 0.0, worstShare = 0.0, lowest = 0.0;
  const double times = 10.0;
  std::vector<double> shares(types), first(types);
  strata.surface(0, first.data());
  for (int i = 0; i < 400; ++i) {
    // The speed swings, so the bed is cut and built in turn
    flow.momentumX(0, 0) = 5.0 * (2.0 + 1.9 * std::sin(0.05 * i));
    exchange.run(5.0, times);
    const std::vector<double> now = strata.totals();
    const std::vector<double> net = content(strata);  // less what rock shed
    double sum = 0.0;
    strata.surface(0, shares.data());
    for (int k = 0; k < types; ++k) {
      const double swell = times / (1.0 - settings.porosity[k]);
      const double all = net[k] + flow.grains(0, 0, k) * swell;
      const double start = before[k] + grains[k] * swell;
      worst = std::max(worst, std::fabs(all / start - 1.0));
      lowest = std::min({lowest, now[k], flow.grains(0, 0, k), shares[k]});
      sum += shares[k];
    }
    worstShare = std::max(worstShare, std::fabs(sum - 1.0));
  }
  check::below("each type in bed and current", worst, 1.0e-11);
  check::below("sum of the shares less 1", worstShare, 1.0e-12);
  check::that("no value below 0", lowest == 0.0);
  check::tell("rock lost (m)", strata.rockLost(0));
  check::near("floor, deposits and rock", flow.floor(0, 0) + 100.0,
              strata.deposits(0) - 2.3 - strata.rockLost(0), 1.0e-9);
  check::tell("coarse sand in the bed surface, before", first[0] + first[1]);
  check::tell("coarse sand in the bed surface, after", shares[0] + shares[1]);

  // Bare rock wears, and sheds its fractions
  Strata bare;
  Strata::make(1, 1, classes, origins, 0.1, bare, error);
  const double rock[] = {0.0, 0.0, 0.6, 0.2, 0.2, 0.0};
  bare.setRock(0, rock, error);
  bare.beginLayer();
  TurbidityExchange onRock(flow, bare, settings, 0.0, nullptr);
  for (int k = 0; k < types; ++k) flow.grains(0, 0, k) = 0.0;
  flow.momentumX(0, 0) = 15.0;
  double floor = flow.floor(0, 0);
  for (int i = 0; i < 20; ++i) onRock.run(5.0, times);
  const double lost = bare.rockLost(0);
  const std::vector<double> kept = bare.totals();
  check::above("rock lost (m)", lost, 1.0e-3);
  worst = 0.0;
  for (int k = 0; k < types; ++k) {
    const double inFlow =
      flow.grains(0, 0, k) * times / (1.0 - settings.porosity[k]);
    worst = std::max(worst, std::fabs(kept[k] + inFlow - rock[k] * lost));
  }
  check::below("each type shed, against its fraction (m)", worst / lost,
               1.0e-11);
  check::near("fall of the floor (m)", floor - flow.floor(0, 0),
              lost - bare.deposits(0), 1.0e-10);

  Strata deep;
  Strata::make(1, 1, classes, origins, 0.1, deep, error);
  deep.beginLayer();
  const double loose[] = {0.0, 0.0, 10.0, 0.0, 0.0, 0.0};
  deep.layDown(0, loose);
  Grid limit(1, 1);
  const double start = flow.floor(0, 0);
  limit(0, 0) = start - 0.05;
  TurbidityExchange held(flow, deep, settings, 0.0, &limit);
  for (int k = 0; k < types; ++k) flow.grains(0, 0, k) = 0.0;
  flow.momentumX(0, 0) = 25.0;
  double low = 0.0;
  for (int i = 0; i < 50; ++i) {
    held.run(5.0, times);
    low = std::min(low, flow.floor(0, 0) - start);
  }
  check::near("fall down to a cemented layer 0.05 m deep", low, -0.05,
              1.0e-9);
}

void fan() {
  Fan fan = runFan("fan", 200.0, 0.0, 50);
  const Fan::Shape s = fan.shape();
  check::above("centre (km)", s.centre, 6.8);
  check::below("centre (km)", s.centre, 8.0);
  check::above("sideways spread (km)", s.spread, 1.8);
  check::below("sideways spread (km)", s.spread, 2.3);

  // Share of sand in the deposit of the step, in rings around its centre
  const double cx = fan.x + 1000.0 * s.centre * fan.ax;
  const double cy = fan.y + 1000.0 * s.centre * fan.ay;
  const int rings = 4;
  const double wide = 1000.0;  // of a ring (m)
  std::vector<double> sand(rings), total(rings);
  for (int iy = 0; iy < fan.n; ++iy) {
    for (int ix = 0; ix < fan.n; ++ix) {
      const double dx = ix * fan.side - cx, dy = iy * fan.side - cy;
      const int ring =
        static_cast<int>(std::sqrt(dx * dx + dy * dy) / wide);
      // Down the slope from the centre: the canyon is no part of the lobe
      if (ring >= rings || dx * fan.ax + dy * fan.ay < 0.0) continue;
      double volumes[2];
      fan.strata.volumes(static_cast<long>(iy) * fan.n + ix, 2, volumes);
      sand[ring] += volumes[0];
      total[ring] += volumes[0] + volumes[1];
    }
  }
  bool falls = true;
  for (int i = 0; i < rings; ++i) {
    check::tell("share of sand, ring " + std::to_string(i + 1),
                sand[i] / total[i]);
    if (i > 0) falls = falls && sand[i] / total[i] < sand[i - 1] / total[i - 1];
  }
  check::that("the share of sand falls outward", falls);
}

void fanTurned() {
  const Fan::Shape straight = runFan("0 degrees", 200.0, 0.0, 50).shape();
  for (const double degrees : {22.5, 45.0}) {
    const std::string name = std::to_string(degrees).substr(0, 4) + " degrees";
    const Fan::Shape s = runFan(name, 200.0, degrees, 50).shape();
    check::below(name + ", shift of the centre (km)",
                 std::fabs(s.centre - straight.centre), 0.5);
    check::below(name + ", change of the area (%)",
                 100.0 * std::fabs(s.area / straight.area - 1.0), 20.0);
  }
}

void fanCells() {
  double low = 1.0e9, high = 0.0;
  for (const double side : {400.0, 200.0, 100.0}) {
    const std::string name = std::to_string(static_cast<int>(side)) + " m";
    const double centre = runFan(name, side, 0.0, 2).shape().centre;
    low = std::min(low, centre);
    high = std::max(high, centre);
  }
  check::below("largest distance between the centres (km)", high - low, 0.5);
}

void fanTogether() {
  double low = 1.0e9, high = 0.0, small = 1.0e9, large = 0.0;
  for (const int together : {1, 5, 10}) {
    TurbidityMethod method;
    method.together = together;
    const Fan::Shape s = runFan(std::to_string(together) + " together",
                                200.0, 0.0, 50, method).shape();
    low = std::min(low, s.centre);
    high = std::max(high, s.centre);
    small = std::min(small, s.area);
    large = std::max(large, s.area);
  }
  check::below("largest distance between the centres (km)", high - low, 0.3);
  check::below("largest difference of the areas (%)",
               100.0 * (large / small - 1.0), 10.0);
}

/// Fewer exchanges are only allowed if they change nothing of weight
void exchangeEvery() {
  TurbidityMethod seldom;
  seldom.exchange_every = 5;
  const Fan each = runFan("each increment", 200.0, 0.0, 50);
  const Fan fifth = runFan("every 5", 200.0, 0.0, 50, seldom);
  const double shift =
    std::fabs(each.shape().centre - fifth.shape().centre);
  double a = 0.0, b = 0.0;
  for (int k = 0; k < 2; ++k) {
    a += each.report.laid[k] - each.report.taken[k];
    b += fifth.report.laid[k] - fifth.report.taken[k];
  }
  const double volume = 100.0 * std::fabs(b / a - 1.0);
  check::tell("shift of the centre (km), 0.1 allowed", shift);
  check::tell("change of the volume laid (%), 2 allowed", volume);
  const bool same = shift <= 0.1 && volume <= 2.0;
  check::that(same ? "every 5 would be allowed"
                   : "every 5 is not allowed: each increment is used",
              same || TurbidityMethod().exchange_every == 1);
}

/// A slope with noise under a wide source: sheet flow cuts gullies
void gullies() {
  const double wide = 5000.0, length = 4000.0;
  for (const double side : {100.0, 50.0}) {
    const int nx = static_cast<int>(length / side + 0.5) + 1;
    const int ny = static_cast<int>(wide / side + 0.5) + 1;
    std::mt19937 random(7);
    Grid top(nx, ny);
    for (double& z : top) {
      // Normal noise from the sum of 12 even ones, the same with each
      // compiler: its standard deviation is 1
      double sum = -6.0;
      for (int i = 0; i < 12; ++i) sum += random() / 4294967296.0;
      z = 0.5 * sum;
    }
    for (int iy = 0; iy < ny; ++iy) {
      for (int ix = 0; ix < nx; ++ix) top(ix, iy) -= 200.0 + 0.07 * side * ix;
    }
    const Grid before = top;
    Strata strata;
    std::string error;
    Strata::make(nx, ny, 2, 1, 0.1, strata, error);
    strata.beginLayer();
    const double bed[] = {400.0, 0.0};  // sand alone: wholly loose
    for (long node = 0; node < static_cast<long>(nx) * ny; ++node) {
      strata.layDown(node, bed);
    }
    strata.beginLayer();
    TurbiditySettings settings;
    settings.cellside = side;
    settings.period = 1.0;
    settings.duration = 3600.0;
    settings.diameter = {0.12e-3, 0.02e-3};
    settings.settling = {0.01109, 3.0e-4};
    settings.porosity = {0.4, 0.4};
    // 10 m2/s for each metre of width
    const std::vector<TurbiditySource> sources = {
      {2.0 * side, wide / 2.0, 0.8 * wide, 8.0 * wide,
       {0.06 * wide, 0.06 * wide}}};
    const std::vector<double> volumes = content(strata);
    Grid speed, thickness;
    TurbidityReport report;
    const bool runs =
      runTurbidity(top, strata, 0.0, 20.0, 0.0, 0.0, sources, settings, speed,
                   thickness, report, error);
    const std::string name = std::to_string(static_cast<int>(side)) + " m";
    check::that(name + ": runs", runs);
    checkVolumes(name, report, volumes, strata, before, top, side);

    // The cut in a cross-section in the middle of the slope, without the
    // parts near the ends of the source
    const int middle = nx / 2;
    std::vector<double> cut;
    double mean = 0.0;
    for (int iy = static_cast<int>(0.15 * ny);
         iy < static_cast<int>(0.85 * ny); ++iy) {
      cut.push_back(before(middle, iy) - top(middle, iy));
      mean += cut.back();
    }
    mean /= cut.size();
    double relief = 0.0;
    for (double value : cut) relief += (value - mean) * (value - mean);
    relief = std::sqrt(relief / cut.size());
    // A gully is cut deeper than the mean by half the relief, and the next
    // one begins after a ridge as high
    int count = 0;
    bool inside = false;
    for (double value : cut) {
      if (!inside && value > mean + relief / 2.0) {
        ++count;
        inside = true;
      }
      if (value < mean - relief / 2.0) inside = false;
    }
    check::tell(name + ": mean cut (m)", mean);
    check::tell(name + ": number of gullies in 3.5 km", count);
    // Noise alone gives a relief of 0.5 m. Gullies are far deeper.
    check::above(name + ": relief of the cut (m), 10 times the noise", relief,
                 5.0);
    check::above(name + ": more than one gully", count, 2.0);
  }
}

/// The thickness of the active layer is a number of the method: with a thin
/// cover of sand on firm rock it must not decide how fast the rock wears
void fanActiveLayer() {
  const struct { double erosion, low, high; } cases[] = {
    {1.0e-7, 0.4, 1.2}, {1.0e-6, 9.0, 10.5}};
  for (const auto& entry : cases) {
    double least = 1.0e9, most = 0.0, near = 1.0e9, far = 0.0;
    for (const double depth : {0.1, 0.5, 2.0}) {
      char name[64];
      std::snprintf(name, sizeof name, "mud %g m/s, layer %g m",
                    entry.erosion, depth);
      Fan fan(200.0, 0.0, 0.0, 0.3, depth);
      fan.settings.mud_erosion = entry.erosion;
      const std::vector<double> before = content(fan.strata);
      check::that(std::string(name) + ": runs", fan.run(50));
      checkVolumes(name, fan, before);
      tell(name, fan);
      // In the middle of the canyon, 2 km from the source
      const int ix = static_cast<int>((fan.x + 2000.0) / fan.side + 0.5);
      const int iy = static_cast<int>(fan.y / fan.side + 0.5);
      const double cut = fan.before(ix, iy) - fan.top(ix, iy);
      check::above(std::string(name) + ": cut at 2 km (m)", cut, entry.low);
      check::below(std::string(name) + ": cut at 2 km (m)", cut, entry.high);
      const Fan::Shape s = fan.shape();
      check::above(std::string(name) + ": centre (km)", s.centre, 6.8);
      check::below(std::string(name) + ": centre (km)", s.centre, 8.0);
      check::above(std::string(name) + ": spread (km)", s.spread, 1.8);
      check::below(std::string(name) + ": spread (km)", s.spread, 2.3);
      least = std::min(least, cut);
      most = std::max(most, cut);
      near = std::min(near, s.centre);
      far = std::max(far, s.centre);
    }
    if (entry.erosion < 5.0e-7) {
      check::below("largest difference of the cuts (m)", most - least, 0.4);
    } else {
      check::below("largest difference of the cuts (%)",
                   100.0 * (most / least - 1.0), 5.0);
    }
    check::below("largest distance between the centres (km)", far - near,
                 0.2);
  }
}

/// Limits of erosion of 0 and 1 m and none, over bare rock and deposits
void groundThatHolds() {
  for (const double cover : {0.0, 20.0}) {
    for (const double limit : {0.0, 1.0, -1.0}) {
      Fan fan(400.0, 0.0, cover, 0.9);  // sand, so that the ground is loose
      const std::vector<double> before = content(fan.strata);
      // Little sediment: the current cuts
      fan.sources[0].supply = {20.0, 20.0};
      Grid erodible(fan.n, fan.n);
      erodible.fill(std::max(0.0, limit));
      const std::string name =
        (cover > 0.0 ? "deposits, " : "rock, ") +
        (limit < 0.0 ? std::string("no limit")
                     : "limit " + std::to_string(static_cast<int>(limit)) +
                         " m");
      check::that(name + ": runs", fan.run(20, TurbidityMethod(),
                                          limit < 0.0 ? nullptr : &erodible));
      checkVolumes(name, fan, before);
      double lost = 0.0;
      for (long node = 0; node < static_cast<long>(fan.n) * fan.n; ++node) {
        lost += fan.strata.rockLost(node);
      }
      const double cut = fan.shape().cut;
      check::tell(name + ": rock lost (m, sum over the nodes)", lost);
      if (limit < 0.0) {
        check::above(name + ": deepest cut (m)", cut, 1.0);
        if (cover == 0.0) check::above(name + ": rock lost", lost, 1.0);
      } else {
        check::below(name + ": deepest cut (m)", cut, limit + 1.0e-9);
        if (limit == 0.0) {
          check::that(name + ": no rock is lost", lost == 0.0);
        }
      }
    }
  }
}

void land() {
  // An island in the way of the current
  Fan fan(200.0);
  for (int iy = 0; iy < fan.n; ++iy) {
    for (int ix = 0; ix < fan.n; ++ix) {
      const double dx = ix * fan.side - fan.x - 6000.0;
      const double dy = iy * fan.side - fan.y;
      if (dx * dx + dy * dy < 1.0e6) fan.top(ix, iy) = 10.0;
    }
  }
  fan.before = fan.top;
  std::vector<double> before = content(fan.strata);
  check::that("island: runs", fan.run(10));
  checkVolumes("island", fan, before);
  double thickest = 0.0;
  bool same = true;
  for (int iy = 0; iy < fan.n; ++iy) {
    for (int ix = 0; ix < fan.n; ++ix) {
      if (fan.before(ix, iy) < 0.0) continue;
      thickest = std::max(thickest, fan.thickness(ix, iy));
      same = same && fan.top(ix, iy) == fan.before(ix, iy);
    }
  }
  check::that("no current on land", thickest == 0.0);
  check::that("land keeps its height", same);

  // A falling sea leaves the source dry
  Fan dry(400.0);
  const double source = dry.top(static_cast<int>(dry.x / dry.side + 0.5),
                                static_cast<int>(dry.y / dry.side + 0.5));
  const double supply = 100.0 * dry.settings.duration;
  int step = 0;
  for (const double sea : {source + 100.0, source + 5.0, source - 1.0}) {
    const Grid start = dry.top;
    before = content(dry.strata);
    check::that("falling sea: runs",
                runTurbidity(dry.top, dry.strata, step, step + 3.0, 0.0, sea,
                             dry.sources, dry.settings, dry.speed,
                             dry.thickness, dry.report, dry.error));
    checkVolumes("falling sea", dry.report, before, dry.strata, start,
                 dry.top, dry.side);
    check::near("events", dry.report.events, 3, 0.0);
    check::near("volume that did not enter", dry.report.refused[0],
                step == 0 ? 0.0 : 3.0 * supply, 1.0e-12);
    check::near("volume that entered", dry.report.in[0],
                step == 0 ? 3.0 * supply : 0.0, 1.0e-12);
    check::that("a note says so", (step > 0) == !dry.report.notes.empty());
    step += 3;
  }
}

void supplies() {
  // Two sources of different grains that meet, with two origins
  Fan two(200.0);
  std::string error;
  Strata::make(two.n, two.n, 2, 2, 0.1, two.strata, error);
  two.strata.beginLayer();
  const double bed[] = {30.0, 0.0, 35.0, 35.0};
  for (long node = 0; node < static_cast<long>(two.n) * two.n; ++node) {
    two.strata.layDown(node, bed);
  }
  two.strata.beginLayer();
  two.settings.diameter = {0.12e-3, 0.12e-3, 0.02e-3, 0.02e-3};
  two.settings.settling = {0.01109, 0.01109, 3.0e-4, 3.0e-4};
  two.settings.porosity = {0.4, 0.4, 0.6, 0.6};
  two.sources = {{two.x, two.y, 400.0, 12000.0, {100.0, 0.0, 100.0, 0.0}},
                 {two.x + 1000.0, two.y + 2500.0, 800.0, 8000.0,
                  {0.0, 50.0, 0.0, 100.0}}};
  std::vector<double> before = content(two.strata);
  check::that("two sources: run", two.run(10));
  checkVolumes("two sources", two, before);
  check::above("sand of the second source laid (m3)", two.report.laid[1],
               1.0e6);
  check::that("both supplies enter", two.report.in[0] > 0.0 &&
              two.report.in[3] > 0.0 && two.report.in[1] > 0.0);

  const struct { const char* name; double sand, mud; } cases[] = {
    {"clear water", 0.0, 0.0}, {"only mud", 0.0, 200.0}};
  for (const auto& entry : cases) {
    Fan fan(400.0);
    fan.sources[0].supply = {entry.sand, entry.mud};
    before = content(fan.strata);
    check::that(std::string(entry.name) + ": runs", fan.run(10));
    checkVolumes(entry.name, fan, before);
    check::that(std::string(entry.name) + ": a current only with sediment",
                (fan.report.computed > 0) == (entry.mud > 0.0));
  }

  // Coarse sand falls out at the source
  Fan coarse(400.0);
  coarse.settings.diameter[0] = 0.5e-3;
  coarse.settings.settling[0] = 0.0717;  // of such a grain
  coarse.sources[0].supply = {200.0, 0.0};
  before = content(coarse.strata);
  const std::string log = describeSources(coarse.top, 0.0, coarse.sources,
                                          coarse.settings);
  check::that("coarse sand: a note at the start",
              log.find("falls out at the source") != std::string::npos);
  check::that("coarse sand: runs", coarse.run(10));
  checkVolumes("coarse sand", coarse, before);
  check::below("coarse sand: out of the grid", coarse.report.out[0], 1.0);
}

/// A run whose classes are split into `origins`. The floor, the rock and the
/// two sources have the same classes for each split. `cover` is the
/// thickness of the deposits on the rock (m).
Fan runSplit(int origins, double cover) {
  Fan fan(200.0);
  const int types = 2 * origins;
  std::string error;
  Strata::make(fan.n, fan.n, 2, origins, 0.5, fan.strata, error);
  fan.strata.beginLayer();
  // Parts of the origins in the ground. They change from node to node, so
  // that the current gets them with steps in between.
  const auto part = [&](long node, int origin) {
    if (origins == 1) return 1.0;
    const double first = 0.1 + 0.2 * (node % 5);
    if (origin == 0) return first;
    return (1.0 - first) / (origins - 1);
  };
  const double sand = 0.3;
  std::vector<double> rock(types), bed(types);
  for (long node = 0; node < static_cast<long>(fan.n) * fan.n; ++node) {
    for (int origin = 0; origin < origins; ++origin) {
      rock[origin] = sand * part(node, origin);
      rock[origins + origin] = (1.0 - sand) * part(node, origin);
    }
    for (int k = 0; k < types; ++k) bed[k] = cover * rock[k];
    fan.strata.setRock(node, rock.data(), error);
    fan.strata.layDown(node, bed.data());
  }
  fan.strata.beginLayer();
  const std::vector<double> diameter = fan.settings.diameter;
  const std::vector<double> settling = fan.settings.settling;
  fan.settings.diameter.clear();
  fan.settings.settling.clear();
  fan.settings.porosity.clear();
  for (int k = 0; k < types; ++k) {
    fan.settings.diameter.push_back(diameter[k / origins]);
    fan.settings.settling.push_back(settling[k / origins]);
    fan.settings.porosity.push_back(k < origins ? 0.4 : 0.6);
  }
  // The first source gives the first origin, the second one the last
  std::vector<double> one(types), two(types);
  one[0] = 100.0;
  one[origins] = 100.0;
  two[origins - 1] = 50.0;
  two[types - 1] = 100.0;
  fan.sources = {{fan.x, fan.y, 400.0, 12000.0, one},
                 {fan.x + 1000.0, fan.y + 2500.0, 800.0, 8000.0, two}};
  const std::vector<double> before = content(fan.strata);
  const std::string name = std::to_string(origins) + " origins, " +
                           (cover > 0.0 ? "deposits" : "bare rock");
  check::that(name + ": runs", fan.run(2));
  checkVolumes(name, fan, before);
  return fan;
}

/// The flow and the bed know only the classes, not where their grains are
/// from
void splitIntoOrigins() {
  for (const double cover : {1.0, 0.0}) {
    const Fan whole = runSplit(1, cover);
    for (const int origins : {2, 3}) {
      const Fan split = runSplit(origins, cover);
      const std::string name = std::to_string(origins) + " origins against 1: ";
      check::below(name + "floor (m)",
                   arma::abs(split.top - whole.top).max(), 1.0e-11);
      check::below(name + "largest speed (m/s)",
                   arma::abs(split.speed - whole.speed).max(), 1.0e-9);
      double worst = 0.0;
      for (int size = 0; size < 2; ++size) {
        double in = 0.0, net = 0.0, out = 0.0;
        for (int k = size * origins; k < (size + 1) * origins; ++k) {
          in += split.report.in[k];
          net += split.report.laid[k] - split.report.taken[k];
          out += split.report.out[k];
        }
        const TurbidityReport& r = whole.report;
        worst = std::max({worst, std::fabs(in - r.in[size]) / r.in[size],
                          std::fabs(net - (r.laid[size] - r.taken[size])) /
                            r.in[size],
                          std::fabs(out - r.out[size]) / r.in[size]});
      }
      check::below(name + "volumes of each class", worst, 1.0e-9);
    }
  }
}

/// Times of the events, long events and restart
void events() {
  check::near("events in 0 to 10 ka, each 1 ka", countEvents(0, 10, 0, 1),
              10, 0.0);
  check::near("events before the first", countEvents(0, 0.5, 0, 1), 0, 0.0);
  long sum = 0;
  const double period = 0.7, step = 0.1;
  for (int i = 0; i < 1000; ++i) {
    sum += countEvents(-50.0 + i * step, -50.0 + (i + 1) * step, -50.0,
                       period);
  }
  check::near("the same in 1000 steps as in one", sum,
              countEvents(-50.0, -50.0 + 1000 * step, -50.0, period), 0.0);

  // An event of 48 h, shortened and in full
  Fan brief(400.0), full(400.0);
  brief.settings.duration = full.settings.duration = 48.0 * 3600.0;
  full.settings.full_duration = true;
  std::vector<double> before = content(brief.strata);
  check::that("long event: runs", brief.run(1));
  checkVolumes("long event", brief, before);
  check::that("in full: runs", full.run(1));
  checkVolumes("in full", full, before);
  check::near("the same supply", brief.report.in[0], full.report.in[0],
              1.0e-12);
  check::tell("increments, shortened", brief.report.increments);
  check::tell("increments, in full", full.report.increments);
  tell("shortened", brief);
  tell("in full", full);
  check::that("fewer increments",
              brief.report.increments < full.report.increments);

  // The slope at the source, and its cells
  const FloorFall fall = steepestFall(brief.before, 400.0, brief.x, brief.y);
  check::near("slope at the source", fall.slope, 0.05, 1.0e-9);
  check::that("direction at the source", fall.x == 1.0 && fall.y == 0.0);
  TurbiditySource source{1000.0, 1000.0, 400.0, 1.0, {}};
  check::near("cells of a source of 400 m",
              sourceCells(20, 20, 100.0, source, {0.05, 1.0, 0.0}).size(), 5,
              0.0);
  source.width = 1.0;
  check::near("cells of a narrow source",
              sourceCells(20, 20, 100.0, source, {0.05, 1.0, 0.0}).size(), 1,
              0.0);
}

/// FNV-1a, a common check sum of bytes
struct Digest {
  std::uint64_t value = 14695981039346656037ull;
  void add(const void* data, std::size_t size) {
    const unsigned char* bytes = static_cast<const unsigned char*>(data);
    for (std::size_t i = 0; i < size; ++i) {
      value = (value ^ bytes[i]) * 1099511628211ull;
    }
  }
  void add(const Grid& grid) {
    add(grid.memptr(), grid.n_elem * sizeof(double));
  }
  void add(const std::vector<double>& values) {
    add(values.data(), values.size() * sizeof(double));
  }
};

void threads() {
  std::uint64_t first = 0;
  for (const int count : {1, 4, 18}) {
#ifdef _OPENMP
    omp_set_num_threads(count);
#endif
    Fan fan(200.0, 22.5);
    check::that("runs", fan.run(12));
    Digest digest;
    digest.add(fan.top);
    digest.add(fan.speed);
    digest.add(fan.thickness);
    for (const auto* values : {&fan.report.in, &fan.report.out,
                               &fan.report.laid, &fan.report.taken}) {
      digest.add(*values);
    }
    fan.strata.visit([&](const void* data, std::size_t size) {
      digest.add(data, size);
    });
    std::printf("      %d threads: %016llx, floor %.17g, laid %.17g\n", count,
                static_cast<unsigned long long>(digest.value),
                arma::accu(fan.top), fan.report.laid[0]);
    if (count == 1) first = digest.value;
    check::that("the same bytes as with one thread", digest.value == first);
  }
}

} // namespace

int main(int count, char** arguments) {
  return check::run({{"exchange_with_strata", exchangeWithStrata},
                     {"fan", fan},
                     {"fan_active_layer", fanActiveLayer},
                     {"fan_turned", fanTurned},
                     {"fan_cells", fanCells},
                     {"fan_events_together", fanTogether},
                     {"exchange_every", exchangeEvery},
                     {"gullies", gullies},
                     {"ground_that_holds", groundThatHolds},
                     {"land", land},
                     {"supplies", supplies},
                     {"split_into_origins", splitIntoOrigins},
                     {"events", events},
                     {"threads", threads}},
                    count, arguments);
}

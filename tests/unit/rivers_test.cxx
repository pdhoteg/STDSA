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
    Tests of the rivers with strata: deltas, lakes, sea level, several rivers,
    sorting, state, and settings
\*---------------------------------------------------------------------------*/

#include <chrono>
#include <map>

#ifdef _OPENMP
#include <omp.h>
#endif

#include "processes/river_settings.h"
#include "river_world.h"

using namespace world;

namespace {

const double kVolumes = 1.0e-12;    // required agreement of the volumes
const int kSeeds = 6;               // floors per mean

/// Checks that hold after every run
void sound(check::Report& report, const std::string& name, const World& w,
           bool good, double sea) {
  report.isTrue(name + ": runs to the end", good);
  report.atMost(name + ": volumes", w.volumeError(), kVolumes);
  report.atMost(name + ": course nodes under water or used twice",
                static_cast<double>(w.badNodes(sea)), 0.0);
}

bool runDelta(World& w, double ka, int steps, double rate = 0.0) {
  for (int i = 0; i < steps; ++i) {
    if (!w.step(ka / steps, rate * ka * i / steps, rate * ka * (i + 1) / steps)) {
      return false;
    }
  }
  return true;
}

/// Mean gain of land over the seeds; checks each run
template <class Prepare>
double meanLand(check::Report& report, const std::string& name, double cell,
                double angle, int steps, const Prepare& prepare) {
  double sum = 0.0;
  bool good = true;
  double volumes = 0.0;
  for (int seed = 0; seed < kSeeds; ++seed) {
    World w = delta(cell, seed, angle);
    prepare(w);
    good = runDelta(w, 0.5, steps) && good;
    volumes = std::max(volumes, w.volumeError());
    sum += w.gained(0.0);
  }
  report.isTrue(name + ": all run to the end", good);
  report.atMost(name + ": volumes", volumes, kVolumes);
  std::printf("      %s: mean land %.2f km2\n", name.c_str(), sum / kSeeds);
  return sum / kSeeds;
}

double spreadOf(const std::vector<double>& v) {
  const double low = *std::min_element(v.begin(), v.end());
  const double high = *std::max_element(v.begin(), v.end());
  return high / low - 1.0;
}

void deltaOnce(check::Report& report) {
  for (int seed = 0; seed < kSeeds; ++seed) {
    World w = delta(100.0, seed);
    const bool good = runDelta(w, 0.5, 1);
    sound(report, "seed " + std::to_string(seed), w, good, 0.0);
    report.within("land gained, km2", w.gained(0.0), 28.0, 37.0);
    std::printf("      %ld increments, %ld steps forward, %ld breakouts, "
                "%ld filled surfaces\n", w.increments, w.stepsForward,
                w.breakouts, w.trace.drainages);
  }
}

void deltaSteps(check::Report& report) {
  std::vector<double> land;
  for (int steps : {1, 10, 50}) {
    land.push_back(meanLand(report, std::to_string(steps) + " steps", 100.0,
                            0.0, steps, [](World&) {}));
  }
  for (double rise : {0.5, 0.0625}) {
    land.push_back(meanLand(report, "rise " + check::Report::number(rise),
                            100.0, 0.0, 1,
                            [&](World& w) { w.limits.rise = rise; }));
  }
  report.atMost("largest mean against the smallest", spreadOf(land), 0.1);
}

void deltaCells(check::Report& report) {
  std::vector<double> land;
  for (double cell : {200.0, 100.0, 50.0}) {
    land.push_back(meanLand(report, check::Report::number(cell) + " m", cell,
                            0.0, 1, [](World&) {}));
  }
  report.atMost("largest mean against the smallest", spreadOf(land), 0.1);
}

void turnedCoast(check::Report& report) {
  std::vector<double> land;
  for (double angle : {0.0, 22.5, 45.0}) {
    long near = 0;
    long all = 0;
    double sum = 0.0;
    bool good = true;
    for (int seed = 0; seed < kSeeds; ++seed) {
      World w = delta(100.0, seed, angle);
      good = runDelta(w, 0.5, 1) && good;
      sum += w.gained(0.0);
      for (const Point& step : w.trace.steps) {
        const double degrees =
          std::atan2(step.y, step.x) * 180.0 / std::acos(-1.0) + 360.0;
        const double off = std::fmod(degrees, 45.0);
        if (off <= 5.0 || off >= 40.0) ++near;
        ++all;
      }
    }
    report.isTrue("all run to the end", good);
    land.push_back(sum / kSeeds);
    const double part = static_cast<double>(near) / static_cast<double>(all);
    std::printf("      coast at %.1f degrees: mean land %.2f km2, %.2f of "
                "the steps along the grid\n", angle, sum / kSeeds, part);
    if (angle == 22.5) {
      report.atMost("part of the steps along the grid at 22.5", part, 0.5);
    }
  }
  report.atMost("largest mean against the smallest", spreadOf(land), 0.1);
}

void seaLevel(check::Report& report) {
  for (double rate : {5.0, -5.0}) {
    World w = delta(100.0, 0);
    const bool good = runDelta(w, 0.5, 10, rate);
    sound(report, rate > 0.0 ? "sea +5 m/ka" : "sea -5 m/ka", w, good,
          0.5 * rate);
  }
}

/// A wave of the sea of 3 ka, `height` m to each side of the first level
void seaWave(check::Report& report, double height) {
  World w = delta(100.0, 0);
  bool good = true;
  long bad = 0;
  const auto sea = [height](double t) {
    return height * std::sin(2.0 * std::acos(-1.0) * t / 3.0);
  };
  const double step = 0.1;
  for (int i = 0; i < 30 && good; ++i) {
    good = w.step(step, sea(i * step), sea((i + 1) * step));
    bad += w.badNodes(sea((i + 1) * step));
  }
  sound(report, "wave of " + check::Report::number(height) +
                  " m to each side and 3 ka", w, good, sea(3.0));
  report.atMost("bad course nodes after all steps", static_cast<double>(bad),
                0.0);
}

void seaWaves(check::Report& report) {
  seaWave(report, 5.0);
  seaWave(report, 10.0);
}

/// Ground that falls 1.5 m per km to the east, with the sea at its end
World slopeWorld(int nx, int ny, double cell, double slope, double coast) {
  World w;
  w.cell = cell;
  w.top.set_size(nx, ny);
  for (int y = 0; y < ny; ++y) {
    for (int x = 0; x < nx; ++x) {
      const double d = x * cell - coast;
      w.top(x, y) = d < 0.0 ? -slope * d : std::max(-60.0, -d / 100.0);
    }
  }
  return w;
}

/// A river through a hollow, over loose ground or over rock. The lake ends
/// when the sill is cut down to its floor, or when it is full.
void throughLake(check::Report& report, bool rock) {
  // The sea stands lower than the floor of the hollow
  const double sea = -10.0;
  World w = slopeWorld(101, 41, 100.0, 1.5e-3, 8000.0);
  double hollow = 0.0;
  for (int y = 0; y < 41; ++y) {
    for (int x = 0; x < 101; ++x) {
      const double r = std::hypot(x * 100.0 - 4000.0, y * 100.0 - 2000.0);
      if (r < 1000.0) w.top(x, y) -= 12.0 * (1.0 - r * r / 1.0e6);
    }
  }
  w.start({kSand, kMud}, {kSandSpeed, kMudSpeed}, {1.0, 0.0});
  Drainage drainage;
  drain(w.top, sea, Edge::east, drainage);
  for (long i = 0; i < w.nx() * w.ny(); ++i) {
    hollow += (drainage.filled[i] - std::max(w.top[i], sea)) * 1.0e4;
  }
  if (rock) {
    w.settings.max_fall = [&](long node, double q, double s) {
      return w.strata.cover(node) < 1.0
               ? rockFallRate(8.0, q, s)
               : std::numeric_limits<double>::infinity();
    };
  }
  const double supply = kGrains / (1.0 - kPorosity);
  w.sources.push_back({0.0, 2000.0, 300.0, {supply, supply}});
  const double length = rock ? 2.5e-4 : 1.0e-5;
  bool good = true;
  bool falls = true;
  double sill = 0.0;
  long node = -1;
  double first = 0.0;
  double early = 0.0;      // sand over the sill before the lake is 90 % full
  int steps = 0;
  for (; steps < 400 && good; ++steps) {
    good = w.step(length, sea, sea);
    if (w.lakes == 0) break;
    const std::vector<long>& course = w.state.courses[0];
    const auto mark = std::find(course.begin(), course.end(), -1);
    const double level = w.top[*(mark + 1)];
    double room = 0.0;
    drain(w.top, sea, Edge::east, drainage);
    for (long i = 0; i < w.nx() * w.ny(); ++i) {
      room += (drainage.filled[i] - std::max(w.top[i], sea)) * 1.0e4;
    }
    // The last pools are too small to hold all of the sand, and ground that
    // was filled up to an older level becomes the sill
    if (room > 0.1 * hollow || !rock) {
      early = w.trace.sandOverSills;
      if (steps == 0) first = level;
      // While the same node is the sill
      else falls = falls && (*(mark + 1) != node || level <= sill + 1.0e-9);
      sill = level;
      node = *(mark + 1);
    }
  }
  const std::string name = rock ? "over rock" : "over loose ground";
  std::printf("      %s: hollow %.3g m3, sand that came %.3g m3; the lake "
              "lasted %d steps of %g ka; its level fell from %.4f to %.4f m\n",
              name.c_str(), hollow, w.trace.sandIntoLakes, steps, length,
              first, sill);
  sound(report, name, w, good, sea);
  report.isTrue("there was a lake, and it went", steps > 1 && steps < 400);
  report.isTrue("the level only falls", falls);
  report.that(sill < first - (rock ? 1.0e-4 : 0.1), "fall of the sill, m",
              first - sill, rock ? "> 0.0001" : "> 0.1");
  report.that(w.trace.sandIntoLakes > 0.0, "sand that came to the lake, m3",
              w.trace.sandIntoLakes, "> 0");
  report.atMost("part of it that passed before the lake was 90 % full",
                early / w.trace.sandIntoLakes, 1.0e-9);
}

void lakeOnTheWay(check::Report& report) {
  throughLake(report, false);
  throughLake(report, true);
}

/// A valley with two sources at the same distance from its axis
World valley(bool swapped, double second) {
  World w = slopeWorld(81, 41, 100.0, 1.0e-3, 7000.0);
  for (int y = 0; y < 41; ++y) {
    for (int x = 0; x < 70; ++x) {
      w.top(x, y) += 0.004 * 100.0 * std::abs(y - 20) * (70 - x) / 70.0;
    }
  }
  w.start({kSand, kMud}, {kSandSpeed, kMudSpeed}, {1.0, 0.0});
  const double supply = 0.5 * kGrains / (1.0 - kPorosity);
  const RiverSource a{0.0, 1000.0, 150.0, {supply, supply}};
  const RiverSource b{0.0, 3000.0, 150.0 * second,
                      {supply * second, supply * second}};
  w.sources = swapped ? std::vector<RiverSource>{b, a}
                      : std::vector<RiverSource>{a, b};
  return w;
}

/// Slope at which a river of 0.3 mm sand carries a load of grains, m³/s
double slopeFor(double water, double sand, double share) {
  RiverChannel river;
  std::string error;
  RiverChannel::make(water, kSand, river, error);
  double low = 0.0;
  double high = 1.0;
  double derivative = 0.0;
  for (int i = 0; i < 100; ++i) {
    const double middle = (low + high) / 2.0;
    (share * river.transport(middle, derivative) < sand ? low : high) = middle;
  }
  return high;
}

void twoRivers(check::Report& report) {
  World w = valley(false, 1.0);
  World other = valley(true, 1.0);
  bool good = true;
  double worst = 0.0;
  bool joined = false;
  for (int i = 0; i < 10 && good; ++i) {
    good = w.step(0.01, 0.0, 0.0) && other.step(0.01, 0.0, 0.0);
    worst = 0.0;
    for (long n = 0; n < w.nx() * w.ny(); ++n) {
      worst = std::max(worst, std::fabs(w.top[n] - other.top[n]));
    }
    const std::vector<long>& main = w.state.courses[0];
    joined = joined || std::find(main.begin(), main.end() - 1,
                                 w.state.courses[1].back()) != main.end() - 1;
  }
  sound(report, "two rivers", w, good, 0.0);
  report.isTrue("they meet", joined);
  report.atMost("heights with the sources in the other order, m", worst,
                1.0e-9);
  report.near("supply of both, m3", w.in[0],
              2.0 * 0.5 * kGrains / (1.0 - kPorosity) * 0.1 * kSecondsPerKa,
              kVolumes);

  World u = valley(false, 0.5);
  good = true;
  for (int i = 0; i < 5 && good; ++i) good = u.step(0.01, 0.0, 0.0);
  sound(report, "two rivers of different size", u, good, 0.0);

  // Below the meeting the slope has to carry the sum of the loads with the
  // sum of the waters. A flume of three rows ends in a deep sea; the second
  // source lies on the course of the first one.
  World v;
  v.cell = 100.0;
  v.top.set_size(81, 3);
  for (int y = 0; y < 3; ++y) {
    for (int x = 0; x < 81; ++x) v.top(x, y) = x < 78 ? 5.0e-4 * 100 * (78 - x) : -5000.0;
  }
  v.start({kSand}, {kSandSpeed}, {1.0});
  const double load = 0.3 * kGrains;
  v.sources = {{0.0, 100.0, 150.0, {load / (1.0 - kPorosity)}},
               {4000.0, 100.0, 100.0, {2.0 * load / (1.0 - kPorosity)}}};
  good = v.step(0.05, 0.0, 0.0);
  sound(report, "flume", v, good, 0.0);
  const auto slopeAt = [&](int from, int to) {
    return (v.top(from, 1) - v.top(to, 1)) / (100.0 * (to - from));
  };
  const auto needed = [](double water, double sand) {
    return slopeFor(water, sand, 0.1);
  };
  report.near("slope above the meeting", slopeAt(5, 35), needed(150.0, load),
              0.01);
  report.near("slope below the meeting", slopeAt(45, 75),
              needed(250.0, 3.0 * load), 0.01);
}

/// A river of 10 km that leaves a grid without a sea at its east edge: a
/// flume of three rows, so that the river stays in its place
void outletAtEdge(check::Report& report) {
  const double water = 300.0;
  const double slope = 5.0e-4;
  const double noSea = -1000.0;
  const int last = 100;
  const auto flume = [&](double part) {
    World w;
    w.cell = 100.0;
    w.top.set_size(last + 1, 3);
    for (int y = 0; y < 3; ++y) {
      for (int x = 0; x <= last; ++x) {
        w.top(x, y) = slope * w.cell * (last - x);
      }
    }
    w.start({kSand}, {kSandSpeed}, {1.0});
    w.settings.open_edge = Edge::east;
    RiverChannel river;
    std::string error;
    RiverChannel::make(water, kSand, river, error);
    double derivative = 0.0;
    const double grains = part * w.settings.flood_share *
                          river.transport(slope, derivative);
    w.sources.push_back({0.0, 100.0, water, {grains / (1.0 - kPorosity)}});
    return w;
  };
  for (double part : {0.1, 1.0, 2.0}) {
    const std::string name = "load x " + check::Report::number(part);
    // The river is near its end state after 0.1 ka. The shorter time looks
    // at it while it still changes.
    for (double time : {0.002, 0.1}) {
      std::vector<Grid> tops;
      for (int steps : {1, 10, 100, 1000}) {
        World w = flume(part);
        const double edge = w.top(last, 1);
        bool good = true;
        bool kept = true;
        for (int i = 0; i < steps && good; ++i) {
          good = w.step(time / steps, noSea, noSea);
          kept = kept && w.top(last, 1) == edge;
        }
        const std::string run = name + ", " + check::Report::number(time) +
                                " ka in " + std::to_string(steps) + " steps";
        sound(report, run, w, good, noSea);
        report.isTrue(run + ": the edge node keeps its height", kept);
        tops.push_back(w.top);
        if (steps == 1000) {
          double change = 0.0;
          double apart = 0.0;
          double all = 0.0;
          for (long i = 0; i < w.nx() * w.ny(); ++i) {
            change = std::max(change, std::fabs(w.top[i] - w.first[i]));
            apart = std::max(apart, std::fabs(tops[3][i] - tops[2][i]));
            all = std::max(all, std::fabs(tops[3][i] - tops[0][i]));
          }
          std::printf("      largest change %.4g m; 1 step against 1000 "
                      "%.3g m\n", change, all);
          // With the load that fits nothing moves: 1e-9 m is the accuracy
          // of the bed solution
          report.atMost(name + ": 100 steps against 1000, m", apart,
                        std::max(0.01 * change, 1.0e-9));
        }
      }
    }
    World w = flume(part);
    bool good = true;
    for (int i = 0; i < 20 && good; ++i) good = w.step(0.5, noSea, noSea);
    sound(report, name + ", 10 ka", w, good, noSea);
    const double needed =
      slopeFor(water, w.sources[0].supply[0] * (1.0 - kPorosity),
               w.settings.flood_share);
    double worst = 0.0;
    for (int x = 0; x < last; ++x) {
      const double s = (w.top(x, 1) - w.top(x + 1, 1)) / w.cell;
      worst = std::max(worst, std::fabs(s / needed - 1.0));
    }
    report.atMost(name + ": slope in the end, relative", worst, 1.0e-3);
    const double before = w.out[0];
    good = w.step(0.1, noSea, noSea);
    report.near(name + ": all that comes leaves in the end, m3",
                w.out[0] - before,
                w.sources[0].supply[0] * 0.1 * kSecondsPerKa, 1.0e-3);
  }

  // Sources on the edge itself: the load leaves at once
  World w = flume(1.0);
  w.sources[0].x = last * w.cell;
  const bool good = w.step(0.1, noSea, noSea);
  sound(report, "source on the edge", w, good, noSea);
  report.near("its load leaves, m3", w.out[0], w.in[0], 0.0);
  report.atMost("change of the ground, m", (w.top - w.first).max(), 0.0);
}

/// Small boxes that the rivers fill up while the sea rises. The sea is there
/// and gone by turns, and with it the open edge.
void filledBox(check::Report& report) {
  const int boxes = 20;
  long bad = 0;
  long lost = 0;
  double volumes = 0.0;
  bool good = true;
  for (int seed = 0; seed < boxes; ++seed) {
    check::Random random(static_cast<unsigned long long>(seed) * 7919ULL);
    World w = slopeWorld(41, 31, 50.0, 2.0e-3, 1200.0);
    for (long i = 0; i < w.nx() * w.ny(); ++i) w.top[i] += random.next();
    w.start({kSand, kMud}, {kSandSpeed, kMudSpeed}, {1.0, 0.0});
    const double supply = 0.3 * kGrains / (1.0 - kPorosity);
    for (int i = 0; i < 3; ++i) {
      w.sources.push_back({random.between(0.0, 300.0),
                           random.between(0.0, 1500.0), 100.0,
                           {supply, supply}});
    }
    for (int i = 0; i < 5 && good; ++i) {
      const double sea = 0.6 * (i + 1);
      good = w.step(0.04, sea - 0.6, sea);
      bad += w.badNodes(sea);
      const bool filled = w.top.min() >= sea - 1.0e-3;
      const Edge edge = openEdge(w.top, Edge::lowest);
      const std::vector<long>& main = w.state.courses[0];
      if (filled && !onEdge(w.top, main.back(), edge)) ++lost;
    }
    volumes = std::max(volumes, w.volumeError());
  }
  report.isTrue("all run to the end", good);
  report.atMost("volumes", volumes, kVolumes);
  report.atMost("bad course nodes", static_cast<double>(bad), 0.0);
  report.atMost("rivers that end inside a box without a sea",
                static_cast<double>(lost), 0.0);
}

/// Mean diameter of the deposits in parts of the way from the source to the
/// column `end`, mm
std::vector<double> diameters(const World& w, const std::vector<double>& d,
                              long end, int parts) {
  std::vector<double> mean;
  std::vector<double> v(d.size());
  for (int p = 0; p < parts; ++p) {
    double logs = 0.0;
    double volume = 0.0;
    for (long y = 0; y < w.ny(); ++y) {
      for (long x = p * end / parts; x < (p + 1) * end / parts; ++x) {
        for (int layer = 1; layer <= w.strata.layers(); ++layer) {
          w.strata.volumes(x + y * w.nx(), layer, v.data());
          for (std::size_t k = 0; k < d.size(); ++k) {
            volume += v[k];
            logs += v[k] * std::log(d[k]);
          }
        }
      }
    }
    mean.push_back(1.0e3 * std::exp(logs / volume));
  }
  std::printf("      mean diameter downstream, mm:");
  for (double m : mean) std::printf(" %.4f", m);
  std::printf("\n");
  return mean;
}

void sorting(check::Report& report) {
  const std::vector<double> d{0.6e-3, 0.3e-3, 0.15e-3};
  const std::vector<double> speed{0.083, 0.0388, 0.0155};   // m/s (Soulsby)
  const std::vector<double> rock{1.0 / 3, 1.0 / 3, 1.0 / 3};
  {
    // One river that stays in its place: a flume of three rows. The sea
    // rises 5 m in 1 ka and makes room for most of the supply.
    World w;
    w.cell = 100.0;
    w.top.set_size(81, 3);
    for (int y = 0; y < 3; ++y) {
      for (int x = 0; x < 81; ++x) {
        w.top(x, y) = x < 78 ? 4.0e-5 * 100.0 * (78 - x) : -100.0;
      }
    }
    w.start(d, speed, rock);
    const double supply = 0.02 * kGrains / (1.0 - kPorosity) / 3.0;
    w.sources.push_back({0.0, 100.0, 300.0, {supply, supply, supply}});
    bool good = true;
    for (int i = 0; i < 10 && good; ++i) {
      good = w.step(0.1, 0.5 * i, 0.5 * (i + 1));
    }
    sound(report, "flume", w, good, 5.0);
    const std::vector<double> mean = diameters(w, d, 75, 5);
    bool falls = true;
    for (int p = 1; p < 5; ++p) falls = falls && mean[p] < mean[p - 1];
    report.isTrue("the mean diameter falls downstream", falls);
  }
  {
    // A basin so wide that the river moves over it. Breakouts mix, so only
    // the two ends are compared.
    World w = slopeWorld(101, 41, 100.0, 6.0e-4, 8000.0);
    check::Random random(5);
    for (long i = 0; i < w.nx() * w.ny(); ++i) {
      w.top[i] += random.between(-0.05, 0.05);
    }
    w.start(d, speed, rock);
    const double supply = kGrains / (1.0 - kPorosity) / 3.0;
    w.sources.push_back({0.0, 2000.0, 300.0, {supply, supply, supply}});
    bool good = true;
    for (int i = 0; i < 20 && good; ++i) {
      good = w.step(0.1, 0.5 * i, 0.5 * (i + 1));
    }
    sound(report, "basin", w, good, 10.0);
    const std::vector<double> mean = diameters(w, d, 80, 5);
    report.isTrue("finer at the coast than at the source", mean[4] < mean[0]);
  }
}

void oddCases(check::Report& report) {
  const double supply = kGrains / (1.0 - kPorosity);
  struct Odd { const char* name; double x; double sand, mud; };
  for (const Odd& odd : {Odd{"source under water", 5000.0, supply, supply},
                         Odd{"no sand", 0.0, 0.0, supply},
                         Odd{"no mud", 0.0, supply, 0.0},
                         Odd{"clear water", 0.0, 0.0, 0.0}}) {
    World w = delta(100.0, 1);
    w.sources[0].x = odd.x;
    w.sources[0].supply = {odd.sand, odd.mud};
    const bool good = runDelta(w, 0.2, 4);
    sound(report, odd.name, w, good, 0.0);
  }
  {
    // Only mud in the run: no sand class at all
    World w = delta(100.0, 1);
    w.start({kMud}, {kMudSpeed}, {1.0});
    w.sources[0].supply = {supply};
    const bool good = runDelta(w, 0.05, 2);
    sound(report, "a run without a sand class", w, good, 0.0);
  }
  {
    // No sea: the river leaves at the open edge
    World w = delta(100.0, 1);
    w.settings.open_edge = Edge::east;
    bool good = true;
    for (int i = 0; i < 2 && good; ++i) good = w.step(0.02, -500.0, -500.0);
    sound(report, "open edge", w, good, -500.0);
    report.isTrue("it ends at the open edge",
                  onEdge(w.top, w.state.courses[0].back(), Edge::east));
  }
  {
    // Rock below a thin cover keeps to its limit. The river has water only.
    World w = slopeWorld(61, 21, 100.0, 2.0e-3, 5000.0);
    w.start({kSand, kMud}, {kSandSpeed, kMudSpeed}, {0.5, 0.5});
    w.sources.push_back({0.0, 1000.0, 300.0, {0.0, 0.0}});
    w.strata.beginLayer();
    const double cover[] = {0.5, 0.0};
    for (long i = 0; i < w.nx() * w.ny(); ++i) {
      w.strata.layDown(i, cover);
      w.top[i] += 0.5;
    }
    w.first = w.top;
    w.settings.max_fall = [&](long node, double q, double s) {
      return w.strata.cover(node) < 1.0
               ? rockFallRate(8.0, q, s)
               : std::numeric_limits<double>::infinity();
    };
    const bool good = w.step(1.0, 0.0, 0.0);
    double deepest = 0.0;
    for (long i = 0; i < w.nx() * w.ny(); ++i) {
      deepest = std::max(deepest, w.strata.rockLost(i));
    }
    report.isTrue("clear water over rock: runs to the end", good);
    const double lost = w.taken[0] + w.taken[1] - w.laid[0] - w.laid[1];
    double height = 0.0;
    for (long i = 0; i < w.nx() * w.ny(); ++i) height += w.first[i] - w.top[i];
    report.atMost("volumes, part of what was taken and laid",
                  std::fabs(height * 1.0e4 - lost) /
                    (w.taken[0] + w.taken[1] + w.laid[0] + w.laid[1]),
                  kVolumes);
    // k Q^½ S is 0.28 m/ka on the slope at the start; it can steepen where
    // the river falls from rock into loose ground, so the bound is wide
    report.within("rock lost in 1 ka, m", deepest, 0.01, 5.0);
  }
}

void allSupply(check::Report& report) {
  // A curve with corners inside the steps; its integral over 1 ka is known:
  // 0 to 0.13: from 1 to 2; to 0.777: down to 0.5; then level
  const Curve curve{{0.0, 1.0}, {0.13, 2.0}, {0.777, 0.5}};
  const double integral = 0.13 * 1.5 + (0.777 - 0.13) * 1.25 + 0.223 * 0.5;
  for (int steps : {1, 10, 100}) {
    World w = delta(200.0, 0);
    const std::vector<double> supply = w.sources[0].supply;
    bool good = true;
    for (int i = 0; i < steps && good; ++i) {
      const double mean = curveMean(curve, static_cast<double>(i) / steps,
                                    static_cast<double>(i + 1) / steps);
      for (std::size_t k = 0; k < supply.size(); ++k) {
        w.sources[0].supply[k] = supply[k] * mean;
      }
      good = w.step(1.0 / steps, 0.0, 0.0);
    }
    const std::string name = std::to_string(steps) + " steps";
    sound(report, name, w, good, 0.0);
    report.near(name + ": supply, m3", w.in[0],
                supply[0] * kSecondsPerKa * integral, kVolumes);
    report.near(name + ": supply of mud, m3", w.in[1],
                supply[1] * kSecondsPerKa * integral, kVolumes);
  }
  report.near("mean of a curve before its first point",
              curveMean(curve, -2.0, -1.0), 1.0, 0.0);
  report.near("mean of an empty curve", curveMean({}, 0.0, 1.0), 1.0, 0.0);
}

void restart(check::Report& report) {
  World a = delta(100.0, 2);
  World b = delta(100.0, 2);
  bool good = true;
  bool same = true;
  for (int i = 0; i < 20 && good; ++i) {
    const double sea = 0.05 * i;
    good = a.step(0.02, sea, sea + 0.05) && b.step(0.02, sea, sea + 0.05);
    // b is stored and read again
    std::string error;
    RiverState read;
    good = good && read.unpack(b.state.pack(), error);
    b.state = read;
    std::vector<char> bytes;
    b.strata.visit([&](const void* data, std::size_t size) {
      const char* p = static_cast<const char*>(data);
      bytes.insert(bytes.end(), p, p + size);
    });
    std::size_t at = 0;
    Strata fresh;
    Strata::make(static_cast<int>(b.nx()), static_cast<int>(b.ny()), 2, 1,
                 0.1, fresh, error);
    good = good && fresh.restore(b.strata.layers(),
      [&](void* data, std::size_t size) {
        std::memcpy(data, bytes.data() + at, size);
        at += size;
        return true;
      }, error);
    b.strata = fresh;
    same = same && a.hash() == b.hash();
  }
  report.isTrue("both run to the end", good);
  report.isTrue("same bytes after every step", same);
  RiverState state;
  std::string error;
  report.isTrue("damaged numbers are refused",
                !state.unpack({1.0, 5.0, 2.0}, error) &&
                !state.unpack({1.0, 1.0, 2.5}, error) && !error.empty());
}

void threads(check::Report& report) {
  std::vector<unsigned long long> found;
  for (int count : {1, 4, 18}) {
#ifdef _OPENMP
    omp_set_num_threads(count);
#endif
    World w = delta(100.0, 3);
    if (!runDelta(w, 0.2, 4)) break;
    found.push_back(w.hash());
    std::printf("      %d threads: %016llx, land %.12g km2\n", count,
                found.back(), w.gained(0.0));
  }
  report.isTrue("same bytes with 1, 4 and 18 threads",
                found.size() == 3 && found[0] == found[1] &&
                found[1] == found[2]);
}

void settings(check::Report& report) {
  RiverGroup good;
  good.sources = {{100.0, 5000.0, 300.0, 0.002, 0.006, 0.009}};
  const auto faults = [](const RiverGroup& g) {
    return checkRiverGroup(g, 3, 101, 101, 100.0);
  };
  report.isTrue("a good group passes", faults(good).empty());
  const auto refused = [&](const char* name, const char* text,
                           const std::function<void(RiverGroup&)>& change) {
    RiverGroup g = good;
    change(g);
    const std::vector<std::string> found = faults(g);
    const bool ok = found.size() == 1 &&
                    found[0].find("[[channel]]") == 0 &&
                    found[0].find(text) != std::string::npos;
    report.isTrue(std::string("refused: ") + name, ok);
    if (!found.empty()) std::printf("      %s\n", found[0].c_str());
  };
  refused("factor", "multiply the water instead",
          [](RiverGroup& g) { g.has_factor = true; });
  refused("rework_factor", "takes and leaves sediment by its transport law",
          [](RiverGroup& g) { g.has_rework_factor = true; });
  refused("no water", "water", [](RiverGroup& g) { g.sources[0][2] = 0.0; });
  refused("negative supply", "negative supply",
          [](RiverGroup& g) { g.sources[0][4] = -1.0; });
  refused("source outside", "outside",
          [](RiverGroup& g) { g.sources[0][0] = 10001.0; });
  refused("wrong length", "values",
          [](RiverGroup& g) { g.sources[0].pop_back(); });
  refused("no sources", "no sources",
          [](RiverGroup& g) { g.sources.clear(); });
  refused("flood_share 0", "flood_share",
          [](RiverGroup& g) { g.flood_share = 0.0; });
  refused("flood_share above 1", "flood_share",
          [](RiverGroup& g) { g.flood_share = 1.1; });
  refused("ridge_width below 1", "ridge_width",
          [](RiverGroup& g) { g.ridge_width = 0.5; });
  refused("breakout_height 0", "breakout_height",
          [](RiverGroup& g) { g.breakout_height = 0.0; });
  refused("mud_with_sand below 0", "mud_with_sand",
          [](RiverGroup& g) { g.mud_with_sand = -1.0; });
  refused("rock_erodibility below 0", "rock_erodibility",
          [](RiverGroup& g) { g.rock_erodibility = -1.0; });
  refused("open_edge", "open_edge",
          [](RiverGroup& g) { g.open_edge = "up"; });
  refused("curve out of order", "order of time",
          [](RiverGroup& g) { g.time_curve = {{1.0, 1.0}, {0.0, 1.0}}; });
}

} // namespace

int main(int argc, char** argv) {
  return check::run(argc, argv, {{"delta", deltaOnce},
                                 {"delta_steps", deltaSteps},
                                 {"delta_cells", deltaCells},
                                 {"turned_coast", turnedCoast},
                                 {"sea_level", seaLevel},
                                 {"sea_waves", seaWaves},
                                 {"open_edge", outletAtEdge},
                                 {"filled_box", filledBox},
                                 {"lake", lakeOnTheWay},
                                 {"two_rivers", twoRivers},
                                 {"sorting", sorting},
                                 {"odd_cases", oddCases},
                                 {"supply", allSupply},
                                 {"restart", restart},
                                 {"threads", threads},
                                 {"settings", settings}});
}

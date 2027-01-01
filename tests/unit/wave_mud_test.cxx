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
    Tests of mud under waves, one case per call:

      stress        three waves against values worked out apart, within 1e-5
      coasts_law    the critical depth of 14 coasts without losses, within
                    0.1 m; the closed form of it against a search
      coasts_runs   the same coasts as plane beds with a supply of mud for
                    500 years, against the depths measured
      mud_supply    ten times the mud moves no coast by more than one node
      spreading     mud released in one row, against the exact solution
      edges         the part that leaves over an open edge; a closed edge
      film          a basin linked with the sea by a film of water keeps its
                    mud; 2 cm of water let it out
      solver        FivePoint: without the modified factor the same bytes as
                    before it was added, with it the same solution
      filling       more mud than room, with an open sea and without
      sandy_bed     20 % mud: the active layer loses it, the sand stays
      firm_bed      80 % mud: below, above and down to the strength; the
                    deepest cut; bare rock
      start_layers  only layers from `fresh_from` on count as fresh
      closed_lake   mud waits while the lake is stirred, and then settles
      shelter       mud rests behind an island and not in the open
      volumes       random beds and waves, several types and steps
      mirror_turn   the same bed mirrored and turned by 90 degrees
      repeat        a second call changes nothing
      threads       the same bytes on 1, 4 and 18 threads; the hash is
                    printed to compare compilers
      refused       wrong input gives an error and changes nothing
      speed         at most six times the time of two wave fields on
                    200 x 80 nodes, one thread. Not judged in a build with
                    the sanitizers

    Every call of the function goes through `rest`, which checks the volumes
    of the report, of the layers and of the bed, in all cases.
\*---------------------------------------------------------------------------*/

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <functional>
#include <limits>
#include <string>
#include <utility>
#include <vector>

#ifdef _OPENMP
#include <omp.h>
#endif

#include "core/five_point.h"
#include "processes/wave_field.h"
#include "processes/wave_mud.h"
#include "processes/wave_transport.h"
#include "wave_test_support.h"

using namespace stdsa;
using namespace stdsa::test;

namespace {

const double kSand = 0.25e-3, kSilt = 0.03e-3, kClay = 0.004e-3;  // m

// Lambda of the default settings, 100 m²/s / 0.001 m/s
const double kReach = 1.0e5;

/// A bed with its layers and the mud that waits
struct Coast {
  Grid top;
  Strata strata;
  WaveMudSettings settings;
  std::vector<double> waiting;
  WaveMudReport report;
};

double worstClosure = 0.0;  // of all calls of a test

/// restMud, with the checks of the volumes
bool rest(Checks& check, Coast& c, const std::vector<WaveCondition>& waves,
          const std::vector<WaveFieldResult>& fields) {
  const int types = c.strata.types(), sources = c.strata.sources();
  const long nodes = static_cast<long>(c.top.n_elem);
  const double area = c.settings.cellside * c.settings.cellside;
  const std::vector<double> totals = c.strata.totals();
  const Grid top = c.top;
  std::vector<double> before(types, 0.0);
  std::vector<std::vector<double>> columns(nodes);
  for (long i = 0; i < nodes; ++i) columns[i] = column(c.strata, i);
  if (!c.waiting.empty())
    for (int t = 0; t < types; ++t) {
      Sum sum;
      for (long i = 0; i < nodes; ++i) sum.add(c.waiting[i * types + t]);
      before[t] = sum.value() * area;
    }
  std::string error;
  if (!check(restMud(c.top, c.strata, waves, fields, c.settings, c.waiting,
                     c.report, error), error))
    return false;
  check(error.empty(), error);
  const std::vector<double> after = c.strata.totals();
  const WaveMudReport& r = c.report;
  double worst = 0.0;
  bool clean = true;
  for (int t = 0; t < types; ++t) {
    Sum waits;
    for (long i = 0; i < nodes; ++i) {
      waits.add(c.waiting[i * types + t]);
      clean = clean && c.waiting[i * types + t] >= 0.0;
    }
    clean = clean && r.taken[t] >= 0.0 && r.settled[t] >= 0.0 &&
            r.left[t] >= 0.0 && r.waiting[t] >= 0.0;
    const double moved = r.taken[t] + before[t];
    const double report = r.taken[t] + before[t] - r.settled[t] - r.left[t] -
                          r.waiting[t];
    const double layers =
        (totals[t] - after[t]) * area - (r.taken[t] - r.settled[t]);
    const double water = waits.value() * area - r.waiting[t];
    if (moved > 0.0) {
      for (double off : {report, layers, water})
        worst = std::max(worst, std::fabs(off) / moved);
    } else {
      check(report == 0.0 && waits.value() == 0.0,
            "a type that does not move has no volumes in the report");
    }
  }
  check(clean, "no volume of the report is negative");
  double sandOff = 0.0, bedOff = 0.0;
  for (long i = 0; i < nodes; ++i) {
    const std::vector<double> now = column(c.strata, i);
    double change = 0.0;
    for (int t = 0; t < types; ++t) {
      clean = clean && now[t] >= 0.0;
      change += now[t] - columns[i][t];
      // Types that did not move: sand, and mud that was nowhere taken
      if (!(c.settings.diameter[t / sources] < 6.25e-5) ||
          r.taken[t] + before[t] == 0.0)
        sandOff = std::max(sandOff, std::fabs(now[t] - columns[i][t]));
    }
    bedOff = std::max(bedOff, std::fabs(change - (c.top[i] - top[i])));
    if (c.strata.rockLost(i) != 0.0) clean = false;
  }
  check(clean, "no volume is negative and no rock is lost");
  check(worst <= 1.0e-12, "each type closes to 1e-12 of what was moved, is " +
                              num(worst));
  check(sandOff <= 1.0e-12, "the sand of each node stays, off by " +
                                num(sandOff) + " m");
  check(bedOff <= 1.0e-12, "the bed follows its layers, off by " +
                               num(bedOff) + " m");
  worstClosure = std::max(worstClosure, worst);
  return true;
}

int finish(const Checks& check) {
  std::printf("volumes: each type closes to %.2e of what was moved\n",
              worstClosure);
  return check.result();
}

/// A coast of one layer with `volume` metres of each class, one source
Coast coast(const Grid& top, double cell, const std::vector<double>& diameter,
            const std::vector<double>& volume, double active = 0.1) {
  Coast c;
  c.top = top;
  c.settings.cellside = cell;
  c.settings.diameter = diameter;
  std::string error;
  Strata::make(static_cast<int>(top.n_rows), static_cast<int>(top.n_cols),
               static_cast<int>(diameter.size()), 1, active, c.strata, error);
  c.strata.beginLayer();
  for (long i = 0; i < static_cast<long>(top.n_elem); ++i)
    c.strata.layDown(i, volume.data());
  return c;
}

/// Lays `volume` metres of each class on every node under water
void supply(Coast& c, const std::vector<double>& volume) {
  for (long i = 0; i < static_cast<long>(c.top.n_elem); ++i) {
    if (!(c.settings.sea_level - c.top[i] > 0.0)) continue;
    c.strata.layDown(i, volume.data());
    for (double v : volume) c.top[i] += v;
  }
}

/// A field with the same height everywhere; the function uses nothing else
WaveFieldResult evenField(const Grid& top, double hrms) {
  WaveFieldResult f;
  f.hrms.set_size(top.n_rows, top.n_cols);
  f.hrms.fill(hrms);
  return f;
}

bool waveFields(Checks& check, const Coast& c,
                const std::vector<WaveCondition>& waves,
                std::vector<WaveFieldResult>& fields) {
  Grid rough;
  bedRoughness(c.strata, c.settings.diameter, {}, rough);
  WaveFieldSettings ws;
  ws.cellside = c.settings.cellside;
  ws.sea_level = c.settings.sea_level;
  BedGradient g;
  std::string error;
  if (!check(shoreGradient(c.top, waves, ws, g, error), error)) return false;
  fields.assign(waves.size(), WaveFieldResult());
  for (std::size_t k = 0; k < waves.size(); ++k)
    if (!check(waveField(c.top, rough, waves[k], ws, g, fields[k], error),
               error))
      return false;
  return true;
}

/// Part of the class in the top `thickness` metres
double topShare(const Strata& strata, long node, int type, double thickness) {
  // A copy of the one column would do, but Strata has none
  Strata copy = strata;
  std::vector<double> load(strata.types(), 0.0);
  copy.cut(node, thickness, false, load.data());
  double total = 0.0;
  for (double v : load) total += v;
  return total > 0.0 ? load[type] / total : 0.0;
}

// Stress -------------------------------------------------------------------

/// Hrms of waves that came from deep water to depth h without losses
double shoaled(double hs, double period, double h) {
  const double deep = kG * period / (4.0 * kPi);  // group speed
  return hs / std::sqrt(2.0) * std::sqrt(deep / refCg(period, h));
}

int stress() {
  Checks check;
  const struct {
    double hs, period, depth, stress;
  } waves[] = {{1.0, 8.0, 10.0, 0.281598},
               {2.4, 11.1, 55.0, 0.127464},
               {0.5, 5.4, 5.0, 0.227080}};
  for (const auto& w : waves) {
    const DepthTable table(w.period, breakerIndex(w.hs, w.period));
    const double found = mudBedStress(
        table, w.period, shoaled(w.hs, w.period, w.depth), w.depth);
    const double off = std::fabs(found / w.stress - 1.0);
    std::printf("Hs %.1f m, %.1f s, %.0f m deep: %.6f Pa (%.6f), off by "
                "%.1e of it\n",
                w.hs, w.period, w.depth, found, w.stress, off);
    check(off <= 1.0e-5, "stress of Hs " + num(w.hs) + " m");
  }
  return check.result();
}

// 14 coasts ----------------------------------------------------------------

struct Measured {
  const char* name;
  double hs, period, depth, law;
};
const Measured kCoasts[] = {
    {"Columbia", 2.3, 10.7, 50, 66.31},    {"Eel", 2.4, 11.1, 55, 70.94},
    {"Russian", 2.3, 11.2, 50, 70.31},     {"San Lorenzo", 2.2, 7.4, 40, 39.10},
    {"Nepean", 1.6, 8.0, 60, 38.33},       {"Copper", 2.4, 9.9, 50, 60.96},
    {"Ebro", 0.8, 5.9, 30, 18.61},         {"Nile", 1.2, 5.6, 20, 20.85},
    {"Tseng-wen", 0.5, 5.4, 11, 12.84},    {"Kao-ping", 0.5, 5.4, 25, 12.84},
    {"Santa Clara", 1.3, 6.6, 30, 27.04},  {"Tronto", 0.7, 3.2, 15, 7.61},
    {"Pescara", 0.7, 3.2, 20, 7.61},       {"Po", 0.7, 3.2, 6, 7.61}};

/// Least depth from which on no point deeper passes the limit, by a search
/// with the stress itself: down from `deep` to 1e-4 m in steps of 0.08 % of
/// the depth, since low waves pass it in less than 0.1 mm of depth, then
/// bisection
double searchDepth(const DepthTable& table, double period, double hrms,
                   double limit, double deep) {
  const int steps = 20000;
  for (int i = steps; i > 0; --i) {
    const double range = std::log(1.0e-4 / deep);
    double lo = deep * std::exp(range * (steps - i + 1) / steps);
    double hi = deep * std::exp(range * (steps - i) / steps);
    if (!(mudBedStress(table, period, hrms, lo) > limit)) continue;
    for (int k = 0; k < 60; ++k) {
      const double mid = 0.5 * (lo + hi);
      (mudBedStress(table, period, hrms, mid) > limit ? lo : hi) = mid;
    }
    return hi;
  }
  return 0.0;
}

int coastsLaw() {
  Checks check;
  double worst = 0.0;
  for (const Measured& m : kCoasts) {
    const double gamma = breakerIndex(m.hs, m.period);
    const StirredDepth stirred(m.period, gamma, 0.08);
    // The height depends on the depth by shoaling: find the depth that is
    // its own critical depth
    double lo = 1.0, hi = 200.0;
    for (int k = 0; k < 60; ++k) {
      const double mid = 0.5 * (lo + hi);
      double least, greatest = 0.0;
      stirred.range(shoaled(m.hs, m.period, mid), least, greatest);
      (greatest > mid ? lo : hi) = mid;
    }
    std::printf("%-12s %6.2f m (%.2f)\n", m.name, hi, m.law);
    worst = std::max(worst, std::fabs(hi - m.law));
  }
  std::printf("largest difference %.3f m (at most 0.1)\n", worst);
  check(worst <= 0.1, "critical depths within 0.1 m, off by " + num(worst));

  // The closed form against a search, also for waves that break
  double off = 0.0;
  int none = 0;
  for (double period : {3.0, 7.0, 14.0})
    for (double limit : {0.08, 1.0})
      for (double hrms : {0.001, 0.05, 0.3, 1.0, 3.0, 9.0}) {
        const double gamma = breakerIndex(1.5, period);
        const DepthTable table(period, gamma);
        const double search = searchDepth(table, period, hrms, limit, 400.0);
        double least = 0.0, greatest = 0.0;
        if (!StirredDepth(period, gamma, limit).range(hrms, least, greatest))
          ++none;
        off = std::max(off, std::fabs(greatest - search));
      }
  std::printf("closed form of the critical depth within %.2e m of a search "
              "(at most 1e-6), %d of 36 waves reach no limit\n", off, none);
  check(off <= 1.0e-6, "critical depth to 1e-6 m, off by " + num(off));
  return check.result();
}

/// The first node under water with mud on a plane bed, after ten steps of 50
/// years with `thickness` metres of mud in a thousand years; -1: none
bool runCoast(Checks& check, const Measured& m, double thickness, int& node,
              double& depth, int& land) {
  const int nx = 100, ny = 6;
  Grid top(nx, ny);
  // The shore is in the west, where the first node is at the sea level
  for (int iy = 0; iy < ny; ++iy)
    for (int ix = 0; ix < nx; ++ix)
      top(ix, iy) = -2.2 * m.depth * ix / (nx - 1);
  Coast c = coast(top, 200.0, {kSand, kSilt}, {10.0, 0.0}, 0.05);
  c.settings.fresh_from = 2;
  const std::vector<WaveCondition> waves{{90.0, m.hs, m.period, 1.0}};
  for (int step = 0; step < 10; ++step) {
    c.strata.beginLayer();
    supply(c, {0.0, thickness * 0.05});
    std::vector<WaveFieldResult> fields;
    if (!waveFields(check, c, waves, fields)) return false;
    if (!rest(check, c, waves, fields)) return false;
  }
  node = -1;
  land = 0;
  for (int ix = 1; ix < nx && node < 0; ++ix)
    if (!(c.top(ix, ny / 2) < 0.0))
      ++land;  // filled to the sea by the supply itself: it has no depth
    else if (topShare(c.strata, ix + static_cast<long>(ny / 2) * nx, 1, 0.05) >
        0.25)
      node = ix;
  depth = node < 0 ? std::numeric_limits<double>::infinity()
                   : -c.top(node, ny / 2);
  return true;
}

int coastsRuns() {
  Checks check;
  double sum = 0.0, squares = 0.0;
  int count = 0;
  for (const Measured& m : kCoasts) {
    int node, land;
    double depth;
    if (!runCoast(check, m, 1.0, node, depth, land)) return 1;
    std::printf("%-12s mud from %6.2f m (node %2d), measured %3.0f m, by the "
                "law %.2f m; %d nodes filled to land\n",
                m.name, depth, node, m.depth, m.law, land);
    if (std::string(m.name) == "Nepean") continue;
    sum += depth - m.depth;
    squares += (depth - m.depth) * (depth - m.depth);
    ++count;
  }
  const double mean = sum / count, rms = std::sqrt(squares / count);
  std::printf("without the Nepean: mean error %.2f m (within 4), root mean "
              "square %.2f m (at most 13)\n", mean, rms);
  check(std::fabs(mean) <= 4.0, "mean error within 4 m, is " + num(mean));
  check(rms <= 13.0, "root mean square at most 13 m, is " + num(rms));
  return finish(check);
}

int mudSupply() {
  Checks check;
  int worst = 0;
  for (const Measured& m : kCoasts) {
    int few, many, landFew, landMany;
    double depthFew, depthMany;
    // Half a metre in each step fills water that is less deep to land before
    // the waves come. Nodes that are land do not count as mud under water
    if (!runCoast(check, m, 1.0, few, depthFew, landFew) ||
        !runCoast(check, m, 10.0, many, depthMany, landMany))
      return 1;
    std::printf("%-12s node %2d (%6.2f m), with ten times the mud %2d "
                "(%6.2f m); %d and %d nodes filled to land\n",
                m.name, few, depthFew, many, depthMany, landFew, landMany);
    worst = std::max(worst, std::abs(few - many));
  }
  std::printf("largest move %d nodes (at most 1)\n", worst);
  check(worst <= 1, "no coast moves by more than one node, by " +
                        std::to_string(worst));
  return finish(check);
}

// Spreading ------------------------------------------------------------------

/// Flat bed 20 m deep without waves, with land in the first column: it
/// closes the edges that it touches, so that nothing varies along y
Coast flatSea(int nx, int ny, double cell) {
  Grid top(nx, ny);
  top.fill(-20.0);
  for (int iy = 0; iy < ny; ++iy) top(0, iy) = 1.0;
  Coast c = coast(top, cell, {kSand, kSilt}, {1.0, 0.0});
  c.strata.beginLayer();
  c.waiting.assign(static_cast<std::size_t>(nx) * ny * 2, 0.0);
  return c;
}

int spreading() {
  Checks check;
  const double length = std::sqrt(kReach * 20.0);  // 1414 m
  double last = 0.0;
  for (double cell : {100.0, 50.0, 25.0}) {
    // 12 lengths to each side: what the edges change is exp(-20) of f where
    // it is compared, within 4 lengths
    const int half = static_cast<int>(std::ceil(12.0 * length / cell));
    const int nx = 2 * half + 2, ny = 3, row = half + 1;
    Coast c = flatSea(nx, ny, cell);
    const double released = 10.0;  // S, m² per metre of the row
    for (int iy = 0; iy < ny; ++iy)
      c.waiting[(row + iy * nx) * 2 + 1] = released / cell;
    if (!rest(check, c, {}, {})) return 1;
    double relative = 0.0;
    for (int iy = 0; iy < ny; ++iy)
      for (int ix = 1; ix < nx; ++ix) {
        const double x = std::fabs((ix - row) * cell);
        if (x > 4.0 * length) continue;
        const double exact = released / (2.0 * length) * std::exp(-x / length);
        const double f = column(c.strata, ix + iy * nx)[1];
        relative = std::max(relative, std::fabs(f / exact - 1.0));
      }
    std::printf("cells of %3.0f m: f within %.3e of the exact solution",
                cell, relative);
    if (last > 0.0) {
      const double order = std::log2(last / relative);
      std::printf(", order %.3f", order);
      check(order > 1.9 && order < 2.1, "the error falls with the square of "
                                        "the cell side, order " + num(order));
    }
    std::printf("\n");
    if (cell == 50.0)
      check(relative <= 0.01, "within 1 % on cells of 50 m, off by " +
                                  num(relative));
    last = relative;
  }
  return finish(check);
}

int edges() {
  Checks check;
  const double length = std::sqrt(kReach * 20.0);
  // The row is in the middle of its cells, half a cell from the edge: the
  // part exp(-distance / length) / 2 leaves. 20 cells farther in, too
  for (double cell : {200.0, 100.0, 50.0}) {
    for (int back : {0, 20}) {
      const int nx = static_cast<int>(20.0 * length / cell), ny = 4;
      Coast c = flatSea(nx, ny, cell);
      for (int iy = 0; iy < ny; ++iy)
        c.waiting[(nx - 1 - back + iy * nx) * 2 + 1] = 0.1;
      if (!rest(check, c, {}, {})) return 1;
      const double part = c.report.left[1] / (0.1 * ny * cell * cell);
      const double exact = 0.5 * std::exp(-(back + 0.5) * cell / length);
      const double off = part / exact - 1.0;
      // No limit is set for cells of 100 m; that of 200 m holds there too
      const double most = cell == 50.0 ? 1.0e-3 : 5.0e-3;
      std::printf("cells of %3.0f m, row %2d cells from the open edge: %.6f "
                  "leaves, exact %.6f, off by %+.2e of it (at most %.0e)\n",
                  cell, back, part, exact, off, most);
      check(std::fabs(off) <= most, "the part that leaves over the edge, off "
                                    "by " + num(off));
    }
  }
  // One dry node closes the edge
  const int nx = 200, ny = 21;
  Coast c = flatSea(nx, ny, 50.0);
  c.top(nx - 1, 0) = 1.0;
  for (int iy = 1; iy < ny; ++iy)
    c.waiting[(nx - 1 + iy * nx) * 2 + 1] = 0.1;
  if (!rest(check, c, {}, {})) return 1;
  std::printf("edge with land: %.3g m³ leave, %.6g m³ settle\n",
              c.report.left[1], c.report.settled[1]);
  check(c.report.left[1] == 0.0, "nothing leaves over an edge with land");
  check(c.report.waiting[1] == 0.0, "all settles");
  return finish(check);
}

int film() {
  Checks check;
  // A basin 3 m deep in the west, a wall with one node of water in it, and a
  // deep sea in the east. The waves stir the basin to the bottom. One node
  // of the open east side is a film too, which does not close the side
  const int nx = 40, ny = 21, wall = 15;
  const WaveCondition w{90.0, 2.0, 8.0, 1.0};
  for (double link : {1.0e-30, 1.0e-12, 1.0e-3, 0.019, 0.02, 0.03}) {
    const bool passes = link >= 0.02;
    Grid top(nx, ny);
    for (int iy = 0; iy < ny; ++iy)
      for (int ix = 0; ix < nx; ++ix)
        top(ix, iy) = ix == 0 || ix == wall ||
                              (ix < wall && (iy == 0 || iy == ny - 1))
                          ? 1.0
                      : ix < wall ? -3.0
                                  : -100.0;
    top(wall, 10) = -link;
    top(nx - 1, 3) = -1.0e-12;
    Coast c = coast(top, 100.0, {kSand, kSilt}, {5.0, 0.0});
    c.settings.fresh_from = 2;
    c.strata.beginLayer();
    double inBasin = 0.0;
    for (int iy = 1; iy < ny - 1; ++iy)
      for (int ix = 1; ix < wall; ++ix) {
        const double mud[2] = {0.0, 0.2};
        c.strata.layDown(ix + iy * nx, mud);
        c.top(ix, iy) += 0.2;
        inBasin += 0.2;
      }
    // Mud that waits in the link and in the film at the edge, and mud in the
    // sea so that there is always a system to solve
    const long gate = wall + 10 * nx, edge = nx - 1 + 3 * nx;
    c.waiting.assign(static_cast<std::size_t>(nx) * ny * 2, 0.0);
    c.waiting[gate * 2 + 1] = 0.01;
    c.waiting[edge * 2 + 1] = 0.01;
    c.waiting[(nx - 2 + 10 * nx) * 2 + 1] = 0.1;
    if (!rest(check, c, {w}, {evenField(c.top, 1.5)})) return 1;
    double waits = 0.0;
    for (int iy = 0; iy < ny; ++iy)
      for (int ix = 0; ix < wall; ++ix) waits += c.waiting[(ix + iy * nx) * 2 + 1];
    std::printf("link of %.3g m: %.15f of the mud of the basin waits; %.4g m³ "
                "settle, %.4g leave, %d rounds\n", link, waits / inBasin,
                c.report.settled[1], c.report.left[1], c.report.rounds);
    check(c.report.rounds > 0 && c.report.left[1] > 0.0,
          "the sea is solved and its side is open");
    check(c.waiting[edge * 2 + 1] == 0.01, "mud in a film waits there");
    if (passes) {
      check(waits == 0.0 && c.waiting[gate * 2 + 1] == 0.0,
            "the mud leaves the basin");
    } else {
      check(std::fabs(waits / inBasin - 1.0) <= 1.0e-12,
            "all mud of the basin waits, off by " + num(waits / inBasin - 1.0));
      check(c.waiting[gate * 2 + 1] == 0.01, "the mud of the link waits there");
    }
  }
  return finish(check);
}

/// A system like those of the mud: random depths, a place for the mud at a
/// tenth of the nodes, and a right-hand side of random sources
FivePoint randomSystem(std::vector<double>& source) {
  const int nx = 120, ny = 80;
  Random random(21);
  std::vector<double> depth(nx * ny);
  for (double& h : depth) h = random.range(0.02, 30.0);
  FivePoint m(nx, ny);
  source.assign(nx * ny, 0.0);
  for (int i = 0; i < nx * ny; ++i) {
    source[i] = random.uniform();
    m.diag[i] += random.uniform() < 0.1 ? 1.0 : 0.0;
    const auto couple = [&](int j, double& side) {
      side = 2.5 * std::min(depth[i], depth[j]);
      m.diag[i] += side;
      m.diag[j] += side;
    };
    if (i % nx + 1 < nx) couple(i + 1, m.east[i]);
    if (i + nx < nx * ny) couple(i + nx, m.north[i]);
  }
  return m;
}

unsigned long long hashOf(const std::vector<double>& v) {
  unsigned long long hash = 14695981039346656037ULL;  // FNV offset basis
  const unsigned char* p = reinterpret_cast<const unsigned char*>(v.data());
  for (std::size_t k = 0; k < v.size() * sizeof(double); ++k) {
    hash ^= p[k];
    hash *= 1099511628211ULL;  // FNV prime of 64 bits
  }
  return hash;
}

int solver() {
  Checks check;
  // Of the solution by the factor as it was before the argument was added
  const unsigned long long before = 0x7d63f1212cd8bdefULL;
  std::vector<double> source, plain, zero, modified;
  FivePoint m = randomSystem(source);
  m.factor();
  check(m.solve(source, plain), "solved with the plain factor");
  m.factor(0.0);
  check(m.solve(source, zero), "solved with part 0");
  m.factor(0.98);
  check(m.solve(source, modified), "solved with part 0.98");
  double off = 0.0, most = 0.0;
  for (std::size_t i = 0; i < plain.size(); ++i) {
    off = std::max(off, std::fabs(modified[i] - plain[i]));
    most = std::max(most, std::fabs(plain[i]));
  }
  std::printf("plain factor: %016llx (%016llx); part 0.98: within %.2e of "
              "the largest value (at most 1e-9)\n", hashOf(plain), before,
              off / most);
  check(hashOf(plain) == before, "the plain factor gives the bytes of before");
  check(hashOf(zero) == before, "part 0 gives the bytes of before");
  check(off <= 1.0e-9 * most, "the same solution with part 0.98, off by " +
                                  num(off / most));
  return check.result();
}

// Filling --------------------------------------------------------------------

/// Critical depth of even waves
double criticalDepth(const WaveCondition& w, double hrms, double stress) {
  double least, greatest = 0.0;
  StirredDepth(w.period, breakerIndex(w.height, w.period), stress)
      .range(hrms, least, greatest);
  return greatest;
}

int filling() {
  Checks check;
  const WaveCondition w{90.0, 1.5, 7.0, 0.6};
  const double hrms = 1.0;
  for (int kind : {0, 1, 2}) {
    // Open sea, closed basin, and a closed basin with the mean waves given:
    // twice as high as the condition, so twice the height at every node.
    // Calm time, here with a period that would show, never counts
    const bool open = kind == 0, given = kind == 2;
    const WaveCondition calm{90.0, 0.0, 20.0, 0.4};
    const double hc =
        given ? criticalDepth({90.0, 3.0, 9.0, 1.0}, 2.0 * hrms, 0.08)
              : criticalDepth(w, hrms, 0.08);
    // Land, a stirred terrace 2 m above the critical depth, a basin 10 cm
    // below it, and in the open case a slope down to the open sea
    const int nx = 120, ny = 20;
    Grid top(nx, ny);
    for (int iy = 0; iy < ny; ++iy)
      for (int ix = 0; ix < nx; ++ix)
        top(ix, iy) = ix == 0    ? 1.0
                      : ix < 30  ? -hc + 2.0
                      : ix < 90  ? -hc - 0.1
                      : open     ? -hc - 0.1 - 0.5 * (ix - 90)
                                 : 1.0;
    Coast c = coast(top, 100.0, {kSand, kSilt}, {5.0, 0.0});
    c.settings.fresh_from = 2;
    if (given) {
      c.settings.height = 3.0;
      c.settings.period = 9.0;
    }
    c.strata.beginLayer();
    // 1 m of mud on the terrace, 30 m per unit width of cells, against 6 m
    // of room in the basin
    for (int iy = 0; iy < ny; ++iy)
      for (int ix = 1; ix < 30; ++ix) {
        const double mud[2] = {0.0, 1.0};
        c.strata.layDown(ix + iy * nx, mud);
        c.top(ix, iy) += 1.0;
      }
    if (!rest(check, c, {w, calm},
              {evenField(c.top, hrms), evenField(c.top, 0.0)}))
      return 1;
    double shallow = 1e300, basin = 0.0, far = 0.0;
    for (int iy = 0; iy < ny; ++iy)
      for (int ix = 1; ix < nx; ++ix) {
        const double laid = c.top(ix, iy) - top(ix, iy);
        if (laid > 0.0) shallow = std::min(shallow, -c.top(ix, iy) - hc);
        if (ix >= 30 && ix < 90) basin += laid * 1.0e4;
        if (ix >= 90) far += laid * 1.0e4;
      }
    const double room = 60.0 * ny * 0.1 * 1.0e4;
    std::printf("%s: critical depth %.4f m; %.4g m³ taken, room %.4g m³ in "
                "the basin; %.4g settle there, %.4g farther out, %.4g leave, "
                "%.4g wait; %d rounds\n  shallowest node with mud %.2e m "
                "below the critical depth (at least -1e-6)\n",
                open ? "open sea" : given ? "closed basin, mean waves given"
                                : "closed basin", hc, c.report.taken[1],
                room, basin, far, c.report.left[1], c.report.waiting[1],
                c.report.rounds, shallow);
    check(c.report.taken[1] > 3.0 * room, "more mud than room");
    check(shallow >= -1.0e-6, "no node ends shallower than the critical "
                              "depth, by " + num(shallow));
    if (open)
      check(far > 0.0 && c.report.left[1] > 0.0, "the rest lies farther out "
                                                 "or has left");
    else
      check(std::fabs(basin / room - 1.0) < 1.0e-6 &&
                c.report.waiting[1] > 0.0,
            "a closed basin is filled and the rest waits");
  }
  return finish(check);
}

// Sandy and firm beds ----------------------------------------------------------

/// A bed 5 m deep beside a deep one, both of the same mix, with the first
/// layer old and an empty new one
Coast shelf(double sand, double mud, double active = 0.1) {
  const int nx = 30, ny = 6;
  Grid top(nx, ny);
  for (int iy = 0; iy < ny; ++iy)
    for (int ix = 0; ix < nx; ++ix)
      top(ix, iy) = ix == 0 ? 1.0 : ix < 15 ? -5.0 : -200.0;
  Coast c = coast(top, 200.0, {kSand, kSilt}, {sand, mud}, active);
  c.settings.fresh_from = 2;
  c.strata.beginLayer();
  return c;
}

/// Hrms of waves that stress the bed at `depth` by `stress`
double heightFor(const WaveCondition& w, double stress, double depth) {
  const DepthTable table(w.period, breakerIndex(w.height, w.period));
  double lo = 0.0, hi = table.largestHeight(depth);
  for (int k = 0; k < 100; ++k) {
    const double mid = 0.5 * (lo + hi);
    (mudBedStress(table, w.period, mid, depth) < stress ? lo : hi) = mid;
  }
  return hi;
}

int sandyBed() {
  Checks check;
  Coast c = shelf(8.0, 2.0);
  const WaveCondition w{90.0, 1.5, 7.0, 1.0};
  const Grid top = c.top;
  if (!rest(check, c, {w}, {evenField(c.top, 1.0)})) return 1;
  double off = 0.0, most = 0.0, surface[2];
  for (int iy = 0; iy < 6; ++iy)
    for (int ix = 1; ix < 15; ++ix) {
      const long i = ix + iy * 30;
      off = std::max(off, std::fabs(top[i] - c.top[i] - 0.2 * 0.1));
      c.strata.surface(i, surface);
      most = std::max(most, surface[1]);
    }
  std::printf("20 %% mud, active layer 0.1 m: the bed falls by 0.02 m within "
              "%.1e m; the active layer, filled up from below, has %.4f mud\n",
              off, most);
  check(off <= 1.0e-12, "all mud of the active layer is taken once");
  // It is refilled by 0.02 m of the old bed with 20 % mud
  check(std::fabs(most - 0.04) <= 1.0e-12, "only the mud of the refill is in "
                                           "the active layer");
  return finish(check);
}

int firmBed() {
  Checks check;
  const WaveCondition w{90.0, 3.0, 9.0, 1.0};
  {
    Coast c = shelf(2.0, 8.0);
    const std::vector<unsigned char> before = bytes(c.top, c.strata);
    if (!rest(check, c, {w}, {evenField(c.top, heightFor(w, 0.5, 5.0))}))
      return 1;
    const bool same = bytes(c.top, c.strata) == before;
    std::printf("80 %% mud under 0.5 Pa: %s\n", same ? "unchanged" : "CHANGED");
    check(same, "between the two limits the bed is unchanged to the byte");
  }
  {
    Coast c = shelf(2.0, 8.0);
    if (!rest(check, c, {w}, {evenField(c.top, heightFor(w, 2.5, 5.0))}))
      return 1;
    double off = 0.0, fall = 0.0, surface[2], lower[2];
    for (int iy = 0; iy < 6; ++iy)
      for (int ix = 1; ix < 15; ++ix) {
        const long i = ix + iy * 30;
        c.strata.surface(i, surface);
        c.strata.volumes(i, 2, lower);
        off = std::max({off, std::fabs(surface[0] - 1.0),
                        std::fabs(lower[0] - 0.1)});
        fall = std::max(fall, -5.0 - c.top[i]);
      }
    std::printf("80 %% mud under 2.5 Pa: 0.1 m of sand is left within %.1e; "
                "the bed falls by %.4f m\n", off, fall);
    check(off <= 1.0e-12, "the cut ends with the thickness of the active "
                          "layer of sand, off by " + num(off));
  }
  {
    Coast c = shelf(0.0, 30.0);
    const double hrms = heightFor(w, 1.5, 5.0);
    if (!rest(check, c, {w}, {evenField(c.top, hrms)})) return 1;
    const DepthTable table(w.period, breakerIndex(w.height, w.period));
    const double end = mudBedStress(table, w.period, hrms, -c.top(5, 2));
    std::printf("pure mud under 1.5 Pa: cut to %.4f m of water, where the "
                "stress is %.9f Pa\n", -c.top(5, 2), end);
    check(std::fabs(end - 1.0) <= 1.0e-6, "the cut ends at the strength");
  }
  {
    // 15 s waves of Hrms 7 m pass 1 Pa down to more than 50 m
    Coast c = shelf(0.03, 29.97);
    const WaveCondition storm{90.0, 10.0, 15.0, 1.0};
    for (long i = 0; i < 180; ++i)
      if (c.top[i] == -5.0) c.top[i] = -30.0;
    if (!rest(check, c, {storm}, {evenField(c.top, 7.0)})) return 1;
    const double fall = -30.0 - c.top(5, 2);
    std::printf("storm: the bed falls by %.6f m, 20 m less the sand\n", fall);
    check(std::fabs(fall - 20.0 * 0.999) <= 1.0e-9, "at most 20 m are cut");
  }
  {
    Coast c = shelf(0.0, 1.0);
    if (!rest(check, c, {w}, {evenField(c.top, heightFor(w, 2.5, 5.0))}))
      return 1;
    std::printf("1 m of mud on rock: the bed falls by %.15g m\n",
                -5.0 - c.top(5, 2));
    check(std::fabs(-6.0 - c.top(5, 2)) <= 1.0e-12, "rock is never cut");
  }
  return finish(check);
}

int startLayers() {
  Checks check;
  const WaveCondition w{90.0, 3.0, 9.0, 1.0};
  for (int from : {4, 3, 2, 1}) {
    // Old firm mud in layer 1, a second part of it in layer 2, pure mud in
    // layer 3; the stress is below the strength
    Coast c = shelf(2.0, 8.0);
    const double firm[2] = {0.1, 0.4}, fresh[2] = {0.0, 0.5};
    for (long i = 0; i < 180; ++i) c.strata.layDown(i, firm);
    c.strata.beginLayer();
    for (long i = 0; i < 180; ++i) c.strata.layDown(i, fresh);
    c.settings.fresh_from = from;
    const Coast before = c;
    if (!rest(check, c, {w}, {evenField(c.top, heightFor(w, 0.5, 5.0))}))
      return 1;
    const long i = 5 + 2 * 30;
    double was[2], is[2], kept = 0.0;
    for (int layer = 1; layer < from && layer <= 3; ++layer) {
      before.strata.volumes(i, layer, was);
      c.strata.volumes(i, layer, is);
      kept = std::max({kept, std::fabs(was[0] - is[0]),
                       std::fabs(was[1] - is[1])});
    }
    const double fall = before.top[i] - c.top[i];
    std::printf("fresh from layer %d: the bed falls by %.6f m, the layers "
                "below change by %.1e m\n", from, fall, kept);
    if (from == 4)
      check(bytes(c.top, c.strata) == bytes(before.top, before.strata),
            "no fresh layer: unchanged to the byte");
    if (from == 3) {
      check(std::fabs(fall - 0.5) <= 1.0e-12, "the fresh layer is taken");
      check(kept <= 1.0e-12, "the layers below stay");
    }
    if (from == 2)
      check(fall > 0.9 - 1.0e-9 && fall < 1.1, "two layers are taken");
    if (from == 1) check(fall > 1.1, "all layers are fresh");
  }
  return finish(check);
}

// Places -------------------------------------------------------------------

int closedLake() {
  Checks check;
  // Two lakes that do not touch. The second has 1e-9 of the mud, too little
  // to be taken; 1e-8 m of mud waits in it at one node
  const int nx = 41, ny = 20;
  Grid top(nx, ny);
  for (int iy = 0; iy < ny; ++iy)
    for (int ix = 0; ix < nx; ++ix)
      top(ix, iy) = ix == 0 || iy == 0 || ix == nx - 1 || iy == ny - 1 ||
                            ix == 20
                        ? 1.0
                        : -3.0 - 0.02 * ix;
  Coast c = coast(top, 100.0, {kSand, kSilt, kClay}, {5.0, 0.0, 0.0});
  c.settings.fresh_from = 2;
  c.strata.beginLayer();
  for (long i = 0; i < nx * ny; ++i) {
    if (!(c.top[i] < 0.0)) continue;
    const double part = i % nx < 20 ? 1.0 : 1.0e-9;
    const double mud[3] = {0.0, 0.2 * part, 0.1 * part};
    c.strata.layDown(i, mud);
    c.top[i] += mud[1] + mud[2];
  }
  const WaveCondition w{90.0, 2.0, 8.0, 1.0};
  if (!rest(check, c, {w}, {evenField(c.top, 1.5)})) return 1;
  const double waits = c.report.waiting[1] / c.report.taken[1];
  std::printf("stirred: %.6g m³ of silt taken, %.15f of it waits, %.3g m³ "
              "settle\n", c.report.taken[1], waits, c.report.settled[1]);
  check(c.report.taken[1] > 0.0 && std::fabs(waits - 1.0) <= 1.0e-12 &&
            c.report.settled[1] == 0.0 && c.report.left[1] == 0.0,
        "all mud waits");
  const long small = 30 + 10 * nx;
  c.waiting[small * 3 + 1] += 1.0e-8;
  const Coast before = c;
  double inFirst = 0.0, inSecond = 0.0;
  for (long i = 0; i < nx * ny; ++i)
    (i % nx < 20 ? inFirst : inSecond) += c.waiting[i * 3 + 1];
  if (!rest(check, c, {}, {})) return 1;
  double first = 0.0, second = 0.0;
  for (long i = 0; i < nx * ny; ++i) {
    const double laid =
        column(c.strata, i)[1] - column(before.strata, i)[1];
    (i % nx < 20 ? first : second) += laid;
  }
  std::printf("calm: the lakes get %.15g m (%.15g) and %.9g m (%.9g); "
              "%.3g m³ wait\n", first, inFirst, second, inSecond, c.report.waiting[1]);
  check(c.report.waiting[1] == 0.0 && c.report.left[1] == 0.0, "all settles");
  check(std::fabs(first / inFirst - 1.0) <= 1.0e-12,
        "in the lake, to 1e-12, off by " + num(first / inFirst - 1.0));
  // 1e-8 m on a bed of 5 m: the rounding of the layers is 1e-7 of it
  check(std::fabs(second / inSecond - 1.0) <= 1.0e-6,
        "each lake keeps its own mud");
  return finish(check);
}

int shelter() {
  Checks check;
  // Flat bed 12 m deep, an island of 1 km, waves from the west
  const int nx = 80, ny = 61;
  Grid top(nx, ny);
  for (int iy = 0; iy < ny; ++iy)
    for (int ix = 0; ix < nx; ++ix)
      top(ix, iy) =
          std::max(std::abs(ix - 30), std::abs(iy - 30)) <= 5 ? 2.0 : -12.0;
  Coast c = coast(top, 100.0, {kSand, kSilt}, {5.0, 0.0});
  c.settings.fresh_from = 2;
  c.strata.beginLayer();
  supply(c, {0.0, 0.05});
  const std::vector<WaveCondition> waves{{270.0, 1.5, 7.0, 1.0}};
  std::vector<WaveFieldResult> fields;
  if (!waveFields(check, c, waves, fields)) return 1;
  if (!rest(check, c, waves, fields)) return 1;
  const long behind = 40 + 30L * nx, open = 40 + 8L * nx;
  const double mudBehind = column(c.strata, behind)[1];
  const double mudOpen = column(c.strata, open)[1];
  std::printf("12 m deep: %.4f m of mud behind the island (Hrms %.3f m), "
              "%.4f m in the open (Hrms %.3f m)\n",
              mudBehind, fields[0].hrms[behind], mudOpen,
              fields[0].hrms[open]);
  check(mudBehind > 0.05 && mudOpen == 0.0,
        "mud rests behind the island and not in the open");
  return finish(check);
}

// Random beds --------------------------------------------------------------

/// How the nodes of a turned or mirrored grid lie in the first one
struct Map {
  int nx, ny;  // of the first grid
  int kind;    // 0: the same, 1: mirrored in x, 2: turned by 90 degrees
  int width() const { return kind == 2 ? ny : nx; }
  int height() const { return kind == 2 ? nx : ny; }
  long from(int ix, int iy) const {  // the node in the first grid
    if (kind == 1) return nx - 1 - ix + static_cast<long>(iy) * nx;
    // Clockwise: (x, y) goes to (y, -x)
    if (kind == 2) return nx - 1 - iy + static_cast<long>(ix) * nx;
    return ix + static_cast<long>(iy) * nx;
  }
  double azimuth(double a) const {
    return kind == 1 ? 360.0 - a : kind == 2 ? a + 90.0 : a;
  }
};

/// No azimuth on a diagonal of the grid: there the wave field itself takes
/// one of two main axes, and is not the same when it is turned
std::vector<WaveCondition> climate(const Map& map) {
  std::vector<WaveCondition> waves{{250.0, 0.8, 5.0, 0.5},
                                   {285.0, 1.6, 7.0, 0.3},
                                   {230.0, 3.0, 9.5, 0.1}};
  for (WaveCondition& w : waves) w.azimuth = map.azimuth(w.azimuth);
  return waves;
}

/// Bed from 40 m deep in the west to land in the east, with shoals and
/// islands; old beds from sandy to muddy, and two fresh layers. Three
/// classes from two sources
Coast randomCoast(int nx, int ny, std::uint64_t seed, int kind) {
  const Map map{nx, ny, kind};
  const int types = 6;
  Random random(seed);
  const Grid bumps = randomBed(nx, ny, 200.0, random, 10);
  Coast c;
  c.settings.cellside = 200.0;
  c.settings.diameter = {kSand, kSilt, kClay};
  c.settings.fresh_from = 2;
  std::string error;
  Strata::make(map.width(), map.height(), 3, 2, 0.1, c.strata, error);
  std::vector<double> volume[3];
  for (auto& layer : volume) layer.resize(static_cast<std::size_t>(nx) * ny * types);
  for (long i = 0; i < static_cast<long>(nx) * ny; ++i)
    for (int t = 0; t < types; ++t) {
      // Patches of old firm mud
      const bool firm = (i % nx / 7 + i / nx / 7) % 2 == 0;
      const bool sand = t < 2;
      volume[0][i * types + t] =
          random.range(0.5, 1.0) * (sand ? (firm ? 0.5 : 2.0) : 0.3);
      volume[1][i * types + t] = random.range(0.0, 0.05);
      volume[2][i * types + t] = sand ? 0.0 : random.range(0.0, 0.05);
    }
  c.top.set_size(map.width(), map.height());
  for (auto& layer : volume) {
    c.strata.beginLayer();
    for (int iy = 0; iy < map.height(); ++iy)
      for (int ix = 0; ix < map.width(); ++ix)
        c.strata.layDown(ix + static_cast<long>(iy) * map.width(),
                         &layer[map.from(ix, iy) * types]);
  }
  for (int iy = 0; iy < map.height(); ++iy)
    for (int ix = 0; ix < map.width(); ++ix) {
      const long from = map.from(ix, iy);
      c.top(ix, iy) = -42.0 + 44.0 * (from % nx) / (nx - 1) +
                      0.4 * bumps[from] + 4.0;
    }
  return c;
}

/// `steps` steps with new mud, waves and a sea that falls by 1 m each time
bool runSteps(Checks& check, Coast& c, const std::vector<WaveCondition>& waves,
              int steps) {
  for (int s = 0; s < steps; ++s) {
    c.strata.beginLayer();
    supply(c, {0.0, 0.0, 0.03, 0.01, 0.0, 0.02});
    std::vector<WaveFieldResult> fields;
    if (!waveFields(check, c, waves, fields)) return false;
    if (!rest(check, c, waves, fields)) return false;
    c.settings.sea_level -= 1.0;
  }
  return true;
}

int volumes() {
  Checks check;
  for (std::uint64_t seed = 1; seed <= 8; ++seed) {
    Coast c = randomCoast(70, 50, seed, 0);
    const double before = worstClosure;
    worstClosure = 0.0;
    if (!runSteps(check, c, climate({70, 50, 0}), 4)) return 1;
    std::printf("bed %d: closes to %.2e; last step %.3g m³ taken, %.3g "
                "settled, %.3g left, %.3g wait, %d rounds\n",
                static_cast<int>(seed), worstClosure,
                c.report.taken[2] + c.report.taken[4],
                c.report.settled[2] + c.report.settled[4],
                c.report.left[2] + c.report.left[4],
                c.report.waiting[2] + c.report.waiting[4], c.report.rounds);
    worstClosure = std::max(worstClosure, before);
  }
  return finish(check);
}

int mirrorTurn() {
  Checks check;
  const int nx = 60, ny = 44, types = 6;
  for (std::uint64_t seed : {3, 11}) {
    Coast first = randomCoast(nx, ny, seed, 0);
    if (!runSteps(check, first, climate({nx, ny, 0}), 3)) return 1;
    for (int kind : {1, 2}) {
      const Map map{nx, ny, kind};
      Coast c = randomCoast(nx, ny, seed, kind);
      if (!runSteps(check, c, climate(map), 3)) return 1;
      double bed = 0.0, layers = 0.0, water = 0.0;
      for (int iy = 0; iy < map.height(); ++iy)
        for (int ix = 0; ix < map.width(); ++ix) {
          const long i = ix + static_cast<long>(iy) * map.width();
          const long j = map.from(ix, iy);
          bed = std::max(bed, std::fabs(c.top[i] - first.top[j]));
          const std::vector<double> a = column(c.strata, i);
          const std::vector<double> b = column(first.strata, j);
          for (int t = 0; t < types; ++t) {
            layers = std::max(layers, std::fabs(a[t] - b[t]));
            water = std::max(water, std::fabs(c.waiting[i * types + t] -
                                              first.waiting[j * types + t]));
          }
        }
      const double worst = std::max({bed, layers, water});
      std::printf("bed %d %s: heights within %.2e m, layers %.2e m, waiting "
                  "mud %.2e m (at most 1e-9)\n", static_cast<int>(seed),
                  kind == 1 ? "mirrored" : "turned", bed, layers, water);
      check(worst <= 1.0e-9, "the same result to 1e-9 m, off by " +
                                 num(worst));
    }
  }
  return finish(check);
}

int repeat() {
  Checks check;
  // Fresh layers of sand and mud over sand without mud
  const int nx = 70, ny = 50;
  Coast c = randomCoast(nx, ny, 5, 0);
  c.settings.diameter = {kSand, kSilt, kClay};
  std::string error;
  Strata::make(nx, ny, 3, 2, 0.1, c.strata, error);
  Random random(7);
  for (int layer = 0; layer < 4; ++layer) {
    c.strata.beginLayer();
    for (long i = 0; i < nx * ny; ++i) {
      double v[6];
      for (int t = 0; t < 6; ++t)
        // A fresh layer is thicker than the active layer, 0.1 m, so that no
        // fresh mud is mixed into the old sand: there it would be older mud
        v[t] = layer == 0 ? (t < 2 ? 2.0 : 0.0) : random.range(0.02, 0.07);
      c.strata.layDown(i, v);
    }
  }
  const std::vector<WaveCondition> waves = climate({nx, ny, 0});
  std::vector<WaveFieldResult> fields;
  if (!waveFields(check, c, waves, fields)) return 1;
  const Grid start = c.top;
  if (!rest(check, c, waves, fields)) return 1;
  const Grid once = c.top;
  if (!rest(check, c, waves, fields)) return 1;
  const double first = arma::abs(once - start).max();
  const double second = arma::abs(c.top - once).max();
  std::printf("the first call changes the bed by up to %.3f m, a second one "
              "by %.2e m (at most 1e-6)\n", first, second);
  check(first > 0.01, "the first call moves mud");
  check(second <= 1.0e-6, "a second call changes nothing, by " + num(second));
  if (!waveFields(check, c, waves, fields)) return 1;
  if (!rest(check, c, waves, fields)) return 1;
  std::printf("with waves made anew for the changed bed: %.2e m; not "
              "judged\n", arma::abs(c.top - once).max());
  return finish(check);
}

// Threads, input, speed ------------------------------------------------------

int threads() {
  Checks check;
  std::vector<unsigned char> first;
  for (int count : {1, 4, 18}) {
#ifdef _OPENMP
    omp_set_num_threads(count);
#endif
    Coast c = randomCoast(120, 90, 9, 0);
    if (!runSteps(check, c, climate({120, 90, 0}), 3)) return 1;
    std::vector<unsigned char> all = bytes(c.top, c.strata);
    const auto add = [&](const std::vector<double>& v) {
      const unsigned char* p =
          reinterpret_cast<const unsigned char*>(v.data());
      all.insert(all.end(), p, p + v.size() * sizeof(double));
    };
    add(c.waiting);
    add(c.report.taken);
    add(c.report.settled);
    add(c.report.left);
    add(c.report.waiting);
    unsigned long long hash = 14695981039346656037ULL;  // FNV offset basis
    for (unsigned char b : all) {
      hash ^= b;
      hash *= 1099511628211ULL;  // FNV prime of 64 bits
    }
    std::printf("%2d threads: %016llx (%zu bytes)\n", count, hash,
                all.size());
    if (first.empty()) first = all;
    else check(all == first, "the same bytes on " + std::to_string(count) +
                                 " threads");
  }
  return finish(check);
}

int refused() {
  Checks check;
  const double nan = std::numeric_limits<double>::quiet_NaN();
  const double infinite = std::numeric_limits<double>::infinity();
  struct Input {
    Coast c;
    std::vector<WaveCondition> waves;
    std::vector<WaveFieldResult> fields;
  };
  Input good;
  good.c = shelf(8.0, 2.0);
  good.c.waiting.assign(30 * 6 * 2, 0.0);
  good.c.waiting[2 * 31 + 1] = 0.5;
  good.c.report.rounds = 77;  // must stay
  good.waves = {{90.0, 1.5, 7.0, 1.0}};
  good.fields = {evenField(good.c.top, 1.0)};

  std::vector<std::pair<std::string, std::function<void(Input&)>>> wrong;
  const struct {
    const char* name;
    double WaveMudSettings::*value;
  } settings[] = {{"cellside", &WaveMudSettings::cellside},
                  {"critical_stress", &WaveMudSettings::critical_stress},
                  {"mud_strength", &WaveMudSettings::mud_strength},
                  {"mixing", &WaveMudSettings::mixing},
                  {"floc_settling", &WaveMudSettings::floc_settling}};
  for (const auto& s : settings)
    for (double v : {0.0, -1.0, nan, infinite}) {
      const auto value = s.value;
      wrong.emplace_back(std::string(s.name) + " " + num(v),
                         [value, v](Input& in) { in.c.settings.*value = v; });
    }
  const auto add = [&](const char* name, std::function<void(Input&)> change) {
    wrong.emplace_back(name, std::move(change));
  };
  add("sea level", [=](Input& in) { in.c.settings.sea_level = nan; });
  add("height alone", [](Input& in) { in.c.settings.height = 1.0; });
  add("period alone", [](Input& in) { in.c.settings.period = 5.0; });
  add("height below 0", [](Input& in) {
    in.c.settings.height = -1.0;
    in.c.settings.period = 5.0;
  });
  add("height without end", [=](Input& in) {
    in.c.settings.height = infinite;
    in.c.settings.period = 5.0;
  });
  add("fresh_from", [](Input& in) { in.c.settings.fresh_from = 0; });
  add("diameters", [](Input& in) { in.c.settings.diameter.pop_back(); });
  add("diameter 0", [](Input& in) { in.c.settings.diameter[0] = 0.0; });
  add("size of the bed", [](Input& in) { in.c.top.zeros(29, 6); });
  add("height of the bed", [=](Input& in) { in.c.top[7] = nan; });
  add("no field", [](Input& in) { in.fields.clear(); });
  add("size of a field", [](Input& in) { in.fields[0].hrms.zeros(6, 30); });
  add("wave height", [=](Input& in) { in.fields[0].hrms[3] = nan; });
  add("wave height below 0", [](Input& in) { in.fields[0].hrms[3] = -1.0; });
  add("period of a condition", [](Input& in) { in.waves[0].period = 0.0; });
  add("share of a condition", [](Input& in) { in.waves[0].share = 0.0; });
  add("height of a condition", [=](Input& in) { in.waves[0].height = nan; });
  add("size of the waiting mud", [](Input& in) { in.c.waiting.pop_back(); });
  add("waiting mud below 0", [](Input& in) { in.c.waiting[1] = -1.0; });
  add("sand that waits", [](Input& in) { in.c.waiting[2] = 1.0; });
  add("no layer", [](Input& in) {
    std::string error;
    Strata::make(30, 6, 2, 1, 0.1, in.c.strata, error);
  });
  int refusals = 0;
  for (const auto& w : wrong) {
    Input in = good;
    w.second(in);
    const std::vector<unsigned char> before = bytes(in.c.top, in.c.strata);
    const std::vector<double> waiting = in.c.waiting;
    std::string error;
    const bool made = restMud(in.c.top, in.c.strata, in.waves, in.fields,
                              in.c.settings, in.c.waiting, in.c.report, error);
    check(!made && !error.empty(), w.first + " is refused with a text");
    bool same = in.c.waiting.size() == waiting.size();
    for (std::size_t k = 0; same && k < waiting.size(); ++k)
      same = in.c.waiting[k] == waiting[k];
    check(same && in.c.report.rounds == 77 && in.c.report.taken.empty() &&
              bytes(in.c.top, in.c.strata) == before,
          w.first + ": nothing is changed");
    if (!made) ++refusals;
  }
  std::printf("%d of %zu wrong inputs refused\n", refusals, wrong.size());
  Input in = good;
  check(rest(check, in.c, in.waves, in.fields), "the right input is taken");
  return finish(check);
}

int speed() {
  Checks check;
  using Clock = std::chrono::steady_clock;
  const auto since = [](Clock::time_point t) {
    return std::chrono::duration<double>(Clock::now() - t).count();
  };
  const int nx = 200, ny = 80;
  // From 60 m depth to land, with shoals; fresh mud everywhere
  Random random(9);
  const Grid bumps = randomBed(nx, ny, 200.0, random, 12);
  Grid top(nx, ny);
  for (int iy = 0; iy < ny; ++iy)
    for (int ix = 0; ix < nx; ++ix)
      top(ix, iy) = -60.0 + 62.0 * ix / (nx - 1) + 0.1 * bumps(ix, iy) + 1.5;
  Coast c = coast(top, 200.0, {kSand, kSilt, kClay}, {10.0, 0.0, 0.0});
  c.settings.fresh_from = 2;
  c.strata.beginLayer();
  supply(c, {0.0, 0.03, 0.02});
  const std::vector<WaveCondition> waves{{250.0, 1.0, 6.0, 0.7},
                                         {285.0, 2.0, 9.0, 0.3}};
  Grid rough;
  bedRoughness(c.strata, c.settings.diameter, {}, rough);
  WaveFieldSettings ws;
  ws.cellside = 200.0;
  for (int count : {1, 6}) {
#ifdef _OPENMP
    omp_set_num_threads(count);
#endif
    double field = 1e300, whole = 1e300, mud = 1e300;
    int rounds = 0;
    for (int r = 0; r < 7; ++r) {
      std::string error;
      BedGradient g;
      std::vector<WaveFieldResult> fields(2);
      const auto begin = Clock::now();
      if (!check(shoreGradient(c.top, waves, ws, g, error), error)) return 1;
      const auto middle = Clock::now();
      for (int k = 0; k < 2; ++k)
        if (!check(waveField(c.top, rough, waves[k], ws, g, fields[k], error),
                   error))
          return 1;
      field = std::min(field, since(middle));
      whole = std::min(whole, since(begin));
      Coast work = c;
      const auto start = Clock::now();
      if (!check(restMud(work.top, work.strata, waves, fields, work.settings,
                         work.waiting, work.report, error), error))
        return 1;
      mud = std::min(mud, since(start));
      rounds = work.report.rounds;
    }
    std::printf("%d x %d, %d threads: mud %.2f ms in %d rounds, two wave "
                "fields %.2f ms (%.2f times%s), with their gradient %.2f ms\n",
                nx, ny, count, 1e3 * mud, rounds, 1e3 * field, mud / field,
                count == 1 ? ", at most 6" : "; not judged", 1e3 * whole);
#ifdef STDSA_SANITIZED
    std::printf("  not judged: built with the sanitizers\n");
#else
    if (count == 1)
      check(mud <= 6.0 * field, "at most six times the two wave fields on one "
                                "thread, is " + num(mud / field));
#endif
  }
  return check.result();
}

}  // namespace

int main(int argc, char** argv) {
  const std::string name = argc > 1 ? argv[1] : "";
  const struct {
    const char* name;
    std::function<int()> run;
  } cases[] = {{"stress", stress},          {"coasts_law", coastsLaw},
               {"coasts_runs", coastsRuns}, {"mud_supply", mudSupply},
               {"spreading", spreading},    {"edges", edges},
               {"film", film},              {"solver", solver},
               {"filling", filling},        {"sandy_bed", sandyBed},
               {"firm_bed", firmBed},       {"start_layers", startLayers},
               {"closed_lake", closedLake}, {"shelter", shelter},
               {"volumes", volumes},        {"mirror_turn", mirrorTurn},
               {"repeat", repeat},          {"threads", threads},
               {"refused", refused},        {"speed", speed}};
  for (const auto& c : cases)
    if (name == c.name) return c.run();
  std::printf("unknown case '%s'\n", name.c_str());
  return 2;
}

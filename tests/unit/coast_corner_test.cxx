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
    Tests on a coast with a corner: a spit has to grow from it, of the same
    length for other cells and increments.

    Waves that come at more than the angle of the greatest transport make the
    coast unstable, so single runs differ by chance. Sets of runs are
    compared, whose start beds differ by 1e-6 m. The runs of a set go side by
    side, each on one thread.

    Waves of 1.5 m and 9 s, a shoreface that moves down to 10 m, passes of
    100 years. Land is the bed above the contour of the coast, 0.3 m below
    the sea level; nodes are joined to all eight neighbours.
\*---------------------------------------------------------------------------*/

#if defined(_OPENMP)
#include <omp.h>
#endif

#include "drift_cases.h"
#include "drift_scene.h"

using namespace scene;

namespace {

const double kLand = -0.3;

// The corner lies east of here, m; other capes of the coast are not counted
const double kCornerFrom = 3800.0;

struct Setup {
  bool fine = false;        // cells of 50 m in place of 100 m
  bool single = false;      // waves from one direction
  double advance = 0.5;     // largest advance, cells
  int changed = 0;          // number of a start bed changed by 1e-6 m
  double years = 200.0;
};

struct Land {
  Point tip;                // northernmost new land joined to the mainland
  double length = 0;        // of the tip from the coast at the start, m
  double gained = 0;        // area of all land, against the start, km²
  std::vector<int> specks;  // cells of each other piece of land
  bool edge = false;        // the new land of the spit reaches an edge
  std::vector<double> share;  // of the laid sand by distance northward, for
                              // each km
};

/// The bed of the test, read once
const Grid& cornerBed() {
  static double cellside = 0.0;
  static const Grid top = readGrid(STDSA_TEST_DATA "/coast_corner.grid", cellside);
  return top;
}

Scene corner(const Setup& setup) {
  double cellside = 100.0;
  Grid top = cornerBed();
  if (setup.fine) {
    top = halfCells(top, cellside);
    cellside *= 0.5;
  }
  if (setup.changed > 0) {
    unsigned long long state = 7919ull * setup.changed;
    for (double& z : top) {
      state = state * 6364136223846793005ull + 1442695040888963407ull;
      z += 1e-6 * (static_cast<double>(state >> 33) / (1ull << 30) - 1.0);
    }
  }
  Scene s = sand(top, cellside);
  s.settings.active_depth = 10.0;
  s.settings.largest_advance = setup.advance;
  if (setup.single) {
    s.conditions = {wavesFrom(120.0, 1.5, 9.0, 0.1)};
  } else {
    s.conditions = {wavesFrom(150.0, 1.5, 9.0, 0.02),
                    wavesFrom(120.0, 1.5, 9.0, 0.05),
                    wavesFrom(90.0, 1.5, 9.0, 0.02),
                    wavesFrom(60.0, 1.5, 9.0, 0.01)};
  }
  return s;
}

Land measure(const Grid& top, const Grid& start, double cellside) {
  const int nx = static_cast<int>(top.n_rows);
  const int ny = static_cast<int>(top.n_cols);
  std::vector<int> piece(top.n_elem, -1), size, stack;
  for (int first = 0; first < nx * ny; ++first) {
    if (piece[first] >= 0 || top[first] < kLand) continue;
    const int number = static_cast<int>(size.size());
    size.push_back(0);
    piece[first] = number;
    stack.assign(1, first);
    while (!stack.empty()) {
      const int i = stack.back();
      stack.pop_back();
      ++size[number];
      for (int dy = -1; dy <= 1; ++dy)
        for (int dx = -1; dx <= 1; ++dx) {
          const int x = i % nx + dx, y = i / nx + dy;
          if (x < 0 || y < 0 || x >= nx || y >= ny) continue;
          const int j = x + y * nx;
          if (piece[j] >= 0 || top[j] < kLand) continue;
          piece[j] = number;
          stack.push_back(j);
        }
    }
  }
  Land land;
  const int main = static_cast<int>(
      std::max_element(size.begin(), size.end()) - size.begin());
  long now = 0, then = 0;
  land.share.assign(static_cast<std::size_t>(ny * cellside / 1000.0) + 1, 0);
  double laid = 0.0;
  for (int i = 0; i < nx * ny; ++i) {
    now += top[i] >= kLand;
    then += start[i] >= kLand;
    const double up = std::max(0.0, top[i] - start[i]);
    laid += up;
    land.share[static_cast<int>((i / nx) * cellside / 1000.0)] += up;
    if (piece[i] != main || start[i] >= kLand ||
        i % nx * cellside < kCornerFrom)
      continue;
    land.tip = Point(i % nx * cellside, i / nx * cellside);
    land.edge = land.edge || i / nx == ny - 1 || i % nx == nx - 1;
  }
  for (double& v : land.share) v /= std::max(laid, 1e-300);
  land.gained = (now - then) * cellside * cellside * 1e-6;
  land.length = 1e9;
  for (int i = 0; i < nx * ny; ++i)
    if (start[i] >= kLand)
      land.length = std::min(
          land.length, std::hypot(i % nx * cellside - land.tip.x,
                                  i / nx * cellside - land.tip.y));
  for (std::size_t p = 0; p < size.size(); ++p)
    if (static_cast<int>(p) != main) land.specks.push_back(size[p]);
  std::sort(land.specks.rbegin(), land.specks.rend());
  return land;
}

Scene run(const char* name, const Setup& setup, Land& land) {
  Scene s = corner(setup);
  const Grid start = s.top;
  const test::Timer timer;
  for (double y = 0.0; y < setup.years && s.good; y += 100.0) pass(s, 100.0);
  land = measure(s.top, start, s.settings.cellside);
  std::printf("%s: tip at (%.2f, %.2f) km, %.2f km long, land %+.2f km², "
              "%d increments, waiting at most %.1f %%, %.1f s\n  specks:",
              name, land.tip.x / 1000, land.tip.y / 1000,
              land.length / 1000, land.gained, s.increments,
              100.0 * s.most_waiting, timer.seconds());
  for (int size : land.specks) std::printf(" %d", size);
  std::printf("\n  laid sand by km from the south, %%:");
  for (double part : land.share) std::printf(" %.0f", 100.0 * part);
  std::printf("\n");
  test::atMost("volume balance", balanceError(s), 1e-12);
  return s;
}

// Runs of a set at the same time
const int kSideBySide = 8;

/// One run of a set: the land after each of the years asked for
struct Run {
  bool good = false;
  std::string error;
  std::vector<Land> land;
  double balance = 0, waiting = 0;
  double waits = 0;  // part of the moved sand that waits at the end
  int increments = 0;
};

/// Runs the start beds 1 to `beds` and measures them after `years`
std::vector<Run> runSet(const char* name, const Setup& setup, int beds,
                        const std::vector<double>& years) {
  const test::Timer timer;
  cornerBed();
  std::vector<Run> runs(beds);
#if defined(_OPENMP)
#pragma omp parallel for schedule(dynamic) \
    num_threads(std::min(kSideBySide, omp_get_max_threads()))
#endif
  for (int b = 0; b < beds; ++b) {
    Run& one = runs[b];
    Setup changed = setup;
    changed.changed = b + 1;
    Scene s = corner(changed);
    const Grid start = s.top;
    one.good = true;
    double done = 0.0;
    for (double until : years) {
      for (; one.good && done < until; done += 100.0)
        one.good = runPass(s, 100.0, one.error);
      one.land.push_back(measure(s.top, start, s.settings.cellside));
    }
    one.balance = balanceError(s);
    one.waiting = s.most_waiting;
    one.waits = sum(s.report.waiting) / (sum(s.taken) + sum(s.in));
    one.increments = s.increments;
  }
  std::printf("%s, %d start beds, %.1f s\n", name, beds, timer.seconds());
  double balance = 0.0, waiting = 0.0;
  for (const Run& one : runs) {
    if (!one.good) std::printf("error: %s\n", one.error.c_str());
    CHECK_THAT(one.good, "a run ends without an error");
    balance = std::max(balance, one.balance);
    waiting = std::max(waiting, one.waiting);
    const Land& land = one.land.back();
    std::printf("  tip (%.2f, %.2f) km, %.2f km long, land %+.2f km², %d "
                "increments, specks:",
                land.tip.x / 1000, land.tip.y / 1000, land.length / 1000,
                land.gained, one.increments);
    for (int size : land.specks) std::printf(" %d", size);
    std::printf("\n");
  }
  std::printf("  mean of the laid sand by km from the south, %%:");
  for (std::size_t k = 0; k < runs[0].land.back().share.size(); ++k) {
    double part = 0.0;
    for (const Run& one : runs) part += one.land.back().share[k] / beds;
    std::printf(" %.0f", 100.0 * part);
  }
  std::printf("\n  largest part that waited %.1f %%\n", 100.0 * waiting);
  test::atMost("largest volume balance", balance, 1e-12);
  return runs;
}

/// Mean place of the tips in km and its standard deviation in x and y
struct Tips {
  Point mean, deviation;
};

Tips tipsOf(const std::vector<Run>& runs) {
  Tips tips;
  const double count = static_cast<double>(runs.size());
  for (const Run& one : runs) tips.mean += one.land.back().tip / 1000.0;
  tips.mean /= count;
  for (const Run& one : runs) {
    const Point away = one.land.back().tip / 1000.0 - tips.mean;
    tips.deviation += Point(away.x * away.x, away.y * away.y);
  }
  tips.deviation /= count - 1.0;
  tips.deviation = Point(std::sqrt(tips.deviation.x),
                         std::sqrt(tips.deviation.y));
  std::printf("  mean tip (%.3f, %.3f) km\n", tips.mean.x, tips.mean.y);
  return tips;
}

int largestSpeck(const Land& land) {
  return land.specks.empty() ? 0 : land.specks[0];
}

const int kBeds = 20;

/// Checks a set alone and against the first set with the same waves: cells
/// of 100 m, advance of half a cell
void checkSet(const char* name, const Setup& setup) {
  Setup plain;
  plain.single = setup.single;
  const bool first = !setup.fine && setup.advance == plain.advance;
  const std::vector<Run> runs = runSet(name, setup, kBeds, {200.0});
  const Tips tips = tipsOf(runs);
  if (!first) {
    const Tips other =
        tipsOf(runSet("compared with: 100 m, half a cell", plain, kBeds,
                      {200.0}));
    test::atMost("distance of the mean tips, km",
                 std::hypot(tips.mean.x - other.mean.x,
                            tips.mean.y - other.mean.y), 0.3);
  }
  test::atMost("standard deviation of the tip in x, km", tips.deviation.x,
               0.15);
  test::atMost("standard deviation of the tip in y, km", tips.deviation.y,
               0.15);
  int broken = 0, largest = 0;
  double shortest = 1e9;
  for (const Run& one : runs) {
    const int speck = largestSpeck(one.land.back());
    broken += speck > 4;
    largest = std::max(largest, speck);
    shortest = std::min(shortest, one.land.back().length);
  }
  CHECK_THAT(shortest >= 300.0, "a spit of 3 cells or more has grown");
  test::atMost("beds with a speck above 4 cells, of 20", broken, kBeds / 4);
  test::atMost("cells of the largest speck", largest, 40);
}

void set100() { checkSet("100 m, half a cell", Setup()); }
void setFifth() {
  Setup setup;
  setup.advance = 0.2;
  checkSet("100 m, a fifth of a cell", setup);
}
void set50() {
  Setup setup;
  setup.fine = true;
  checkSet("50 m, half a cell", setup);
}
void setSingle() {
  Setup setup;
  setup.single = true;
  checkSet("one direction, half a cell", setup);
}
void setSingleFifth() {
  Setup setup;
  setup.single = true;
  setup.advance = 0.2;
  checkSet("one direction, a fifth of a cell", setup);
}

void fourDirections() {
  Land land;
  run("the bed as it is, 100 m", Setup(), land);
  CHECK_THAT(land.length >= 300.0, "a spit of 3 cells or more has grown");
}

void checkWaiting(const std::vector<Run>& runs) {
  double most = 0.0;
  for (const Run& one : runs) most = std::max(most, one.waits);
  test::atMost("part that waits at the end", most, 0.01);
}

void long600() {
  const std::vector<Run> runs =
      runSet("600 years", Setup(), 10, {200.0, 600.0});
  double least = 1e9;
  int largest = 0;
  for (const Run& one : runs) {
    least = std::min(least, one.land[1].tip.y - one.land[0].tip.y);
    largest = std::max(largest, largestSpeck(one.land[1]));
  }
  // The spit grows north
  std::printf("the shortest growth from 200 to 600 years: %.2f km\n",
              least / 1000.0);
  CHECK_THAT(least >= 1500.0, "every spit has grown by 1.5 km or more");
  test::atMost("cells of the largest speck", largest, 4);
  checkWaiting(runs);
}

void long1000() {
  const std::vector<Run> runs = runSet("1000 years", Setup(), 10, {1000.0});
  int reached = 0, largest = 0;
  for (const Run& one : runs) {
    reached += one.land[0].edge;
    largest = std::max(largest, largestSpeck(one.land[0]));
  }
  std::printf("spits that reach the edge: %d of 10\n", reached);
  CHECK_THAT(reached == 10, "every spit reaches the edge of the grid");
  test::atMost("cells of the largest speck", largest, 4);
  checkWaiting(runs);
}

void single50() {
  Setup setup;
  setup.single = true;
  setup.fine = true;
  Land land;
  std::printf("only reported:\n");
  run("one direction, 50 m", setup, land);
}

void waiting() {
  Land land;
  const Scene s = run("100 m", Setup(), land);
  test::atMost("largest part that waited", s.most_waiting, 0.15);
  double left = 0.0;
  for (double v : s.waiting.volume) left += std::fabs(v);
  test::atMost("part that waits at the end",
               left / (sum(s.taken) + sum(s.in)), 0.01);
}

void threads() {
  std::string first;
#if defined(_OPENMP)
  for (int count : {1, 4, 18}) {
    omp_set_num_threads(count);
#else
  for (int count : {1}) {
#endif
    Land land;
    const std::string now = bytes(run("100 m", Setup(), land));
    std::printf("%2d threads: hash %016llx\n", count, hashOf(now));
    if (first.empty()) first = now;
    CHECK_THAT(now == first, "same bytes as with one thread");
  }
}

const test::Case kCases[] = {{"four_directions", fourDirections},
                             {"set_100", set100},
                             {"set_fifth", setFifth},
                             {"set_50", set50},
                             {"set_single", setSingle},
                             {"set_single_fifth", setSingleFifth},
                             {"long_600", long600},
                             {"long_1000", long1000},
                             {"single_50", single50},
                             {"waiting", waiting},
                             {"threads", threads}};

}  // namespace

int main(int argc, char** argv) {
  return test::runCases(kCases, argc, argv);
}

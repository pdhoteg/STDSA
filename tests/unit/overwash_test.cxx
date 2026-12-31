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
    Tests of the overwash on bars whose rooms are known by hand, on bars in
    a still and in a rising sea, and of its volumes, grains, symmetry and
    repeatability.

    Unless a case says otherwise: waves of 1.5 m and 9 s straight onto the
    bar for 0.1 of the time, sand of 0.25 mm, passes of 10 years. Only the
    overwash changes the bed, except in the cases with the drift.

    Land is the bed above the contour of the coast, 0.3 m below the sea.
\*---------------------------------------------------------------------------*/

#if defined(_OPENMP)
#include <omp.h>
#endif

#include <limits>

#include "bar_scene.h"
#include "drift_cases.h"
#include "processes/coast_values.h"

using namespace scene;

namespace {

const double kHeight = 1.5, kPeriod = 9.0, kShare = 0.1;
const double kYears = 10.0;
const double kLand = -0.3;     // against the sea level, m
const double kReach = 200.0;   // critical width, m
const double kCrest = 2.0;     // top of a bar above the sea, m
const double kRate = 5.0;      // greatest rate, m³ per m and year

WaveCondition eastWaves() { return wavesFrom(90.0, kHeight, kPeriod, kShare); }

Scene barScene(const Grid& top, double cellside) {
  Scene s = sand(top, cellside);
  s.conditions = {eastWaves()};
  return s;
}

double largestChange(const Grid& a, const Grid& b) {
  return arma::abs(a - b).max();
}

void printHash(const char* what, const Scene& s) {
  std::printf("%s: hash %016llx\n", what, hashOf(bytes(s)));
}

/// Relative difference
double apart(double a, double b) {
  return std::fabs(a - b) / std::max(std::fabs(a), std::fabs(b));
}

// Amount -----------------------------------------------------------------

/// Distance of the coast, 0.3 m deep on Dean's profile, from the shore
double coastBeforeShore() {
  return std::pow(-kLand / deanFactor(settlingSpeed(kSand, 0.0)), 1.5);
}

/// Room per metre of coast (m²) of a row across the straight bar in cells of
/// 100 m. The coast lies at x = 2130 m + d with d = 3 to 6 m, and the bar
/// begins at 1980 m: the nodes behind it are 2100 and 2000 on the bar and
/// 1900 in the lagoon. Their distances are 30 + d, 130 + d and 230 + d.
double roomByHand(double lagoon) {
  const double d = coastBeforeShore();
  const double first = kCrest * (30.0 + d) / 100.0;
  const double second = kCrest;
  const double third =
      (kCrest + lagoon) * ((kReach - (230.0 + d)) / 100.0 + 0.5);
  return 100.0 * (first + second + third);
}

double lagoonOfRow(int iy) { return 2.0 + 0.05 * iy; }

/// Straight bar in cells of 100 m with another depth of the lagoon in each
/// row
Grid unevenLagoon(int rows) {
  Grid top = straightBar(100.0, 100.0 * (rows - 1), BarShape());
  for (int iy = 0; iy < rows; ++iy)
    for (double& z : top.col(iy))
      if (z == -BarShape().lagoon) z = -lagoonOfRow(iy);
  return top;
}

/// Volume of a pass by the law, m³ per metre of coast
double volumeByHand(double room, double exposure, double years) {
  const double rate =
      kRate * exposure * std::min(1.0, room / (2.0 * kReach));
  return room * (1.0 - std::exp(-rate * years / room));
}

/// The shoreface moves down to 9 m here. Then the points lie one cell apart,
/// and each has the nodes of one row
void amount() {
  const int rows = 31;
  const Grid top = unevenLagoon(rows);
  Scene s = barScene(top, 100.0);
  s.settings.active_depth = 9.0;
  const OverwashReport r = wash(s, kYears);
  double all = 0.0, worstCut = 0.0, worstLaid = 0.0, greatest = 0.0;
  for (int iy = 0; iy < rows; ++iy) {
    const double room = roomByHand(lagoonOfRow(iy));
    const double volume = 100.0 * volumeByHand(room, 1.0, kYears);
    greatest = std::max(greatest, kRate * room / (2.0 * kReach));
    double cut = 0.0, laid = 0.0;
    for (arma::uword ix = 0; ix < top.n_rows; ++ix) {
      const double rise = s.drift(ix, iy) * 1e4;
      laid += rise;
      cut += rise - (s.top(ix, iy) - top(ix, iy)) * 1e4;
    }
    all += volume;
    worstCut = std::max(worstCut, apart(cut, volume));
    worstLaid = std::max(worstLaid, apart(laid, volume));
  }
  std::printf("volume by hand %.6f m³, rate up to %.4f m³ per m and year\n",
              all, greatest);
  test::atMost("volume wanted against that by hand, part",
               apart(r.wanted, all), 1e-12);
  test::atMost("volume taken against that wanted, part",
               apart(r.taken[0], r.wanted), 1e-12);
  test::atMost("volume laid against that wanted, part",
               apart(r.laid[0], r.wanted), 1e-12);
  test::atMost("greatest rate, part", apart(r.greatest, greatest), 1e-12);
  test::atMost("cut in each row, largest error, part", worstCut, 1e-12);
  test::atMost("deposit in each row, largest error, part", worstLaid, 1e-12);
  test::atMost("length of the bars, error, m",
               std::fabs(r.bars - 100.0 * rows), 1e-9);
}

/// The shoreface moves down to 13.5 m, and the points are farther apart than
/// the rows: some have one row and some have two
void amountShared() {
  const int rows = 31;
  Scene s = barScene(unevenLagoon(rows), 100.0);
  const OverwashReport r = wash(s, kYears);
  const double width = std::pow(
      kBarDepth / deanFactor(settlingSpeed(kSand, 0.0)), 1.5);
  const double length = 100.0 * (rows - 1);
  const int pieces =
      2 * static_cast<int>(std::lround(0.5 * length / (width / 9.0)));
  const double spacing = length / pieces;
  // A point stands for the rows that are nearest to it
  std::vector<double> part(pieces + 1, 0.0), room(pieces + 1, 0.0);
  for (int iy = 0; iy < rows; ++iy) {
    const int p = static_cast<int>(std::lround(100.0 * iy / spacing));
    part[p] += 100.0;
    room[p] += roomByHand(lagoonOfRow(iy)) * 100.0;
  }
  double all = 0.0;
  for (int p = 0; p <= pieces; ++p)
    if (part[p] > 0.0)
      all += part[p] * volumeByHand(room[p] / part[p], 1.0, kYears);
  std::printf("points every %.2f m, volume by hand %.6f m³\n", spacing, all);
  test::atMost("volume wanted against that by hand, part",
               apart(r.wanted, all), 1e-12);
  test::atMost("volume taken, part", apart(r.taken[0], r.wanted), 1e-12);
  test::atMost("volume laid, part", apart(r.laid[0], r.wanted), 1e-12);
  test::atMost("length of the bars, error, m",
               std::fabs(r.bars - 100.0 * rows), 1e-9);
}

/// A straight bar gives the same volume in all its rows, those at the edges
/// of the grid included. The cells are smaller than the distance of the
/// points, so that points have different numbers of rows.
void evenEdges() {
  for (const double cellside : {50.0, 25.0}) {
    const Grid top = straightBar(cellside, 3000.0, BarShape());
    Scene s = barScene(top, cellside);
    const OverwashReport r = wash(s, kYears);
    const int rows = static_cast<int>(top.n_cols);
    const double mean = r.wanted / rows;
    double worstCut = 0.0, worstLaid = 0.0;
    for (int iy = 0; iy < rows; ++iy) {
      double cut = 0.0, laid = 0.0;
      for (arma::uword ix = 0; ix < top.n_rows; ++ix) {
        laid += s.drift(ix, iy);
        cut += s.drift(ix, iy) - (s.top(ix, iy) - top(ix, iy));
      }
      const double area = cellside * cellside;
      worstCut = std::max(worstCut, apart(cut * area, mean));
      worstLaid = std::max(worstLaid, apart(laid * area, mean));
    }
    std::printf("cells of %g m: %.6f m³ in each of %d rows\n", cellside, mean,
                rows);
    CHECK(mean > 0.0);
    test::atMost("cut in each row, largest difference, part", worstCut,
                 1e-12);
    test::atMost("deposit in each row, largest difference, part", worstLaid,
                 1e-12);
    test::atMost("length of the bars, error, m",
                 std::fabs(r.bars - cellside * rows), 1e-9);
  }
}

/// The shore lies 5 m past the node at 2100 m, so this node is closer to the
/// coast than a quarter of a cell. In a bar of 100 m it is the only land and
/// has room; in one of 150 m the node behind it is land too, and it has none
void lastLand() {
  const double lagoon = BarShape().lagoon;
  const double s = 5.0 + coastBeforeShore();
  const double far = (kCrest + lagoon) * ((kReach - 200.0 - s) / 100.0 + 0.5);
  for (const bool only : {true, false}) {
    BarShape shape;
    shape.width = only ? 100.0 : 150.0;
    const Grid top = straightBar(100.0, 3000.0, shape, 2105.0);
    Scene scene = barScene(top, 100.0);
    scene.settings.active_depth = 9.0;
    const OverwashReport r = wash(scene, kYears);
    const double room =
        100.0 * (far + (only ? kCrest * s / 100.0 + kCrest + lagoon : kCrest));
    std::printf("bar of %g m: room by hand %.3f m², deposit on the front node "
                "%.4f m\n", shape.width, room, scene.drift(21, 15));
    test::atMost("volume against that by hand, part",
                 apart(r.wanted / r.bars, volumeByHand(room, 1.0, kYears)),
                 1e-12);
    CHECK((scene.drift(21, 15) > 0.0) == only);
  }
}

void limit() {
  BarShape shape;
  shape.lagoon = 8.0;
  Scene s = barScene(straightBar(100.0, 3000.0, shape), 100.0);
  s.settings.active_depth = 9.0;
  const double room = roomByHand(shape.lagoon);
  std::printf("missing volume %.1f m², the greatest rate is reached at "
              "%.0f m²\n", room, 2.0 * kReach);
  CHECK(room > 2.0 * kReach);
  // The rate also follows from the volume, V = R (1 - exp(-q t / R))
  const OverwashReport r = wash(s, kYears);
  test::atMost("greatest rate against 5 m³ per m and year, part",
               apart(r.greatest, kRate), 1e-12);
  const double rate = -room * std::log1p(-r.wanted / (r.bars * room)) / kYears;
  test::atMost("rate from the volume of the pass, part", apart(rate, kRate),
               1e-12);
}

/// Sea floors that begin 1 m deep and then fall far less than Dean's profile:
/// its smallest advance would take many times the volume
void flatBed() {
  for (const double slope : {0.002, 0.001}) {
    Grid top = straightBar(100.0, 3000.0, BarShape());
    for (arma::uword iy = 0; iy < top.n_cols; ++iy)
      for (arma::uword ix = 0; ix < top.n_rows; ++ix) {
        const double seaward = ix * 100.0 - kShore;
        if (seaward > 0.0) top(ix, iy) = -1.0 - slope * seaward;
      }
    Scene s = barScene(top, 100.0);
    const OverwashReport r = wash(s, kYears);
    std::printf("slope of 1:%.0f, %.1f m³ per m\n", 1.0 / slope,
                r.wanted / r.bars);
    CHECK(r.wanted > 0.0);
    test::atMost("volume taken against that wanted, part",
                 apart(r.taken[0], r.wanted), 1e-12);
    test::atMost("volume laid against that wanted, part",
                 apart(r.laid[0], r.wanted), 1e-12);
  }
}

// Bars over 300 years ----------------------------------------------------

/// The bar in one row or section across it
struct Section {
  double width = 0;    // of all its land, m
  int pieces = 0;      // of land with water on both sides
};

/// Measures the land between two places on a line across the bar, whose
/// heights against the sea level are given every `step` metres. The ends of
/// the land lie where the height passes the contour of the coast.
Section measure(const std::vector<double>& z, double step) {
  Section section;
  for (std::size_t i = 1; i < z.size(); ++i) {
    const bool a = z[i - 1] > kLand, b = z[i] > kLand;
    if (a && b) section.width += step;
    if (a == b) continue;
    const double part = (kLand - z[i - 1]) / (z[i] - z[i - 1]);
    section.width += step * (b ? 1.0 - part : part);
    section.pieces += b;
  }
  return section;
}

struct Widths {
  double least = std::numeric_limits<double>::infinity(), most = 0, sum = 0;
  int sections = 0, standing = 0, whole = 0;
  void add(const Section& s) {
    ++sections;
    standing += s.pieces > 0;
    whole += s.pieces == 1;
    least = std::min(least, s.width);
    most = std::max(most, s.width);
    sum += s.width;
  }
  double mean() const { return sum / sections; }
};

/// All rows of the straight bar
Widths rowsOf(const Scene& s) {
  const double dx = s.settings.cellside;
  // From the middle of the lagoon on
  const int from = static_cast<int>(1200.0 / dx);
  Widths widths;
  for (arma::uword iy = 0; iy < s.top.n_cols; ++iy) {
    std::vector<double> z;
    for (arma::uword ix = from; ix < s.top.n_rows; ++ix)
      z.push_back(s.top(ix, iy) - s.settings.sea_level);
    widths.add(measure(z, dx));
  }
  return widths;
}

/// Passes in a sea that rises by `rise` m a year, 300 years unless told
/// otherwise. Returns the greatest height above the highest allowed top of a
/// bar.
double runPasses(Scene& s, double rise, int passes = 30) {
  double over = -std::numeric_limits<double>::infinity();
  const Grid start = s.top;
  for (int pass = 0; pass < passes; ++pass) {
    s.settings.sea_level = rise * kYears * (pass + 1);
    wash(s, kYears);
    for (arma::uword i = 0; i < s.top.n_elem; ++i)
      if (s.top[i] != start[i] && start[i] < kMainland)
        over = std::max(over, s.top[i] - s.settings.sea_level - kCrest);
  }
  return over;
}

void still(double cellside) {
  for (const double lagoon : {2.0, 4.0}) {
    for (const double width : {100.0, 150.0}) {
      BarShape shape;
      shape.lagoon = lagoon;
      shape.width = width;
      Scene s = barScene(straightBar(cellside, 3000.0, shape), cellside);
      const double over = runPasses(s, 0.0);
      const Widths w = rowsOf(s);
      std::printf("lagoon %g m, bar %g m, cells of %g m: %.1f to %.1f m "
                  "wide at the end, mean %.1f m, %.0f m³ per m washed over\n",
                  lagoon, width, cellside, w.least, w.most, w.mean(),
                  s.taken[0] / (3000.0 + cellside));
      CHECK_THAT(w.whole == w.sections, "one bar in every row");
      test::near("least width, m", w.least, 185.0, 45.0);
      test::near("greatest width, m", w.most, 185.0, 45.0);
      test::atMost("highest node above the top allowed, m", over, 1e-12);
      printHash("state", s);
    }
  }
}
void still100() { still(100.0); }
void still50() { still(50.0); }
void still25() { still(25.0); }

const double kRise = 0.003;   // of the sea, m a year

void rising(double cellside) {
  Scene s = barScene(straightBar(cellside, 3000.0, BarShape()), cellside);
  const double over = runPasses(s, kRise);
  const Widths w = rowsOf(s);
  std::printf("cells of %g m: %.1f to %.1f m wide at the end, mean %.1f m\n",
              cellside, w.least, w.most, w.mean());
  CHECK_THAT(w.whole == w.sections, "the bar stands in every row");
  test::near("least width, m", w.least, 175.0, 55.0);
  test::near("greatest width, m", w.most, 175.0, 55.0);
  std::printf("highest node above the top allowed: %.3g m\n", over);
  printHash("state", s);
}
void rising100() { rising(100.0); }
void rising50() { rising(50.0); }

/// A bar in cells of 100 m stands wherever its shore lies between two nodes
void shorePlaces() {
  int runs = 0, good = 0;
  for (const double lagoon : {2.0, 4.0}) {
    for (const double width : {100.0, 150.0}) {
      Widths all;
      for (int place = 0; place < 20; ++place) {
        BarShape shape;
        shape.lagoon = lagoon;
        shape.width = width;
        const double past = 1.0 + 5.0 * place;
        Scene s = barScene(straightBar(100.0, 3000.0, shape, 2100.0 + past),
                           100.0);
        runPasses(s, 0.0);
        const Widths w = rowsOf(s);
        ++runs;
        good += w.whole == w.sections;
        if (w.whole != w.sections)
          std::printf("shore %g m past a node: one bar in %d of %d rows\n",
                      past, w.whole, w.sections);
        all.least = std::min(all.least, w.least);
        all.most = std::max(all.most, w.most);
      }
      std::printf("lagoon %g m, bar %g m, 20 places: rows of %.1f to %.1f m\n",
                  lagoon, width, all.least, all.most);
    }
  }
  std::printf("one bar in every row in %d of %d runs\n", good, runs);
  CHECK_THAT(good == runs, "one bar in every row of every run");
}

/// Place of the front of the bar in a row, m: where its land ends toward the
/// sea
double frontOf(const Scene& s, int iy) {
  const auto height = [&](int ix) {
    return s.top(ix, iy) - s.settings.sea_level;
  };
  int ix = static_cast<int>(s.top.n_rows) - 2;
  while (ix > 0 && !(height(ix) > kLand)) --ix;
  const double part =
      (kLand - height(ix)) / (height(ix + 1) - height(ix));
  return (ix + part) * s.settings.cellside;
}

/// Way of the front of every row toward the land, m
struct Ways {
  double least = std::numeric_limits<double>::infinity(), most = -least;
  double mean = 0;
};

std::vector<double> frontsOf(const Scene& s) {
  std::vector<double> fronts(s.top.n_cols);
  for (std::size_t iy = 0; iy < fronts.size(); ++iy)
    fronts[iy] = frontOf(s, static_cast<int>(iy));
  return fronts;
}

Ways waysFrom(const std::vector<double>& start, const Scene& s) {
  const std::vector<double> now = frontsOf(s);
  Ways ways;
  for (std::size_t iy = 0; iy < now.size(); ++iy) {
    const double way = start[iy] - now[iy];
    ways.least = std::min(ways.least, way);
    ways.most = std::max(ways.most, way);
    ways.mean += way / now.size();
  }
  return ways;
}

const int kLongRun = 120;   // passes, 1200 years

/// Bar in front of a lagoon of 4 m, its shore `past` m seaward of a node
Scene movingBar(double cellside, double past) {
  BarShape shape;
  shape.lagoon = 4.0;
  return barScene(straightBar(cellside, 3000.0, shape, 2100.0 + past),
                  cellside);
}

void printMove(double cellside, double past, const Ways& ways,
               const Widths& w) {
  std::printf("cells of %g m, shore %g m past a node: moved %.1f to %.1f m, "
              "mean %.1f m; %.1f to %.1f m wide; one bar in %d of %d rows\n",
              cellside, past, ways.least, ways.most, ways.mean, w.least,
              w.most, w.whole, w.sections);
}

/// The bar follows a rising sea for 1200 years, moved by the overwash alone.
/// In small cells it can break up, since nothing evens out the coast; there
/// the values are printed and not checked.
void moves(double cellside, bool checked = true) {
  for (const double past : {5.0, 30.0, 80.0}) {
    Scene s = movingBar(cellside, past);
    const std::vector<double> start = frontsOf(s);
    runPasses(s, kRise, kLongRun);
    const Ways ways = waysFrom(start, s);
    const Widths w = rowsOf(s);
    printMove(cellside, past, ways, w);
    if (checked) {
      test::near("least way of the front, m", ways.least, 210.0, 110.0);
      test::near("greatest way of the front, m", ways.most, 210.0, 110.0);
      CHECK_THAT(w.whole == w.sections, "the bar stands in every row");
    }
    printHash("state", s);
  }
}
void moves100() { moves(100.0); }
void moves50() { moves(50.0); }
void moves25() { moves(25.0, false); }

/// The same with the drift after the overwash of every pass. The waves come
/// straight onto the bar, or half of the time each from both sides of that.
void movesWithDrift(double cellside, double past, double aside) {
  Scene s = movingBar(cellside, past);
  if (aside > 0.0)
    s.conditions = {
        wavesFrom(90.0 - aside, kHeight, kPeriod, 0.5 * kShare),
        wavesFrom(90.0 + aside, kHeight, kPeriod, 0.5 * kShare)};
  const std::vector<double> start = frontsOf(s);
  int passes = 0, rows = 0, most = 0, last = 0;   // without exactly one bar
  for (int i = 1; i <= kLongRun; ++i) {
    s.settings.sea_level = kRise * kYears * i;
    wash(s, kYears);
    if (!pass(s, kYears)) return;
    const Widths w = rowsOf(s);
    const int broken = w.sections - w.whole;
    if (broken == 0) continue;
    ++passes;
    rows += broken;
    most = std::max(most, broken);
    last = i;
  }
  const Ways ways = waysFrom(start, s);
  const Widths w = rowsOf(s);
  std::printf("waves from %g° to the side\n", aside);
  printMove(cellside, past, ways, w);
  std::printf("rows without exactly one bar during the run: %d in %d of %d "
              "passes, at most %d at a time", rows, passes, kLongRun, most);
  if (passes > 0) std::printf(", last in year %g", last * kYears);
  std::printf("\n");
  test::near("least way of the front, m", ways.least, 200.0, 120.0);
  test::near("greatest way of the front, m", ways.most, 200.0, 120.0);
  CHECK_THAT(w.whole == w.sections, "one bar in every row at the end");
  printHash("state", s);
}

const double kAside = 20.0;   // of the waves from both sides, degrees

void driftMoves(double cellside, double aside) {
  const std::vector<double> places =
      cellside == 100.0  ? std::vector<double>{5.0, 30.0, 80.0}
      : cellside == 50.0 ? std::vector<double>{5.0, 15.0, 30.0}
                         : std::vector<double>{5.0, 12.0, 20.0};
  for (const double past : places) movesWithDrift(cellside, past, aside);
}
void driftMoves100() { driftMoves(100.0, 0.0); }
void driftMoves50() { driftMoves(50.0, 0.0); }
void driftMoves25() { driftMoves(25.0, 0.0); }
void driftMovesSides100() { driftMoves(100.0, kAside); }
void driftMovesSides50() { driftMoves(50.0, kAside); }
void driftMovesSides25() { driftMoves(25.0, kAside); }

void withoutOverwash() {
  for (const double cellside : {100.0, 50.0}) {
    Scene s = barScene(straightBar(cellside, 3000.0, BarShape()), cellside);
    s.settings.sea_level = kRise * 300.0;
    const Widths w = rowsOf(s);
    std::printf("cells of %g m, without overwash:\n", cellside);
    test::atMost("rows with land left of the bar", w.standing, 0);
  }
}

// Where there is no overwash ---------------------------------------------

/// Runs passes that must change nothing at all
void nothing(Scene& s, const char* what) {
  s.drift.zeros(s.top.n_rows, s.top.n_cols);
  const std::string before = bytes(s);
  for (int pass = 0; pass < 3; ++pass) {
    const OverwashReport r = wash(s, kYears);
    CHECK_THAT(r.wanted == 0.0 && r.bars == 0.0 && r.greatest == 0.0 &&
                   r.taken[0] == 0.0, "the report says that nothing moved");
  }
  const bool same = bytes(s) == before;
  std::printf("%s: %s\n", what, same ? "same bytes" : "changed");
  CHECK_THAT(same, "nothing changes");
}

void noBar() {
  for (const double cellside : {100.0, 50.0}) {
    Grid mainland = straightBar(cellside, 3000.0, BarShape());
    for (arma::uword iy = 0; iy < mainland.n_cols; ++iy)
      for (arma::uword ix = 0; ix < mainland.n_rows; ++ix)
        if (ix * cellside <= kShore) mainland(ix, iy) = 0.0;
    Scene s = barScene(mainland, cellside);
    nothing(s, "mainland");
    BarShape wide;
    wide.width = 500.0;
    Scene t = barScene(straightBar(cellside, 3000.0, wide), cellside);
    nothing(t, "bar of 500 m");
  }
}

/// A lagoon that is joined to the sea by a gap in the bar: its shores are
/// coasts too
void lagoonSide() {
  const double dx = 50.0, length = 8000.0;
  Grid top = straightBar(dx, length, BarShape());
  for (int iy = 0; iy < static_cast<int>(top.n_cols); ++iy)
    if (std::fabs(iy * dx - 0.5 * length) < 400.0)
      for (double& z : top.col(iy))
        if (z == 0.0) z = -3.0;
  Scene s = barScene(top, dx);
  CoastSettings coast;
  coast.cellside = coast.spacing = dx;
  coast.level = kLand;
  coast.smoothing = 2.0 * dx;
  coast.least_length = 6.0 * dx;
  coast.open_side[0] = coast.open_side[2] = coast.open_side[3] = false;
  std::vector<CoastLine> lines;
  CoastFinder().find(top, coast, lines);
  int inside = 0;
  for (const CoastLine& line : lines)
    for (const Point& p : line.points)
      inside += std::fabs(p.x - (kShore - 150.0)) < dx;
  std::printf("%d points of the coast on the lagoon side of the bar\n",
              inside);
  CHECK(inside > 50);
  const OverwashReport r = wash(s, kYears);
  CHECK(r.wanted > 0.0);
  // Rows more than 1 km from the gap: cut only on the beach toward the sea.
  // In the lagoon beyond the reach of the waves nothing changes at all
  double cut = 0.0, beyond = 0.0;
  for (int iy = 0; iy < static_cast<int>(top.n_cols); ++iy)
    for (int ix = 0; ix < static_cast<int>(top.n_rows); ++ix) {
      const double x = ix * dx - kShore;
      const double change = s.top(ix, iy) - top(ix, iy);
      if (std::fabs(iy * dx - 0.5 * length) > 1400.0 && x < -1.5 * dx)
        cut = std::max(cut, s.drift(ix, iy) - change);
      if (x < -kReach - 2.0 * dx) beyond = std::max(beyond, std::fabs(change));
    }
  test::atMost("cut on the lagoon side, m", cut, 1e-12);
  test::atMost("change beyond the reach of the waves, m", beyond, 0.0);
}

void lee() {
  // Waves from the land, waves along the coast, and none at all
  for (const double azimuth : {270.0, 180.0}) {
    Scene s = barScene(straightBar(100.0, 3000.0, BarShape()), 100.0);
    s.conditions = {wavesFrom(azimuth, kHeight, kPeriod, kShare)};
    nothing(s, azimuth > 200.0 ? "waves from the land"
                               : "waves along the coast");
  }
  Scene calm = barScene(straightBar(100.0, 3000.0, BarShape()), 100.0);
  calm.conditions = {wavesFrom(90.0, 0.0, kPeriod, kShare)};
  nothing(calm, "no waves");

  // An island of 4 km before the middle of a bar of 10 km. Nodes up to 1.5
  // (200 m + a cell) from the last point that waves reach can still change
  const double dx = 100.0, length = 10000.0;
  Grid top = straightBar(dx, length, BarShape());
  for (int iy = 0; iy < static_cast<int>(top.n_cols); ++iy)
    for (int ix = 0; ix < static_cast<int>(top.n_rows); ++ix)
      if (std::fabs(iy * dx - 0.5 * length) <= 2000.0 &&
          std::fabs(ix * dx - 4000.0) <= 300.0)
        top(ix, iy) = 5.0;
  Scene s = barScene(top, dx);
  const OverwashReport r = wash(s, kYears);
  double behind = 0.0, open = std::numeric_limits<double>::infinity();
  for (int iy = 0; iy < static_cast<int>(top.n_cols); ++iy) {
    double change = 0.0;
    for (int ix = 0; ix * dx < kShore + 500.0; ++ix)
      change = std::max(change, std::fabs(s.top(ix, iy) - top(ix, iy)));
    const double y = std::fabs(iy * dx - 0.5 * length);
    if (y < 1500.0) behind = std::max(behind, change);
    if (y > 2500.0) open = std::min(open, change);
  }
  std::printf("bars along %.0f of %.0f m\n", r.bars, length);
  test::atMost("largest change of the bar behind the island, m", behind, 0.0);
  std::printf("least change of a row beside it: %.3g m\n", open);
  CHECK(open > 0.0);
}

/// The place in the grid whose bed counts for a place outside it: where a
/// straight way in the direction of the nearer end of an open coast first
/// meets an edge, forward or backward, or else the nearest place
Point placeThatCounts(const Point& p, double right, double upper,
                      const CoastLine* line) {
  if (p.x >= 0.0 && p.y >= 0.0 && p.x <= right && p.y <= upper) return p;
  const Point nearest(std::min(std::max(p.x, 0.0), right),
                      std::min(std::max(p.y, 0.0), upper));
  if (!line || line->closed || line->size() < 4) return nearest;
  const std::vector<Point>& c = line->points;
  const std::size_t n = c.size();
  const bool first = std::hypot(p.x - c[0].x, p.y - c[0].y) <=
                     std::hypot(p.x - c[n - 1].x, p.y - c[n - 1].y);
  const Point way = first ? c[0] - c[3] : c[n - 1] - c[n - 4];
  double least = std::numeric_limits<double>::infinity();
  Point found = nearest;
  const auto consider = [&](double t, const Point& q) {
    if (!(std::fabs(t) < least) || q.x < 0.0 || q.y < 0.0 || q.x > right ||
        q.y > upper)
      return;
    least = std::fabs(t);
    found = q;
  };
  for (const double x : {0.0, right}) {
    const double t = (x - p.x) / way.x;
    consider(t, Point(x, p.y + way.y * t));
  }
  for (const double y : {0.0, upper}) {
    const double t = (y - p.y) / way.y;
    consider(t, Point(p.x + way.x * t, y));
  }
  return found;
}

/// Ways that leave the grid against a search of every half cell: without a
/// coast, and with open coasts in all directions
void leeEdges() {
  Grid top(60, 50);
  top.fill(-5.0);
  for (int k = 0; k <= 6; ++k) {
    top(30 + k, 0) = 1.0;     // land that goes on beyond the south
    top(59, 20 + k) = 1.0;    // and beyond the east
  }
  LeeFinder finder;
  finder.set(top, 10.0, -0.1);
  for (const bool coast : {false, true}) {
    int wrong = 0, land = 0, beyond = 0, moved = 0;
    for (int k = 0; k < 20000; ++k) {
      const double a = 0.7236 * k;
      const Point p(5.9 * ((k * 37) % 100), 4.9 * ((k * 61) % 100));
      const Point u(std::cos(a), std::sin(a));
      // Four points through a place in the grid, bent in the middle
      CoastLine line;
      const double b = 1.1931 * k, c = b + 0.8 * std::sin(0.377 * k);
      const Point middle(5.9 * ((k * 53) % 100), 4.9 * ((k * 29) % 100));
      const Point one(std::cos(b), std::sin(b)), two(std::cos(c), std::sin(c));
      line.points = {middle - one * 200.0, middle - one * 70.0,
                     middle + two * 70.0, middle + two * 200.0};
      const CoastLine* given = coast ? &line : nullptr;
      bool inside = false, found = false, byNearest = false;
      for (int j = 0; 30.0 + 5.0 * j <= 600.0; ++j) {
        const Point q = p + u * (30.0 + 5.0 * j);
        byNearest = byNearest || bedAt(top, 10.0, q) > -0.1;
        if (!(bedAt(top, 10.0, placeThatCounts(q, 590.0, 490.0, given)) >
              -0.1))
          continue;
        found = true;
        inside =
            inside || (q.x >= 0 && q.y >= 0 && q.x <= 590 && q.y <= 490);
      }
      land += found;
      beyond += found && !inside;
      moved += found != byNearest;
      wrong += found != finder.behindLand(p, u, 30.0, 600.0, given);
    }
    std::printf("%s: %d ways meet land, %d of them only outside the grid; "
                "the coast decides on %d\n",
                coast ? "open coasts" : "no coast", land, beyond, moved);
    CHECK(beyond > 1000 && (moved > 1000) == coast);
    test::atMost("ways that differ from a full search", wrong, 0);
  }
}

struct CoastPlace {
  Point place;
  bool reached = false;   // by the waves of any condition
};

/// The points of all coasts, found as the drift and the overwash find them
std::vector<CoastPlace> coastPlaces(const Scene& s) {
  const double dx = s.settings.cellside;
  const MovingShoreface moving =
      movingShoreface(s.conditions, s.settings.diameter, s.settings.settling,
                      s.settings.active_depth);
  std::vector<Point> travel(s.conditions.size());
  CoastSettings coast;
  coast.cellside = dx;
  coast.level = -kCoastDepth;
  coast.spacing = std::max(dx, moving.width / kPointsPerWidth);
  coast.smoothing = std::max(kSmoothCells * dx, kSmoothPart * moving.width);
  coast.least_length = kLeastLine * dx;
  for (bool& side : coast.open_side) side = false;
  for (std::size_t c = 0; c < travel.size(); ++c) {
    waveDirection(s.conditions[c].azimuth, travel[c].x, travel[c].y);
    if (travel[c].x > 0.0) coast.open_side[0] = true;
    if (travel[c].x < 0.0) coast.open_side[1] = true;
    if (travel[c].y > 0.0) coast.open_side[2] = true;
    if (travel[c].y < 0.0) coast.open_side[3] = true;
  }
  std::vector<CoastLine> lines;
  CoastFinder().find(s.top, coast, lines);
  LeeFinder finder;
  finder.set(s.top, dx, -kLeeDepth);
  const double farthest = dx * std::max(s.top.n_rows, s.top.n_cols);
  std::vector<CoastPlace> places;
  for (const CoastLine& line : lines) {
    for (int i = 0; i < line.size(); ++i) {
      const Point& normal = line.normals[i];
      CoastPlace one;
      one.place = line.points[i];
      for (const Point& t : travel)
        one.reached =
            one.reached ||
            (t.x * normal.x + t.y * normal.y < 0.0 &&
             !finder.behindLand(one.place + normal * (kLeeFront * dx), -t,
                                kLeeNearest * dx, farthest, &line));
      places.push_back(one);
    }
  }
  return places;
}

/// A bar and its lagoon run from edge to edge. Waves that come in obliquely
/// do not reach the mainland behind them through the edges of the grid.
void lagoonEdges() {
  const double middle = kShore - BarShape().width - 0.5 * kLagoon;
  for (const double cellside : {100.0, 50.0}) {
    for (const double aside : {20.0, 35.0}) {
      const Grid top = straightBar(cellside, 3000.0, BarShape());
      Scene s = barScene(top, cellside);
      s.conditions = {
          wavesFrom(90.0 - aside, kHeight, kPeriod, 0.5 * kShare),
          wavesFrom(90.0 + aside, kHeight, kPeriod, 0.5 * kShare)};
      int points = 0, lit = 0, onBar = 0;
      for (const CoastPlace& one : coastPlaces(s)) {
        const bool mainland = one.place.x < middle;
        points += mainland;
        (mainland ? lit : onBar) += one.reached;
      }
      std::printf("cells of %g m, waves from %g° to both sides: %d points on "
                  "the mainland, waves reach %d points of the bar\n",
                  cellside, aside, points, onBar);
      CHECK(points > 0 && onBar > 0);
      test::atMost("points of the mainland that waves reach", lit, 0);

      if (!pass(s, kYears)) return;
      double change = 0.0;
      for (int iy = 0; iy < static_cast<int>(top.n_cols); ++iy)
        for (int ix = 0; ix * cellside < middle; ++ix)
          change = std::max(change, std::fabs(s.top(ix, iy) - top(ix, iy)));
      test::atMost("largest change of the mainland by the drift, m", change,
                   0.0);
    }
  }
}

/// The same for a coast at an angle to the grid. The bar meets the edges
/// elsewhere than the mainland does, so close to the edges waves may reach
/// the mainland. The top of the bar lies above the sea: in cells of 100 m a
/// bar this thin whose top is at the sea level lets oblique waves through.
void lagoonOblique() {
  const double side = 10000.0;
  const double shore = 800.0;   // of the bar, from the middle of the grid
  const double middle = shore - BarShape().width - 0.5 * kLagoon;
  const double near = BarShape().width + kLagoon;
  const double crest = 0.5;     // of the bar, above the sea, m
  for (const double cellside : {100.0, 50.0}) {
    for (const double turn : {30.0, 45.0}) {
      const double angle = turn * std::acos(-1.0) / 180.0;
      const auto seaward = [&](double x, double y) {
        return (x - 0.5 * side) * std::cos(angle) +
               (y - 0.5 * side) * std::sin(angle);
      };
      const int n = static_cast<int>(std::lround(side / cellside)) + 1;
      Grid top(n, n);
      for (int iy = 0; iy < n; ++iy)
        for (int ix = 0; ix < n; ++ix) {
          const double off = seaward(ix * cellside, iy * cellside) - shore;
          const bool bar = off <= 0.0 && off >= -BarShape().width;
          top(ix, iy) = bar ? crest : barProfile(off, BarShape());
        }
      for (const double aside : {20.0, 35.0}) {
        Scene s = barScene(top, cellside);
        s.conditions = {
            wavesFrom(90.0 - turn - aside, kHeight, kPeriod, 0.5 * kShare),
            wavesFrom(90.0 - turn + aside, kHeight, kPeriod, 0.5 * kShare)};
        int points = 0, lit = 0, litNear = 0, onBar = 0;
        double farthest = 0.0;   // from the edges, of a point with waves
        for (const CoastPlace& one : coastPlaces(s)) {
          const Point& p = one.place;
          if (seaward(p.x, p.y) > middle) {
            onBar += one.reached;
            continue;
          }
          const double edge =
              std::min({p.x, p.y, side - p.x, side - p.y});
          if (edge >= near) ++points;
          if (!one.reached) continue;
          (edge >= near ? lit : litNear) += 1;
          farthest = std::max(farthest, edge);
        }
        std::printf("cells of %g m, coast at %g°, waves from %g° to both "
                    "sides: %d points away from the edges; waves reach %d "
                    "points nearer to them, up to %.0f m away, and %d of the "
                    "bar\n", cellside, turn, aside, points, litNear, farthest,
                    onBar);
        CHECK(points > 0 && onBar > 0);
        test::atMost("points away from the edges that waves reach", lit, 0);
      }
    }
  }
}

/// Waves from the sea, from the land and oblique: the parts of the flux
void exposure() {
  Scene s = barScene(straightBar(100.0, 3000.0, BarShape()), 100.0);
  s.settings.active_depth = 9.0;
  s.conditions = {wavesFrom(90.0, 1.5, 9.0, 0.1),
                  wavesFrom(270.0, 2.0, 8.0, 0.05),
                  wavesFrom(60.0, 1.0, 6.0, 0.2)};
  const double sea = 0.1 * 1.5 * 1.5 * 9.0 + 0.2 * 1.0 * 6.0;
  const double land = 0.05 * 2.0 * 2.0 * 8.0;
  const double part = sea / (sea + land);
  const OverwashReport r = wash(s, kYears);
  const double room = roomByHand(BarShape().lagoon);
  std::printf("%.4f of the energy flux comes from the sea\n", part);
  test::atMost("rate, error, part",
               apart(r.greatest, kRate * part * room / (2.0 * kReach)), 1e-12);
  test::atMost("volume, error, part",
               apart(r.wanted / r.bars, volumeByHand(room, part, kYears)),
               1e-12);
}

// Diagonal bar -----------------------------------------------------------

const double kDiagonalSide = 6000.0;

/// Bar at 45 degrees through a square; the sea lies in the north-east
Grid diagonalBar(double cellside) {
  const int n = static_cast<int>(std::lround(kDiagonalSide / cellside)) + 1;
  Grid top(n, n);
  for (int iy = 0; iy < n; ++iy)
    for (int ix = 0; ix < n; ++ix)
      top(ix, iy) = barProfile(
          ((ix + iy) * cellside - kDiagonalSide) * std::sqrt(0.5) - 30.0,
          BarShape());
  return top;
}

void diagonal() {
  const double dx = 50.0;
  const double half = 2500.0;   // of the bar, away from the edges, m
  Scene s = barScene(diagonalBar(dx), dx);
  s.conditions = {wavesFrom(45.0, kHeight, kPeriod, kShare)};
  Scene plain = barScene(straightBar(dx, 6000.0, BarShape()), dx);
  const OverwashReport straight = wash(plain, kYears);
  Scene first = s;
  const OverwashReport slanted = wash(first, kYears);
  double inner = 0.0;
  for (int iy = 0; iy < static_cast<int>(s.top.n_cols); ++iy)
    for (int ix = 0; ix < static_cast<int>(s.top.n_rows); ++ix)
      if (std::fabs((iy - ix) * dx * std::sqrt(0.5)) <= half)
        inner += first.drift(ix, iy) * dx * dx;
  // The nodes counted stand for this length: the rows across the bar lie
  // sqrt(1/2) cells apart
  const double step = dx * std::sqrt(0.5);
  inner /= (2.0 * std::floor(half / step) + 1.0) * step;
  const double wanted = straight.wanted / straight.bars;
  std::printf("first pass: straight %.2f m³ per m, diagonal %.2f m³ per m "
              "away from the edges and %.2f m³ per m of all\n",
              wanted, inner, slanted.wanted / slanted.bars);
  test::atMost("diagonal against straight, away from the edges, part",
               std::fabs(inner / wanted - 1.0), 0.15);
  test::atMost("diagonal against straight, whole coast, part",
               std::fabs(slanted.wanted / slanted.bars / wanted - 1.0), 0.15);

  runPasses(s, kRise);
  Widths w;
  const double fine = 0.1 * dx;
  for (double along = -half; along <= half; along += 0.5 * dx) {
    std::vector<double> z;
    for (double across = -900.0; across <= 1500.0; across += fine) {
      const Point p((0.5 * kDiagonalSide) + (across - along) * std::sqrt(0.5),
                    (0.5 * kDiagonalSide) + (across + along) * std::sqrt(0.5));
      z.push_back(bedAt(s.top, dx, p) - s.settings.sea_level);
    }
    w.add(measure(z, fine));
  }
  std::printf("after 300 years %.1f to %.1f m wide in %d sections, mean "
              "%.1f m\n", w.least, w.most, w.sections, w.mean());
  CHECK_THAT(w.standing == w.sections, "the bar stands in every section");
  CHECK_THAT(w.whole == w.sections, "the bar is one piece of land across");
  printHash("state", s);
}

// Grains and volumes -----------------------------------------------------

/// Mud, sand and gravel in another mix in each row. The points lie one cell
/// apart, so what a row lays comes from its own beach
void classes() {
  const int rows = 31;
  const Grid top = unevenLagoon(rows);
  Scene s = make(top, 100.0, {0.02e-3, kSand, 5e-3}, {0.2, 0.5, 0.3});
  s.settings.active_depth = 9.0;
  s.conditions = {eastWaves()};
  std::string error;
  const int nx = static_cast<int>(top.n_rows);
  CHECK(Strata::make(nx, rows, 3, 1, kActive, s.strata, error));
  s.strata.beginLayer();
  const auto shares = [](int iy, double* v) {
    v[0] = 0.10 + 0.005 * iy;
    v[2] = 0.60 - 0.015 * iy;
    v[1] = 1.0 - v[0] - v[2];
  };
  double v[3];
  for (int iy = 0; iy < rows; ++iy)
    for (int ix = 0; ix < nx; ++ix) {
      shares(iy, v);
      for (double& one : v) one *= kDeposits;
      s.strata.layDown(ix + static_cast<long>(iy) * nx, v);
    }
  s.strata.beginLayer();
  const auto held = [&](const Strata& strata, long node, double* sum) {
    std::fill_n(sum, 3, 0.0);
    double one[3];
    for (int layer = 1; layer <= strata.layers(); ++layer) {
      strata.volumes(node, layer, one);
      for (int k = 0; k < 3; ++k) sum[k] += one[k];
    }
  };
  const Strata before = s.strata;
  // Long enough that the front passes the nodes that are cut as well
  const OverwashReport r = wash(s, 3.0 * kYears);
  std::printf("taken: mud %.1f, sand %.1f, gravel %.1f m³\n", r.taken[0],
              r.taken[1], r.taken[2]);
  CHECK(r.taken[0] > 0.0 && r.taken[1] > 0.0 && r.taken[2] > 0.0);
  test::atMost("sand laid against sand cut, part",
               apart(r.laid[1], r.taken[1]), 1e-12);
  test::atMost("gravel laid against gravel cut, part",
               apart(r.laid[2], r.taken[2]), 1e-12);
  test::atMost("mud laid, m³", r.laid[0], 0.0);
  test::atMost("mud set free against mud cut, part",
               apart(r.freed[0], r.taken[0]), 1e-12);
  test::atMost("sand and gravel set free, m³", r.freed[1] + r.freed[2], 0.0);
  double waits[3] = {0.0, 0.0, 0.0};
  double off = 0.0;
  for (std::size_t i = 0; i < s.waiting.x.size(); ++i) {
    for (int k = 0; k < 3; ++k) waits[k] += s.waiting.volume[3 * i + k];
    off = std::max(off, std::fabs(s.waiting.x[i] - kShore - 5.0));
  }
  CHECK(s.waiting.x.size() == static_cast<std::size_t>(rows));
  test::atMost("mud that waits against mud cut, part",
               apart(waits[0], r.taken[0]), 1e-12);
  test::atMost("sand and gravel that wait, m³", waits[1] + waits[2], 0.0);
  test::atMost("places of the mud from the coast, m", off, 10.0);
  // Node by node: mud never grows, and the deposit has the mix of the row
  double mud = 0.0, mix = 0.0;
  int nodes = 0;
  for (int iy = 0; iy < rows; ++iy)
    for (int ix = 0; ix < nx; ++ix) {
      const long node = ix + static_cast<long>(iy) * nx;
      double now[3], then[3];
      held(s.strata, node, now);
      held(before, node, then);
      mud = std::max(mud, now[0] - then[0]);
      const double rise = s.drift[node];
      // Only nodes that were not cut as well
      if (!(rise > 0.0) || std::fabs(s.top[node] - top[node] - rise) > 1e-12)
        continue;
      ++nodes;
      shares(iy, v);
      for (int k = 1; k < 3; ++k)
        mix = std::max(mix, std::fabs(now[k] - then[k] -
                                      rise * v[k] / (v[1] + v[2])));
    }
  std::printf("%d nodes with a deposit alone\n", nodes);
  CHECK(nodes > 0);
  test::atMost("largest growth of mud at a node, m", mud, 1e-12);
  test::atMost("deposit against the mix of the cut, largest error, m", mix,
               1e-12);

  // Only mud: it is cut, and nothing is laid down
  Scene all = make(top, 100.0, {0.02e-3, kSand}, {1.0, 0.0});
  all.conditions = {eastWaves()};
  const OverwashReport only = wash(all, kYears);
  test::atMost("a coast of mud: laid, m³", sum(only.laid), 0.0);
  test::atMost("a coast of mud: set free against cut, part",
               apart(only.freed[0], only.taken[0]), 1e-12);
  CHECK(only.taken[0] > 0.0 && all.drift.max() == 0.0);
}

void rock() {
  const Grid top = straightBar(100.0, 3000.0, BarShape());
  Grid deposits(top.n_rows, top.n_cols);
  deposits.fill(0.25);
  Scene s = make(top, 100.0, {kSand}, {1.0}, 1, &deposits);
  s.conditions = {eastWaves()};
  double wanted = 0.0;
  for (int pass = 0; pass < 10; ++pass) wanted += wash(s, kYears).wanted;
  double lost = 0.0, below = 0.0, height = 0.0;
  int bare = 0;
  for (arma::uword i = 0; i < top.n_elem; ++i) {
    const double surface = top[i] - deposits[i];
    lost = std::max(lost, s.strata.rockLost(i));
    below = std::max(below, surface - s.top[i]);
    height = std::max(height, std::fabs(s.top[i] - surface -
                                        s.strata.deposits(i)));
    bare += s.strata.deposits(i) < 1e-9;
  }
  std::printf("%d nodes were cut down to the rock; %.0f of %.0f m³ found\n",
              bare, s.taken[0], wanted);
  CHECK(bare > 0);
  test::atMost("rock lost, m", lost, 0.0);
  test::atMost("bed below the rock, m", below, 1e-12);
  test::atMost("bed against rock and deposits, m", height, 1e-12);
}

/// Bar with bends, a lagoon of uneven depth and an uneven top. No part of it
/// lies under the coast contour at the begin: islands would begin their line
/// of points at another place in a mirrored grid
Grid bentBar(double cellside, double length) {
  Grid top = straightBar(cellside, length, BarShape());
  for (int iy = 0; iy < static_cast<int>(top.n_cols); ++iy) {
    const double y = iy * cellside;
    const double shore = kShore + 180.0 * std::sin(y / 900.0) +
                         60.0 * std::sin(y / 370.0 + 1.0);
    BarShape shape;
    shape.width = 170.0 + 40.0 * std::sin(y / 600.0);
    for (int ix = 0; ix < static_cast<int>(top.n_rows); ++ix) {
      const double x = ix * cellside;
      double z = barProfile(x - shore, shape);
      if (z == -shape.lagoon) z += 0.8 * std::sin(x / 310.0 + y / 530.0);
      if (z == 0.0) z = 0.3 + 0.3 * std::sin(x / 70.0 + y / 410.0);
      top(ix, iy) = z;
    }
  }
  return top;
}

/// Six types, two of them mud, on the bent bar
Scene bentScene(double length) {
  Scene s = make(bentBar(50.0, length), 50.0, {0.02e-3, 0.2e-3, 1e-3},
                 {0.1, 0.1, 0.3, 0.2, 0.1, 0.2}, 2);
  s.conditions = {wavesFrom(100.0, kHeight, kPeriod, kShare),
                  wavesFrom(60.0, 1.0, 7.0, 0.2)};
  return s;
}

void volume() {
  Scene s = bentScene(6000.0);
  const Strata before = s.strata;
  const Grid start = s.top;
  std::vector<double> freed(6, 0.0);
  for (int pass = 0; pass < 5; ++pass) {
    s.settings.sea_level = 0.03 * pass;
    const OverwashReport r = wash(s, kYears);
    for (int t = 0; t < 6; ++t) freed[t] += r.freed[t];
  }
  const double area = 2500.0;
  const double moved = sum(s.taken);
  double worst = 0.0, reported = 0.0, bed = 0.0;
  std::vector<double> now(6), then(6);
  std::vector<double> gained(6, 0.0);
  for (long node = 0; node < static_cast<long>(s.top.n_elem); ++node) {
    double all = 0.0;
    for (int layer = 1; layer <= s.strata.layers(); ++layer) {
      s.strata.volumes(node, layer, now.data());
      before.volumes(node, layer, then.data());
      for (int t = 0; t < 6; ++t) {
        gained[t] += (now[t] - then[t]) * area;
        all += now[t] - then[t];
      }
    }
    bed = std::max(bed, std::fabs(s.top[node] - start[node] - all));
  }
  for (int t = 0; t < 6; ++t) {
    double waits = 0.0;
    for (std::size_t i = t; i < s.waiting.volume.size(); i += 6)
      waits += s.waiting.volume[i];
    worst = std::max(worst, std::fabs(gained[t] + waits));
    reported = std::max(reported,
                        std::fabs(s.taken[t] - s.laid[t] - freed[t]));
  }
  std::printf("%.0f m³ were moved\n", moved);
  CHECK(moved > 0.0);
  test::atMost("largest error of a type in the layers, part of moved",
               worst / moved, 1e-12);
  test::atMost("largest error of a type in the report, part of moved",
               reported / moved, 1e-12);
  test::atMost("bed against the layers, m", bed, 1e-10);
}

// Symmetry and repeatability ---------------------------------------------

/// By 90 degrees clockwise: north becomes east
Grid turned(const Grid& g) {
  Grid out(g.n_cols, g.n_rows);
  for (arma::uword iy = 0; iy < g.n_cols; ++iy)
    for (arma::uword ix = 0; ix < g.n_rows; ++ix)
      out(iy, g.n_rows - 1 - ix) = g(ix, iy);
  return out;
}

void symmetry() {
  struct Bed {
    const char* name;
    Grid top;
    double azimuth;
  };
  const Bed beds[] = {{"bent bar", bentBar(50.0, 6000.0), 100.0},
                      {"straight bar",
                       straightBar(100.0, 3000.0, BarShape()), 90.0},
                      {"diagonal bar", diagonalBar(50.0), 45.0}};
  for (const Bed& bed : beds) {
    const double dx = bed.name[0] == 's' ? 100.0 : 50.0;
    const auto run = [&](const Grid& top, double azimuth) {
      Scene s = make(top, dx, {0.02e-3, kSand}, {0.2, 0.8});
      s.conditions = {wavesFrom(azimuth, kHeight, kPeriod, kShare)};
      for (int pass = 0; pass < 5; ++pass) {
        s.settings.sea_level = 0.03 * (pass + 1);
        wash(s, kYears);
      }
      return s.top;
    };
    const Grid plain = run(bed.top, bed.azimuth);
    std::printf("%s, largest change of the bed %.3g m\n", bed.name,
                largestChange(plain, bed.top));
    CHECK(largestChange(plain, bed.top) > 0.1);
    test::atMost("mirrored in y, largest difference, m",
                 largestChange(run(arma::fliplr(bed.top),
                                   180.0 - bed.azimuth),
                               arma::fliplr(plain)), 1e-9);
    test::atMost("mirrored in x, largest difference, m",
                 largestChange(run(arma::flipud(bed.top),
                                   360.0 - bed.azimuth),
                               arma::flipud(plain)), 1e-9);
    test::atMost("turned, largest difference, m",
                 largestChange(run(turned(bed.top), bed.azimuth + 90.0),
                               turned(plain)), 1e-9);
  }
}

/// Land at the southern edge goes on beyond it, and shelters the south of
/// the bar on ways that leave the grid. The turned grid gives the same.
void leeTurned() {
  const double dx = 50.0, length = 6000.0, azimuth = 130.0;
  Grid top = straightBar(dx, length, BarShape());
  for (int iy = 0; iy * dx <= 400.0; ++iy)
    for (int ix = 0; ix < static_cast<int>(top.n_rows); ++ix)
      if (std::fabs(ix * dx - 3600.0) <= 300.0) top(ix, iy) = 5.0;
  const auto run = [&](const Grid& bed, double from) {
    Scene s = barScene(bed, dx);
    s.conditions = {wavesFrom(from, kHeight, kPeriod, kShare)};
    wash(s, kYears);
    return s;
  };
  const Scene plain = run(top, azimuth);
  // Within the grid the land shelters the bar only from about 1000 m on
  double sheltered = 0.0, open = std::numeric_limits<double>::infinity();
  for (int iy = 0; iy < static_cast<int>(top.n_cols); ++iy) {
    double change = 0.0;
    for (int ix = 0; ix * dx < kShore + 500.0; ++ix)
      change = std::max(change, std::fabs(plain.top(ix, iy) - top(ix, iy)));
    if (iy * dx < 500.0) sheltered = std::max(sheltered, change);
    if (iy * dx > 3000.0) open = std::min(open, change);
  }
  test::atMost("largest change of the bar in the lee, m", sheltered, 0.0);
  std::printf("least change of a row that waves reach: %.3g m\n", open);
  CHECK(open > 0.0);
  test::atMost("turned, largest difference of the bed, m",
               largestChange(run(turned(top), azimuth + 90.0).top,
                             turned(plain.top)), 1e-9);
}

void threads() {
  std::string first;
#if defined(_OPENMP)
  for (int count : {1, 4, 18}) {
    omp_set_num_threads(count);
#else
  for (int count : {1}) {
#endif
    Scene s = bentScene(20000.0);
    double moved = 0.0;
    for (int pass = 0; pass < 5; ++pass) {
      s.settings.sea_level = 0.03 * pass;
      moved += wash(s, kYears).wanted;
    }
    const std::string now = bytes(s);
    std::printf("%2d threads: %.0f m³, hash %016llx\n", count, moved,
                hashOf(now));
    CHECK(moved > 0.0);
    if (first.empty()) first = now;
    CHECK_THAT(now == first, "same bytes as with one thread");
  }
}

void refused() {
  Scene s = barScene(straightBar(100.0, 3000.0, BarShape()), 100.0);
  s.drift.zeros(3, 3);
  const std::string before = bytes(s);
  const double nan = std::numeric_limits<double>::quiet_NaN();
  const auto fails = [&](const char* what, const OverwashSettings& settings,
                         double end = 0.01) {
    OverwashReport report;
    std::string error;
    const bool good =
        washOver(s.top, s.strata, 0.0, end, s.conditions, settings, s.waiting,
                 s.drift, report, error);
    std::printf("%s: %s\n", what, error.c_str());
    CHECK_THAT(!good && !error.empty(), what);
    CHECK_THAT(bytes(s) == before, "nothing is changed");
  };
  const OverwashSettings right = washSettings(s);
  for (const double bad : {nan, -1.0}) {
    OverwashSettings settings = right;
    settings.width = bad;
    fails("bad width", settings);
    settings = right;
    settings.rate = bad;
    fails("bad rate", settings);
    settings = right;
    settings.active_depth = bad;
    fails("bad depth", settings);
    settings = right;
    settings.crest = bad;
    fails("bad height of the bars", settings);
  }
  OverwashSettings settings = right;
  settings.width = 0.0;
  fails("width of 0", settings);
  settings = right;
  settings.rate = 0.0;
  fails("rate of 0", settings);
  settings = right;
  settings.width = 99.0;
  fails("cells wider than the critical width", settings);
  settings = right;
  settings.porosity.clear();
  fails("no porosity", settings);
  fails("end before begin", right, -0.01);
  s.conditions[0].height = 60.0;
  fails("waves too steep", right);
  s.conditions = {eastWaves()};

  // A bar that is built up to the sea level only, and cells as wide as the
  // critical width, are allowed
  settings = right;
  settings.crest = 0.0;
  OverwashReport report;
  wash(s, kYears, report, settings);
  std::printf("top of the bars at the sea level: %.0f m³\n", report.laid[0]);
  CHECK(report.laid[0] > 0.0);
  settings = right;
  settings.width = 100.0;
  wash(s, kYears, report, settings);
}

const test::Case kCases[] = {
    {"amount", amount},           {"amount_shared", amountShared},
    {"limit", limit},             {"flat_bed", flatBed},
    {"still_100", still100},      {"still_50", still50},
    {"still_25", still25},        {"rising_100", rising100},
    {"rising_50", rising50},      {"without_overwash", withoutOverwash},
    {"even_edges", evenEdges},    {"lee_edges", leeEdges},
    {"lagoon_edges", lagoonEdges}, {"lagoon_oblique", lagoonOblique},
    {"lee_turned", leeTurned},
    {"last_land", lastLand},      {"shore_places", shorePlaces},
    {"moves_100", moves100},      {"moves_50", moves50},
    {"moves_25", moves25},
    {"drift_moves_100", driftMoves100},
    {"drift_moves_50", driftMoves50},
    {"drift_moves_25", driftMoves25},
    {"drift_moves_sides_100", driftMovesSides100},
    {"drift_moves_sides_50", driftMovesSides50},
    {"drift_moves_sides_25", driftMovesSides25},
    {"no_bar", noBar},            {"lagoon_side", lagoonSide},
    {"lee", lee},                 {"exposure", exposure},
    {"diagonal", diagonal},       {"classes", classes},
    {"rock", rock},               {"volume", volume},
    {"symmetry", symmetry},       {"threads", threads},
    {"refused", refused}};

}  // namespace

int main(int argc, char** argv) {
  return test::runCases(kCases, argc, argv);
}

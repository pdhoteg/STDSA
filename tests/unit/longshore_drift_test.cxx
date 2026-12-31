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
    Tests of the movement along the coast on simple coasts, against exact
    solutions, and of its volumes, grains, symmetry and repeatability.

    Unless a case says otherwise: waves of 1.5 m and 9 s for 0.1 of the time,
    sand of 0.25 mm, a shoreface that moves down to 10 m.

    The place of the coast in the exact solutions is measured by volume: the
    volume that a row across the coast has gained, over the depth of the
    shoreface. The contour itself would add the error of its place between
    two nodes where the profile is no longer Dean's.
\*---------------------------------------------------------------------------*/

#if defined(_OPENMP)
#include <omp.h>
#endif

#include "drift_cases.h"
#include "processes/drift_law.h"
#include "drift_scene.h"

using namespace scene;

namespace {

const double kHeight = 1.5, kPeriod = 9.0, kShare = 0.1, kDepth = 10.0;
const double kDegree = wave::kPi / 180.0;

/// Bed of a coast through the middle of a square of 8 km; its normal toward
/// the sea points `turn` degrees counterclockwise from east
Grid straightBed(double turn, double cellside) {
  const int n = static_cast<int>(std::lround(8000.0 / cellside)) + 1;
  const double c = std::cos(turn * kDegree), s = std::sin(turn * kDegree);
  Grid top(n, n);
  for (int iy = 0; iy < n; ++iy)
    for (int ix = 0; ix < n; ++ix)
      top(ix, iy) = beach((ix * cellside - 4000.0) * c +
                              (iy * cellside - 4000.0) * s, kDepth);
  return top;
}

double largestChange(const Grid& a, const Grid& b) {
  return arma::abs(a - b).max();
}

/// Wave field without losses: the flux of deep water everywhere
WaveFieldResult lossless(const Scene& s) {
  const WaveCondition& c = s.conditions[0];
  WaveFieldSettings field;
  field.cellside = s.settings.cellside;
  field.sea_level = s.settings.sea_level;
  Grid rough(s.top.n_rows, s.top.n_cols);
  rough.fill(2.5 * kSand);
  WaveFieldResult f;
  std::string error;
  CHECK(waveField(s.top, rough, c, field, f, error));
  const double c0 = wave::kGravity * c.period / (2.0 * wave::kPi);
  const double flux =
      wave::kRho * wave::kGravity * 0.5 * c.height * c.height * c0 / 16.0;
  const DepthTable table(c.period, breakerIndex(c.height, c.period));
  double dx, dy;
  waveDirection(c.azimuth, dx, dy);
  for (arma::uword i = 0; i < s.top.n_elem; ++i) {
    const double depth = s.settings.sea_level - s.top[i];
    if (!(depth > 0.0)) continue;
    const double before = dx * f.normal_x[i] + dy * f.normal_y[i];
    const double turned =
        f.dir_x[i] * f.normal_x[i] + f.dir_y[i] * f.normal_y[i];
    if (turned > 0.0)
      f.energy[i] = flux * table.at(depth).per_cg * before / turned;
  }
  return f;
}

bool losslessPass(Scene& s, double years) {
  const std::vector<WaveFieldResult> fields(1, lossless(s));
  std::string error;
  const bool good =
      moveAlongCoast(s.top, s.strata, 0.0, years / 1000.0, s.conditions,
                     fields, s.settings, s.waiting, s.drift, s.report, error);
  CHECK_THAT(good, "the drift ends without an error");
  s.increments += s.report.increments;
  return good;
}

/// Largest change of a node in 100 years: of all, and of those farther than
/// 1.6 km from the edges of the grid
void straightChange(double turn, double off, bool losses, double& all,
                    double& inner) {
  const Grid top = straightBed(turn, 100.0);
  Scene s = sand(top, 100.0);
  s.settings.active_depth = kDepth;
  s.conditions = {wavesFrom(90.0 - turn + off, kHeight, kPeriod, kShare)};
  if (losses) pass(s, 100.0); else losslessPass(s, 100.0);
  all = largestChange(s.top, top);
  inner = 0.0;
  for (int iy = 17; iy < 64; ++iy)
    for (int ix = 17; ix < 64; ++ix)
      inner = std::max(inner, std::fabs(s.top(ix, iy) - top(ix, iy)));
  std::printf("coast at %g degrees, waves %g off, %s: %d increments, largest "
              "change %.3g m, away from the edges %.3g m\n",
              turn, off, losses ? "with losses" : "without losses",
              s.increments, all, inner);
}

void straight(double turn) {
  double all, inner;
  straightChange(turn, 20.0, false, all, inner);
  test::atMost("largest change of a node, m", all, 0.3);
}
void straight0() { straight(0.0); }
void straight20() { straight(20.0); }
void straight45() { straight(45.0); }

void straightLosses(double turn) {
  double all, inner;
  straightChange(turn, 20.0, true, all, inner);
  test::atMost("largest change away from the edges, m", inner, 1.0);
}
void losses0() { straightLosses(0.0); }
void losses20() { straightLosses(20.0); }
void losses45() { straightLosses(45.0); }

/// Waves so oblique that a straight coast is unstable. The end of a coast
/// that meets the edges of the grid at an angle must not set it off.
void straightSteep() {
  double all, inner;
  for (const bool losses : {false, true}) {
    for (double turn : {0.0, 20.0, 45.0}) {
      straightChange(turn, 60.0, losses, all, inner);
      if (turn == 45.0 && !losses)
        test::atMost("largest change away from the edges, m", inner, 1e-3);
      else
        std::printf("  only reported\n");
    }
  }
}

DriftLaw lawOfTests() {
  DriftLaw law;
  std::string error;
  CHECK(DriftLaw::make(kHeight, kPeriod, kShare,
                       deanFactor(settlingSpeed(kSand, 0.0)), law, error));
  return law;
}

/// Advance of the coast in a row across it, by volume, m
double advanceOf(const Grid& now, const Grid& then, int iy, double cellside) {
  double sum = 0.0;
  for (arma::uword ix = 0; ix < now.n_rows; ++ix)
    sum += now(ix, iy) - then(ix, iy);
  return sum * cellside / kDepth;
}

const double kBumpHeight = 400.0, kBumpLength = 1200.0;

/// Coast that faces east with a bump; flat land at the sea level
Grid bumpBed(double cellside) {
  const int nx = static_cast<int>(std::lround(6000.0 / cellside)) + 1;
  const int ny = static_cast<int>(std::lround(12000.0 / cellside)) + 1;
  Grid top(nx, ny);
  for (int iy = 0; iy < ny; ++iy) {
    const double y = (iy * cellside - 6000.0) / kBumpLength;
    const double shore =
        2030.0 + kBumpHeight * std::exp(-0.5 * y * y);
    for (int ix = 0; ix < nx; ++ix)
      top(ix, iy) = std::min(0.0, beach(ix * cellside - shore, kDepth));
  }
  return top;
}

void bump(double cellside, double limit) {
  const double years = 10.0;
  const Grid top = bumpBed(cellside);
  for (const bool losses : {false, true}) {
    Scene s = sand(top, cellside);
    s.settings.active_depth = kDepth;
    s.conditions = {wavesFrom(90.0, kHeight, kPeriod, kShare)};
    if (losses) pass(s, years); else losslessPass(s, years);
    const double k = lawOfTests().at(0.0, 1.0).slope *
                     grainFactor(kSand, wave::kDefaultPorosity) / kDepth;
    const double length2 =
        kBumpLength * kBumpLength + 2.0 * k * years / 1000.0;
    double sum = 0.0, peak = 0.0, exactPeak = 0.0;
    int count = 0;
    for (int iy = 0; iy < static_cast<int>(top.n_cols); ++iy) {
      const double y = iy * cellside - 6000.0;
      if (std::fabs(y) > 4000.0) continue;
      const double exact = kBumpHeight * kBumpLength / std::sqrt(length2) *
                           std::exp(-0.5 * y * y / length2);
      const double found =
          kBumpHeight *
              std::exp(-0.5 * y * y / (kBumpLength * kBumpLength)) +
          advanceOf(s.top, top, iy, cellside);
      sum += (found - exact) * (found - exact);
      ++count;
      peak = std::max(peak, found);
      exactPeak = std::max(exactPeak, exact);
    }
    const double rms = std::sqrt(sum / count);
    std::printf("%s: peak %.1f m, exact %.1f m, %d increments\n",
                losses ? "waves with losses, only reported"
                       : "waves without losses, as in the exact solution",
                peak, exactPeak, s.increments);
    if (losses) {
      std::printf("rms %.2f m\n", rms);
    } else {
      test::atMost("rms from the exact shape, m", rms, limit);
    }
  }
}
void bump100() { bump(100.0, 20.0); }
void bump50() { bump(50.0, 15.0); }

/// Walls at both edges, waves 10 degrees off: sand piles up at one wall and
/// is lost at the other. With k = Q / (D tan(angle)) the diffusion equation
/// gives, at a distance x from the wall and with L = sqrt(4 k t),
/// y = tan(angle) (L / sqrt(pi) exp(-(x/L)²) - x erfc(x/L))
void groyne(double cellside, double years) {
  const double angle = 10.0 * kDegree;
  const int nx = static_cast<int>(std::lround(4000.0 / cellside)) + 1;
  const int ny = static_cast<int>(std::lround(20000.0 / cellside)) + 1;
  Grid top(nx, ny);
  for (int iy = 0; iy < ny; ++iy)
    for (int ix = 0; ix < nx; ++ix)
      top(ix, iy) = std::min(0.0, beach(ix * cellside - 1530.0, kDepth));
  Scene s = sand(top, cellside);
  s.settings.active_depth = kDepth;
  s.settings.closed_edges = true;
  s.conditions = {wavesFrom(100.0, kHeight, kPeriod, kShare)};
  losslessPass(s, years);
  const double k = lawOfTests().at(angle, 1.0).value *
                   grainFactor(kSand, wave::kDefaultPorosity) /
                   (kDepth * std::tan(angle));
  const double length = std::sqrt(4.0 * k * years / 1000.0);
  const double greatest = std::tan(angle) * length / std::sqrt(wave::kPi);
  // Nearer to the wall than two standard deviations of the smoothing the
  // coast is held by the reflection at its end
  const double near = 600.0;
  double worst[2] = {0.0, 0.0}, worstNear[2] = {0.0, 0.0};
  for (int iy = 0; iy < ny / 2; ++iy) {
    // The wall stands at the edge of the last cell, half a cell from its node
    const double distance = (iy + 0.5) * cellside;
    const double x = distance / length;
    const double exact =
        std::tan(angle) * length *
        (std::exp(-x * x) / std::sqrt(wave::kPi) - x * std::erfc(x));
    // The waves come from the south of east: north gains
    const double error[2] = {
        std::fabs(advanceOf(s.top, top, ny - 1 - iy, cellside) - exact),
        std::fabs(advanceOf(s.top, top, iy, cellside) + exact)};
    for (int side = 0; side < 2; ++side) {
      double& w = distance > near ? worst[side] : worstNear[side];
      w = std::max(w, error[side]);
    }
  }
  std::printf("greatest advance %.1f m, at the wall %.1f m, %d increments\n",
              greatest, advanceOf(s.top, top, ny - 1, cellside),
              s.increments);
  test::atMost("growth, error, part of the greatest", worst[0] / greatest,
               0.05);
  test::atMost("retreat, error", worst[1] / greatest, 0.05);
  test::atMost("growth, error near the wall, m", worstNear[0], 25.0);
  test::atMost("retreat, error near the wall, m", worstNear[1], 25.0);
  test::atMost("sand over the edges, m³", sum(s.report.in) + sum(s.report.out),
               0.0);
}

void groyne100() { groyne(100.0, 100.0); }
void groyneShort() { groyne(100.0, 20.0); }
void groyneShort50() { groyne(50.0, 20.0); }

void island() {
  const double cellside = 100.0;
  const int n = 101;
  Grid top(n, n);
  for (int iy = 0; iy < n; ++iy)
    for (int ix = 0; ix < n; ++ix)
      top(ix, iy) =
          beach(std::hypot(ix - 50.0, iy - 50.0) * cellside - 2000.0, kDepth);
  Scene s = sand(top, cellside);
  s.settings.active_depth = kDepth;
  for (int d = 0; d < 16; ++d)
    s.conditions.push_back(
        wavesFrom(22.5 * d, kHeight, kPeriod, kShare / 16.0));
  pass(s, 100.0);
  // Points of the contour as it is, hardly smoothed
  CoastSettings settings;
  settings.cellside = cellside;
  settings.level = -0.3;
  settings.sea_level = 0.0;
  settings.spacing = cellside;
  settings.least_length = 6.0 * cellside;
  CoastFinder finder;
  std::vector<CoastLine> lines;
  finder.find(s.top, settings, lines);
  CHECK_THAT(lines.size() == 1 && lines[0].closed, "one island");
  if (lines.empty()) return;
  // Centre of the area inside
  const std::vector<Point>& p = lines[0].points;
  double area = 0.0;
  Point centre;
  for (std::size_t i = 0; i < p.size(); ++i) {
    const Point& a = p[i];
    const Point& b = p[(i + 1) % p.size()];
    const double cross = a.x * b.y - b.x * a.y;
    area += 0.5 * cross;
    centre += (a + b) * (cross / 6.0);
  }
  centre /= area;
  double mean = 0.0, worst = 0.0;
  for (const Point& q : p)
    mean += std::hypot(q.x - centre.x, q.y - centre.y) / p.size();
  for (const Point& q : p)
    worst = std::max(worst, std::fabs(std::hypot(q.x - centre.x,
                                                 q.y - centre.y) - mean));
  std::printf("mean radius %.1f m, %d increments\n", mean, s.increments);
  test::atMost("radius from its mean, cells", worst / cellside, 1.5);
  test::atMost("shift of the centre, cells",
               std::hypot(centre.x - 5000.0, centre.y - 5000.0) / cellside,
               0.5);
}

/// Bump under oblique waves with several grain types
Scene bumpOf(const std::vector<double>& diameter,
             const std::vector<double>& share, int sources = 1) {
  Scene s = make(bumpBed(100.0), 100.0, diameter, share, sources);
  s.settings.active_depth = kDepth;
  s.conditions = {wavesFrom(100.0, kHeight, kPeriod, kShare),
                  wavesFrom(75.0, 1.0, 7.0, kShare)};
  return s;
}

void volume() {
  Scene one = bumpOf({kSand}, {1.0});
  for (int i = 0; i < 3; ++i) pass(one, 10.0);
  test::atMost("one type", balanceError(one), 1e-12);
  Scene many = bumpOf({0.02e-3, 0.2e-3, 1e-3},
                      {0.1, 0.1, 0.3, 0.2, 0.1, 0.2}, 2);
  for (int i = 0; i < 3; ++i) pass(many, 10.0);
  test::atMost("mud, sand and gravel from two sources", balanceError(many),
               1e-12);
}

void rock() {
  // Thin deposits over rock: 1 m under the bump, 0 on the land behind it
  const Grid top = bumpBed(100.0);
  Grid deposits(top.n_rows, top.n_cols);
  deposits.fill(1.0);
  for (arma::uword i = 0; i < top.n_elem; ++i)
    if (top[i] >= 0.0) deposits[i] = 0.0;
  Scene s = make(top, 100.0, {kSand}, {1.0}, 1, &deposits);
  s.settings.active_depth = kDepth;
  s.conditions = {wavesFrom(100.0, kHeight, kPeriod, kShare)};
  for (int i = 0; i < 5; ++i) pass(s, 20.0);
  double lost = 0.0, below = 0.0, apart = 0.0;
  int bare = 0;
  for (arma::uword i = 0; i < top.n_elem; ++i) {
    lost = std::max(lost, s.strata.rockLost(i));
    const double surface = top[i] - deposits[i];
    below = std::max(below, surface - s.top[i]);
    apart = std::max(apart, std::fabs(s.top[i] - surface -
                                      s.strata.deposits(i)));
    bare += deposits[i] > 0.0 && s.strata.deposits(i) < 1e-9;
  }
  std::printf("%d nodes were cut down to the rock\n", bare);
  CHECK(bare > 0);
  test::atMost("rock lost, m", lost, 0.0);
  test::atMost("bed below the rock, m", below, 1e-12);
  test::atMost("bed against rock and deposits, m", apart, 1e-10);
  test::atMost("balance", balanceError(s), 1e-12);
}

void mud() {
  Scene s = bumpOf({0.02e-3, kSand}, {0.3, 0.7});
  const Grid start = s.top;
  for (int i = 0; i < 3; ++i) pass(s, 10.0);
  test::atMost("mud over the edges, m³", s.in[0] + s.out[0], 0.0);
  std::printf("mud set free %.4g m³, laid %.4g m³, waiting %.4g m³\n",
              s.taken[0], s.laid[0], s.report.waiting[0]);
  CHECK(s.taken[0] > 0.0 && s.out[1] > 0.0);
  // Mud is laid only below half the depth of the shoreface. Mixing in the
  // active layer can lift at most what was there before
  double high = 0.0;
  std::vector<double> v(2);
  for (arma::uword i = 0; i < s.top.n_elem; ++i) {
    if (s.top[i] < -0.5 * kDepth + 1e-9 || s.top[i] <= start[i]) continue;
    s.strata.volumes(i, s.strata.layers(), v.data());
    high = std::max(high, v[0] - 0.3 * kActive);
  }
  test::atMost("mud laid on the upper shoreface, m", high, 1e-9);
  test::atMost("mud that waits, m³", s.report.waiting[0], 0.0);
  test::atMost("balance", balanceError(s), 1e-12);
}

/// Sea without a coast and mud that waits at the given places (m) from the
/// begin, `volume` m³ each
Scene mudAt(const Grid& top, const std::vector<Point>& places,
            const std::vector<double>& volume) {
  Scene s = make(top, 100.0, {0.02e-3, kSand}, {0.3, 0.7});
  s.settings.active_depth = kDepth;
  s.conditions = {wavesFrom(90.0, kHeight, kPeriod, kShare)};
  for (std::size_t j = 0; j < places.size(); ++j) {
    s.waiting.x.push_back(places[j].x);
    s.waiting.y.push_back(places[j].y);
    s.waiting.volume.push_back(volume[j]);
    s.waiting.volume.push_back(0.0);
    s.before[0] += volume[j];
  }
  return s;
}

/// Error of the volumes, as a part of the mud that was there to be laid
double mudBalance(const Scene& s, double mud, double area = 1e4) {
  const std::vector<double> now = s.strata.totals();
  double waits = 0.0;
  for (std::size_t i = 0; i < s.waiting.volume.size(); i += 2)
    waits += s.waiting.volume[i];
  return std::fabs(now[0] * area + waits - s.before[0]) / mud;
}

double shoreWidth() {
  return std::pow(kDepth / deanFactor(settlingSpeed(kSand, 0.0)), 1.5);
}

void mudPlace() {
  // Flat sea floor, then one with another room at each node. In cells of 1 km
  // the farthest nodes are left out of the sum
  for (const Point& kind : {Point(100, 1), Point(100, 0), Point(1000, 1),
                            Point(1000, 0)}) {
    const double cellside = kind.x;
    const bool flat = kind.y > 0.0;
    Grid top(90, 70);
    for (int iy = 0; iy < 70; ++iy)
      for (int ix = 0; ix < 90; ++ix)
        top(ix, iy) = flat ? -20.0 : -12.0 - 7.0 * std::sin(ix * 0.7 + iy);
    const Point place(31.3 * cellside, 25.7 * cellside);
    const double area = cellside * cellside;
    const double volume = (cellside > 500.0 ? 20.0 : 2000.0) * area;
    Scene s = mudAt(top, {place}, {volume});
    s.settings.cellside = cellside;
    s.before[0] = s.strata.totals()[0] * area + volume;
    pass(s, 10.0);
    // Written out once more, straight from the rule
    const double width = shoreWidth();
    Grid part(90, 70);
    double all = 0.0;
    for (int iy = 0; iy < 70; ++iy)
      for (int ix = 0; ix < 90; ++ix) {
        const double away =
            std::hypot(ix * cellside - place.x, iy * cellside - place.y);
        part(ix, iy) = std::max(0.0, -5.0 - top(ix, iy)) *
                       std::exp(-away / width);
        all += part(ix, iy);
      }
    double error = 0.0, largest = 0.0;
    for (arma::uword i = 0; i < top.n_elem; ++i) {
      const double exact = part[i] / all * volume / area;
      largest = std::max(largest, exact);
      error = std::max(error, std::fabs(s.top[i] - top[i] - exact));
      if (!flat && !(part[i] > 0.0)) CHECK(s.top[i] == top[i]);
    }
    std::printf("%s, cells of %g m, thickest deposit %.3f m\n",
                flat ? "flat floor at 20 m" : "uneven floor", cellside,
                largest);
    test::atMost("error of the thickness, part of the largest",
                 error / largest, 1e-12);
    CHECK(s.waiting.volume.empty());
    test::atMost("balance", mudBalance(s, volume, area), 1e-12);
  }
}

void mudFull() {
  // Shallow in the west, deep in the east. The rooms are 1.5 m and 15 m
  Grid top(60, 60);
  for (int iy = 0; iy < 60; ++iy)
    for (int ix = 0; ix < 60; ++ix) top(ix, iy) = ix < 20 ? -6.5 : -20.0;
  const double room = 1e4 * 60 * (20 * 1.5 + 40 * 15.0);
  for (const double part : {0.2, 0.9, 0.999}) {
    const std::vector<Point> places = {Point(210.0, 1500.0),
                                       Point(340.0, 3320.0),
                                       Point(-40.0, 4900.0)};
    const double mud = part * room;
    Scene s = mudAt(top, places, {0.5 * mud, 0.3 * mud, 0.2 * mud});
    pass(s, 10.0);
    double high = -1e9, near = 0.0, far = 0.0;
    int full = 0;
    for (int iy = 0; iy < 60; ++iy)
      for (int ix = 0; ix < 60; ++ix) {
        high = std::max(high, s.top(ix, iy));
        full += s.top(ix, iy) > -5.0 - 1e-9;
        const double rise = s.top(ix, iy) - top(ix, iy);
        (ix < 20 ? near : far) += rise * 1e4;
      }
    std::printf("mud for %g of the room: %d nodes full, %.3g m³ near, %.3g m³ "
                "farther out\n", part, full, near, far);
    test::atMost("highest bed above half the depth, m", high + 5.0, 1e-12);
    CHECK_THAT(full > 0 && far > 0.0, "the floor near the place is full");
    test::atMost("part of the mud that waits", sum(s.waiting.volume) / mud,
                 0.0);
    test::atMost("balance", mudBalance(s, mud), 1e-12);
  }
  // More than there is room for: the sea fills up and the rest waits
  const double mud = 1.5 * room;
  Scene s = mudAt(top, {Point(210.0, 1500.0)}, {mud});
  pass(s, 10.0);
  test::atMost("highest bed above half the depth, m", s.top.max() + 5.0,
               1e-12);
  std::printf("1.5 times the room: %.6g of the room was filled\n",
              s.report.laid[0] / room);
  test::atMost("balance", mudBalance(s, mud), 1e-12);
}

void mudNoRoom() {
  // Without a coast, and with one that retreats
  Grid flat(30, 30);
  flat.fill(-4.0);
  Scene s = mudAt(flat, {Point(1000.0, 1200.0)}, {5000.0});
  pass(s, 10.0);
  CHECK(s.waiting.volume.size() == 2 && s.waiting.x[0] == 1000.0 &&
        s.waiting.y[0] == 1200.0);
  test::near("mud that waits, m³", s.report.waiting[0], 5000.0, 5e-9);
  CHECK(largestChange(s.top, flat) == 0.0);
  test::atMost("balance", mudBalance(s, 5000.0), 1e-12);

  // Rock 4 m below the sea level, so that the retreat makes no room itself
  Grid shallow = bumpBed(100.0);
  for (double& z : shallow) z = std::max(z, -4.0);
  const Grid deposits = shallow + 4.0;
  Scene t = make(shallow, 100.0, {0.02e-3, kSand}, {0.3, 0.7}, 1, &deposits);
  t.settings.active_depth = kDepth;
  t.conditions = {wavesFrom(100.0, kHeight, kPeriod, kShare)};
  pass(t, 10.0);
  std::printf("coast: mud set free %.4g m³, waiting %.4g m³\n", t.taken[0],
              t.report.waiting[0]);
  CHECK(t.taken[0] > 0.0);
  test::atMost("part of it laid", t.laid[0] / t.taken[0], 0.0);
  test::near("part of it that waits", t.report.waiting[0] / t.taken[0], 1.0,
             1e-12);
  test::atMost("balance", balanceError(t), 1e-12);
}

void mudOrder() {
  // The same places in another order give the same bytes
  const Grid top = straightBed(20.0, 100.0);
  std::vector<Point> places;
  std::vector<double> volume;
  for (int j = 0; j < 200; ++j) {
    places.push_back(Point(4000.0 + 700.0 * std::sin(j * 1.7),
                           40.0 * ((j * 37) % 200)));
    volume.push_back(3000.0 + 10.0 * ((j * 61) % 97));
  }
  Scene one = mudAt(top, places, volume);
  std::reverse(places.begin(), places.end());
  std::reverse(volume.begin(), volume.end());
  Scene two = mudAt(top, places, volume);
  two.before = one.before;
  pass(one, 10.0);
  pass(two, 10.0);
  CHECK(largestChange(one.top, top) > 0.0);
  CHECK_THAT(bytes(one) == bytes(two), "same bytes in another order");
}

void sorting() {
  // Sand of two sizes, half each, everywhere; that of the middle has a
  // source of its own. Waves from the south of east carry it north
  const Grid top = straightBed(0.0, 100.0);
  const double deposits = 5.0;  // thin, so that the totals are precise
  Scene s = make(top, 100.0, {0.2e-3, 1.0e-3}, {0.5, 0.0, 0.5, 0.0}, 2);
  std::string error;
  CHECK(Strata::make(81, 81, 2, 2, kActive, s.strata, error));
  s.strata.beginLayer();
  std::vector<double> v(4);
  for (int iy = 0; iy < 81; ++iy) {
    const bool middle = iy >= 25 && iy <= 35;
    for (int ix = 0; ix < 81; ++ix) {
      v[0] = v[2] = middle ? 0.0 : 0.5 * deposits;
      v[1] = v[3] = middle ? 0.5 * deposits : 0.0;
      s.strata.layDown(ix + 81L * iy, v.data());
    }
  }
  s.strata.beginLayer();
  s.before = s.strata.totals();
  for (double& x : s.before) x *= 1e4;
  s.settings.active_depth = kDepth;
  s.conditions = {wavesFrom(110.0, kHeight, kPeriod, kShare)};
  // Short enough that little of it reaches the edge of the grid
  pass(s, 0.2);
  std::printf("over the edge from the middle: %.3g and %.3g m³\n", s.out[1],
              s.out[3]);
  // Mean distance north of what left the middle
  double way[2] = {0.0, 0.0}, all[2] = {0.0, 0.0};
  for (int iy = 36; iy < 81; ++iy)
    for (int ix = 0; ix < 81; ++ix)
      for (int layer = 1; layer <= s.strata.layers(); ++layer) {
        s.strata.volumes(ix + 81L * iy, layer, v.data());
        for (int k = 0; k < 2; ++k) {
          way[k] += v[2 * k + 1] * (iy - 35.0) * 100.0;
          all[k] += v[2 * k + 1];
        }
      }
  for (int k = 0; k < 2; ++k) way[k] /= std::max(all[k], 1e-300);
  std::printf("0.2 mm: %.4g m³ went %.0f m; 1 mm: %.4g m³ went %.0f m\n",
              all[0] * 1e4, way[0], all[1] * 1e4, way[1]);
  CHECK_THAT(all[0] > all[1] && way[0] > way[1],
             "the finer sand goes farther, and more of it");
  test::atMost("balance", balanceError(s), 1e-12);
}

void sources() {
  Scene one = bumpOf({0.2e-3, 1e-3}, {0.6, 0.4});
  Scene three = bumpOf({0.2e-3, 1e-3}, {0.1, 0.2, 0.3, 0.2, 0.1, 0.1}, 3);
  for (int i = 0; i < 3; ++i) {
    pass(one, 10.0);
    pass(three, 10.0);
  }
  CHECK(largestChange(one.top, bumpBed(100.0)) > 0.1);
  test::atMost("largest difference of the beds, m",
               largestChange(one.top, three.top), 1e-9);
}

Grid mirrored(const Grid& g) { return arma::fliplr(g); }  // south to north
/// By 90 degrees clockwise: north becomes east
Grid turned(const Grid& g) {
  Grid out(g.n_cols, g.n_rows);
  for (arma::uword iy = 0; iy < g.n_cols; ++iy)
    for (arma::uword ix = 0; ix < g.n_rows; ++ix)
      out(iy, g.n_rows - 1 - ix) = g(ix, iy);
  return out;
}

void symmetry(const Grid& top, double azimuth, double years) {
  const auto run = [&](const Grid& bed, double from) {
    Scene s = sand(bed, 100.0);
    s.settings.active_depth = kDepth;
    s.conditions = {wavesFrom(from, kHeight, kPeriod, kShare)};
    pass(s, years);
    return s.top;
  };
  const Grid plain = run(top, azimuth);
  std::printf("largest change of the bed %.3g m\n",
              largestChange(plain, top));
  test::atMost("mirrored, largest difference, m",
               largestChange(run(mirrored(top), 180.0 - azimuth),
                             mirrored(plain)), 1e-9);
  test::atMost("turned, largest difference, m",
               largestChange(run(turned(top), azimuth + 90.0), turned(plain)),
               1e-9);
}
void mirrorStraight() { symmetry(straightBed(20.0, 100.0), 90.0, 100.0); }
void mirrorBump() { symmetry(bumpBed(100.0), 90.0, 10.0); }

/// The mirrored coast with mud, in x and in y
void mirrorMud() {
  const auto run = [](const Grid& bed, double from) {
    Scene s = make(bed, 100.0, {0.02e-3, kSand}, {0.3, 0.7});
    s.settings.active_depth = kDepth;
    s.conditions = {wavesFrom(from, kHeight, kPeriod, kShare)};
    pass(s, 10.0);
    CHECK(s.taken[0] > 0.0);
    return s.top;
  };
  const Grid top = bumpBed(100.0);
  const Grid plain = run(top, 100.0);
  std::printf("largest change of the bed %.3g m\n",
              largestChange(plain, top));
  test::atMost("mirrored in y, largest difference, m",
               largestChange(run(arma::fliplr(top), 80.0),
                             arma::fliplr(plain)), 1e-9);
  test::atMost("mirrored in x, largest difference, m",
               largestChange(run(arma::flipud(top), 260.0),
                             arma::flipud(plain)), 1e-9);
}

void restart() {
  // Waiting sand is given at the begin, so that there is some to save
  const auto start = [] {
    Scene s = bumpOf({0.02e-3, 0.2e-3, 1e-3}, {0.2, 0.5, 0.3});
    return s;
  };
  Scene whole = start();
  pass(whole, 10.0);
  whole.waiting.x.push_back(2500.0);
  whole.waiting.y.push_back(6100.0);
  for (double v : {1000.0 / 3.0, 20000.0 / 7.0, 100.1})
    whole.waiting.volume.push_back(v);
  test::Folder folder;
  const std::string path = folder.file("state");
  {
    std::ofstream file(path, std::ios::binary);
    const auto put = [&](const void* data, std::size_t size) {
      file.write(static_cast<const char*>(data),
                 static_cast<std::streamsize>(size));
    };
    const std::size_t count = whole.waiting.x.size();
    put(&count, sizeof count);
    put(whole.waiting.x.data(), count * sizeof(double));
    put(whole.waiting.y.data(), count * sizeof(double));
    put(whole.waiting.volume.data(), 3 * count * sizeof(double));
    put(whole.top.memptr(), whole.top.n_elem * sizeof(double));
    whole.strata.visit(put);
  }
  Scene again = start();
  {
    std::ifstream file(path, std::ios::binary);
    const auto get = [&](void* data, std::size_t size) {
      file.read(static_cast<char*>(data), static_cast<std::streamsize>(size));
      return static_cast<bool>(file);
    };
    std::size_t count = 0;
    get(&count, sizeof count);
    CHECK(count >= 1 && count < 1000);
    again.waiting.x.resize(count);
    again.waiting.y.resize(count);
    again.waiting.volume.resize(3 * count);
    get(again.waiting.x.data(), count * sizeof(double));
    get(again.waiting.y.data(), count * sizeof(double));
    get(again.waiting.volume.data(), 3 * count * sizeof(double));
    get(again.top.memptr(), again.top.n_elem * sizeof(double));
    std::string error;
    CHECK(again.strata.restore(whole.strata.layers(), get, error));
  }
  for (int i = 0; i < 2; ++i) {
    pass(whole, 10.0);
    pass(again, 10.0);
  }
  CHECK_THAT(bytes(whole) == bytes(again), "same bytes after a restart");
}

void keptWaiting() {
  // No coast at all: what waits is kept, and closes
  Grid top(30, 30);
  top.fill(-20.0);
  Scene s = sand(top, 100.0);
  s.conditions = {wavesFrom(90.0, kHeight, kPeriod, kShare)};
  s.waiting.x = {1000.0};
  s.waiting.y = {1000.0};
  s.waiting.volume = {5000.0};
  pass(s, 10.0);
  CHECK(s.waiting.volume.size() == 1 && s.report.waiting[0] == 5000.0);
  CHECK(largestChange(s.top, top) == 0.0);
  // On a coast it finds room, also without waves
  Scene t = bumpOf({kSand}, {1.0});
  t.waiting = s.waiting;
  t.waiting.x = {2400.0};
  t.waiting.y = {6000.0};
  t.before[0] += 5000.0;
  pass(t, 10.0);
  CHECK(t.waiting.volume.empty());
  test::atMost("balance", balanceError(t), 1e-12);
}

void defaultDepth() {
  Scene s = sand(bumpBed(100.0), 100.0);
  // Calm for half of the time; mean of 1 m for 0.4 and 2 m for 0.1: 1.2 m
  s.conditions = {wavesFrom(90.0, 1.0, 8.0, 0.4),
                  wavesFrom(90.0, 2.0, 9.0, 0.1)};
  pass(s, 1.0);
  test::near("9 mean heights, m", s.report.depth, 10.8, 1e-9);
  // One rare storm: twice its breaker height
  s.conditions = {wavesFrom(90.0, 0.5, 6.0, 0.999),
                  wavesFrom(90.0, 5.0, 12.0, 0.001)};
  pass(s, 1.0);
  test::near("2 breaker heights, m", s.report.depth,
             2.0 * breakerLine(5.0, 12.0, 0.0).height, 1e-9);
}

void refused() {
  Scene s = bumpOf({kSand}, {1.0});
  const std::vector<WaveFieldResult> none;
  std::string error;
  const std::string before = bytes(s);
  CHECK(!moveAlongCoast(s.top, s.strata, 0.0, 0.01, s.conditions, none,
                        s.settings, s.waiting, s.drift, s.report, error));
  CHECK(!error.empty() && bytes(s) == before);
  const std::vector<WaveFieldResult> small(2);
  CHECK(!moveAlongCoast(s.top, s.strata, 0.0, 0.01, s.conditions, small,
                        s.settings, s.waiting, s.drift, s.report, error));
  DriftSettings settings = s.settings;
  settings.porosity.clear();
  CHECK(!moveAlongCoast(s.top, s.strata, 0.0, 0.01, {}, {}, settings,
                        s.waiting, s.drift, s.report, error));
  CHECK(!moveAlongCoast(s.top, s.strata, 0.01, 0.0, {}, {}, s.settings,
                        s.waiting, s.drift, s.report, error));
  CHECK(moveAlongCoast(s.top, s.strata, 0.0, 0.01, {}, {}, s.settings,
                       s.waiting, s.drift, s.report, error));
  CHECK(bytes(s).size() >= before.size() && s.drift.max() == 0.0);
}

/// A coast of 40 km with enough points and nodes for all parallel loops
Scene wide() {
  const int nx = 120, ny = 400;
  Grid top(nx, ny);
  for (int iy = 0; iy < ny; ++iy)
    for (int ix = 0; ix < nx; ++ix)
      top(ix, iy) = beach(ix * 100.0 - 4030.0 -
                              300.0 * std::sin(iy * 0.05), kDepth);
  Scene s = make(top, 100.0, {0.02e-3, 0.2e-3, 1e-3},
                 {0.1, 0.1, 0.3, 0.2, 0.1, 0.2}, 2);
  s.settings.active_depth = kDepth;
  s.conditions = {wavesFrom(120.0, kHeight, kPeriod, 0.05),
                  wavesFrom(60.0, kHeight, kPeriod, 0.03)};
  return s;
}

void threads() {
  std::string first;
#if defined(_OPENMP)
  for (int count : {1, 4, 18}) {
    omp_set_num_threads(count);
#else
  for (int count : {1}) {
#endif
    Scene s = wide();
    pass(s, 5.0);
    pass(s, 5.0);
    const std::string now = bytes(s);
    std::printf("%2d threads: %d increments, hash %016llx\n", count,
                s.increments, hashOf(now));
    if (first.empty()) first = now;
    CHECK_THAT(now == first, "same bytes as with one thread");
  }
}

const test::Case kCases[] = {
    {"straight_0", straight0},       {"straight_20", straight20},
    {"straight_45", straight45},     {"losses_0", losses0},
    {"losses_20", losses20},         {"losses_45", losses45},
    {"straight_steep", straightSteep},
    {"bump_100", bump100},           {"bump_50", bump50},
    {"groyne", groyne100},           {"groyne_20_years", groyneShort},
    {"groyne_20_years_50", groyneShort50}, {"island", island},
    {"volume", volume},              {"rock", rock},
    {"mud", mud},                    {"mud_place", mudPlace},
    {"mud_full", mudFull},           {"mud_no_room", mudNoRoom},
    {"mud_order", mudOrder},         {"mirror_mud", mirrorMud},
    {"sorting", sorting},
    {"sources", sources},            {"mirror_straight", mirrorStraight},
    {"mirror_bump", mirrorBump},     {"restart", restart},
    {"kept_waiting", keptWaiting},   {"default_depth", defaultDepth},
    {"refused", refused},            {"threads", threads}};

}  // namespace

int main(int argc, char** argv) {
  return test::runCases(kCases, argc, argv);
}

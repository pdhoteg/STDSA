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
    Coasts that gain or lose a given amount of sand, for the tests of the
    drift: the beds, the passes and the check of the volumes.

    Waves of 0.72 m and 9 s for 0.1 of the time, sand of 0.25 mm on Dean's
    profile, a shoreface that moves down to 6.5 m.
\*---------------------------------------------------------------------------*/

#pragma once

#include "drift_scene.h"
#include "processes/coast_values.h"

namespace scene {

constexpr double kQuietHeight = 0.72, kQuietPeriod = 9.0, kQuietShare = 0.1;
constexpr double kQuietDepth = 6.5;   // of the shoreface, m

/// A scene and what its coast gained and lost in all passes, m³
struct Balance {
  Scene s;
  std::vector<double> gained, lost;   // per type
  double unmet = 0;
  double asked = 0;                   // exposed length times time, m a
};

/// Gives a scene the waves of these tests, from the azimuth `from`, and the
/// balance `b` in m³ per m and year
inline Balance withBalance(Scene s, double from, double b) {
  Balance run;
  s.settings.active_depth = kQuietDepth;
  s.settings.balance_given = true;
  s.settings.sand_balance = b;
  s.conditions = {wavesFrom(from, kQuietHeight, kQuietPeriod, kQuietShare)};
  run.gained = run.lost = std::vector<double>(s.before.size(), 0.0);
  run.s = std::move(s);
  return run;
}

/// Adds the report of the last pass
inline void collect(Balance& run, double years) {
  const DriftReport& r = run.s.report;
  for (std::size_t t = 0; t < r.gained.size(); ++t) {
    run.gained[t] += r.gained[t];
    run.lost[t] += r.lost[t];
  }
  run.unmet += r.unmet;
  run.asked += r.exposed * years;
}

inline void balancePass(Balance& run, double years) {
  pass(run.s, years);
  collect(run, years);
}

/// Largest error of the volumes of a type, as a part of what was moved: of
/// the layers against what came and went, and of the report itself
inline double closure(const Balance& run) {
  const Scene& s = run.s;
  const double area = s.settings.cellside * s.settings.cellside;
  const std::vector<double> now = s.strata.totals();
  const double moved = sum(s.taken) + sum(s.in) + sum(run.gained);
  double worst = 0.0;
  for (std::size_t t = 0; t < now.size(); ++t) {
    double waits = 0.0;
    for (std::size_t i = t; i < s.waiting.volume.size(); i += now.size())
      waits += s.waiting.volume[i];
    const double came = s.in[t] - s.out[t] + run.gained[t] - run.lost[t];
    worst = std::max(worst, std::fabs(now[t] * area - s.before[t] - came +
                                      waits));
    worst = std::max(worst, std::fabs(s.laid[t] - s.taken[t] - came + waits));
  }
  return moved > 0.0 ? worst / moved : worst;
}

/// Straight coast across a grid of the given sides, m, whose shore lies
/// `shore` from the west in the middle of the grid; its normal toward the
/// sea points `turn` degrees counterclockwise from east, and whose shoreface
/// moves down to `depth`
inline Grid quietBed(double width, double length, double cellside,
                     double shore, double turn = 0.0,
                     double depth = kQuietDepth) {
  const int nx = static_cast<int>(std::lround(width / cellside)) + 1;
  const int ny = static_cast<int>(std::lround(length / cellside)) + 1;
  const double angle = turn * wave::kPi / 180.0;
  const double c = std::cos(angle), s = std::sin(angle);
  Grid top(nx, ny);
  for (int iy = 0; iy < ny; ++iy)
    for (int ix = 0; ix < nx; ++ix)
      top(ix, iy) = beach((ix * cellside - shore) * c +
                              (iy * cellside - 0.5 * length) * s,
                          depth);
  return top;
}

/// Coast that faces east with a bump of 400 m at the distance `middle` from
/// the southern edge; flat land at the sea level
inline Grid bumpNearEdge(double cellside, double middle) {
  const int nx = static_cast<int>(std::lround(4000.0 / cellside)) + 1;
  const int ny = static_cast<int>(std::lround(10000.0 / cellside)) + 1;
  Grid top(nx, ny);
  for (int iy = 0; iy < ny; ++iy) {
    const double y = (iy * cellside - middle) / 1200.0;
    const double shore = 1530.0 + 400.0 * std::exp(-0.5 * y * y);
    for (int ix = 0; ix < nx; ++ix)
      top(ix, iy) = std::min(0.0, beach(ix * cellside - shore, kQuietDepth));
  }
  return top;
}

/// Bar of 600 m that faces east, a lagoon of 2 m depth and 1500 m width
/// behind it, open at both edges, and the mainland. `shore` receives the shore
/// of the bar
inline Grid barBed(double cellside, double length, double& shore) {
  const int nx = static_cast<int>(std::lround(5000.0 / cellside)) + 1;
  const int ny = static_cast<int>(std::lround(length / cellside)) + 1;
  shore = 2930.0;
  Grid top(nx, ny);
  for (int iy = 0; iy < ny; ++iy)
    for (int ix = 0; ix < nx; ++ix) {
      const double sea = ix * cellside - shore;
      top(ix, iy) = sea > 0.0       ? beach(sea, kQuietDepth)
                    : sea > -600.0  ? 0.5
                    : sea > -2100.0 ? -2.0
                                    : 5.0;
    }
  return top;
}

/// The only coast of a bed, with the points that the drift follows
inline CoastLine followedCoast(const Grid& top, double cellside) {
  const double width = std::pow(
      kQuietDepth / deanFactor(settlingSpeed(kSand, 0.0)), 1.5);
  CoastSettings settings;
  settings.cellside = cellside;
  settings.level = -kCoastDepth;
  settings.spacing = std::max(cellside, width / kPointsPerWidth);
  settings.smoothing =
      std::max(kSmoothCells * cellside, kSmoothPart * width);
  settings.least_length = kLeastLine * cellside;
  CoastFinder finder;
  std::vector<CoastLine> lines;
  finder.find(top, settings, lines);
  CHECK_THAT(lines.size() == 1, "one coast");
  return lines.empty() ? CoastLine() : lines[0];
}

/// Advance of the coast in a row across it, by volume, m, if the shoreface
/// moves down to `depth`
inline double advanceByVolume(const Grid& now, const Grid& then, int iy,
                              double cellside, double depth = kQuietDepth) {
  double sum = 0.0;
  for (arma::uword ix = 0; ix < now.n_rows; ++ix)
    sum += now(ix, iy) - then(ix, iy);
  return sum * cellside / depth;
}

}  // namespace scene

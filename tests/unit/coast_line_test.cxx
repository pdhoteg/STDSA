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
    Tests of the coast as lines: which water counts, the side of the sea,
    the smoothing, the lee and the strips
\*---------------------------------------------------------------------------*/

#include <algorithm>
#include <cmath>
#include <vector>

#include "drift_cases.h"
#include "core/types.h"
#include "processes/coast_line.h"

using namespace stdsa;

namespace {

CoastSettings plain(double cellside) {
  CoastSettings s;
  s.cellside = cellside;
  s.level = 0.0;
  s.sea_level = 0.0;
  s.spacing = cellside;
  s.smoothing = 2.0 * cellside;
  s.least_length = 6.0 * cellside;
  return s;
}

/// Land inside a circle, or outside it
Grid disc(int n, double radius, double sign) {
  Grid top(n, n);
  const double m = 0.5 * (n - 1);
  for (int iy = 0; iy < n; ++iy)
    for (int ix = 0; ix < n; ++ix)
      top(ix, iy) = sign * (radius - std::hypot(ix - m, iy - m));
  return top;
}

/// Bed with the coast `shift` cells from the middle of the grid and the sea in
/// the direction of `turn` degrees counterclockwise from east. `dean`: Dean's
/// profile, otherwise a plane that falls by 1 m a cell
Grid coastBed(int n, double turn, double shift, bool dean, Point& normal) {
  const double a = turn * 0.017453292519943295;
  normal = Point(std::cos(a), std::sin(a));
  Grid top(n, n);
  const double m = 0.5 * (n - 1);
  for (int iy = 0; iy < n; ++iy)
    for (int ix = 0; ix < n; ++ix) {
      const double s =
          (ix - m) * normal.x + (iy - m) * normal.y - shift;
      top(ix, iy) = s <= 0.0 ? -0.5 * s
                    : dean   ? -1.7 * std::pow(s, 2.0 / 3.0)
                             : -s;
    }
  return top;
}

/// The contour 0.3 m below the sea, not smoothed; cells of 1 m
std::vector<CoastLine> contourOf(const Grid& top) {
  CoastSettings settings = plain(1.0);
  settings.level = -0.3;
  settings.smoothing = 0.0;
  CoastFinder finder;
  std::vector<CoastLine> lines;
  finder.find(top, settings, lines);
  return lines;
}

/// Largest distance of the contour from its true place, cells, where the bed
/// goes on beyond the wet nodes (not next to the edges)
double misplaced(double turn, bool dean) {
  const int n = 61;
  const double m = 0.5 * (n - 1);
  const double depth = dean ? std::pow(0.3 / 1.7, 1.5) : 0.3;
  double worst = 0.0;
  for (int k = 0; k <= 50; ++k) {
    Point normal;
    const double shift = 0.02 * k;
    const std::vector<CoastLine> lines =
        contourOf(coastBed(n, turn, shift, dean, normal));
    if (!CHECK(lines.size() == 1)) return 1e9;
    int count = 0;
    for (const Point& p : lines[0].points) {
      if (std::min(p.x, p.y) < 3.0 || std::max(p.x, p.y) > n - 4.0) continue;
      ++count;
      worst = std::max(worst, std::fabs((p.x - m) * normal.x +
                                        (p.y - m) * normal.y - shift -
                                        depth));
    }
    CHECK(count > 40);
  }
  return worst;
}

void place() {
  for (double turn : {0.0, 20.0, 45.0}) {
    std::printf("coast at %g degrees\n", turn);
    test::atMost("  Dean's profile, largest error, cells",
                 misplaced(turn, true), 1e-10);
    test::atMost("  plane bed, largest error, cells",
                 misplaced(turn, false), 0.5);
  }
  double worst = 0.0;
  for (int k = 0; k <= 50; ++k) {
    const double radius = 20.0 + 0.02 * k;
    const std::vector<CoastLine> lines = contourOf(disc(61, radius, 1.0));
    if (!CHECK(lines.size() == 1)) return;
    for (const Point& p : lines[0].points)
      worst = std::max(worst, std::fabs(std::hypot(p.x - 30.0, p.y - 30.0) -
                                        radius - 0.3));
  }
  test::atMost("circle, largest error, cells", worst, 0.5);
}

void sides() {
  // Dean's profile at 30 degrees to the grid, away from the edges
  Point normal;
  const Grid top = coastBed(61, 30.0, 0.0, true, normal);
  CoastFinder finder;
  std::vector<CoastLine> lines;
  finder.find(top, plain(1.0), lines);
  CHECK(lines.size() == 1 && !lines[0].closed);
  double turned = 0.0, away = 0.0;
  for (int i = 0; i < lines[0].size(); ++i) {
    const Point& n = lines[0].normals[i];
    const Point& p = lines[0].points[i];
    // Farther from the ends than both passes of the smoothing reach
    if (i < 28 || i >= lines[0].size() - 28) continue;
    turned = std::max(turned, std::hypot(n.x - normal.x, n.y - normal.y));
    away = std::max(away, std::fabs(normal.x * (p.x - 30) +
                                    normal.y * (p.y - 30)));
  }
  test::atMost("normal of a straight coast", turned, 1e-10);
  test::atMost("distance of its points from the coast, cells", away, 1e-10);
}

void smoothing() {
  // On a circle of radius R a Gaussian g leaves R e, e = exp(-(s/R)^2 / 2);
  // the second pass brings back most of the difference
  const double radius = 20.0;
  CoastFinder finder;
  std::vector<CoastLine> lines;
  CoastSettings settings = plain(1.0);
  settings.smoothing = 4.0;
  // Dean's profile around the disc, so that the contour itself is exact but
  // for the bend of the coast
  Grid bed = disc(61, radius, 1.0);
  for (double& z : bed)
    if (z < 0.0) z = -std::pow(-z, 2.0 / 3.0);
  finder.find(bed, settings, lines);
  CHECK(lines.size() == 1 && lines[0].closed);
  const double once = std::exp(-0.5 * 0.2 * 0.2);
  const double wanted =
      radius * once * (2.0 - std::exp(-0.5 * 0.204 * 0.204));
  double least = 1e9, most = 0.0, outward = 1.0;
  for (int i = 0; i < lines[0].size(); ++i) {
    const Point p = lines[0].points[i] - Point(30, 30);
    const double r = std::hypot(p.x, p.y);
    least = std::min(least, r);
    most = std::max(most, r);
    const Point& n = lines[0].normals[i];
    outward = std::min(outward, (p.x * n.x + p.y * n.y) / r);
  }
  test::near("least radius of the smoothed circle", least, wanted, 0.05);
  test::near("largest radius", most, wanted, 0.05);
  test::near("normals point outward, least cosine", outward, 1.0, 1e-3);
  // The ends of an open line are held
  std::vector<Point> open;
  for (int i = 0; i < 12; ++i) open.push_back(Point(i, i * i * 0.1));
  std::vector<Point> smooth = open;
  smoothLine(smooth, false, 1.0, 3.0);
  CHECK(smooth.front() == open.front() && smooth.back() == open.back());
}

void openSea() {
  // Sea in the east; a lake; a bay in the west that touches the edge there
  Grid top(60, 40);
  top.fill(1.0);
  for (int iy = 0; iy < 40; ++iy)
    for (int ix = 40; ix < 60; ++ix) top(ix, iy) = -1.0;
  for (int iy = 5; iy < 15; ++iy)
    for (int ix = 20; ix < 30; ++ix) top(ix, iy) = -1.0;
  for (int iy = 20; iy < 35; ++iy)
    for (int ix = 0; ix < 8; ++ix) top(ix, iy) = -1.0;
  CoastFinder finder;
  std::vector<CoastLine> lines;
  CoastSettings settings = plain(1.0);
  finder.find(top, settings, lines);
  CHECK_THAT(lines.size() == 2, "waves from all sides: sea and bay");
  settings.open_side[0] = false;
  finder.find(top, settings, lines);
  CHECK_THAT(lines.size() == 1, "no waves from the west: the sea alone");
  CHECK(!lines.empty() && lines[0].points[0].x > 35.0);
  settings.least_length = 100.0;
  finder.find(top, settings, lines);
  CHECK_THAT(lines.empty(), "short coasts are left out");
}

void saddle() {
  // Two lands that meet at a corner: joined if the mean of the four nodes
  // is land
  for (const double land : {1.5, 0.5}) {
    Grid top(40, 40);
    top.fill(-1.0);
    for (int i = 10; i < 20; ++i)
      for (int j = 10; j < 20; ++j) top(i, j) = top(i + 10, j + 10) = land;
    CoastFinder finder;
    std::vector<CoastLine> lines;
    finder.find(top, plain(1.0), lines);
    CHECK(lines.size() == (land > 1.0 ? 1u : 2u));
  }
}

void lee() {
  // A wall at x = 30, y = 10 to 20; the ways are compared with a search of
  // every half cell
  Grid top(60, 50);
  top.fill(-5.0);
  for (int iy = 10; iy <= 20; ++iy) top(30, iy) = 1.0;
  LeeFinder finder;
  finder.set(top, 10.0, -0.1);
  CHECK(finder.behindLand(Point(100, 150), Point(1, 0), 30.0, 600.0));
  CHECK(!finder.behindLand(Point(100, 150), Point(-1, 0), 30.0, 600.0));
  CHECK(!finder.behindLand(Point(100, 150), Point(1, 0), 30.0, 150.0));
  CHECK(!finder.behindLand(Point(290, 150), Point(1, 0), 30.0, 600.0));
  int wrong = 0, land = 0;
  for (int k = 0; k < 20000; ++k) {
    const double a = 0.7236 * k;
    const Point p(5.9 * ((k * 37) % 100), 4.9 * ((k * 61) % 100));
    const Point u(std::cos(a), std::sin(a));
    bool found = false;
    for (int j = 0; 30.0 + 5.0 * j <= 600.0; ++j) {
      const Point q = p + u * (30.0 + 5.0 * j);
      if (q.x < 0 || q.y < 0 || q.x > 590 || q.y > 490) continue;
      found = found || bedAt(top, 10.0, q) > -0.1;
    }
    land += found;
    wrong += found != finder.behindLand(p, u, 30.0, 600.0);
  }
  CHECK(land > 1000);
  test::atMost("ways that differ from a full search", wrong, 0);
}

void strips() {
  // A wall of land 6 cells thick: nodes in the sea beyond it do not belong
  // to the coast on this side
  Grid top(80, 60);
  for (int iy = 0; iy < 60; ++iy)
    for (int ix = 0; ix < 80; ++ix)
      top(ix, iy) = 3.0 - std::fabs(ix - 40.0);
  CoastFinder finder;
  std::vector<CoastLine> lines;
  finder.find(top, plain(1.0), lines);
  CHECK(lines.size() == 2);
  if (lines.size() != 2) return;
  const std::vector<CoastLine> one(1, lines[0]);
  StripSettings settings;
  settings.cellside = 1.0;
  settings.reach = 14.0;
  settings.seaward = 14.0;
  settings.landward = 3.0;
  StripFinder stripFinder;
  CoastStrips found;
  stripFinder.find(top, one, settings, found);
  const double side = one[0].points[0].x > 40.0 ? 1.0 : -1.0;
  int beyond = 0, wrongSign = 0;
  for (std::size_t i = 0; i < found.node.size(); ++i) {
    const double x = side * (found.node[i] % 80 - 40.0);
    if (x < -4.0) ++beyond;
    if (x == 3.0) continue;  // on the coast itself
    if ((x > 3.0) != (found.sea[i] > 0.0)) ++wrongSign;
  }
  CHECK(found.node.size() > 500);
  test::atMost("nodes beyond the land", beyond, 0);
  test::atMost("nodes on the wrong side of the coast", wrongSign, 0);
  std::vector<int> nodes = found.node;
  std::sort(nodes.begin(), nodes.end());
  CHECK(std::adjacent_find(nodes.begin(), nodes.end()) == nodes.end());
}

const test::Case kCases[] = {{"place", place},     {"sides", sides},
                                {"smoothing", smoothing},
                             {"open_sea", openSea}, {"saddle", saddle},
                             {"lee", lee},         {"strips", strips}};

}  // namespace

int main(int argc, char** argv) {
  return test::runCases(kCases, argc, argv);
}

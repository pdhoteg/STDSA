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
    Tests of the positions of the grid nodes on the map

    Prints a checksum of many positions, to compare compilers.
\*---------------------------------------------------------------------------*/

#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <string>
#include <vector>

#include "io/node_positions.h"
#include "diffusion_test_support.h"

using namespace stdsa;
using test::Checks;
using test::num;

namespace {

const double kTolerance = 1.0e-9;  // m, asked for by the task

/// Quarter turns: (east, north) of a step in x and in y, by hand
void testQuarters(Checks& check) {
  struct Case { double rotation; int xe, xn, ye, yn; };
  const Case cases[] = {
    {0.0, 1, 0, 0, 1},      {90.0, 0, -1, 1, 0},   {180.0, -1, 0, 0, -1},
    {270.0, 0, 1, -1, 0},   {-90.0, 0, 1, -1, 0},  {-180.0, -1, 0, 0, -1},
    {360.0, 1, 0, 0, 1},    {450.0, 0, -1, 1, 0},  {-3690.0, 0, 1, -1, 0}};
  const int nx = 4, ny = 3;
  const double side = 25.0, x0 = 431000.5, y0 = 5123000.25;  // m, exact
  for (const Case& c : cases) {
    const NodePositions p = nodePositions(nx, ny, side, x0, y0, c.rotation);
    bool same = p.easting.size() == 12 && p.northing.size() == 12;
    for (int iy = 0; iy < ny && same; ++iy) {
      for (int ix = 0; ix < nx; ++ix) {
        const int i = ix + iy * nx;
        same = same &&
               p.easting[i] == x0 + side * (ix * c.xe + iy * c.ye) &&
               p.northing[i] == y0 + side * (ix * c.xn + iy * c.yn);
      }
    }
    check(same, "quarter turns: " + std::to_string(c.rotation));
  }
}

/// 30 degrees, cos = sqrt(3) / 2 = 0.86602540378443865, sin = 1 / 2
void testThirty(Checks& check) {
  const NodePositions p = nodePositions(3, 2, 100.0, 1000.0, 2000.0, 30.0);
  // Node (2, 1): east 200 cos + 100 sin, north 100 cos - 200 sin
  const double east[] = {1000.0, 1086.602540378443865, 1173.20508075688773,
                         1050.0, 1136.602540378443865, 1223.20508075688773};
  const double north[] = {2000.0, 1950.0, 1900.0, 2086.602540378443865,
                          2036.602540378443865, 1986.602540378443865};
  for (int i = 0; i < 6; ++i) {
    check(std::fabs(p.easting[i] - east[i]) <= 1.0e-12 * 2000.0 &&
            std::fabs(p.northing[i] - north[i]) <= 1.0e-12 * 2000.0,
          "30 degrees, node " + std::to_string(i));
  }
}

/// Error of `position` = origin + a cos 30 + b / 2, with a and b whole
/// numbers. `long double` has only 64 bits on some computers, so the exact
/// value is kept as a sum of parts. The differences here have no rounding
/// error: near 5e6 all numbers are multiples of 2^-30.
double errorAtThirty(double position, double origin, double a, double b) {
  const double c = std::sqrt(0.75);            // cos 30, rounded
  const double rest = -std::fma(c, c, -0.75) / (2.0 * c);  // what c lacks
  const double product = a * c;
  const double lost = std::fma(a, c, -product);
  return (((position - origin) - b / 2.0) - product) - lost - a * rest;
}

/// The grid for which the task gives the largest error
void testLarge(Checks& check) {
  const int n = 2000;
  const double side = 100.0, x0 = 5000000.37, y0 = 5123456.789;  // m
  const auto from = std::chrono::steady_clock::now();
  const NodePositions p = nodePositions(n, n, side, x0, y0, 30.0);
  const double seconds = std::chrono::duration<double>(
                           std::chrono::steady_clock::now() - from).count();
  double worst = 0.0;
  for (int iy = 0; iy < n; ++iy) {
    for (int ix = 0; ix < n; ++ix) {
      const std::size_t i = ix + static_cast<std::size_t>(iy) * n;
      const double x = ix * side, y = iy * side;
      worst = std::max(worst, std::fabs(errorAtThirty(p.easting[i], x0, x,
                                                      y)));
      worst = std::max(worst, std::fabs(errorAtThirty(p.northing[i], y0, y,
                                                      -x)));
    }
  }
  std::printf("2000 x 2000 nodes: largest error %.3e m, %.4f s\n", worst,
              seconds);
  check(worst <= kTolerance, "large grid: error " + num(worst));
}

/// Distances, right angles and sense for angles all round
void testShape(Checks& check) {
  const int nx = 7, ny = 5;
  const double side = 50.0;
  double length = 0.0, angle = 0.0;
  for (int step = -40; step <= 40; ++step) {
    const double rotation = 9.7 * step;  // no multiple of 90 but 0
    const NodePositions p = nodePositions(nx, ny, side, 300.0, 700.0,
                                          rotation);
    for (int iy = 0; iy + 1 < ny; ++iy) {
      for (int ix = 0; ix + 1 < nx; ++ix) {
        const int i = ix + iy * nx;
        const double xe = p.easting[i + 1] - p.easting[i];
        const double xn = p.northing[i + 1] - p.northing[i];
        const double ye = p.easting[i + nx] - p.easting[i];
        const double yn = p.northing[i + nx] - p.northing[i];
        length = std::max(length, std::fabs(std::hypot(xe, xn) - side));
        length = std::max(length, std::fabs(std::hypot(ye, yn) - side));
        angle = std::max(angle, std::fabs(xe * ye + xn * yn) / side);
        // The second direction is left of the first: the cross product is
        // side^2 and not -side^2
        angle = std::max(angle,
                         std::fabs(xe * yn - xn * ye - side * side) / side);
      }
    }
  }
  std::printf("distances off by %.1e m, right angles by %.1e m\n", length,
              angle);
  check(length <= kTolerance, "distance of neighbours: " + num(length));
  check(angle <= kTolerance, "right angles and sense: " + num(angle));
}

void testFullTurn(Checks& check) {
  double worst = 0.0;
  for (double rotation : {0.0, 12.3, 30.0, 45.0, 135.0, -77.7, 359.9}) {
    const NodePositions a = nodePositions(50, 40, 100.0, 5.0e6, 4.0e5,
                                          rotation);
    for (double turn : {360.0, -360.0}) {
      const NodePositions b = nodePositions(50, 40, 100.0, 5.0e6, 4.0e5,
                                            rotation + turn);
      for (std::size_t i = 0; i < a.easting.size(); ++i) {
        worst = std::max(worst, std::fabs(a.easting[i] - b.easting[i]));
        worst = std::max(worst, std::fabs(a.northing[i] - b.northing[i]));
      }
    }
  }
  std::printf("a full turn changes at most %.1e m\n", worst);
  check(worst <= kTolerance, "a full turn changes " + num(worst));
}

void testSmall(Checks& check) {
  const NodePositions one = nodePositions(1, 1, 10.0, 12.5, -7.25, 33.0);
  check(one.easting == std::vector<double>{12.5} &&
          one.northing == std::vector<double>{-7.25},
        "1 by 1 node lies at the origin");
  const NodePositions column = nodePositions(1, 4, 10.0, 0.0, 0.0, 90.0);
  check(column.easting == std::vector<double>{0.0, 10.0, 20.0, 30.0} &&
          column.northing == std::vector<double>(4, 0.0),
        "1 by 4 nodes turned by 90 run to the east");
  const NodePositions row = nodePositions(4, 1, 10.0, 0.0, 0.0, 90.0);
  check(row.easting == std::vector<double>(4, 0.0) &&
          row.northing == std::vector<double>{0.0, -10.0, -20.0, -30.0},
        "4 by 1 nodes turned by 90 run to the south");
}

void printChecksum() {
  std::uint64_t sum = 14695981039346656037ull;  // start of the FNV-1a hash
  for (int step = 0; step < 3600; ++step) {
    const NodePositions p = nodePositions(5, 4, 123.4, 5.0e5, 5.0e6,
                                          0.1 * step);
    for (const std::vector<double>* v : {&p.easting, &p.northing}) {
      for (double x : *v) {
        std::uint64_t bits;
        std::memcpy(&bits, &x, sizeof(bits));
        sum = (sum ^ bits) * 1099511628211ull;  // prime of the same hash
      }
    }
  }
  std::printf("checksum of 3600 rotations: %016llx\n",
              static_cast<unsigned long long>(sum));
}

} // namespace

int main() {
  Checks check;
  testQuarters(check);
  testThirty(check);
  testLarge(check);
  testShape(check);
  testFullTurn(check);
  testSmall(check);
  printChecksum();
  return check.result();
}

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
    Tests of the direction toward the shore, one case per call:

      plane_beds     planes at 0, 30 and 90 degrees to the grid: n is their
                     normal within 1e-9, far from the edges
      plane_edges    the same planes, checked at every node up to the
                     edges and corners of the grid, and on a grid one node
                     wide
      edge_mirror    a straight Dean beach that meets a grid edge at a right
                     angle: n in the edge rows is that of the middle within
                     1e-9; with one edge node raised by 0.5 m, n at its
                     neighbours within 10 degrees of the normal of the beach;
                     with a flat at the sea level of which half the rows go
                     from 1e-6 m above to 1e-6 m below it, n between 2 and 10
                     m depth turns by less than 0.001 degrees.
                     The error of n near the edges of a Dean beach at 30
                     degrees is printed, not judged
      one_bump       a bump of 0.5 m on one cell of a ramp 1:2500 at 5 m
                     depth: n at its eight neighbours within 10 degrees of
                     the normal of the ramp
      island         a round island, slope 1:20, radius 20 cells: n within 5
                     degrees of the radius between 2 and 10 m depth
      rough_ramp     a ramp 1:2500 with 1 cm of roughness under waves for 10
                     ka: the bumps between 2 and 10 m depth are at most two
                     thirds of those that grow when n comes from the bed
                     smoothed over half a wave length only
      shared         the gradient made once for a step: waves of height 0 do
                     not count, and one condition alone gives the same bytes
                     as the call without it
      threads        the same bytes on 1, 4 and 18 threads; the hash is
                     printed to compare compilers
      speed          12 conditions on 160 x 100 nodes: the gradient takes at
                     most 10 % of the time of the waves; its time on
                     400 x 400 nodes is printed. Not judged in a build
                     with the sanitizers
\*---------------------------------------------------------------------------*/

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <functional>
#include <string>
#include <vector>

#ifdef _OPENMP
#include <omp.h>
#endif

#include "processes/shoreface.h"
#include "processes/wave_field.h"
#include "processes/wave_transport.h"
#include "wave_test_support.h"

using namespace stdsa;
using namespace stdsa::test;

namespace {

const double kDegree = kPi / 180.0;

/// Angle in degrees between n of `field` and the direction (ex, ey)
double angleTo(const WaveFieldResult& f, int ix, int iy, double ex,
               double ey) {
  const double nx = f.normal_x(ix, iy), ny = f.normal_y(ix, iy);
  return std::fabs(std::atan2(nx * ey - ny * ex, nx * ex + ny * ey)) / kDegree;
}

/// Wave field on a bed with an even roughness of 1 mm
bool field(const Grid& bed, const WaveCondition& c, double cell,
           WaveFieldResult& f, std::string& error) {
  Grid rough(bed.n_rows, bed.n_cols);
  rough.fill(0.001);
  WaveFieldSettings ws;
  ws.cellside = cell;
  return waveField(bed, rough, c, ws, f, error);
}

// Planes ---------------------------------------------------------------

int planeBeds() {
  Checks check;
  // Slope 1:100: where it is 15 m deep the smoothing is 0.2 h / slope = 300
  // m, the least of 3 cells; deeper it grows with the depth to 950 m at the
  // 47 m of the deepest node checked. So both the least and the
  // interpolated levels are used
  const int n = 241;
  const double cell = 100.0, slope = 0.01;
  // The longest level used is 12 cells; what the edges change falls as a
  // Gaussian, and beyond 8 sigma, 96 cells, it is below 1e-13
  const int margin = 100;
  for (double turn : {0.0, 30.0, 90.0}) {
    const double ex = std::cos(turn * kDegree), ey = std::sin(turn * kDegree);
    Grid bed(n, n);
    for (int iy = 0; iy < n; ++iy)
      for (int ix = 0; ix < n; ++ix)
        bed(ix, iy) = -20.0 + slope * cell *
                                  ((ix - n / 2) * ex + (iy - n / 2) * ey);
    // Waves 20 degrees off the normal; azimuths count from north, clockwise
    WaveCondition c;
    c.azimuth = 270.0 - turn + 20.0;
    c.height = 1.5;
    c.period = 9.0;
    WaveFieldResult f;
    std::string error;
    if (!check(field(bed, c, cell, f, error), error)) return 1;
    double worst = 0.0, slopeWorst = 0.0;
    double shallow = 1e300, deep = 0.0;
    WaveFieldSettings ws;
    ws.cellside = cell;
    BedGradient g;
    if (!check(shoreGradient(bed, {c}, ws, g, error), error)) return 1;
    for (int iy = 0; iy < n; ++iy)
      for (int ix = 0; ix < n; ++ix) {
        if (ix < margin || iy < margin || ix >= n - margin ||
            iy >= n - margin)
          continue;
        worst = std::max(worst, std::hypot(f.normal_x(ix, iy) - ex,
                                           f.normal_y(ix, iy) - ey));
        slopeWorst = std::max(slopeWorst,
                              std::hypot(g.x(ix, iy) - slope * ex,
                                         g.y(ix, iy) - slope * ey) / slope);
        shallow = std::min(shallow, -bed(ix, iy));
        deep = std::max(deep, -bed(ix, iy));
      }
    std::printf("plane at %.0f degrees: n off by %.2e, gradient by %.2e of "
                "the slope, %.1f to %.1f m deep\n",
                turn, worst, slopeWorst, shallow, deep);
    check(worst <= 1.0e-9, "plane at " + num(turn) + " degrees: n within "
                           "1e-9 of its normal, off by " + num(worst));
  }
  return check.result();
}

int planeEdges() {
  Checks check;
  // Slopes with a short and a long smoothing: 1:100 on cells of 100 m needs
  // the least of 3 cells up to 15 m depth, 1:2500 on cells of 500 m needs
  // 0.2 h / slope = 5 km, 10 cells, at 10 m depth
  const struct {
    double slope, cell;
  } ramps[] = {{0.01, 100.0}, {1.0 / 2500.0, 500.0}};
  const int nx = 160, ny = 100;
  for (const auto& r : ramps)
    for (double turn : {0.0, 30.0, 90.0}) {
      const double ex = std::cos(turn * kDegree), ey = std::sin(turn * kDegree);
      Grid bed(nx, ny);
      for (int iy = 0; iy < ny; ++iy)
        for (int ix = 0; ix < nx; ++ix)
          bed(ix, iy) = -10.0 + r.slope * r.cell *
                                    ((ix - nx / 2) * ex + (iy - ny / 2) * ey);
      WaveCondition c;
      c.azimuth = 270.0 - turn + 20.0;  // 20 degrees off the normal
      c.height = 1.5;
      c.period = 9.0;
      WaveFieldResult f;
      std::string error;
      if (!check(field(bed, c, r.cell, f, error), error)) return 1;
      double edge = 0.0, inside = 0.0;
      for (int iy = 0; iy < ny; ++iy)
        for (int ix = 0; ix < nx; ++ix) {
          const double off = std::hypot(f.normal_x(ix, iy) - ex,
                                        f.normal_y(ix, iy) - ey);
          const bool rim = ix == 0 || iy == 0 || ix == nx - 1 || iy == ny - 1;
          double& worst = rim ? edge : inside;
          worst = std::max(worst, off);
        }
      std::printf("plane 1:%.0f at %.0f degrees: n off by %.2e at the edge "
                  "nodes, %.2e at the others\n",
                  1.0 / r.slope, turn, edge, inside);
      check(edge <= 1.0e-9 && inside <= 1.0e-9,
            "plane 1:" + num(1.0 / r.slope) + " at " + num(turn) +
                " degrees: n within 1e-9 up to the edge");
    }
  // One node wide: smoothed along its length only
  Grid line(nx, 1);
  for (int ix = 0; ix < nx; ++ix) line(ix, 0) = -10.0 + 0.2 * (ix - nx / 2);
  WaveFieldSettings ws;
  ws.cellside = 500.0;
  BedGradient g;
  std::string error;
  if (!check(shoreGradient(line, {{270.0, 1.5, 9.0, 1.0}}, ws, g, error),
             error))
    return 1;
  double worst = 0.0;
  for (int ix = 0; ix < nx; ++ix)
    worst = std::max(worst, std::fabs(g.x(ix, 0) - 1.0 / 2500.0) * 2500.0 +
                                std::fabs(g.y(ix, 0)));
  std::printf("one node wide: gradient off by %.2e of the slope\n", worst);
  check(worst <= 1.0e-9, "one node wide: the slope of the line");
  return check.result();
}

/// Dean beach of 0.25 mm sand, h = A s^(2/3) with A = 0.067 w^0.44 (w in
/// cm/s) and s the distance to the shoreline, on 160 x 100 cells of 100 m.
/// (ex, ey) points to the land; the shoreline passes `offshore` cells from
/// the middle of the grid. The land rises by 1:100
Grid deanBeach(double ex, double ey, double offshore) {
  const int nx = 160, ny = 100;
  const double cell = 100.0;
  const double w = settlingSpeed(0.25e-3, 0.0);
  const double a = 0.067 * std::pow(100.0 * w, 0.44);
  Grid bed(nx, ny);
  for (int iy = 0; iy < ny; ++iy)
    for (int ix = 0; ix < nx; ++ix) {
      const double s =
          (offshore - (ix - nx / 2) * ex - (iy - ny / 2) * ey) * cell;
      bed(ix, iy) = s > 0.0 ? -a * std::pow(s, 2.0 / 3.0) : -0.01 * s;
    }
  return bed;
}

int edgeMirror() {
  Checks check;
  const double cell = 100.0;
  std::string error;
  // Waves 20 degrees off a coast in the east
  WaveCondition c;
  c.azimuth = 290.0;
  c.height = 1.5;
  c.period = 9.0;
  const Grid beach = deanBeach(1.0, 0.0, 60.0);
  const int nx = static_cast<int>(beach.n_rows);
  const int ny = static_cast<int>(beach.n_cols);
  WaveFieldResult f;
  if (!check(field(beach, c, cell, f, error), error)) return 1;
  double rows = 0.0, off = 0.0;
  for (int iy = 0; iy < ny; ++iy)
    for (int ix = 0; ix < nx; ++ix) {
      if (!(beach(ix, iy) < 0.0)) continue;
      const double nxv = f.normal_x(ix, iy), nyv = f.normal_y(ix, iy);
      rows = std::max(rows, std::hypot(nxv - f.normal_x(ix, ny / 2),
                                       nyv - f.normal_y(ix, ny / 2)));
      off = std::max(off, std::hypot(nxv - 1.0, nyv));
    }
  std::printf("straight Dean beach: n of all rows within %.2e of the middle "
              "row, within %.2e of the normal\n", rows, off);
  check(rows <= 1.0e-9, "n in the edge rows is that of the middle within "
                        "1e-9, off by " + num(rows));

  for (double depth : {2.0, 5.0, 10.0}) {
    // The node of the edge row nearest to this depth
    int bx = 0;
    for (int ix = 1; ix < nx; ++ix)
      if (std::fabs(beach(ix, 0) + depth) < std::fabs(beach(bx, 0) + depth))
        bx = ix;
    Grid raised = beach;
    raised(bx, 0) += 0.5;
    if (!check(field(raised, c, cell, f, error), error)) return 1;
    double worst = 0.0;
    for (int iy = 0; iy <= 1; ++iy)
      for (int ix = bx - 1; ix <= bx + 1; ++ix)
        if (ix != bx || iy != 0)
          worst = std::max(worst, angleTo(f, ix, iy, 1.0, 0.0));
    std::printf("edge node raised by 0.5 m at %.2f m depth: n of its "
                "neighbours within %.3f degrees of the normal\n",
                -beach(bx, 0), worst);
    check(worst <= 10.0, "raised edge node: n within 10 degrees, off by " +
                             num(worst));
  }

  // A flat of 20 cells in place of the land, up to the edge of the grid:
  // 1e-6 m above the sea, then in half of the rows 1e-6 m below it. Such
  // films are what the shoreface leaves in cells that it fills. The
  // direction must not jump
  Grid flat = beach;
  int shore = 0;  // first dry cell; the land is at large ix
  while (beach(shore, 0) < 0.0) ++shore;
  for (int iy = 0; iy < ny; ++iy)
    for (int ix = shore; ix < nx; ++ix)
      flat(ix, iy) = 1.0e-6;
  WaveFieldResult above, below;
  if (!check(field(flat, c, cell, above, error), error)) return 1;
  for (int iy = 0; iy < ny / 2; ++iy)
    for (int ix = shore; ix < nx; ++ix)
      flat(ix, iy) = -1.0e-6;
  if (!check(field(flat, c, cell, below, error), error)) return 1;
  double turned = 0.0;
  int nodes = 0;
  for (int iy = 0; iy < ny; ++iy)
    for (int ix = 0; ix < nx; ++ix) {
      const double h = -flat(ix, iy);
      if (h < 2.0 || h > 10.0) continue;
      turned = std::max(turned, angleTo(below, ix, iy, above.normal_x(ix, iy),
                                        above.normal_y(ix, iy)));
      ++nodes;
    }
  std::printf("flat of %d cells, half its rows through the sea level: n of "
              "%d nodes between 2 and 10 m turns by at most %.2e degrees\n",
              nx - shore, nodes, turned);
  check(nodes > 0 && turned < 1.0e-3,
        "flat at the sea level: n turns by less than 0.001 degrees, by " +
            num(turned));

  // At 30 degrees: printed only
  const double ex = std::cos(30.0 * kDegree), ey = std::sin(30.0 * kDegree);
  const Grid oblique = deanBeach(ex, ey, 0.0);
  c.azimuth = 270.0 - 30.0 + 20.0;
  if (!check(field(oblique, c, cell, f, error), error)) return 1;
  // Largest and mean angle by distance from the nearest edge: 0 to 2 cells,
  // 3 to 9 and the rest; between 2 and 10 m depth, and at every depth that
  // the waves reach (L0 / 2 = 63 m)
  for (double shallow : {2.0, 0.0}) {
    const double deep = shallow > 0.0 ? 10.0 : 63.0;
    double most[3] = {0.0, 0.0, 0.0}, sum[3] = {0.0, 0.0, 0.0};
    long count[3] = {0, 0, 0};
    for (int iy = 0; iy < ny; ++iy)
      for (int ix = 0; ix < nx; ++ix) {
        const double h = -oblique(ix, iy);
        if (!(h > shallow) || h > deep) continue;
        const int d = std::min({ix, iy, nx - 1 - ix, ny - 1 - iy});
        const int k = d <= 2 ? 0 : d <= 9 ? 1 : 2;
        const double angle = angleTo(f, ix, iy, ex, ey);
        most[k] = std::max(most[k], angle);
        sum[k] += angle;
        ++count[k];
      }
    std::printf("Dean beach at 30 degrees, %.0f to %.0f m deep: n off by at "
                "most (mean) %.2f (%.2f) degrees in the edge rows 0-2, %.2f "
                "(%.2f) in 3-9, %.2f (%.2f) further in; not judged\n",
                shallow, deep, most[0], sum[0] / count[0], most[1],
                sum[1] / count[1], most[2], sum[2] / count[2]);
  }
  return check.result();
}

// One bump -------------------------------------------------------------

// The gentle ramp of the tests
const double kRampSlope = 1.0 / 2500.0;

int oneBump() {
  Checks check;
  for (double cell : {100.0, 250.0, 500.0}) {
    // From land 2 m high to 15 m depth, the shore to the west
    const int nx = static_cast<int>(17.0 / (kRampSlope * cell));
    const int ny = 81;
    Grid bed(nx, ny);
    for (int iy = 0; iy < ny; ++iy)
      for (int ix = 0; ix < nx; ++ix)
        bed(ix, iy) = 2.0 - kRampSlope * cell * ix;
    const int bx = static_cast<int>(std::lround(7.0 / (kRampSlope * cell)));
    const int by = ny / 2;
    const double depth = -bed(bx, by);
    bed(bx, by) += 0.5;
    WaveCondition c;
    c.azimuth = 90.0;  // from the sea
    c.height = 1.0;
    c.period = 5.0;
    WaveFieldResult f;
    std::string error;
    if (!check(field(bed, c, cell, f, error), error)) return 1;
    double worst = 0.0;
    for (int dy = -1; dy <= 1; ++dy)
      for (int dx = -1; dx <= 1; ++dx)
        if (dx != 0 || dy != 0)
          worst = std::max(worst, angleTo(f, bx + dx, by + dy, -1.0, 0.0));
    std::printf("bump at %.2f m depth, cells of %.0f m: n of its neighbours "
                "within %.3f degrees of the normal of the ramp\n",
                depth, cell, worst);
    check(worst <= 10.0, "bump, cells of " + num(cell) + " m: n within 10 "
                         "degrees, off by " + num(worst));
  }
  return check.result();
}

// Island ---------------------------------------------------------------

int island() {
  Checks check;
  // A cone, 1:20, dry to 20 cells from its middle
  const int n = 121, middle = n / 2;
  const double cell = 100.0;
  Grid bed(n, n);
  for (int iy = 0; iy < n; ++iy)
    for (int ix = 0; ix < n; ++ix)
      bed(ix, iy) =
          (20.0 - std::hypot(ix - middle, iy - middle)) * cell / 20.0;
  WaveCondition c;
  c.azimuth = 250.0;
  c.height = 1.5;
  c.period = 9.0;
  WaveFieldSettings ws;
  ws.cellside = cell;
  BedGradient g;
  std::string error;
  if (!check(shoreGradient(bed, {c}, ws, g, error), error)) return 1;
  // The gradient before it is turned to the side the waves go to: it must
  // point to the middle all around
  double worst = 0.0;
  int count = 0;
  for (int iy = 0; iy < n; ++iy)
    for (int ix = 0; ix < n; ++ix) {
      const double depth = -bed(ix, iy);
      if (depth < 2.0 || depth > 10.0) continue;
      const double rx = middle - ix, ry = middle - iy;
      const double gx = g.x(ix, iy), gy = g.y(ix, iy);
      worst = std::max(worst, std::fabs(std::atan2(gx * ry - gy * rx,
                                                   gx * rx + gy * ry)) /
                                  kDegree);
      ++count;
    }
  std::printf("island: %d nodes between 2 and 10 m, n within %.3f degrees of "
              "the radius\n", count, worst);
  check(count > 0 && worst <= 5.0, "island: n within 5 degrees of the "
                                   "radius, off by " + num(worst));
  return check.result();
}

// Rough ramp -----------------------------------------------------------

/// Gradient of the bed smoothed over half a wave length only, written
/// apart from the code: passes of (1/4, 1/2, 1/4) along x and y
BedGradient halfWaveGradient(const Grid& bed, double period, double cell) {
  const int nx = static_cast<int>(bed.n_rows);
  const int ny = static_cast<int>(bed.n_cols);
  const double sigma = 0.5 * kG * period * period / (2.0 * kPi);
  const long passes = std::lround(2.0 * sigma * sigma / (cell * cell));
  Grid a = bed;
  const auto at = [](const Grid& g, int ix, int iy) {
    return g(std::min(std::max(ix, 0), static_cast<int>(g.n_rows) - 1),
             std::min(std::max(iy, 0), static_cast<int>(g.n_cols) - 1));
  };
  for (long p = 0; p < passes; ++p) {
    for (int along = 0; along < 2; ++along) {
      const Grid b = a;
      const int sx = along == 0 ? 1 : 0, sy = 1 - sx;
      for (int iy = 0; iy < ny; ++iy)
        for (int ix = 0; ix < nx; ++ix)
          a(ix, iy) = 0.5 * b(ix, iy) + 0.25 * (at(b, ix - sx, iy - sy) +
                                                at(b, ix + sx, iy + sy));
    }
  }
  BedGradient g;
  g.x.zeros(nx, ny);
  g.y.zeros(nx, ny);
  for (int iy = 0; iy < ny; ++iy)
    for (int ix = 0; ix < nx; ++ix) {
      const int spanX = std::min(ix + 1, nx - 1) - std::max(ix - 1, 0);
      const int spanY = std::min(iy + 1, ny - 1) - std::max(iy - 1, 0);
      g.x(ix, iy) = (at(a, ix + 1, iy) - at(a, ix - 1, iy)) / (spanX * cell);
      g.y(ix, iy) = (at(a, ix, iy + 1) - at(a, ix, iy - 1)) / (spanY * cell);
    }
  return g;
}

/// Bumps between 2 and 10 m depth: rms height of a node against the mean of
/// its two neighbours, across the coast (x) and along it (y)
void bumps(const Grid& bed, double& across, double& along) {
  double sx = 0.0, sy = 0.0;
  long count = 0;
  for (arma::uword iy = 1; iy + 1 < bed.n_cols; ++iy)
    for (arma::uword ix = 1; ix + 1 < bed.n_rows; ++ix) {
      const double z = bed(ix, iy);
      if (-z < 2.0 || -z > 10.0) continue;
      const double dx = z - 0.5 * (bed(ix - 1, iy) + bed(ix + 1, iy));
      const double dy = z - 0.5 * (bed(ix, iy - 1) + bed(ix, iy + 1));
      sx += dx * dx;
      sy += dy * dy;
      ++count;
    }
  across = count > 0 ? std::sqrt(sx / count) : 0.0;
  along = count > 0 ? std::sqrt(sy / count) : 0.0;
}

/// 10 ka of waves on the rough ramp in steps of 2 ka, each with its own
/// waves. `local`: n from the bed smoothed over half a wave length only
bool rampRun(const Grid& start, double cell, bool local, Grid& top,
             std::string& error) {
  const int nx = static_cast<int>(start.n_rows);
  const int ny = static_cast<int>(start.n_cols);
  // 0.25 mm sand, far more than the waves move (100 m), active layer 0.1 m
  const std::vector<double> diameter{0.25e-3}, porosity{0.4}, rough{0.0};
  const std::vector<double> settling{settlingSpeed(diameter[0], 0.0)};
  const double rock = 1.0, deposit = 100.0;
  top = start;
  Strata strata;
  if (!Strata::make(nx, ny, 1, 1, 0.1, strata, error)) return false;
  strata.beginLayer();
  for (arma::uword i = 0; i < top.n_elem; ++i) {
    if (!strata.setRock(i, &rock, error)) return false;
    strata.layDown(i, &deposit);
  }
  strata.beginLayer();
  const std::vector<WaveCondition> conditions{{90.0, 1.0, 5.0, 0.4}};
  const auto tables = depthTables(conditions);
  WaveFieldSettings ws;
  ws.cellside = cell;
  ShorefaceSettings ss;
  ss.cellside = cell;
  ss.settling = settling;
  for (double t = 0.0; t < 10.0; t += 2.0) {
    Grid ks;
    bedRoughness(strata, diameter, rough, ks);
    BedGradient toShore;
    if (local) toShore = halfWaveGradient(top, conditions[0].period, cell);
    else if (!shoreGradient(top, conditions, ws, toShore, error)) return false;
    std::vector<WaveFieldResult> fields(1);
    if (!waveField(top, ks, conditions[0], ws, toShore, fields[0], error))
      return false;
    ShoreDirection direction;
    shoreDirection(conditions, tables, fields, settling, porosity, ks, 0.0,
                   top, 1, direction);
    const DiffusivityAt k = [&](double, const Grid& z, double* d) {
      waveDiffusivity(conditions, tables, fields, settling, porosity, ks, 0.0,
                      z, 1, d);
    };
    ShorefaceReport report;
    if (!shoreface(top, strata, t, t + 2.0, k, direction, ss, report, error))
      return false;
    ss.first_increment = report.next_increment;
  }
  return true;
}

int roughRamp() {
  Checks check;
  for (double cell : {500.0, 250.0}) {
    // From land 1 m high to 14 m depth, 20 km of coast, each node moved by
    // up to 1 cm up or down
    const int nx = static_cast<int>(15.0 / (kRampSlope * cell));
    const int ny = static_cast<int>(20000.0 / cell);
    Random random(11);
    Grid bed(nx, ny);
    for (int iy = 0; iy < ny; ++iy)
      for (int ix = 0; ix < nx; ++ix)
        bed(ix, iy) = 1.0 - kRampSlope * cell * ix + random.range(-0.01, 0.01);
    Grid before, now;
    std::string error;
    if (!check(rampRun(bed, cell, true, before, error) &&
                   rampRun(bed, cell, false, now, error),
               error))
      return 1;
    double x0, y0, xOld, yOld, xNew, yNew;
    bumps(bed, x0, y0);
    bumps(before, xOld, yOld);
    bumps(now, xNew, yNew);
    std::printf("rough ramp, %d x %d cells of %.0f m, bumps across / along "
                "the coast: start %.4f / %.4f m; n from half a wave length "
                "%.4f / %.4f m; n toward the shore %.4f / %.4f m (%.2f and "
                "%.2f of them)\n",
                nx, ny, cell, x0, y0, xOld, yOld, xNew, yNew, xNew / xOld,
                yNew / yOld);
    check(xNew <= 2.0 / 3.0 * xOld, "cells of " + num(cell) + " m: bumps "
          "across the coast at most two thirds, are " + num(xNew / xOld));
    check(yNew <= 2.0 / 3.0 * yOld, "cells of " + num(cell) + " m: bumps "
          "along the coast at most two thirds, are " + num(yNew / yOld));
  }
  return check.result();
}

// Shared gradient, threads and time --------------------------------------

/// The bytes of a grid at the end of `all`
void add(std::vector<unsigned char>& all, const Grid& g) {
  const unsigned char* c = reinterpret_cast<const unsigned char*>(g.memptr());
  all.insert(all.end(), c, c + g.n_elem * sizeof(double));
}

/// The bytes of a wave field
std::vector<unsigned char> bytesOf(const WaveFieldResult& f) {
  std::vector<unsigned char> all;
  for (const Grid* g : {&f.energy, &f.hrms, &f.orbital, &f.friction,
                        &f.breaking, &f.bed_loss, &f.dir_x, &f.dir_y,
                        &f.celerity, &f.normal_x, &f.normal_y, &f.contours})
    add(all, *g);
  return all;
}

/// `count` conditions around the west, up to 3 m and 11 s
std::vector<WaveCondition> climate(int count) {
  std::vector<WaveCondition> c(count);
  for (int k = 0; k < count; ++k) {
    c[k].azimuth = 215.0 + 10.0 * k;
    c[k].height = 0.8 + 0.2 * k;
    c[k].period = 5.5 + 0.5 * k;
    c[k].share = 1.0 / count;
  }
  return c;
}

/// Gentle bed with shoals and islands, the shore in the east: from 20 m
/// depth to land 1 m high
Grid shoals(int nx, int ny, std::uint64_t seed) {
  Random random(seed);
  const Grid bumpy = randomBed(nx, ny, 100.0, random, 12);
  Grid bed(nx, ny);
  for (int iy = 0; iy < ny; ++iy)
    for (int ix = 0; ix < nx; ++ix)
      bed(ix, iy) = -20.0 + 21.0 * ix / (nx - 1) + 0.1 * bumpy(ix, iy) + 1.5;
  return bed;
}

int shared() {
  Checks check;
  const Grid bed = shoals(120, 90, 5);
  Grid rough(120, 90);
  rough.fill(0.001);
  WaveFieldSettings ws;
  ws.cellside = 100.0;
  std::string error;
  const std::vector<WaveCondition> alone{{250.0, 1.5, 9.0, 0.5}};
  // Longer waves of height 0: no waves, so they do not count
  const std::vector<WaveCondition> calm{alone[0], {250.0, 0.0, 25.0, 0.5}};
  // The same with a height count, and here L0 / 2 is 488 m, over 3 cells
  std::vector<WaveCondition> swell = calm;
  swell[1].height = 1.0;
  BedGradient a, b, c;
  WaveFieldResult given, own;
  if (!check(shoreGradient(bed, alone, ws, a, error) &&
                 shoreGradient(bed, calm, ws, b, error) &&
                 shoreGradient(bed, swell, ws, c, error) &&
                 waveField(bed, rough, alone[0], ws, a, given, error) &&
                 waveField(bed, rough, alone[0], ws, own, error),
             error))
    return 1;
  check(arma::abs(a.x - b.x).max() == 0.0 && arma::abs(a.y - b.y).max() == 0.0,
        "waves of height 0 do not count");
  check(arma::abs(a.x - c.x).max() > 0.0, "the longest waves count");
  check(bytesOf(given) == bytesOf(own),
        "one condition alone: the same bytes with and without the gradient");
  BedGradient wrong;
  wrong.x.zeros(3, 3);
  wrong.y.zeros(3, 3);
  check(!waveField(bed, rough, alone[0], ws, wrong, own, error),
        "a gradient of another size is refused");
  std::printf("shared gradient: %s\n", error.c_str());
  return check.result();
}

int threads() {
  Checks check;
  const Grid bed = shoals(200, 160, 9);
  Grid rough(200, 160);
  rough.fill(0.001);
  WaveFieldSettings ws;
  ws.cellside = 100.0;
  const std::vector<WaveCondition> conditions = climate(3);
  std::vector<unsigned char> first;
  for (int count : {1, 4, 18}) {
#ifdef _OPENMP
    omp_set_num_threads(count);
#endif
    std::string error;
    BedGradient g;
    if (!check(shoreGradient(bed, conditions, ws, g, error), error)) return 1;
    std::vector<unsigned char> all;
    add(all, g.x);
    add(all, g.y);
    for (const WaveCondition& c : conditions) {
      WaveFieldResult f;
      if (!check(waveField(bed, rough, c, ws, g, f, error), error)) return 1;
      const std::vector<unsigned char> b = bytesOf(f);
      all.insert(all.end(), b.begin(), b.end());
    }
    unsigned long long hash = 14695981039346656037ULL;  // FNV offset basis
    for (unsigned char c : all) {
      hash ^= c;
      hash *= 1099511628211ULL;  // FNV prime of 64 bits
    }
    std::printf("%2d threads: %016llx (%zu bytes)\n", count, hash, all.size());
    if (first.empty()) first = all;
    else check(all == first, "the same bytes on " + std::to_string(count) +
                                 " threads");
  }
  return check.result();
}

/// Seconds of a step on `bed`, the least of `rounds`: the gradient alone,
/// and the waves with it (gradient, fields of all conditions and direction
/// of the grains; not the movement of the grains)
bool timeStep(const Grid& bed, const std::vector<WaveCondition>& conditions,
              int rounds, double& gradient, double& waves,
              std::string& error) {
  using Clock = std::chrono::steady_clock;
  const auto since = [](Clock::time_point t) {
    return std::chrono::duration<double>(Clock::now() - t).count();
  };
  Grid rough(bed.n_rows, bed.n_cols);
  rough.fill(0.001);
  WaveFieldSettings ws;
  ws.cellside = 100.0;
  const auto tables = depthTables(conditions);
  const std::vector<double> settling{settlingSpeed(0.25e-3, 0.0)};
  const std::vector<double> porosity{0.4};
  gradient = waves = 1e300;  // above every time
  for (int r = 0; r < rounds; ++r) {
    const auto begin = Clock::now();
    BedGradient g;
    if (!shoreGradient(bed, conditions, ws, g, error)) return false;
    gradient = std::min(gradient, since(begin));
    std::vector<WaveFieldResult> fields(conditions.size());
    for (std::size_t k = 0; k < conditions.size(); ++k)
      if (!waveField(bed, rough, conditions[k], ws, g, fields[k], error))
        return false;
    ShoreDirection direction;
    shoreDirection(conditions, tables, fields, settling, porosity, rough, 0.0,
                   bed, 1, direction);
    waves = std::min(waves, since(begin));
  }
  return true;
}

int speed() {
  Checks check;
  const std::vector<WaveCondition> conditions = climate(12);
  for (int count : {1, 6}) {
#ifdef _OPENMP
    omp_set_num_threads(count);
#endif
    std::string error;
    double gradient, waves;
    if (!check(timeStep(shoals(160, 100, 9), conditions, 3, gradient, waves,
                        error), error))
      return 1;
    std::printf("160 x 100, %d threads: gradient %.4f s of %.4f s for 12 "
                "conditions (%.1f %%)\n",
                count, gradient, waves, 100.0 * gradient / waves);
#ifdef STDSA_SANITIZED
    // The sanitizers slow the plain loop of the filter several times more
    // than the rest of the waves, so the share says nothing in this build
    std::printf("  not judged: built with the sanitizers\n");
#else
    check(gradient <= 0.1 * waves, "the gradient within 10 % of the waves on " +
          std::to_string(count) + " threads, is " + num(gradient / waves));
#endif
    if (!check(timeStep(shoals(400, 400, 9), conditions, 1, gradient, waves,
                        error), error))
      return 1;
    std::printf("400 x 400, %d threads: gradient %.3f s of %.3f s for 12 "
                "conditions (%.1f %%)\n",
                count, gradient, waves, 100.0 * gradient / waves);
  }
  return check.result();
}

}  // namespace

int main(int argc, char** argv) {
  const std::string name = argc > 1 ? argv[1] : "";
  const struct {
    const char* name;
    std::function<int()> run;
  } cases[] = {{"plane_beds", planeBeds}, {"plane_edges", planeEdges},
               {"edge_mirror", edgeMirror}, {"one_bump", oneBump},
               {"island", island},        {"rough_ramp", roughRamp},
               {"shared", shared},        {"threads", threads},
               {"speed", speed}};
  for (const auto& c : cases)
    if (name == c.name) return c.run();
  std::printf("unknown case '%s'\n", name.c_str());
  return 2;
}

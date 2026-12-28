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
    Diffusivity of slope dispersion for each grain class and node

    The groups are added in their order, so each value is formed by the same
    operations whatever the number of threads.
\*---------------------------------------------------------------------------*/

#include "processes/slope_dispersion.h"

#include <algorithm>
#include <cmath>

namespace stdsa {

namespace {

#ifdef _OPENMP
// Grids with fewer nodes run on one thread; the work of a node is a few
// nanoseconds, below the cost of starting the threads
const long kParallelNodes = 1024;
#endif

/// Value of a curve at x: 1 if empty, linear between the points, constant
/// beyond the ends. Of two points with the same x the later one counts.
double curveAt(const Curve& curve, double x) {
  if (curve.empty()) return 1.0;
  if (!(x > curve.front().x)) return curve.front().y;
  if (!(x < curve.back().x)) return curve.back().y;
  // First point beyond x; the one before it is at or below x
  const auto after = std::upper_bound(
    curve.begin(), curve.end(), x,
    [](double value, const Point& p) { return value < p.x; });
  const Point& b = *after;
  const Point& a = *(after - 1);
  return a.y + (b.y - a.y) * ((x - a.x) / (b.x - a.x));
}

std::string groupName(std::size_t g) {
  return "dispersion group " + std::to_string(g + 1) + ": ";
}

bool validValue(double v) { return v >= 0.0 && std::isfinite(v); }

/// Checks a multiplier curve: finite rising x, values at least 0
bool checkCurve(const Curve& curve, const std::string& name,
                const char* what, const char* axis, std::string& error) {
  for (std::size_t i = 0; i < curve.size(); ++i) {
    if (!std::isfinite(curve[i].x) ||
        (i > 0 && curve[i].x < curve[i - 1].x)) {
      error = name + "`" + what + "` must have rising, finite " + axis;
      return false;
    }
    if (!validValue(curve[i].y)) {
      error = name + "`" + what + "` must have values of at least 0";
      return false;
    }
  }
  return true;
}

} // namespace

void slopeDiffusivity(const std::vector<SlopeDispersionGroup>& groups,
                      const Curve& sea_level, double time, const Grid& top,
                      int classes, double* d) {
  const long nodes = static_cast<long>(top.n_elem);
  const double* h = top.memptr();
  const double sea = sea_level.empty() ? 0.0 : curveAt(sea_level, time);
  std::fill(d, d + nodes * classes, 0.0);
  for (const SlopeDispersionGroup& group : groups) {
    const double inTime = curveAt(group.time_curve, time);
    const bool one = group.diffusivity.size() == 1;
    const double* given = group.diffusivity.data();
    const double* map = group.map.is_empty() ? nullptr : group.map.memptr();
#ifdef _OPENMP
#pragma omp parallel for schedule(static) if (nodes >= kParallelNodes)
#endif
    for (long i = 0; i < nodes; ++i) {
      const double factor = curveAt(group.level_curve, h[i] - sea) * inTime *
                            (map ? map[i] : 1.0);
      double* row = d + i * classes;
      for (int k = 0; k < classes; ++k) {
        row[k] += given[one ? 0 : k] * factor;
      }
    }
  }
}

bool checkSlopeDispersion(const std::vector<SlopeDispersionGroup>& groups,
                          int classes, int nx, int ny, std::string& error) {
  if (classes < 1) {
    error = "slope dispersion needs at least one grain class";
    return false;
  }
  for (std::size_t g = 0; g < groups.size(); ++g) {
    const SlopeDispersionGroup& group = groups[g];
    const std::string name = groupName(g);
    const std::size_t count = group.diffusivity.size();
    if (count != 1 && count != static_cast<std::size_t>(classes)) {
      error = name + "`diffusivity` has " + std::to_string(count) +
              " values; give one value, or one per grain class (" +
              std::to_string(classes) + ")";
      return false;
    }
    for (double v : group.diffusivity) {
      if (!validValue(v)) {
        error = name + "`diffusivity` must be at least 0 (m²/ka)";
        return false;
      }
    }
    if (!checkCurve(group.level_curve, name, "level_curve", "heights",
                    error) ||
        !checkCurve(group.time_curve, name, "time_curve", "times", error)) {
      return false;
    }
    if (!group.map.is_empty()) {
      if (static_cast<long>(group.map.n_rows) != nx ||
          static_cast<long>(group.map.n_cols) != ny) {
        error = name + "`map` has " + std::to_string(group.map.n_rows) +
                " x " + std::to_string(group.map.n_cols) +
                " nodes, but the grid has " + std::to_string(nx) + " x " +
                std::to_string(ny);
        return false;
      }
      for (double v : group.map) {
        if (!validValue(v)) {
          error = name + "`map` must have values of at least 0";
          return false;
        }
      }
    }
  }
  return true;
}

std::string slopeFactorRefused(int group) {
  return "dispersion group " + std::to_string(group) +
         ": `factor` is no longer used; give `diffusivity` in m²/ka for "
         "each grain class (FILE_FORMATS.md, section 4)";
}

} // namespace stdsa

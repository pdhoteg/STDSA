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
    Settings of a group of rivers: checks, and values that follow from them
\*---------------------------------------------------------------------------*/

#include "processes/river_settings.h"

#include <algorithm>
#include <cmath>

namespace stdsa {

namespace {

// Values of a source before its supply: x, y, water
const std::size_t kBeforeSupply = 3;

double curveAt(const Curve& curve, double x) {
  if (x <= curve.front().x) return curve.front().y;
  if (x >= curve.back().x) return curve.back().y;
  std::size_t i = 1;
  while (curve[i].x < x) ++i;
  const Point& a = curve[i - 1];
  const Point& b = curve[i];
  return a.y + (b.y - a.y) * ((x - a.x) / (b.x - a.x));
}

} // namespace

bool edgeFromName(const std::string& name, Edge& edge) {
  if (name.empty()) edge = Edge::lowest;
  else if (name == "west") edge = Edge::west;
  else if (name == "east") edge = Edge::east;
  else if (name == "south") edge = Edge::south;
  else if (name == "north") edge = Edge::north;
  else return false;
  return true;
}

double curveMean(const Curve& curve, double begin, double end) {
  if (curve.empty()) return 1.0;
  if (!(end > begin)) return curveAt(curve, begin);
  // The trapezoids between the corners inside the time are exact
  double x = begin;
  double y = curveAt(curve, begin);
  double area = 0.0;
  const auto add = [&](double nextX, double nextY) {
    area += (nextX - x) * (y + nextY) / 2.0;
    x = nextX;
    y = nextY;
  };
  for (const Point& p : curve) {
    if (p.x > begin && p.x < end) add(p.x, p.y);
  }
  add(end, curveAt(curve, end));
  return area / (end - begin);
}

double rockFallRate(double erodibility, double discharge, double slope) {
  return erodibility * std::sqrt(discharge) * slope;
}

std::vector<std::string> checkRiverGroup(const RiverGroup& group, int classes,
                                         int nx, int ny, double cellside) {
  std::vector<std::string> faults;
  const auto fault = [&](const std::string& text) {
    faults.push_back(group.name + ": " + text);
  };
  if (group.has_factor) {
    fault("factor is no longer used: multiply the water instead");
  }
  if (group.has_rework_factor) {
    fault("rework_factor is no longer used: the river now takes and leaves "
          "sediment by its transport law; remove the line");
  }
  if (!(group.flood_share > 0.0 && group.flood_share <= 1.0)) {
    fault("flood_share must be above 0 and at most 1");
  }
  if (!(group.ridge_width >= 1.0) || !std::isfinite(group.ridge_width)) {
    fault("ridge_width must be 1 or more river widths");
  }
  if (!(group.breakout_height > 0.0) ||
      !std::isfinite(group.breakout_height)) {
    fault("breakout_height must be above 0 river depths");
  }
  if (!(group.mud_with_sand >= 0.0) || !std::isfinite(group.mud_with_sand)) {
    fault("mud_with_sand must be 0 or more");
  }
  if (!(group.rock_erodibility >= 0.0) ||
      !std::isfinite(group.rock_erodibility)) {
    fault("rock_erodibility must be 0 or more");
  }
  Edge edge;
  if (!edgeFromName(group.open_edge, edge)) {
    fault("open_edge must be west, east, south or north");
  }
  const auto checkCurve = [&](const Curve& curve, const std::string& name) {
    for (std::size_t i = 0; i < curve.size(); ++i) {
      if (!std::isfinite(curve[i].x) || !std::isfinite(curve[i].y) ||
          curve[i].y < 0.0) {
        fault(name + " has a value that is negative or not a number");
        return;
      }
      if (i > 0 && !(curve[i].x > curve[i - 1].x)) {
        fault(name + " must have its points in the order of time");
        return;
      }
    }
  };
  checkCurve(group.time_curve, "time_curve");
  checkCurve(group.water_curve, "water_curve");

  if (group.sources.empty()) fault("has no sources");
  const std::size_t length = kBeforeSupply + static_cast<std::size_t>(classes);
  for (std::size_t i = 0; i < group.sources.size(); ++i) {
    const std::vector<double>& source = group.sources[i];
    const std::string name = "source " + std::to_string(i + 1) + " ";
    if (source.size() != length) {
      fault(name + "has " + std::to_string(source.size()) +
            " values: give x, y, the water, and the supply of each of the " +
            std::to_string(classes) + " classes");
      continue;
    }
    if (!std::all_of(source.begin(), source.end(),
                     [](double v) { return std::isfinite(v); })) {
      fault(name + "has a value that is not a number");
      continue;
    }
    if (source[0] < 0.0 || source[0] > (nx - 1) * cellside ||
        source[1] < 0.0 || source[1] > (ny - 1) * cellside) {
      fault(name + "lies outside the grid: move it inside");
    }
    if (!(source[2] > 0.0)) {
      fault(name + "needs water above 0 m3/s");
    }
    if (std::any_of(source.begin() + kBeforeSupply, source.end(),
                    [](double v) { return v < 0.0; })) {
      fault(name + "has a negative supply: give 0 or more");
    }
  }
  return faults;
}

} // namespace stdsa

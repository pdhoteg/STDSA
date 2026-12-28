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
    The submarine fan on which several tests run

    A slope of 0.05 goes over into one of 0.008 at 4 km from the source. A
    canyon 40 m deep runs down the slope and gets shallow from there to its
    end at 5 km. The floor is bare rock of sand and mud. The whole can be
    turned on the grid.
\*---------------------------------------------------------------------------*/

#pragma once

#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <string>
#include <vector>

#include "processes/turbidity_currents.h"

namespace stdsa {

struct Fan {
  double side;               // of a cell (m)
  int n;                     // nodes along x and y
  double ax, ay;             // direction down the slope
  double x, y;               // the source
  Grid before, top;
  Strata strata;
  TurbiditySettings settings;
  std::vector<TurbiditySource> sources;
  Grid speed, thickness;
  TurbidityReport report;
  std::string error;

  static constexpr double kSize = 16000.0;  // of the basin (m)

  /// Height of the floor `a` metres down the slope from the source and `b`
  /// metres beside the axis
  static double floorAt(double a, double b) {
    const double slope =
      a < 4000.0 ? -100.0 - 0.05 * a : -300.0 - 0.008 * (a - 4000.0);
    const double depth =
      40.0 * std::max(0.0, std::min(1.0, (5000.0 - a) / 1000.0));
    const double part = b / 400.0;
    return slope - depth * std::exp(-part * part);
  }

  /// `degrees` turns the slope; `sand` is the share of sand in the rock, and
  /// in deposits of the thickness `cover` (m) on it; `depth` is the thickness
  /// of the active layer (m)
  explicit Fan(double cellside, double degrees = 0.0, double cover = 0.0,
               double sand = 0.3, double depth = 0.5)
    : side(cellside), n(static_cast<int>(kSize / cellside + 0.5) + 1) {
    const double angle = degrees * std::acos(-1.0) / 180.0;
    ax = std::cos(angle);
    ay = std::sin(angle);
    x = 4000.0;
    y = degrees == 0.0 ? kSize / 2.0 : 4000.0;
    top.set_size(n, n);
    for (int iy = 0; iy < n; ++iy) {
      for (int ix = 0; ix < n; ++ix) {
        const double dx = ix * side - x;
        const double dy = iy * side - y;
        top(ix, iy) = floorAt(dx * ax + dy * ay, dy * ax - dx * ay);
      }
    }
    before = top;
    Strata::make(n, n, 2, 1, depth, strata, error);
    strata.beginLayer();
    const double rock[] = {sand, 1.0 - sand};
    const double bed[] = {sand * cover, (1.0 - sand) * cover};
    for (long node = 0; node < static_cast<long>(n) * n; ++node) {
      strata.setRock(node, rock, error);
      if (cover > 0.0) strata.layDown(node, bed);
    }
    strata.beginLayer();
    settings.cellside = side;
    settings.period = 1.0;
    settings.duration = 6.0 * 3600.0;
    settings.diameter = {0.12e-3, 0.02e-3};
    settings.settling = {0.01109, 3.0e-4};
    settings.porosity = {0.4, 0.4};
    // 12 000 m3/s with 1 % of grains, half of them sand; pores of 40 %
    sources = {{x, y, 400.0, 12000.0, {100.0, 100.0}}};
  }

  bool run(int events, const TurbidityMethod& method = TurbidityMethod(),
           const Grid* erodible = nullptr) {
    const double sea = 0.0;
    return runTurbidityWith(method, top, strata, 0.0, events, 0.0, sea,
                            sources, settings, speed, thickness, report,
                            error, erodible);
  }

  struct Shape {
    double centre = 0.0;     // of the deposit, from the source (km)
    double spread = 0.0;     // standard deviation across the axis (km)
    double area = 0.0;       // above 10 % of the greatest thickness (km2)
    double thickest = 0.0;   // m
    double cut = 0.0;        // deepest erosion (m)
  };

  Shape shape() const {
    Shape result;
    const Grid change = top - before;
    double sum = 0.0, along = 0.0, across = 0.0, square = 0.0;
    for (int iy = 0; iy < n; ++iy) {
      for (int ix = 0; ix < n; ++ix) {
        const double laid = std::max(0.0, change(ix, iy));
        const double dx = ix * side - x;
        const double dy = iy * side - y;
        const double b = dy * ax - dx * ay;
        sum += laid;
        along += laid * (dx * ax + dy * ay);
        across += laid * b;
        square += laid * b * b;
      }
    }
    across /= sum;
    result.centre = along / sum / 1000.0;
    result.spread = std::sqrt(square / sum - across * across) / 1000.0;
    result.thickest = change.max();
    result.cut = -std::min(0.0, change.min());
    for (double laid : change) {
      if (laid > 0.1 * result.thickest) result.area += side * side / 1.0e6;
    }
    return result;
  }
};

} // namespace stdsa

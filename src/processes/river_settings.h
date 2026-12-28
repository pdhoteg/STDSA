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

#pragma once

#include <string>
#include <vector>

#include "core/types.h"
#include "processes/drainage.h"

namespace stdsa {

/// The values of one [[channel]] group as they stand in the run file
struct RiverGroup {
  std::string name = "[[channel]]";  // for the messages
  std::vector<std::vector<double>> sources;  // x, y, water, supply per class
  Curve time_curve;                  // multiplies the sediment against time, ka
  Curve water_curve;                 // multiplies the water against time, ka
  double flood_share = 0.1;          // median of 201 rivers (Hayden et al. 2021)
  double ridge_width = 6;            // levees of 2.5 river widths on each side
  double breakout_height = 0.7;      // median of ridges (Jobe et al. 2020)
  double mud_with_sand = 1;          // Parker et al. (2008)
  double rock_erodibility = 8;       // m/ka per (m³/s)^½ and unit slope: 1e-6
                                     // per year for drainage area
  std::string open_edge;             // empty: the lowest edge
  bool has_factor = false;           // whether the group has these old keys
  bool has_rework_factor = false;
};

/// Checks a group for a grid of nx * ny nodes and the number of grain
/// classes. Returns one message per fault; none if all is well.
std::vector<std::string> checkRiverGroup(const RiverGroup& group, int classes,
                                         int nx, int ny, double cellside);

/// Edge with this name; an empty name is the lowest edge
bool edgeFromName(const std::string& name, Edge& edge);

/// Mean of a curve over a time. Between its points the curve is straight;
/// before the first and after the last point it keeps their value. A curve
/// without points is 1.
double curveMean(const Curve& curve, double begin, double end);

/// Greatest rate at which a river cuts into rock, m/ka: k Q^½ S
double rockFallRate(double erodibility, double discharge, double slope);

} // namespace stdsa

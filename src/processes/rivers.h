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
    Rivers and lakes

    Rivers enter the grid at sources, run to the sea, to lakes or out of the
    grid, build ridges and leave them, and exchange sediment with the strata.
\*---------------------------------------------------------------------------*/

#pragma once

#include <functional>
#include <string>
#include <vector>

#include "core/strata.h"
#include "core/types.h"
#include "processes/drainage.h"

namespace stdsa {

struct RiverSource {
  double x = 0, y = 0, water = 0;    // m, m, m³/s in flood
  std::vector<double> supply;        // per type, m³/s with pores
};
struct RiverSettings {
  double cellside = 0, flood_share = 0.1, ridge_width = 6,
         breakout_height = 0.7, mud_with_sand = 1;
  Edge open_edge = Edge::lowest;
  std::vector<double> diameter, settling, porosity;   // per type
  /// Greatest fall of firm ground, m/ka, from node, Q and S; infinite if loose
  std::function<double(long, double, double)> max_fall;
};
struct RiverState {
  /// Nodes of each river from its source on, with all reaches. At a lake
  /// the node where the river comes in is followed by -1 and the sill. The
  /// last node is the mouth, the node of another river, or on the open edge.
  std::vector<std::vector<long>> courses;
  std::vector<double> pack() const;
  bool unpack(const std::vector<double>& numbers, std::string& error);
};
struct RiverReport {
  std::vector<double> in, out, laid, taken;   // per type, m³ with pores
  long increments = 0, steps_forward = 0, breakouts = 0;
  long lakes = 0;                             // on the courses at the end
  std::string notes;
};

/// Moves all rivers over one step. The strata need at least one layer.
bool moveRivers(Grid& top, Strata& strata, double duration_ka,
                double sea_begin, double sea_end,
                const std::vector<RiverSource>& sources,
                const RiverSettings& settings, RiverState& state,
                RiverReport& report, std::string& error);

} // namespace stdsa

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
    Bed of one reach of a river over one increment of time

    The bed rises or falls until the slope at each node can carry the sand that
    arrives (backward Euler). Where it rises, the ridge beside the river rises
    with it. Rock and firm ground fall no faster than their limit.
\*---------------------------------------------------------------------------*/

#pragma once

#include <string>
#include <vector>

#include "processes/river_channel.h"

namespace stdsa {

/// One reach for one increment. All arrays have one value per course node;
/// ridge heights lie one node after the other.
struct ReachProblem {
  std::vector<double> bed;           // e0
  std::vector<double> distance;      // to the next node
  std::vector<std::vector<double>> ridge;  // heights of the ridge nodes that can rise
  std::vector<double> fall_area;     // m², area that falls with the node
  std::vector<double> mobility;      // sum of F m
  std::vector<double> max_fall;      // m in this increment; may be infinite
  std::vector<double> mud_factor;    // volume laid per volume of sand laid
  double cell_area = 0, duration = 0, porosity = 0, flood_share = 0;
  double load_in = 0;                // m³/s of grains
  double level_below = 0;            // height after the last node
};
struct ReachResult {
  std::vector<double> bed;           // e
  std::vector<double> load;          // q after each node
  int solves = 0, rounds = 0;        // Newton steps, and sets of held nodes
};

/// Solves the increment. Returns false with a text if it finds no solution;
/// a shorter increment may then have one.
bool solveReach(const ReachProblem& problem, const RiverChannel& channel,
                ReachResult& result, std::string& error);

} // namespace stdsa

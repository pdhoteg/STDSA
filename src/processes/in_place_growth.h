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
    Growth in place on the grid: all nodes and all groups

    Every node is computed on its own, see column_growth.h. The sediment of
    all groups is laid down together, as one mixture. The result does not
    depend on the number of threads.
\*---------------------------------------------------------------------------*/

#pragma once

#include <string>
#include <vector>

#include "core/piecewise_curve.h"
#include "core/strata.h"
#include "core/types.h"
#include "processes/column_growth.h"
#include "processes/growth_laws.h"
#include "processes/vertical_motion.h"

namespace stdsa {

/// What grew in one step
struct GrowthReport {
  std::vector<double> volume;    // per type of the strata, m3
  double thickest = 0;           // greatest thickness at a node, m
  long divisions = 0;            // greatest number of divisions in time
  long unresolved = 0;           // nodes that needed more than the limit
};

/// Growth from time `begin` to `end`, ka. `share[g]` is the product of all
/// factors of group g that are constant in the step, one value per node.
/// `motion` is null if the crust is at rest; `motion_done` says whether `top`
/// contains its motion of this step already. The strata need a layer. On an
/// error the text says why, and nothing is changed.
bool growInPlace(Grid& top, Strata& strata, double begin, double end,
                 const PiecewiseCurve& sea,
                 const std::vector<GrowthGroup>& groups,
                 const std::vector<Grid>& share, const VerticalMotion* motion,
                 bool motion_done, double cell_area, GrowthReport& report,
                 std::string& error);

/// Waves that blow for a part of the time
struct GrowthWaves {
  double time_share = 1;
  double period = 0;             // s
  Grid orbital;                  // velocity of the water at the bed, m/s
  Grid power;                    // power that the waves lose; may be empty
                                 // if no group has an energy curve
};

/// The product of all factors of a group that are constant in a step: map,
/// motion of the water, suspended sediment and the curves against the waves.
/// `suspended` is the sediment that settles, m/ka, and may be empty for 0.
/// The factors that depend on the waves are multiplied for each condition,
/// and the products are averaged by the share of the time.
bool growthShare(int nx, int ny, const GrowthFactors& factors,
                 const std::vector<GrowthWaves>& waves, const Grid& suspended,
                 Grid& share, std::string& error);

} // namespace stdsa

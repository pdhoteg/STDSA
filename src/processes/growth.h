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
    In-situ growth of sediment (carbonates, aggradation)
\*---------------------------------------------------------------------------*/

#pragma once

#include "../core/column_grid.h"

namespace stdsa {

/// Settings of the growth ([[growth]]; one entry per group)
struct GrowthInput {
  Vec factor; // factor: growth rate (m/ka)
  Vec sed_id; // sed_id: sediment grown (1 = SED1, ...)
  CurveList level_curve; // level_curve: factor vs depth (2-col)
  Volume map; // map: factor map of each group
  CurveList time_curve; // time_curve: factor vs time
  CurveList energy_curve; // energy_curve: factor vs wave energy
  CurveList clarity_curve; // clarity_curve: factor vs turbidity
};

/// Grow or accumulate sediments in situ
bool growSediment(Grid& top, // top (updated)
  ColumnGrid& columns, // sediments (updated)
  float timebeg, float timeend, // times in ka
  const Curve& time_sealevel_curve, // sea level curve
  const GrowthInput& in, // growth keywords
  const Grid& energy_map, // wave energy (empty: no effect)
  const Grid& turbidity_map); // turbidity (empty: no effect)

/// Whether any active group has a clarity curve
bool growthUsesClarity(const GrowthInput& in);

/// Thickness (m) of the sediment that is not grown (no group's sed_id),
/// above the basement, at each node
void clasticThickness(const ColumnGrid& columns, const GrowthInput& in,
  Grid& thick);

/// Turbidity (m/ka): the rate at which sediment that is not grown built up
/// under water in the step (thickness now minus thickness before, over
/// duration), spread out by smoothing to the turbid water around it
void turbidityMap(const ColumnGrid& columns, const GrowthInput& in,
  const Grid& top, float sealevel, const Grid& before, float duration,
  Grid& turbidity);

} // namespace stdsa

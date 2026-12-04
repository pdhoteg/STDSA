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

/// Growth keywords as read (one entry per GROWTH_FACTOR group)
struct GrowthInput {
  Vec factor; // GROWTH_FACTOR: growth rate (m/ka)
  Vec sed_id; // GROWTH_SED_ID: sediment grown (1 = SED1, ...)
  CurveList level_curve; // LEVEL_GROWTH_CURVE: factor vs depth (2-col)
  Volume map; // GROWTH_MAP: factor map of each group
  CurveList time_curve; // TIME_GROWTH_CURVE: factor vs time
  CurveList erg_curve; // ERG_GROWTH_CURVE: factor vs wave energy
  CurveList clarity_curve; // CLARITY_GROWTH_CURVE: NOT USED YET
};

/// Grow or accumulate sediments in situ
bool growSediment(Grid& top, // top (updated)
  ColumnGrid& columns, // sediments (updated)
  float timebeg, float timeend, // times in ka
  const Curve& time_sealevel_curve, // sea level curve
  const GrowthInput& in, // growth keywords
  const Grid& erg_map, // wave energy (empty: no effect)
  const Grid& clarity_map); // NOT USED YET

} // namespace stdsa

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
    Slope and wave dispersion of sediment (diffusion)
\*---------------------------------------------------------------------------*/

#pragma once

#include "../core/column_grid.h"

namespace stdsa {

class Stability; // ../model/stability.h

/// Settings of the dispersion ([[dispersion]]; one entry per group)
struct DispersionInput {
  Vec factor; // factor: diffusion coefficient
  CurveList level_curve; // level_curve: factor vs depth (2-col)
  CurveList time_curve; // time_curve: factor vs time (2-col)
  Volume map; // map: factor map of each group
};

/// Move sediments according to dispersion
bool disperseSediment(Grid& top, // top (updated)
  ColumnGrid& columns, // sediments (updated)
  const float cellside, // cell side in m
  const float timebeg, const float timeend, // times in ka
  const Curve& time_sealevel_curve, // sea level curve
  const DispersionInput& in, // dispersion settings
  Stability* st = nullptr); // increments and their record (none: as before)

/// Move sediments according to wave energy
bool disperseByWaves(Grid& top, // top (updated)
  ColumnGrid& columns, // sediments (updated)
  const float cellside, // cell side in m
  const float timebeg, const float timeend, // times in ka
  const float wave_sed_factor, // factor
  const Grid& wave_energy_map, // wave energy map
  Stability* st = nullptr); // increments and their record

/// Process a single increment of sediment movement
bool dispersionIncrement(Grid& topused, // top (updated)
  ColumnGrid& columns, // sediments (updated)
  const Grid& coeffs_map,
  const float coeff, // coefficient
  bool merge = true); // whether to merge down (true except for channels)

} // namespace stdsa

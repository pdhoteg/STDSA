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
    Backstripping: decompaction of the deposits and the tectonic
    subsidence they record, after the last step

    For the end of each step k the layers laid down up to k are taken out
    of the final columns, the younger ones stripped off, and moved back up
    to the surface: each keeps its solid and takes the thickness the
    porosity law of [compaction] gives at its depth at time k (the
    decompacted thickness). The column of S_k metres, with mean bulk
    density rho_s (pore water and grains), is replaced by water in local
    (Airy) isostasy:
        Y_k = S_k (rho_m - rho_s) / (rho_m - rho_w) + W_k
              - dSL_k rho_m / (rho_m - rho_w),
    W_k the water depth at time k (sea level less the surface, both as the
    run had them; negative on land) and dSL_k the sea-level change since
    the start. Y_k - Y_0 is the tectonic subsidence since the start of the
    run, what the basement would have done without the sediment load and
    the sea-level change.
\*---------------------------------------------------------------------------*/

#pragma once

#include <vector>

#include "compaction.h"

namespace stdsa {

struct BackstripInput {
  bool on = false; // A [backstrip] table is given
  Vec grain_density; // grain_density: per sediment, or one value (kg/m3)
  float mantle_density = 3300; // mantle_density (kg/m3)
  float water_density = 1030; // water_density (kg/m3)
};

/// Thickness a layer of thickness h with its top at depth z1 has when its
/// top is at depth z2 (deeper: compacted; shallower: decompacted; the
/// solid is kept; phi0, c: porosity law of the layer)
double thicknessAtDepth(double h, double z1, double z2, double phi0,
  double c);

/// Backstrip the final columns. layers[k], water[k] and sea[k] (k = 0 ..
/// steps): number of layers of each column (the basement included), water
/// depth and sea level at the start (k = 0) and at the end of each step.
/// The deposit of steps up to k is the layers below the fewest a column
/// had from step k on (erosion takes whole layers off the top, and later
/// steps add new ones). thickness and subsidence get one slice per step:
/// decompacted thickness of the deposits and tectonic subsidence since
/// the start (m, positive down)
void backstripColumns(const ColumnGrid& columns,
  const std::vector<Grid>& layers, const CompactionInput& compaction,
  const BackstripInput& in, const std::vector<Grid>& water,
  const std::vector<float>& sea, Volume& thickness, Volume& subsidence);

} // namespace stdsa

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
    Sheet flow: unconfined flow from source maps over the land surface, the
    sediment it erodes and deposits, and the plume where it reaches the sea
\*---------------------------------------------------------------------------*/

#pragma once

#include "../core/column_grid.h"

namespace stdsa {

class Stability; // ../model/stability.h

/// Settings of the sheet flow ([[sheet_flow]]; one entry per group)
struct SheetFlowInput {
  Vec factor; // factor: discharge (m3/s) per unit of the source map
  float sed_factor = 0; // sed_factor: sediment carried, one for all
  float plume_length = 2000; // plume_length: plume length (m) of the
                             // finest sediment, one for all
  CurveList time_curve; // time_curve: factor vs time (2-col)
  Volume map; // map: source map of each group
};

/// Settling velocity (m/s) of a grain of diameter diam (mm) in water
float settlingVelocity(float diam);

/// Source discharge (m3/s) of all groups at the given time
void sheetFlowSources(const SheetFlowInput& in, float time, int nx, int ny,
  Grid& src);

/// Move sediment by sheet flow from timebeg to timeend (ka) at sea level
/// sealevel. The water runs from the sources down the land surface, split
/// among the lower neighbours by slope. It carries sed_factor * discharge
/// * slope * time (m3) of sediment: it erodes where it carries less and
/// deposits, coarsest first, where it carries more. Where it reaches the
/// sea its load settles: coarse grains fill the water next to the entry up
/// to sea level, fine grains spread as a plume that thins with distance
/// (plume_length for the finest grain, shorter for faster-settling ones).
/// discharge (m3/s) and depth (m) of the flow at the end of the step are
/// returned; lost is the volume (m3) carried out over the grid edges and
/// to_sea the volume brought to the sea.
void moveBySheetFlow(Grid& top, ColumnGrid& columns, float cellside,
  float timebeg, float timeend, float sealevel, const Vec& diameters,
  const SheetFlowInput& in, Grid& discharge, Grid& depth, double& lost,
  double& to_sea, Stability* st = nullptr);

/// Detachment limit of the erosion by overland flow (stream power): at
/// most k * Q^m * S^n (m/ka; Q discharge in m3/s, S slope) is eroded,
/// times sed_k where deposits lie above the basement (bedrock)
struct ErosionLaw {
  float k = 0; // Bedrock erodibility
  float m = 0.5F; // Discharge exponent
  float n = 1; // Slope exponent
  float sed_k = 1; // Erodibility of deposits / that of bedrock
  const Grid* rock_k = nullptr; // Erodibility of the bare rock at each
                                // node / k (bedrock units); none: 1
};

/// The flow of moveBySheetFlow from the source discharge src (m3/s per
/// node), carrying sed_factor * discharge * slope * time (m3); with a law,
/// erosion is also limited by it
void moveByOverlandFlow(Grid& top, ColumnGrid& columns, float cellside,
  float timebeg, float timeend, float sealevel, const Vec& diameters,
  const Grid& src, float sed_factor, float plume_length,
  const ErosionLaw* law, Grid& discharge, Grid& depth, double& lost,
  double& to_sea, Stability* st = nullptr);

} // namespace stdsa

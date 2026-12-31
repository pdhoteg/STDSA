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
    What a run holds while it goes on: the surface, the sediment columns,
    the motion of the crust and the maps of the last step; and the time
    span of one pass
\*---------------------------------------------------------------------------*/

#pragma once

#include "../core/strata.h"
#include "../core/types.h"
#include "checkpoint.h"
#include "result_file.h"
#include "stability.h"

namespace stdsa {

class BedrockUnits; // ../processes/bedrock.h

/// State of a run that the processes change
struct ModelState {
  double time = 0; // Start of the step under way (ka)
  Strata strata; // Sediment columns
  Grid top; // Surface (m)
  Grid tectonics; // Vertical movement since the start (m); empty: none yet

  Grid fold_growth; // Thickness (m) the deposits gained as buried layers
                    // folded, since the start (empty: no folding): the rock
                    // under them rose by that much less than the surface

  Grid other_motion; // Rate (m/ka) at which the structure other than
                     // [[tectonics]] moves the surface in the pass,
                     // for growth (empty: at rest)
  bool motion_done = false; // The surface has that motion already

  // Maps of the last step, written with it (empty: not made)
  Grid wave_energy; // WAVE_ERG_MAP: power the waves lose (W/m2)
  Grid wave_energy_x; // WAVE_ERGVX_MAP: that power along the waves
  Grid wave_energy_y; // WAVE_ERGVY_MAP
  Grid current_x; // WAVE_CUR_VX_MAP: wave-induced current (m/s)
  Grid current_y; // WAVE_CUR_VY_MAP
  Grid drift; // DRIFT_MAP: net sand carried along the coast (m3 a year)
  Grid overwash; // OVERWASH_MAP: sand washed over bars in the step (m)
  Grid wave_height; // WAVE_HEIGHT_MAP: significant wave height (m)
  Grid wave_orbital; // WAVE_ORBITAL_MAP: orbital velocity at the bed (m/s)
  Grid turbidity; // TURBIDITY_MAP (m/ka)
  Grid sheet_discharge; // SFLOW_DISCHARGE_MAP (m3/s)
  Grid sheet_depth; // SFLOW_DEPTH_MAP (m)
  Grid slope_failure; // SLOPE_FAILURE_MAP: deposit (> 0) or scar (< 0) of
                      // slope failure in the step (m)
  Grid event_speed; // EVENT_SPEED_MAP: largest speed of turbidity currents
                    // in the step (m/s)
  Grid event_thickness; // EVENT_THICKNESS_MAP: their largest thickness (m)
  Grid tide_velocity; // TIDE_VELOCITY_MAP: peak tidal current (m/s)
  Grid pelagic; // PELAGIC_MAP: pelagic rain laid down in the step (m)
  Grid exposure; // EXPOSURE_MAP: time above the sea in the step (ka)
  Grid karst; // KARST_MAP: thickness dissolved in the step (m)
  Grid cement; // CEMENT_MAP: thickness cemented in the step (m)
  Grid toc; // TOC_MAP: organic carbon of the step's deposit (wt %)
  Grid oxygen; // OXYGEN_MAP: oxygen of the bottom water (0 to 1)
  Grid bedrock_unit; // BEDROCK_UNIT_MAP: unit at the top of the rock
  Grid rock_erodibility; // Stream-power erodibility factor of the bare
                         // rock (bedrock units; not written)

  const BedrockUnits* rock_units = nullptr; // Units of the rock (none: one
                                            // rock)
  Stability* stability = nullptr; // Record of the explicit schemes (none:
                                  // not recorded)
};

/// A time span of one pass
struct Pass {
  int step = 0; // Layer step (0: the first)
  double begin = 0; // ka
  double end = 0; // ka
  bool backward = false; // The processes run in the opposite order
  bool last = false; // The last pass of the run
};

} // namespace stdsa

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
    Settings of the waves and of the longshore current as read from the
    run file: the wave conditions of each [[wave]] group, the factor of
    their heights against time, whether they move sediment, and the mixing
    of the current.
\*---------------------------------------------------------------------------*/

#pragma once

#include <vector>

#include "../core/types.h"
#include "wave_field.h"

namespace stdsa {

/// One [[wave]] group
struct WaveGroup {
  std::vector<WaveCondition> sources; // sources: one condition per row
  Curve time_curve; // time_curve: factor of the heights vs time (empty: 1)
  bool move_sediment = true; // move_sediment: the waves move sediment
};

struct WaveInput {
  std::vector<WaveGroup> groups; // Empty: no waves
};

/// [wave_currents]
struct WaveCurrentInput {
  bool on = false; // The table is given
  double mixing = 0.5; // M of Battjes (1975), Goda (2006, eq. 15)
};

/// [longshore_drift]
struct LongshoreDriftInput {
  bool on = false; // The table is given
  double active_depth = 0; // m; 0: from the heights of the waves
  bool balance_given = false; // sand_balance is in the table
  double sand_balance = 0; // Of the coast (m3 per m and year); < 0: a loss
};

/// [overwash]
struct OverwashInput {
  bool on = false; // The table is given
  double width = 200; // Critical width of a bar (m)
  double crest_height = 2; // Greatest height of its top above the sea (m)
  double rate = 5; // Greatest amount (m3 per m of coast and year)
};

/// [wave_mud]
struct WaveMudInput {
  bool on = false; // The table is given
  double height = 0; // Mean waves of the coast: significant height (m)
  double period = 0; // and period (s); both 0: the means of [[wave]]
  double critical_stress = 0.08; // Up to which mud can rest (Pa)
  double mud_strength = 1; // Of firm mud (Pa)
};

} // namespace stdsa

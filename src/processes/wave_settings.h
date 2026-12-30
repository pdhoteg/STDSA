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
    Checks of the wave settings, on
    values that the reader of the settings file has already parsed. The
    messages name the group, as "[[wave]] 2" or "[wave_currents]".
\*---------------------------------------------------------------------------*/

#pragma once

#include <string>
#include <vector>

#include "processes/wave_field.h"

namespace stdsa {

/// Adds the conditions of the `sources` rows of one [[wave]] group. Each
/// row has 3 or 4 numbers: azimuth, height Hs, period, share (1 if left
/// out).
bool waveSources(const std::string& group,
                 const std::vector<std::vector<double>>& rows,
                 std::vector<WaveCondition>& conditions, std::string& error);

/// The shares of all conditions of all groups together at most 1
bool checkShares(const std::vector<WaveCondition>& conditions,
                 std::string& error);

/// Message for a key of a wave group that is refused, with what replaces
/// it; empty if the key is not refused. `group` is "[[wave]] ..." or
/// "[wave_currents]".
std::string refusedWaveKey(const std::string& group, const std::string& key);

/// [wave_currents]: needs [[wave]]; mixing at least 0
bool checkCurrentSettings(bool has_waves, double mixing, std::string& error);

/// [longshore_drift]: needs waves that move sediment and a grain class of at
/// least 0.1 mm; `diameter` in m; active_depth at least 0
bool checkDriftSettings(bool has_waves, const std::vector<double>& diameter,
                        double active_depth, std::string& error);

/// [sediments] roughness and settling_velocity: empty, or one value of at
/// least 0 for each class
bool checkSedimentWaveSettings(const std::vector<double>& roughness,
                               const std::vector<double>& settling,
                               int classes, std::string& error);

}  // namespace stdsa

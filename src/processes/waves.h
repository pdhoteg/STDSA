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
    Wave energy (refraction, dissipation) and its vectors
\*---------------------------------------------------------------------------*/

#pragma once

#include <vector>
#include "../core/column_grid.h"

namespace stdsa {

/// Settings of the waves ([[wave]]; one entry per group)
struct WaveInput {
  Vec factor; // factor: factor of each group
  float sed_factor = 0; // sed_factor: dispersion by waves (all groups)
  TableList sources; // sources: 3 rows (azimuth, amplitude, period)
                     // per source
  CurveList time_curve; // time_curve: factor vs time
};

/// Waves
bool simulateWaves(Grid& top, // top (updated)
  ColumnGrid& columns, // sediments (updated)
  float cellside, // cell side in m
  float timebeg, float timeend, // times in ka
  const Curve& time_sealevel_curve, // sea level curve
  const WaveInput& in, // wave settings
  Grid& energy_w, // wave energy (updated)
  Grid& energy_x, // wave energy vector (updated)
  Grid& energy_y);

bool waveGroup(Grid& top, // top (updated)
  float cellside, // cell side in m
  float sea_level, // sea level
  float time, // time [ka]
  float wave_factor, // factor
  const Grid& wave_sources, // sources (3-col: azim, amplit, period)
  const Curve& time_wave_curve,
  Grid& energy_w, // energy (updated)
  Grid& energy_x, // wave energy vector accumulated (updated)
  Grid& energy_y);

bool waveSource(Grid& top, // top (updated)
  float cellside, // cell side in m
  float sea_level, // sea level
  float wave_factor_time, // factor
  const Vec& wave_source, // source (3-col: azim, amplit, period)
  Grid& energy_w, // energy (updated)
  Grid& energy_x, // wave energy vector accumulated (updated)
  Grid& energy_y);

/// Find power dissipation in orthogonal grid
void wavePowerOrtho(const Grid& orthotop, // top
  float cellside, float sea_level, // cell side in m, sea level in m
  float wheight, float wperiod, // wave height, wave period
  Grid& orthoerg, // power dissipated (W/m^2) (result)
  Grid& orthoaz); // wave azimuth [deg] (result)

///  Find wave velocity as a function of period and depth
float waveVel(float wperiod, float depth);

///  Find wave velocity field as a function of period and depth
bool waveVelField(const Grid& top, float sealevel,
  float wperiod, Grid& wavevel);

/// Interpolate shifted entire vector of float (used for wave energy)
void shiftWaveEnergy(std::vector<float>& xpos, std::vector<float>& vals);

} // namespace stdsa

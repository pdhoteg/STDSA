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
    Wave-induced longshore currents and the sediment they carry
\*---------------------------------------------------------------------------*/

#pragma once

#include "../core/column_grid.h"

namespace stdsa {

/// Settings of the wave-induced currents ([wave_currents])
struct WaveCurrentInput {
  float factor = 0; // Strength of the currents; 0: off
  float sed_factor = 0; // Sediment flux per unit width and current
  float max_depth = 10; // Depth of the surf zone (m)
};

/// Longshore drive of the waves: the part of the (smoothed) wave energy
/// vector along the depth contours, times the cosine of the angle between
/// the waves and the shore normal (so strongest for waves at 45 degrees to
/// the shore, none for waves straight onshore), times factor, smoothed over
/// a few cells; under water only. drivex, drivey in m/s
void waveCurrentDrive(const Grid& top, // top
  float sealevel, // sea level (m)
  float factor, // [wave_currents] factor
  const Grid& energy_x, // wave energy vector
  const Grid& energy_y,
  Grid& drivex, // drive (result)
  Grid& drivey);

/// Current (m/s) at one node from the drive and the water depth: only in the
/// surf zone, falling linearly from the full drive at sea level to none at
/// max_depth; at most 2 m/s
void surfZoneCurrent(float depth, float max_depth, float drivex,
  float drivey, float& vx, float& vy);

/// Current map from the drive at the present surface
void waveCurrentMap(const Grid& top, float sealevel, float max_depth,
  const Grid& drivex, const Grid& drivey,
  Grid& curvx, // current (result)
  Grid& curvy);

/// Move sediment with the longshore currents. In each time increment every
/// node under water erodes in proportion to its current (from the drive and
/// its depth at that moment; the most transportable sediment moves the full
/// thickness, coarser ones less) and passes the load to its downstream
/// neighbours in x and y that are under water (load sent toward a dry
/// neighbour stays where it is). The grid edges are open: sediment carried
/// over an edge leaves the model, and a node where the current comes in
/// over an edge receives from outside what it sends on in that direction
/// (as if the coast went on beyond the grid). Volumes carried out and
/// brought in (m3) are added to lost and gained
void moveByWaveCurrents(Grid& top, // top (updated)
  ColumnGrid& columns, // sediments (updated)
  float cellside, // cell side (m)
  float timebeg, float timeend, // times (ka)
  float sealevel, // sea level (m)
  float max_depth, // [wave_currents] max_depth (m)
  float sed_factor, // [wave_currents] sed_factor: sediment flux per unit width
                    // (m2/ka) per m/s of current
  const Grid& drivex, // drive (m/s)
  const Grid& drivey,
  double& lost, // volume carried out over the edges (m3, updated)
  double& gained); // volume brought in over the edges (m3, updated)

} // namespace stdsa

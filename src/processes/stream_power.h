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
    Stream-power erosion of the land: rain (a uniform runoff) runs off all
    land above sea level, down the surface as in sheet flow, so the
    discharge of a node grows with its drainage area. The flow erodes up
    to its capacity, transport * Q * S * time (m3; Q discharge in m3/s, S
    slope, time in ka), but no faster than the detachment (bedrock
    incision) limit E = erodibility * Q^m * S^n (m/ka), times
    sediment_erodibility where deposits lie above the basement (the
    bedrock supplies sediment with the basement fractions). Above its
    capacity it deposits, coarsest first; where it reaches the sea its
    load settles near the entry or spreads as a plume (as in sheet flow).
    Uplifted ground (faults, folds) is thus cut into valleys and its
    debris shed to the basins.

    Orographic rain: the runoff of a land node is multiplied by
      (1 + rain_gradient * h / 1000) * (1 + windward_factor * S)
    (each factor 0 at least), h its height above sea level (m) and S the
    slope of the ground along the direction the wind blows to (wind from
    wind_azimuth, degrees clockwise from north): slopes facing the wind
    (S > 0) get more rain, slopes in their lee less.
\*---------------------------------------------------------------------------*/

#pragma once

#include "../core/column_grid.h"

namespace stdsa {

class Stability; // ../model/stability.h

struct StreamPowerInput {
  float k = 0; // erodibility: erodibility (m/ka per (m3/s)^m); 0: off
  float m = 0.5F; // m: discharge exponent
  float n = 1; // n: slope exponent
  float runoff = 0.5F; // runoff: effective rain (m/a)
  float transport = 1e6F; // transport: m3 per m3/s, unit slope, ka
  float sed_k = 1; // sediment_erodibility: erodibility of deposits / bedrock
  float plume_length = 2000; // plume_length (m), finest sediment
  float rain_gradient = 0; // rain_gradient: rain increase per km of height
  float wind_azimuth = 0; // wind_azimuth: wind from (degrees from north)
  float windward = 0; // windward_factor: rain increase per unit of
                      // windward slope
};

inline bool streamPowerOn(const StreamPowerInput& in) { return in.k > 0; }

/// Erode the land by stream power from timebeg to timeend (ka) at sea level
/// sealevel; discharge (m3/s) at the end is returned, lost is the volume
/// (m3) carried out over the grid edges, to_sea the volume brought to the
/// sea, eroded the bedrock and deposits taken from the land
void erodeByStreamPower(Grid& top, ColumnGrid& columns, float cellside,
  float timebeg, float timeend, float sealevel, const Vec& diameters,
  const StreamPowerInput& in, Grid& discharge, double& lost,
  double& to_sea, const Grid* rock_k = nullptr, Stability* st = nullptr);

} // namespace stdsa

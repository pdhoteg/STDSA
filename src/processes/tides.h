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
    Tides ([tide]): tidal currents from the tidal prism, erosion where they
    are fast, and settling of the load where the water is quiet.

    Around the mean sea level the water rises and falls by range (m) every
    period (h). Each node under high water stores a prism, the water it
    takes between low and high water (cell area times the part of the
    range above the ground). The prism drains to the open sea (nodes
    deeper than open_depth below the mean sea level, or else the wet nodes
    on the grid edges) along the paths of a priority flood from the open
    sea: each node passes its water to the neighbours flooded before it,
    in proportion to their depth, so the flow gathers in the channels; the
    open sea takes it in (no currents are modelled there). The flow
    through a node is the prism of all the nodes behind it over half a
    period, shared with its wet neighbours in four passes (a channel is
    wider than one node: lateral exchange across it); its peak velocity, pi/2 times the mean over the
    cross-section (cell side times the mean water depth), at most the
    critical velocity sqrt(g h) (tidal flow is subcritical), is
    TIDE_VELOCITY_MAP (m/s).
    Where the velocity u is above the critical velocity uc of a sediment
    its grains are eroded at factor * f * (u^2/uc^2 - 1) m/ka, f the
    fraction of the sediment in the top layer, but not below the depth at
    which the peak flow would just reach uc (the channel comes to fit the
    prism it carries: the prism - cross-section relation of tidal
    inlets). The load is spread over the
    wet nodes (a diffusion over the tidal excursion, excursion m per half
    period) and settles where u is below uc, faster for faster-settling
    grains: sand stays near the channels, mud reaches the tidal flats,
    which build up to high water. The range is multiplied by time_curve.
    Nothing crosses the grid edges; mass is kept.
\*---------------------------------------------------------------------------*/

#pragma once

#include "../core/column_grid.h"

namespace stdsa {

class Stability; // ../model/stability.h

struct TideInput {
  float range = 0; // range: tidal range (m); 0: off
  float factor = 0; // factor: erosion rate scale (m/ka)
  Vec critical_velocity; // critical_velocity: per sediment (m/s)
  float period = 12.42F; // period: tidal period (h)
  float open_depth = 10; // open_depth: open sea below this depth (m)
  float excursion = 2000; // excursion: tidal excursion (m)
  Curve time_curve; // time_curve: factor of the range vs time
};

inline bool tidesOn(const TideInput& in) { return in.range > 0; }

/// Totals of the tides (m3)
struct TideTotals {
  double eroded = 0; // Volume taken up by the currents
};

/// Tidal currents, erosion and settling from timebeg to timeend (ka) at
/// mean sea level sealevel; velocity gets the peak velocity (m/s).
/// diameters: grain diameters (mm).
void moveByTides(Grid& top, ColumnGrid& columns, float cellside,
  float timebeg, float timeend, float sealevel, const Vec& diameters,
  const TideInput& in, Grid& velocity, TideTotals& totals,
  Stability* st = nullptr);

} // namespace stdsa

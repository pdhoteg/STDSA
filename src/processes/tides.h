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
    range above the ground). The prisms drain to the open sea (nodes
    deeper than open_depth below the mean sea level, or else the wet nodes
    on the grid edges). Friction holds the flow back, so it goes as h^2
    times the slope of the water surface (friction linear in the speed, h
    the mean water depth), and what leaves a node is what it stores: one
    linear system for the surface. The water spreads over the width of an
    estuary and gathers where it is deep (after Rinaldo et al. 1999). The
    peak velocity, pi/2 times the mean over half a period, is at most the
    critical velocity sqrt(g h) (tidal flow is subcritical);
    TIDE_VELOCITY_MAP holds it (m/s). None is modelled in the open sea, and
    water that high water does not join with it has no tide.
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

#include <string>
#include <vector>

#include "../core/strata.h"
#include "../core/piecewise_curve.h"
#include "../core/types.h"

namespace stdsa {

class Stability; // ../model/stability.h

struct TideInput {
  double range = 0; // range: tidal range (m); 0: off
  double factor = 0; // factor: erosion rate scale (m/ka)
  Vec critical_velocity; // critical_velocity: per sediment (m/s)
  double period = 12.42; // period: tidal period (h)
  double open_depth = 10; // open_depth: open sea below this depth (m)
  double excursion = 2000; // excursion: tidal excursion (m)
  PiecewiseCurve time_curve; // time_curve: factor of the range vs time
};

inline bool tidesOn(const TideInput& in) { return in.range > 0; }

/// Totals of the tides (m3)
struct TideTotals {
  double eroded = 0; // Volume taken up by the currents
};

/// Currents of one tide, per node
struct TidalCurrents {
  std::vector<int> nodes; // Under high water and joined with the open sea
  std::vector<double> depth; // Mean water depth (m)
  std::vector<double> flow; // Peak flow per width (m2/s)
  Grid velocity; // Peak velocity (m/s)
};

/// range (m), period (h); false if the water surface was not found
bool tidalCurrents(const Grid& top, double cellside, double sealevel,
  double range, double period, double open_depth, TidalCurrents& out);

/// Tidal currents, erosion and settling from timebeg to timeend (ka) at
/// mean sea level sealevel; velocity gets the peak velocity (m/s).
/// settling: settling speeds of the sediments (m/s). False with a message
/// if the currents were not found.
bool moveByTides(Grid& top, Strata& strata, double cellside,
  double timebeg, double timeend, double sealevel, const Vec& settling,
  const TideInput& in, Grid& velocity, TideTotals& totals,
  std::string& error, Stability* st = nullptr);

} // namespace stdsa

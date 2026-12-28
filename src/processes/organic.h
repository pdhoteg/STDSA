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
    Organic matter ([organic]): the organic carbon content (TOC) of the
    sediment laid down in each step, a source-rock indicator.

    The plankton of the surface water fixes productivity gC/m2/a (times
    productivity_map, if given, and the time_curve factor). The part that
    reaches the floor through h m of water falls as
    J = P / (0.0238 h + 0.212) (Suess 1980). The part of J that is buried
    grows with the sedimentation rate S (cm/ka) of the step where the
    bottom water holds oxygen, burial_max * S^2 / (S^2 + burial_rate^2):
    little is kept where the floor is buried slowly, most of it where
    it is buried fast; where the water holds no oxygen it is
    anoxic_efficiency * S / (S + 1) (sulphate reduction still consumes
    it on a starved floor), or the oxic part if that is more. TOC therefore peaks at moderate rates and falls
    where faster deposition dilutes it.
    The oxygen of the bottom water (0 to 1, OXYGEN_MAP) is 1, but 0 in
    the oxygen-minimum zone (between omz_top and omz_bottom m of water)
    and falling to 0 in stagnant water: water trapped below the spill
    level of its basin (a priority flood from the wet grid edges) more
    than stagnant_depth m deep holds none, linear in between. The buried
    carbon over the dry mass of the deposit (dry_density kg/m3) is the
    TOC (wt %, TOC_MAP), of the net deposit of the step; 0 where the
    step laid nothing down or less than 0.2 cm/ka (a floor so starved
    that its organic matter is oxidised before it is buried). It is a
    property of the deposit only: the carbon adds no thickness.
\*---------------------------------------------------------------------------*/

#pragma once

#include "../core/strata.h"
#include "../core/piecewise_curve.h"
#include "../core/types.h"

namespace stdsa {

struct OrganicInput {
  double productivity = 0; // productivity: primary production (gC/m2/a)
  Grid productivity_map; // productivity_map: factor of it (empty: 1)
  double burial_max = 0.6; // burial_max: oxic burial at fast deposition
  double burial_rate = 30; // burial_rate: S (cm/ka) of half burial_max
  double anoxic_efficiency = 0.3; // anoxic_efficiency: anoxic burial
  double omz_top = 0, omz_bottom = 0; // omz_top, omz_bottom (m); 0: none
  double stagnant_depth = 0; // stagnant_depth (m); 0: no stagnation
  double dry_density = 1600; // dry_density: of the deposit (kg/m3)
  PiecewiseCurve time_curve; // time_curve: factor of the productivity vs time
};

inline bool organicOn(const OrganicInput& in) {
  return in.productivity > 0;
}

/// Oxygen of the bottom water (0 to 1) at mean sea level sealevel
void bottomOxygen(const Grid& top, double sealevel, const OrganicInput& in,
  Grid& oxygen);

/// Organic carbon (g/m2) buried with deposit (m, laid down over duration
/// ka) under the water at mean sea level sealevel, at time (ka)
void buriedCarbon(const Grid& top, const Grid& deposit, const Grid& oxygen,
  double time, double duration, double sealevel, const OrganicInput& in,
  Grid& carbon);

} // namespace stdsa

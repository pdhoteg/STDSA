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
    Hillslope diffusion of the land ([hillslope]): soil creep and slope
    wash move the ground down the slope at a rate that grows with the
    slope, apart from the rivers ([stream_power]) and from the dispersion
    (which also acts under water).

    Between a land node and each lower neighbour (four neighbours) the
    flux per m of width is q = diffusivity * S (m2/ka), S the slope, or,
    with critical_slope Sc, q = diffusivity * S / (1 - (S / Sc)^2)
    (non-linear creep: the flux grows fast as the slope nears Sc; the
    ratio is held below 0.95). Ground leaves land nodes only; nodes under
    the sea receive it. The time step is split so that the explicit scheme
    stays stable. The ground taken carries the composition of the eroded
    layers (the basement supplies its fractions) and is laid down in the
    top layer where it arrives. Nothing crosses the grid edges.
\*---------------------------------------------------------------------------*/

#pragma once

#include "../core/strata.h"
#include "../core/types.h"

namespace stdsa {

class Stability; // ../model/stability.h

struct HillslopeInput {
  double diffusivity = 0; // diffusivity (m2/ka); 0: off
  double critical_slope = 0; // critical_slope (m/m); 0: linear creep
};

inline bool hillslopeOn(const HillslopeInput& in) {
  return in.diffusivity > 0;
}

/// Diffuse the land over duration (ka) at sea level sealevel; to_sea is
/// increased by the volume (m3) moved into the sea, moved by the volume
/// moved in all
void diffuseHillslopes(Grid& top, Strata& strata, double cellside,
  double duration, double sealevel, const HillslopeInput& in, double& moved,
  double& to_sea, Stability* st = nullptr);

} // namespace stdsa

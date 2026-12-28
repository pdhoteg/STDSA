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
    Pelagic and hemipelagic rain ([pelagic]): the background settling of
    plankton tests and fine clay from the water column.

    Under the sea the ground gains, per ka (times the time_curve factor),
    rate m of the pelagic composition everywhere and hemipelagic m of the
    hemipelagic composition at the shore, falling off as
    exp(-distance / shore_length) with the distance to the nearest land
    node (two-pass chamfer distance, steps of the cell side and of
    sqrt(2) times it). Both are scaled by the water depth: nothing above
    min_depth (the waves keep the fines in suspension), all below
    full_depth, linear in between. The carbonate sediments of the rain
    dissolve on the way down below the lysocline: their part falls
    linearly to nothing at the carbonate compensation depth ccd
    (0: no dissolution). Depths are taken at the mean sea level of the
    step. Where the other processes bring little, the rain alone builds a
    thin condensed section.
\*---------------------------------------------------------------------------*/

#pragma once

#include "../core/strata.h"
#include "../core/piecewise_curve.h"
#include "../core/types.h"

namespace stdsa {

struct PelagicInput {
  double rate = 0; // rate: pelagic rain (m/ka)
  Vec composition; // composition: parts of each sediment in the pelagic rain
  double hemipelagic = 0; // hemipelagic: extra rain at the shore (m/ka)
  Vec hemipelagic_composition; // its parts (empty: composition)
  double shore_length = 20000; // shore_length: decay length (m)
  double min_depth = 0; // min_depth: no rain in shallower water (m)
  double full_depth = 100; // full_depth: full rain below (m)
  Vec carbonate; // carbonate: sediments that dissolve (1 = SED1, ...)
  double lysocline = 0; // lysocline: dissolution starts below (m; 0: ccd)
  double ccd = 0; // ccd: no carbonate below (m); 0: no dissolution
  PiecewiseCurve time_curve; // time_curve: factor of the rates vs time
};

inline bool pelagicOn(const PelagicInput& in) {
  return in.rate > 0 || in.hemipelagic > 0;
}

/// Lay down the pelagic and hemipelagic rain of a (sub-)step of duration
/// (ka) at mean sea level sealevel; time (ka) is the middle of the step.
/// rained (same size as top) gets the thickness laid down added to;
/// returns the volume (m3).
double rainPelagic(Grid& top, Strata& strata, double cellside,
  double time, double duration, double sealevel, const PelagicInput& in,
  Grid& rained);

} // namespace stdsa

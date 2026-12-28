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
    Subaerial exposure and karst ([karst]): dissolution of the soluble
    sediments (carbonates) while the ground is above the sea.

    The time a node spends above the sea in a step is measured on the
    sea-level curve (kSamples levels through the step). While exposed,
    rainwater dissolves the soluble sediments at rate (m of soluble
    sediment per ka, times the time_curve factor for the climate) from the
    top down; the insoluble grains stay as a residue. Insoluble sediment
    shields what is under it: dissolution stops at the layer below cover m
    of insoluble sediment, so a clastic cover or a thick residue (terra
    rossa) seals the surface. Only deposits dissolve, not the basement.
    What is dissolved leaves the model in solution.
\*---------------------------------------------------------------------------*/

#pragma once

#include "../core/strata.h"
#include "../core/piecewise_curve.h"
#include "../core/types.h"

namespace stdsa {

struct KarstInput {
  double rate = 0; // rate: soluble sediment dissolved (m/ka exposed); 0: off
  Vec soluble; // soluble: sediments that dissolve (1 = SED1, ...)
  double cover = 1; // cover: insoluble thickness (m) that stops dissolution
  PiecewiseCurve time_curve; // time_curve: factor of the rate vs time (climate)
};

inline bool karstOn(const KarstInput& in) { return in.rate > 0; }

/// Dissolve the soluble sediments of the nodes above the sea from begin to
/// end (ka). exposure gets the time (ka) each node was above the sea and
/// dissolved the thickness it lost (m), both added to; returns the volume
/// dissolved (m3).
double dissolveExposed(Grid& top, Strata& strata, double cellside,
  double begin, double end, const PiecewiseCurve& sealevel_curve, const KarstInput& in,
  Grid& exposure, Grid& dissolved);

} // namespace stdsa

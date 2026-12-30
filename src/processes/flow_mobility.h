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
    How easily each grain size moves in the flow over the land

    At the same flow the transport law of Engelund and Hansen (1967), A
    Monograph on Sediment Transport in Alluvial Streams, goes with 1 / d.
    The capacity of the flow is given for a reference sand, so the mobility
    of a class is its transport relative to that sand.
\*---------------------------------------------------------------------------*/

#pragma once

#include "core/types.h"

namespace stdsa {

/// Diameter of the sand for which the capacity of the flow is given, mm.
/// Its mobility is 1.
constexpr double kReferenceDiameter = 0.25;

/// Finer grains do not move more easily than grains of this diameter, mm.
/// The law is meant for sand above about 0.15 mm; finer beds carry more than
/// it gives (Ma et al., 2017, Science Advances 3, e1603298). The limit is a
/// choice, the same as in the river formulas.
constexpr double kLeastDiameter = 0.1;

/// Mobility of each class, dimensionless, from its diameter in mm (finite
/// and above 0): kReferenceDiameter / max(diameter, kLeastDiameter)
Vec flowMobility(const Vec& diameters);

} // namespace stdsa

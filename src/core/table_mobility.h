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
    Mobility of the grain classes from their diameters

    TEMPORARY. The rivers, the dispersion and the overland flow still use
    this table. It goes when they get their own transport laws.
\*---------------------------------------------------------------------------*/

#pragma once

#include "core/types.h"

namespace stdsa {

/// Mobility of each type from its diameter (mm): 100 at 1 mm, twice as much
/// for each factor of 10 finer
Vec tableMobility(const Vec& diameters);

} // namespace stdsa

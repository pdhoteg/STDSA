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
    Vertical tectonics
\*---------------------------------------------------------------------------*/

#pragma once

#include "../core/types.h"

namespace stdsa {

/// Vertical tectonics keywords as read (one entry per TECT_FACTOR group)
struct TectonicsInput {
  Vec factor; // TECT_FACTOR: factor of each group
  Volume map; // TECT_MAP: uplift rate map of each group (m/ka)
  CurveList time_curve; // TIME_TECT_CURVE: factor vs time
};

/// Add the uplift of all groups between timebeg and timeend to tectonics
bool updateTectonics(Grid& tectonics, // tectonic elevation map (updated)
  float timebeg, float timeend, // times in ka
  const TectonicsInput& in); // tectonics keywords

} // namespace stdsa

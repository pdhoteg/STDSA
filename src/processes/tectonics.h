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

/// Settings of the tectonics ([[tectonics]]; one entry per group)
struct TectonicsInput {
  Vec factor; // factor: factor of each group
  Volume map; // map: uplift rate map of each group (m/ka)
  CurveList time_curve; // time_curve: factor vs time
};

/// Add the uplift of all groups between timebeg and timeend to tectonics
bool updateTectonics(Grid& tectonics, // tectonic elevation map (updated)
  float timebeg, float timeend, // times in ka
  const TectonicsInput& in); // tectonics settings

} // namespace stdsa

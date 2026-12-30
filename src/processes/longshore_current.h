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
    Longshore current driven by the momentum the waves give up, against
    linearised bed friction and the mixing of breaking. It is a map only; the
    sand that moves along the coast: longshore_drift.h.
\*---------------------------------------------------------------------------*/

#pragma once

#include <string>
#include <vector>

#include "core/types.h"
#include "processes/wave_field.h"

namespace stdsa {

struct CurrentSettings {
  double cellside = 0, sea_level = 0;
  double mixing = 0.5;  // M of nu = M h (D_b / rho)^(1/3) (Goda 2006, eq. 15)
};

/// The current (m/s) at each node from the wave fields of the step
bool longshoreCurrent(const Grid& bed,
                      const std::vector<WaveCondition>& conditions,
                      const std::vector<WaveFieldResult>& fields,
                      const CurrentSettings& settings, Grid& vx, Grid& vy,
                      std::string& error);

}  // namespace stdsa

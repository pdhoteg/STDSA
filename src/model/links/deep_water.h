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
    Links to the processes of deep water and of the sea floor:
    turbidity currents, slope failure, pelagic rain and organic carbon
\*---------------------------------------------------------------------------*/

#pragma once

#include <memory>
#include <vector>

#include "model/links/link.h"
#include "model/links/run_settings.h"

namespace stdsa {

/// Adds the links whose process is on
void addDeepWaterLinks(const LinkSettings& settings,
                  std::vector<std::unique_ptr<Link>>& links);

} // namespace stdsa

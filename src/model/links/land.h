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
    Links to the processes of the land: stream power, hillslope diffusion
    and sheet flow
\*---------------------------------------------------------------------------*/

#pragma once

#include <memory>
#include <vector>

#include "model/links/link.h"
#include "model/links/run_settings.h"

namespace stdsa {

/// Adds the links whose process is on
void addLandLinks(const LinkSettings& settings,
                  std::vector<std::unique_ptr<Link>>& links);

} // namespace stdsa

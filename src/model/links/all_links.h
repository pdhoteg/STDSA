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
    All processes of a run as links
\*---------------------------------------------------------------------------*/

#pragma once

#include <memory>
#include <string>
#include <vector>

#include "model/links/link.h"
#include "model/links/run_settings.h"

namespace stdsa {

/// The links of all processes that the settings turn on. Their order does
/// not matter. `settings` must outlive them. Remarks go to `notes`
std::vector<std::unique_ptr<Link>> makeLinks(const LinkSettings& settings,
                                             std::vector<std::string>& notes);

} // namespace stdsa

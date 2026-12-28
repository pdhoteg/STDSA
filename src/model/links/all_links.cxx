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

\*---------------------------------------------------------------------------*/

#include "model/links/all_links.h"

#include "model/links/carbonates.h"
#include "model/links/coast.h"
#include "model/links/deep_water.h"
#include "model/links/land.h"
#include "model/links/rivers.h"
#include "model/links/slope_dispersion.h"

namespace stdsa {

std::vector<std::unique_ptr<Link>> makeLinks(
    const LinkSettings& settings, std::vector<std::string>& notes) {
  std::shared_ptr<WaveSea> waves;
  if (!settings.in->wave.groups.empty())
    waves = std::make_shared<WaveSea>(settings);
  std::vector<std::unique_ptr<Link>> links;
  addLandLinks(settings, links);
  addRiverLinks(settings, links);
  addCoastLinks(settings, waves, links);
  addDeepWaterLinks(settings, links);
  addDispersionLinks(settings, links);
  addCarbonateLinks(settings, waves, links, notes);
  return links;
}

} // namespace stdsa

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

#include "model/links/wave_sea.h"

#include "processes/river_settings.h"
#include "processes/wave_transport.h"

namespace stdsa {

bool WaveSea::make(const Pass& pass, const ModelState& state,
                   std::string& error) {
  ++made_;
  conditions_.clear();
  fields_.clear();
  moves_.clear();
  bed_ = state.top;
  sea_level_ = s_.seaMean(pass.begin, pass.end);
  bedRoughness(state.strata, s_.grains.class_diameter,
               s_.grains.class_roughness, roughness_);
  WaveFieldSettings settings;
  settings.cellside = s_.cellside();
  settings.sea_level = sea_level_;
  for (const WaveGroup& group : s_.in->wave.groups) {
    const double factor = curveMean(group.time_curve, pass.begin, pass.end);
    for (WaveCondition condition : group.sources) {
      condition.height *= factor;
      if (!(condition.height > 0)) continue;
      conditions_.push_back(condition);
      moves_.push_back(group.move_sediment);
    }
  }
  if (conditions_.empty()) return true;
  // The direction toward the shore is one for all conditions
  BedGradient to_shore;
  if (!shoreGradient(bed_, conditions_, settings, to_shore, error))
    return false;
  fields_.resize(conditions_.size());
  for (std::size_t k = 0; k < conditions_.size(); ++k) {
    if (!waveField(bed_, roughness_, conditions_[k], settings, to_shore,
                   fields_[k], error))
      return false;
  }
  return true;
}

} // namespace stdsa

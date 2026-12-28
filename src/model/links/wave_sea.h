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
    The waves of a pass: the wave field of each condition over the bed as it
    is when the field is made

    The waves need it to move sediment and to drive their current, and growth
    needs it for the motion of the water. Both use the same object.
\*---------------------------------------------------------------------------*/

#pragma once

#include <string>
#include <vector>

#include "model/links/run_settings.h"
#include "model/model_state.h"
#include "processes/wave_field.h"

namespace stdsa {

class WaveSea {
public:
  explicit WaveSea(const LinkSettings& settings) : s_(settings) {}

  /// Makes the fields for the bed as it is, at the mean sea level of the
  /// pass. The heights are those of the settings times the mean of the
  /// factor of their group; a condition without waves is left out
  bool make(const Pass& pass, const ModelState& state, std::string& error);

  const std::vector<WaveCondition>& conditions() const { return conditions_; }
  const std::vector<WaveFieldResult>& fields() const { return fields_; }
  /// Whether the group of a condition moves sediment
  const std::vector<char>& moves() const { return moves_; }

  const Grid& bed() const { return bed_; }
  const Grid& roughness() const { return roughness_; }
  double seaLevel() const { return sea_level_; }

  /// How often the fields were made
  long made() const { return made_; }

private:
  const LinkSettings& s_;
  std::vector<WaveCondition> conditions_;
  std::vector<WaveFieldResult> fields_;
  std::vector<char> moves_;
  Grid bed_, roughness_;
  double sea_level_ = 0;
  long made_ = 0;
};

} // namespace stdsa

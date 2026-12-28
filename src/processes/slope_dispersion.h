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
    Diffusivity of slope dispersion for each grain class and node

    D_k = sum over groups g of d_k * level(h - s(t)) * time(t) * map(node),
    after Rivenaes (1992). A missing curve or map is 1; curves are linear
    between their points and constant beyond the first and the last.
\*---------------------------------------------------------------------------*/

#pragma once

#include <string>
#include <vector>

#include "core/types.h"

namespace stdsa {

struct SlopeDispersionGroup {
  std::vector<double> diffusivity; // one value, or one per class, m²/ka
  Curve level_curve;               // empty: 1
  Curve time_curve;                // empty: 1
  Grid map;                        // empty: 1
};

/// Fills `d` as `DiffusivityAt` requires, from the groups and the sea level
void slopeDiffusivity(const std::vector<SlopeDispersionGroup>& groups,
                      const Curve& sea_level, double time, const Grid& top,
                      int classes, double* d);

/// Checks the groups. Returns false with a message naming the group and key
bool checkSlopeDispersion(const std::vector<SlopeDispersionGroup>& groups,
                          int classes, int nx, int ny, std::string& error);

/// The message that refuses the old key `factor` in group `group` (from 1),
/// for the reader of the settings
std::string slopeFactorRefused(int group);

} // namespace stdsa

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

#include "tectonics.h"
#include "../core/grid_ops.h"

#include <iostream>

using namespace std;

namespace stdsa {

bool updateTectonics(Grid& tectonics, // uplift position (updated)
  float timebeg, float timeend, // times in ka
  const TectonicsInput& in) { // tectonics settings

  // Check
  if (in.factor.size() != in.map.n_slices)
    return false;
  if (in.factor.size() != in.time_curve.size())
    return false;

  // Find parameters 
  float time = (timebeg + timeend) / 2.0F;
  float duration = timeend - timebeg;

  // Process each group
  int ngroups = (int)(in.factor.size()); // Number of factor-map-curve groups
  for (int igroup = 0; igroup < ngroups; igroup++) {
    float factor = in.factor(igroup) * duration *
      interpolateValue(in.time_curve[igroup], time, 1.0F);
    if (factor == 0)
      continue;
    if (!in.map.slice(igroup).empty())
      addMultiply(tectonics, in.map.slice(igroup), factor);
    else
      tectonics += factor;
  }
  return true;
}

} // namespace stdsa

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
    How easily each grain size moves in the flow over the land
\*---------------------------------------------------------------------------*/

#include "processes/flow_mobility.h"

#include <algorithm>
#include <cassert>
#include <cmath>

namespace stdsa {

Vec flowMobility(const Vec& diameters) {
  Vec mobility(diameters.n_elem);
  for (arma::uword k = 0; k < diameters.n_elem; ++k) {
    assert(std::isfinite(diameters[k]) && diameters[k] > 0.0);
    mobility[k] = kReferenceDiameter / std::max(diameters[k], kLeastDiameter);
  }
  return mobility;
}

} // namespace stdsa

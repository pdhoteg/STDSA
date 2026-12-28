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
    Mobility of the grain classes from their diameters (temporary)
\*---------------------------------------------------------------------------*/

#include "core/table_mobility.h"
#include "core/detmath.h"

namespace stdsa {

Vec tableMobility(const Vec& diameters) {
  const double kPower = 0.30103;   // log10(2)
  const double kLargest = 10000.0; // mm; larger blocks hardly move
  Vec mobility(diameters.n_elem);
  for (arma::uword k = 0; k < diameters.n_elem; k++) {
    const double d = diameters(k);
    mobility(k) = d <= kLargest ? 100.0 * dm::pow(d, -kPower) : 62500.0 / d;
  }
  return mobility;
}

} // namespace stdsa

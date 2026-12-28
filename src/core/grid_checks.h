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
    Checks of a whole grid: values that are not finite numbers, and maps that
    are zero everywhere
\*---------------------------------------------------------------------------*/

#pragma once

#include "core/types.h"

namespace stdsa {

/// True if a value is NaN or infinite. `where` is then the first such node,
/// from the south row to the north row and from west to east in a row;
/// otherwise it is left as it was
bool firstNonFinite(const arma::Mat<double>& grid, Node& where);

/// True if every value is 0 or -0, and for an empty grid
bool allZero(const arma::Mat<double>& grid);

} // namespace stdsa

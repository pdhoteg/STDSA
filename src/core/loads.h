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
    Sums over the grain types of a load or of one layer
\*---------------------------------------------------------------------------*/

#pragma once

namespace stdsa {

inline double loadSum(const double* load, int types) {
  double all = 0;
  for (int k = 0; k < types; k++)
    all += load[k];
  return all;
}

/// to += part * from
inline void addLoad(double* to, const double* from, int types,
  double part = 1.0) {
  for (int k = 0; k < types; k++)
    to[k] += part * from[k];
}

} // namespace stdsa

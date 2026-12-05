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
    Stream-power erosion of the land
\*---------------------------------------------------------------------------*/

#include "stream_power.h"
#include "sheet_flow.h"

namespace stdsa {

void erodeByStreamPower(Grid& top, ColumnGrid& columns, float cellside,
  float timebeg, float timeend, float sealevel, const Vec& diameters,
  const StreamPowerInput& in, Grid& discharge, double& lost,
  double& to_sea) {
  const double kSecondsPerYear = 365.25 * 86400.0;
  double q = (double)in.runoff / kSecondsPerYear * cellside * cellside;
  Grid src(size(top), arma::fill::zeros);
  for (arma::uword i = 0; i < top.n_elem; i++)
    if (top[i] >= sealevel)
      src[i] = (float)q;
  ErosionLaw law;
  law.k = in.k;
  law.m = in.m;
  law.n = in.n;
  law.sed_k = in.sed_k;
  Grid depth;
  moveByOverlandFlow(top, columns, cellside, timebeg, timeend, sealevel,
    diameters, src, in.transport, in.plume_length, &law, discharge, depth,
    lost, to_sea);
}

} // namespace stdsa

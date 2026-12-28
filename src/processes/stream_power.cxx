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
#include "../core/detmath.h"

#include <algorithm>

namespace stdsa {

void erodeByStreamPower(Grid& top, Strata& strata, const Vec& mobility,
  double cellside,
  double timebeg, double timeend, double sealevel, const Vec& diameters,
  const StreamPowerInput& in, Grid& discharge, double& lost,
  double& to_sea, const Grid* rock_k, Stability* st,
  const std::function<void()>& look_up_rock) {
  const double kSecondsPerYear = 365.25 * 86400.0;
  double q = (double)in.runoff / kSecondsPerYear * cellside * cellside;
  Grid src(size(top), arma::fill::zeros);
  for (arma::uword i = 0; i < top.n_elem; i++)
    if (top[i] >= sealevel)
      src[i] = (double)q;
  if (in.rain_gradient != 0 || in.windward != 0) {
    // Orographic rain: more with height and on slopes facing the wind
    int nx = (int)top.n_rows, ny = (int)top.n_cols;
    double az = in.wind_azimuth * 3.14159265358979323846 / 180.0;
    double wx = -dm::sin(az), wy = -dm::cos(az); // Direction blown to
    for (int iy = 0; iy < ny; iy++)
      for (int ix = 0; ix < nx; ix++) {
        if (src(ix, iy) == 0)
          continue;
        int x0 = std::max(ix - 1, 0), x1 = std::min(ix + 1, nx - 1);
        int y0 = std::max(iy - 1, 0), y1 = std::min(iy + 1, ny - 1);
        double sx = x1 > x0 ? ((double)top(x1, iy) - top(x0, iy)) /
          ((x1 - x0) * (double)cellside) : 0.0;
        double sy = y1 > y0 ? ((double)top(ix, y1) - top(ix, y0)) /
          ((y1 - y0) * (double)cellside) : 0.0;
        double h = (double)top(ix, iy) - sealevel;
        double f = std::max(0.0, 1.0 + in.rain_gradient * h / 1000.0) *
          std::max(0.0, 1.0 + in.windward * (sx * wx + sy * wy));
        src(ix, iy) = (double)(q * f);
      }
  }
  ErosionLaw law;
  law.k = in.k;
  law.m = in.m;
  law.n = in.n;
  law.sed_k = in.sed_k;
  if (rock_k != nullptr && rock_k->n_elem == top.n_elem)
    law.rock_k = rock_k;
  law.look_up_rock = look_up_rock;
  Grid depth;
  moveByOverlandFlow(top, strata, mobility, cellside, timebeg, timeend, sealevel,
    diameters, src, in.transport, in.plume_length, &law, discharge, depth,
    lost, to_sea, st);
}

} // namespace stdsa

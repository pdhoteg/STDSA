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
    Subaerial exposure and karst
\*---------------------------------------------------------------------------*/

#include "karst.h"
#include "../core/grid_ops.h"

#include <vector>

namespace stdsa {

namespace {
const int kSamples = 10; // Sea levels through a step for the exposure
} // namespace

double dissolveExposed(Grid& top, ColumnGrid& columns, float cellside,
  float begin, float end, const Curve& sealevel_curve, const KarstInput& in,
  Grid& exposure, Grid& dissolved) {
  int nx = (int)top.n_rows, ny = (int)top.n_cols;
  if (exposure.n_rows != top.n_rows || exposure.n_cols != top.n_cols)
    exposure.zeros(size(top));
  if (dissolved.n_rows != top.n_rows || dissolved.n_cols != top.n_cols)
    dissolved.zeros(size(top));
  int nsed = SedColumn::numSediments();
  std::vector<bool> sol(nsed, false);
  for (float id : in.soluble) {
    int is = (int)id - 1;
    if (is >= 0 && is < nsed)
      sol[is] = true;
  }
  float duration = end - begin;
  if (!(duration > 0))
    return 0;
  float sea[kSamples];
  for (int k = 0; k < kSamples; k++)
    sea[k] = interpolateValue(sealevel_curve,
      begin + duration * (k + 0.5F) / kSamples, 0.0F);
  float factor = in.time_curve.empty() ? 1.0F :
    interpolateValue(in.time_curve, 0.5F * (begin + end), 1.0F);
  if (factor < 0)
    factor = 0;
  double area = (double)cellside * cellside, total = 0;
  for (int iy = 0; iy < ny; iy++)
    for (int ix = 0; ix < nx; ix++) {
      int above = 0;
      for (int k = 0; k < kSamples; k++)
        if (top(ix, iy) > sea[k])
          above++;
      if (above == 0)
        continue;
      float exposed = duration * above / kSamples;
      exposure(ix, iy) += exposed;
      float left = in.rate * factor * exposed; // To dissolve (m)
      if (!(left > 0))
        continue;
      SedColumn& col = columns(ix, iy);
      float cover = 0, lost = 0;
      for (int layer = (int)col.nLayers() - 1; layer >= 1 && left > 0 &&
          cover < in.cover; layer--) {
        float* sed = col[layer];
        float s = 0, rest = 0;
        for (int is = 0; is < nsed; is++)
          (sol[is] ? s : rest) += sed[is];
        if (s > 0) {
          float take = left < s ? left : s;
          float keep = take < s ? 1.0F - take / s : 0.0F;
          for (int is = 0; is < nsed; is++)
            if (sol[is])
              sed[is] *= keep;
          left -= take;
          lost += take;
        }
        cover += rest;
      }
      // Emptied layers at the top go
      while (col.nLayers() > 1 && col.thickTop() <= 0)
        col.remove_back();
      top(ix, iy) -= lost;
      dissolved(ix, iy) += lost;
      total += (double)lost * area;
    }
  return total;
}

} // namespace stdsa

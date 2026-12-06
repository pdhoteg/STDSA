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
    Early cementation
\*---------------------------------------------------------------------------*/

#include "cementation.h"
#include "../core/detmath.h"
#include "../core/grid_ops.h"

#include <vector>

namespace stdsa {

namespace {

const int kSamples = 10; // Sea levels through a step

/// Cement the part 1 - exp(-rate t) of the grains in the top depth m of
/// the deposits of col; returns the thickness cemented (m)
float cementZone(SedColumn& col, const std::vector<int>& to, float rate,
  float t, float depth) {
  if (!(rate > 0) || !(t > 0) || !(depth > 0))
    return 0;
  float p = (float)(1.0 - dm::exp(-(double)rate * t));
  int nsed = SedColumn::numSediments();
  float above = 0, done = 0;
  for (int layer = (int)col.nLayers() - 1; layer >= 1 && above < depth;
      layer--) {
    float* sed = col[layer];
    float h = col.thickAt(layer);
    if (!(h > 0))
      continue;
    float part = above + h <= depth ? 1.0F : (depth - above) / h;
    for (int is = 0; is < nsed; is++)
      if (to[is] >= 0 && sed[is] > 0) {
        float c = sed[is] * p * part;
        sed[is] -= c;
        sed[to[is]] += c;
        done += c;
      }
    above += h;
  }
  return done;
}

} // namespace

double cementColumns(const Grid& top, ColumnGrid& columns, float cellside,
  float begin, float end, const Curve& sealevel_curve,
  const CementationInput& in, Grid& cemented) {
  int nx = (int)top.n_rows, ny = (int)top.n_cols;
  if (cemented.n_rows != top.n_rows || cemented.n_cols != top.n_cols)
    cemented.zeros(size(top));
  int nsed = SedColumn::numSediments();
  std::vector<int> to(nsed, -1); // Cemented sediment of each (-1: none)
  for (size_t k = 0; k < in.from.n_elem && k < in.to.n_elem; k++) {
    int a = (int)in.from(k) - 1, b = (int)in.to(k) - 1;
    if (a >= 0 && a < nsed && b >= 0 && b < nsed)
      to[a] = b;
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
      float z = top(ix, iy);
      int dry = 0, marine = 0;
      for (int k = 0; k < kSamples; k++)
        if (z > sea[k])
          dry++;
        else if (sea[k] - z <= in.marine_max_depth)
          marine++;
      if (dry == 0 && marine == 0)
        continue;
      SedColumn& col = columns(ix, iy);
      float done =
        cementZone(col, to, in.meteoric_rate * factor,
          duration * dry / kSamples, in.meteoric_depth) +
        cementZone(col, to, in.marine_rate * factor,
          duration * marine / kSamples, in.marine_depth);
      cemented(ix, iy) += done;
      total += (double)done * area;
    }
  return total;
}

void cementedFractions(const ColumnGrid& columns,
  const std::vector<Grid>& layers, const CementationInput& in,
  Volume& frac) {
  int nx = columns.numCols(), ny = columns.numRows();
  int nsteps = (int)layers.size() - 1;
  frac.zeros(nx, ny, nsteps > 0 ? nsteps : 0);
  if (nsteps < 1)
    return;
  int nsed = SedColumn::numSediments();
  std::vector<bool> cement(nsed, false);
  for (float id : in.to) {
    int is = (int)id - 1;
    if (is >= 0 && is < nsed)
      cement[is] = true;
  }
  std::vector<int> tops(nsteps + 1);
  for (int iy = 0; iy < ny; iy++)
    for (int ix = 0; ix < nx; ix++) {
      const SedColumn& col = columns(ix, iy);
      int nlay = (int)col.nLayers(), fewest = nlay;
      for (int k = nsteps; k >= 0; k--) {
        int n = (int)(layers[k](ix, iy) + 0.5F);
        fewest = n < fewest ? n : fewest;
        tops[k] = fewest; // Layers of the deposit of steps up to k
      }
      for (int k = 1; k <= nsteps; k++) {
        double all = 0, cem = 0;
        for (int layer = tops[k - 1] > 1 ? tops[k - 1] : 1;
            layer < tops[k]; layer++) {
          const float* sed = col[layer];
          for (int is = 0; is < nsed; is++) {
            all += sed[is];
            if (cement[is])
              cem += sed[is];
          }
        }
        frac(ix, iy, k - 1) = all > 0 ? (float)(cem / all) : 0.0F;
      }
    }
}

} // namespace stdsa

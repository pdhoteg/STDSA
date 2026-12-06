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
    Backstripping
\*---------------------------------------------------------------------------*/

#include "backstrip.h"
#include "../core/detmath.h"

#include <algorithm>
#include <cmath>
#include <vector>

using namespace std;

namespace stdsa {

double thicknessAtDepth(double h, double z1, double z2, double phi0,
  double c) {
  if (h <= 0 || phi0 <= 0 || c <= 0 || z2 == z1)
    return h;
  // Solid in the layer: its thickness less the pore space, the integral of
  // phi0 * exp(-z / c) from z1 to z1 + h
  double solid = h - phi0 * c * dm::exp(-z1 / c) * (1 - dm::exp(-h / c));
  // Thickness at z2 holding the same solid: g(x) = 0, g increasing and
  // convex (Newton from the right of the root goes down to it)
  double a = phi0 * c * dm::exp(-z2 / c);
  double x = z2 < z1 ? h / (1 - phi0) : h;
  for (int iter = 0; iter < 60; iter++) {
    double e = dm::exp(-x / c);
    double g = x - a * (1 - e) - solid;
    double dg = 1 - a / c * e;
    double dx = g / dg;
    x -= dx;
    if (std::abs(dx) <= 1e-10 * h)
      break;
  }
  return std::max(x, solid);
}

void backstripColumns(const ColumnGrid& columns, const vector<Grid>& layers,
  const CompactionInput& compaction, const BackstripInput& in,
  const vector<Grid>& water, const vector<float>& sea, Volume& thickness,
  Volume& subsidence) {
  int nsed = SedColumn::numSediments();
  int nx = columns.numCols(), ny = columns.numRows();
  int nsteps = (int)water.size() - 1;
  thickness.zeros(nx, ny, nsteps > 0 ? nsteps : 0);
  subsidence.zeros(nx, ny, nsteps > 0 ? nsteps : 0);
  if (nsteps <= 0)
    return;
  double rm = in.mantle_density, rw = in.water_density;
  double fs = 1.0 / (rm - rw);
  vector<double> h, phi0, c, grain; // Per layer, bottom up
  vector<double> y(nsteps + 1);
  vector<int> tops(nsteps + 1);
  for (int iy = 0; iy < ny; iy++) {
    for (int ix = 0; ix < nx; ix++) {
      const SedColumn& col = columns(ix, iy);
      int nlay = (int)col.nLayers();
      h.assign(nlay, 0.0);
      phi0.assign(nlay, 0.0);
      c.assign(nlay, 0.0);
      grain.assign(nlay, 0.0);
      for (int layer = 1; layer < nlay; layer++) {
        const float* sed = col[layer];
        for (int is = 0; is < nsed; is++) {
          double t = sed[is];
          h[layer] += t;
          phi0[layer] += t * compaction.porosity[is];
          c[layer] += t * compaction.decay[is];
          grain[layer] += t * in.grain_density[is];
        }
        if (h[layer] > 0) {
          phi0[layer] /= h[layer];
          c[layer] /= h[layer];
          grain[layer] /= h[layer];
        }
      }
      // Top layer of the deposit of steps up to k
      int fewest = nlay;
      for (int k = nsteps; k >= 0; k--) {
        fewest = std::min(fewest, (int)(layers[k](ix, iy) + 0.5F));
        tops[k] = fewest - 1;
      }
      for (int k = 0; k <= nsteps; k++) {
        int topk = std::max(0, std::min(tops[k], nlay - 1));
        // Present depth of the top of layer topk, then strip and move up
        double zp = 0;
        for (int layer = nlay - 1; layer > topk; layer--)
          zp += h[layer];
        double s = 0, mass = 0; // Decompacted thickness, mass per m2
        for (int layer = topk; layer >= 1; layer--) {
          double hl = h[layer];
          if (hl <= 0)
            continue;
          double x = thicknessAtDepth(hl, zp, s, phi0[layer], c[layer]);
          // Solid of the layer (kept) and its pore water
          double solid = hl - (phi0[layer] > 0 && c[layer] > 0 ?
            phi0[layer] * c[layer] * dm::exp(-zp / c[layer]) *
            (1 - dm::exp(-hl / c[layer])) : 0.0);
          mass += solid * grain[layer] + (x - solid) * rw;
          s += x;
          zp += hl;
        }
        double rs = s > 0 ? mass / s : rm;
        y[k] = s * (rm - rs) * fs + water[k](ix, iy) -
          ((double)sea[k] - sea[0]) * rm * fs;
        if (k > 0)
          thickness(ix, iy, k - 1) = (float)s;
      }
      for (int k = 1; k <= nsteps; k++)
        subsidence(ix, iy, k - 1) = (float)(y[k] - y[0]);
    }
  }
}

} // namespace stdsa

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
    Mechanical compaction of the sediment columns under their own burial
\*---------------------------------------------------------------------------*/

#include "compaction.h"
#include "../core/detmath.h"

#include <algorithm>
#include <cmath>
#include <vector>

using namespace std;

namespace stdsa {

namespace {

const double kOnTop = 1e-3; // A surface this close (m) to the top is on it

} // namespace

bool compactionOn(const CompactionInput& in) {
  return any_of(in.porosity.begin(), in.porosity.end(),
    [](float p) { return p > 0; });
}

double compactedThickness(double h, double z1, double z2, double phi0,
  double c) {
  if (h <= 0 || phi0 <= 0 || c <= 0 || z2 <= z1)
    return h;
  // Solid in the layer: its thickness less the pore space, the integral of
  // phi0 * exp(-z / c) from z1 to z1 + h
  double solid = h - phi0 * c * dm::exp(-z1 / c) * (1 - dm::exp(-h / c));
  // Thickness at z2 holding the same solid: g(x) = 0, g increasing
  double a = phi0 * c * dm::exp(-z2 / c);
  double x = h;
  for (int iter = 0; iter < 50; iter++) {
    double e = dm::exp(-x / c);
    double g = x - a * (1 - e) - solid;
    double dg = 1 - a / c * e;
    double dx = g / dg;
    x -= dx;
    if (std::abs(dx) <= 1e-9 * h)
      break;
  }
  return std::min(h, std::max(x, solid));
}

void compactColumns(Grid& top, ColumnGrid& columns, const Grid& top_start,
  const Grid& top_min, const CompactionInput& in,
  const std::vector<Grid>& surfaces, const Grid& offset,
  std::vector<Grid>& shifts, std::vector<ByteGrid>& cut) {
  int nsed = SedColumn::numSediments();
  int nx = columns.numCols(), ny = columns.numRows();
  // Each column on its own: its rows go to the threads
#pragma omp parallel if ((long)nx * ny >= 4096)
  {
  vector<double> h1, h2; // Layer thicknesses before and after, bottom up
  vector<double> b1, b2; // Height of each layer base above the basement
#pragma omp for schedule(dynamic, 4)
  for (int iy = 0; iy < ny; iy++) {
    for (int ix = 0; ix < nx; ix++) {
      SedColumn& col = columns(ix, iy);
      int nlay = (int)col.nLayers();
      if (nlay <= 1)
        continue;
      double fresh = std::max(0.0, (double)top(ix, iy) - top_start(ix, iy));
      h1.assign(nlay, 0.0);
      h2.assign(nlay, 0.0);
      double above1 = 0, above2 = 0; // Depth of the layer top, old and new
      bool changed = false;
      for (int layer = nlay - 1; layer >= 1; layer--) {
        const float* sed = col[layer];
        double h = 0, phi0 = 0, c = 0;
        for (int is = 0; is < nsed; is++) {
          double t = sed[is];
          h += t;
          if (is < (int)in.porosity.n_elem)
            phi0 += t * in.porosity[is];
          if (is < (int)in.decay.n_elem)
            c += t * in.decay[is];
        }
        double hnew = h;
        if (h > 0) {
          phi0 /= h;
          c /= h;
          double z1 = std::max(0.0, above1 - fresh);
          hnew = compactedThickness(h, z1, above2, phi0, c);
        }
        if (hnew < h) {
          SedColumn::mult(col[layer], (float)(hnew / h));
          hnew = col.thickAt(layer);
          changed = true;
        }
        h1[layer] = h;
        h2[layer] = std::min(h, hnew);
        above1 += h;
        above2 += h2[layer];
      }
      // Surfaces cut by erosion in this step
      for (size_t k = 0; k < surfaces.size(); k++) {
        if (cut[k](ix, iy))
          continue;
        double e = (double)surfaces[k](ix, iy) - shifts[k](ix, iy);
        if (!offset.empty())
          e += offset(ix, iy);
        if (e > (double)top_min(ix, iy) + kOnTop)
          cut[k](ix, iy) = 1;
      }
      if (!changed)
        continue;
      double loss = above1 - above2;
      double base = (double)top(ix, iy) - above1;
      top(ix, iy) = (float)((double)top(ix, iy) - loss);

      // Lower the earlier surfaces with the sediment below them
      b1.assign(nlay + 1, 0.0);
      b2.assign(nlay + 1, 0.0);
      for (int layer = 1; layer < nlay; layer++) {
        b1[layer + 1] = b1[layer] + h1[layer];
        b2[layer + 1] = b2[layer] + h2[layer];
      }
      for (size_t k = 0; k < surfaces.size(); k++) {
        if (cut[k](ix, iy))
          continue;
        double e = (double)surfaces[k](ix, iy) - shifts[k](ix, iy);
        if (!offset.empty())
          e += offset(ix, iy);
        double u = e - base; // Height above the basement
        if (u <= 0) // In the basement
          continue;
        double down;
        if (u >= above1) {
          down = loss;
        }
        else {
          // Layer holding the surface: b1[layer] <= u < b1[layer + 1]
          int layer = (int)(upper_bound(b1.begin() + 1, b1.end(), u) -
            b1.begin()) - 1;
          layer = std::max(1, std::min(layer, nlay - 1));
          double t = h1[layer] > 0 ? (u - b1[layer]) / h1[layer] : 0.0;
          down = u - (b2[layer] + t * h2[layer]);
        }
        if (down > 0)
          shifts[k](ix, iy) = (float)((double)shifts[k](ix, iy) + down);
      }
    }
  }
  }
}

} // namespace stdsa

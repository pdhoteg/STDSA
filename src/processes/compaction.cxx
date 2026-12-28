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
    [](double p) { return p > 0; });
}

double compactedThickness(double h, double z1, double z2, double phi0,
  double c) {
  if (h <= 0 || phi0 <= 0 || c <= 0 || z2 <= z1)
    return h;
  // Solid in the layer: its thickness less the pore space, the integral of
  // phi0 * exp(-z / c) from z1 to z1 + h. expm1 keeps it exact, and above 0,
  // also for layers far thinner than a grain
  double solid = h - phi0 * c * dm::exp(-z1 / c) * -dm::expm1(-h / c);
  // Thickness at z2 holding the same solid: g(x) = 0, g increasing
  double a = phi0 * c * dm::exp(-z2 / c);
  double x = h;
  for (int iter = 0; iter < 50; iter++) {
    double m = dm::expm1(-x / c);
    double g = x + a * m - solid;
    double dg = 1 - a / c * (m + 1);
    double dx = g / dg;
    x -= dx;
    if (std::abs(dx) <= 1e-9 * h)
      break;
  }
  return std::min(h, std::max(x, solid));
}

namespace {

/// Porosity law of a layer: the mean of its sediments by thickness
struct LayerLaw { double h, phi0, c; };

LayerLaw layerLaw(const double* sed, int nsed, const CompactionInput& in) {
  LayerLaw l = {0, 0, 0};
  for (int is = 0; is < nsed; is++) {
    double t = sed[is];
    l.h += t;
    if (is < (int)in.porosity.n_elem)
      l.phi0 += t * in.porosity[is];
    if (is < (int)in.decay.n_elem)
      l.c += t * in.decay[is];
  }
  if (l.h > 0) {
    l.phi0 /= l.h;
    l.c /= l.h;
  }
  return l;
}

} // namespace

double compactedDepth(const std::vector<Grid>& reached, int layer, long node,
  double h) {
  if (layer > (int)reached.size())
    return 0.0;
  // What erosion took from the layer lay at its top
  return std::max(0.0, reached[layer - 1][node] - h);
}

std::vector<Grid> layerBases(const Strata& strata) {
  std::vector<Grid> bases(strata.layers(),
    Grid(strata.nx(), strata.ny(), arma::fill::zeros));
  for (long node = 0; node < (long)strata.nx() * strata.ny(); node++) {
    double depth = 0;
    for (int layer = strata.layers(); layer >= 1; layer--) {
      depth += strata.thickness(node, layer);
      bases[layer - 1][node] = depth;
    }
  }
  return bases;
}

void depositMass(const Strata& strata, const std::vector<Grid>& reached,
  const CompactionInput& in, double water_density, Grid& thickness,
  Grid& mass) {
  const int nsed = strata.types();
  thickness.zeros(strata.nx(), strata.ny());
  mass.zeros(strata.nx(), strata.ny());
#pragma omp parallel if ((long)strata.nx() * strata.ny() >= 4096)
  {
    vector<double> sed(nsed);
#pragma omp for schedule(dynamic, 64)
    for (long node = 0; node < (long)strata.nx() * strata.ny(); node++)
      for (int layer = strata.layers(); layer >= 1; layer--) {
        strata.volumes(node, layer, sed.data());
        const LayerLaw l = layerLaw(sed.data(), nsed, in);
        if (!(l.h > 0))
          continue;
        double grain = 0;
        for (int is = 0; is < nsed; is++)
          grain += sed[is] / l.h * in.grain_density[is];
        const double z = compactedDepth(reached, layer, node, l.h);
        const double pores = l.phi0 <= 0 || l.c <= 0 ? 0.0 : l.phi0 * l.c *
          dm::exp(-z / l.c) * -dm::expm1(-l.h / l.c);
        thickness[node] += l.h;
        mass[node] += grain * (l.h - pores) + water_density * pores;
      }
  }
}

void compactColumns(Grid& top, Strata& strata, std::vector<Grid>& reached,
  const Grid& top_min, const CompactionInput& in,
  const std::vector<Grid>& surfaces, const Grid& offset,
  std::vector<Grid>& shifts, std::vector<ByteGrid>& cut) {
  int nsed = strata.types();
  int nx = strata.nx(), ny = strata.ny();
  const int nlay = strata.layers() + 1; // With the rock
  if (nlay <= 1)
    return;
  // Layers of this step are not compacted yet
  while ((int)reached.size() < nlay - 1)
    reached.emplace_back(nx, ny, arma::fill::value(-1.0));
  // Each column on its own: its rows go to the threads
#pragma omp parallel if ((long)nx * ny >= 4096)
  {
  vector<double> sed(nsed), factor(nlay - 1);
  vector<double> h1, h2; // Layer thicknesses before and after, bottom up
  vector<double> b1, b2; // Height of each layer base above the basement
#pragma omp for schedule(dynamic, 4)
  for (int iy = 0; iy < ny; iy++) {
    for (int ix = 0; ix < nx; ix++) {
      const long node = (long)iy * nx + ix;
      h1.assign(nlay, 0.0);
      h2.assign(nlay, 0.0);
      double above1 = 0, above2 = 0; // Depth of the layer top before and after
      bool changed = false;
      for (int layer = nlay - 1; layer >= 1; layer--) {
        strata.volumes(node, layer, sed.data());
        const LayerLaw l = layerLaw(sed.data(), nsed, in);
        const double h = l.h;
        double hnew = h;
        if (h > 0) {
          const double z1 = compactedDepth(reached, layer, node, h);
          hnew = compactedThickness(h, z1, above2, l.phi0, l.c);
          reached[layer - 1][node] = std::max(z1, above2) + std::min(h, hnew);
        }
        factor[layer - 1] = 1.0;
        if (hnew < h) {
          factor[layer - 1] = hnew / h;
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
      strata.stretch(node, factor.data());
      double loss = above1 - above2;
      double base = (double)top(ix, iy) - above1;
      top(ix, iy) = (double)((double)top(ix, iy) - loss);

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
          shifts[k](ix, iy) = (double)((double)shifts[k](ix, iy) + down);
      }
    }
  }
  }
}

} // namespace stdsa

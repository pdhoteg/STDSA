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
  // phi0 * exp(-z / c) from z1 to z1 + h. expm1 keeps it exact, and above 0,
  // also for layers far thinner than a grain
  double solid = h - phi0 * c * dm::exp(-z1 / c) * -dm::expm1(-h / c);
  // Thickness at z2 holding the same solid: g(x) = 0, g increasing and
  // convex (Newton from the right of the root goes down to it)
  double a = phi0 * c * dm::exp(-z2 / c);
  double x = z2 < z1 ? h / (1 - phi0) : h;
  for (int iter = 0; iter < 60; iter++) {
    double m = dm::expm1(-x / c);
    double g = x + a * m - solid;
    double dg = 1 - a / c * (m + 1);
    double dx = g / dg;
    x -= dx;
    if (std::abs(dx) <= 1e-10 * h)
      break;
  }
  return std::max(x, solid);
}

void backstripColumns(const Strata& strata,
  const std::vector<Grid>& reached, int first,
  const CompactionInput& compaction, const BackstripInput& in,
  const vector<Grid>& water, const vector<double>& sea, Volume& thickness,
  Volume& subsidence) {
  int nsed = strata.types();
  int nx = strata.nx(), ny = strata.ny();
  const int nlay = strata.layers() + 1; // With the rock
  vector<double> sed(nsed);
  int nsteps = (int)water.size() - 1;
  thickness.zeros(nx, ny, nsteps > 0 ? nsteps : 0);
  subsidence.zeros(nx, ny, nsteps > 0 ? nsteps : 0);
  if (nsteps <= 0)
    return;
  double rm = in.mantle_density, rw = in.water_density;
  double fs = 1.0 / (rm - rw);
  vector<double> h, phi0, c, grain; // Per layer, bottom up
  vector<double> y(nsteps + 1);
  for (int iy = 0; iy < ny; iy++) {
    for (int ix = 0; ix < nx; ix++) {
      h.assign(nlay, 0.0);
      phi0.assign(nlay, 0.0);
      c.assign(nlay, 0.0);
      grain.assign(nlay, 0.0);
      for (int layer = 1; layer < nlay; layer++) {
        strata.volumes((long)iy * nx + ix, layer, sed.data());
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
      for (int k = 0; k <= nsteps; k++) {
        int topk = std::min(first + k, nlay - 1); // Deposits up to step k
        // Strip the later layers and move the others up
        double s = 0, mass = 0; // Decompacted thickness, mass per m2
        for (int layer = topk; layer >= 1; layer--) {
          double hl = h[layer];
          if (hl <= 0)
            continue;
          // Compacted as at the greatest depth it has had
          const double zt = compactedDepth(reached, layer,
            (long)iy * nx + ix, hl);
          double x = thicknessAtDepth(hl, zt, s, phi0[layer], c[layer]);
          // Solid of the layer (kept) and its pore water
          double solid = hl - (phi0[layer] > 0 && c[layer] > 0 ?
            phi0[layer] * c[layer] * dm::exp(-zt / c[layer]) *
            -dm::expm1(-hl / c[layer]) : 0.0);
          mass += solid * grain[layer] + (x - solid) * rw;
          s += x;
        }
        double rs = s > 0 ? mass / s : rm;
        y[k] = s * (rm - rs) * fs + water[k](ix, iy) -
          ((double)sea[k] - sea[0]) * rm * fs;
        if (k > 0)
          thickness(ix, iy, k - 1) = (double)s;
      }
      for (int k = 1; k <= nsteps; k++)
        subsidence(ix, iy, k - 1) = (double)(y[k] - y[0]);
    }
  }
}

} // namespace stdsa

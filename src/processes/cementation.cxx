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
#include "../core/loads.h"

#include <vector>

namespace stdsa {

namespace {

const int kSamples = 10; // Sea levels through a step

/// Cement the part 1 - exp(-rate t) of the grains in the top depth m of
/// the deposits of a node; returns the thickness cemented (m)
double cementZone(Strata& strata, long node, const std::vector<int>& to,
  double rate, double t, double depth) {
  if (!(rate > 0) || !(t > 0) || !(depth > 0))
    return 0;
  double p = (double)(1.0 - dm::exp(-(double)rate * t));
  int nsed = strata.types();
  std::vector<double> sed(nsed);
  double above = 0, done = 0;
  // What to cement first, then cement: layers that share the active layer
  // would else see what those above them have cemented
  struct Part { int layer, is; double amount; };
  std::vector<Part> parts;
  for (int layer = strata.layers(); layer >= 1 && above < depth; layer--) {
    strata.volumes(node, layer, sed.data());
    double h = loadSum(sed.data(), nsed);
    if (!(h > 0))
      continue;
    double part = above + h <= depth ? 1.0 : (depth - above) / h;
    for (int is = 0; is < nsed; is++)
      if (to[is] >= 0 && sed[is] > 0)
        parts.push_back({layer, is, sed[is] * p * part});
    above += h;
  }
  for (const Part& c : parts)
    done += strata.convert(node, c.layer, c.is, to[c.is], c.amount);
  return done;
}

} // namespace

double cementColumns(const Grid& top, Strata& strata, double cellside,
  double begin, double end, const PiecewiseCurve& sealevel_curve,
  const CementationInput& in, Grid& cemented) {
  int nx = (int)top.n_rows, ny = (int)top.n_cols;
  if (cemented.n_rows != top.n_rows || cemented.n_cols != top.n_cols)
    cemented.zeros(size(top));
  int nsed = strata.types();
  std::vector<int> to(nsed, -1); // Cemented sediment of each (-1: none)
  for (size_t k = 0; k < in.from.n_elem && k < in.to.n_elem; k++) {
    int a = (int)in.from(k) - 1, b = (int)in.to(k) - 1;
    if (a >= 0 && a < nsed && b >= 0 && b < nsed)
      to[a] = b;
  }
  double duration = end - begin;
  if (!(duration > 0))
    return 0;
  double sea[kSamples];
  for (int k = 0; k < kSamples; k++)
    sea[k] = sealevel_curve.value(begin + duration * (k + 0.5) / kSamples, 0.0);
  double factor = in.time_curve.empty() ? 1.0 :
    (double)in.time_curve.stepMean(begin, end, 1.0);
  if (factor < 0)
    factor = 0;
  double area = (double)cellside * cellside, total = 0;
  for (int iy = 0; iy < ny; iy++)
    for (int ix = 0; ix < nx; ix++) {
      double z = top(ix, iy);
      int dry = 0, marine = 0;
      for (int k = 0; k < kSamples; k++)
        if (z > sea[k])
          dry++;
        else if (sea[k] - z <= in.marine_max_depth)
          marine++;
      if (dry == 0 && marine == 0)
        continue;
      const long node = (long)iy * nx + ix;
      double done =
        cementZone(strata, node, to, in.meteoric_rate * factor,
          duration * dry / kSamples, in.meteoric_depth) +
        cementZone(strata, node, to, in.marine_rate * factor,
          duration * marine / kSamples, in.marine_depth);
      cemented(ix, iy) += done;
      total += (double)done * area;
    }
  return total;
}

void cementedFractions(const Strata& strata, int first,
  const CementationInput& in, Volume& frac) {
  int nx = strata.nx(), ny = strata.ny(), nsed = strata.types();
  int nsteps = strata.layers() - first;
  frac.zeros(nx, ny, nsteps);
  std::vector<bool> cement(nsed, false);
  for (double id : in.to) {
    int is = (int)id - 1;
    if (is >= 0 && is < nsed)
      cement[is] = true;
  }
  std::vector<double> sed(nsed);
  for (int k = 0; k < nsteps; k++)
    for (int iy = 0; iy < ny; iy++)
      for (int ix = 0; ix < nx; ix++) {
        strata.volumes((long)iy * nx + ix, first + 1 + k, sed.data());
        double all = 0, cem = 0;
        for (int is = 0; is < nsed; is++) {
          all += sed[is];
          if (cement[is])
            cem += sed[is];
        }
        frac(ix, iy, k) = all > 0 ? cem / all : 0.0;
      }
}

} // namespace stdsa

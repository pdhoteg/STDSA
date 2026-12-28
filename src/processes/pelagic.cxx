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
    Pelagic and hemipelagic rain
\*---------------------------------------------------------------------------*/

#include "pelagic.h"
#include "../core/detmath.h"

#include <vector>

namespace stdsa {

namespace {

const double kDiagonal = 1.41421356237309505; // sqrt(2)
const double kTiny = 1.0E-12; // Thinnest rain laid down (m)

/// Parts of the sediments, normalised to sum 1 (empty or zero: none)
std::vector<double> parts(const Vec& v, int nsed) {
  std::vector<double> p(nsed, 0.0);
  double sum = 0;
  for (int is = 0; is < nsed && is < (int)v.n_elem; is++)
    if (v(is) > 0)
      sum += v(is);
  if (sum > 0)
    for (int is = 0; is < nsed && is < (int)v.n_elem; is++)
      p[is] = v(is) > 0 ? (double)(v(is) / sum) : 0.0;
  return p;
}

/// Distance (m) of each node to the nearest land node (top >= sealevel):
/// two chamfer passes; -1 where there is no land at all
std::vector<double> shoreDistance(const Grid& top, double sealevel,
  double cs) {
  int nx = (int)top.n_rows, ny = (int)top.n_cols, n = nx * ny;
  const double far = 1.0E30;
  std::vector<double> d(n, far);
  bool land = false;
  for (int i = 0; i < n; i++)
    if (top[i] >= sealevel) {
      d[i] = 0;
      land = true;
    }
  if (!land)
    return std::vector<double>(n, -1.0);
  double diag = cs * kDiagonal;
  auto relax = [&](int i, int jx, int jy, double w) {
    if (jx < 0 || jx >= nx || jy < 0 || jy >= ny)
      return;
    double v = d[jy * nx + jx] + w;
    if (v < d[i])
      d[i] = v;
  };
  for (int iy = 0; iy < ny; iy++) // Forward
    for (int ix = 0; ix < nx; ix++) {
      int i = iy * nx + ix;
      relax(i, ix - 1, iy, cs);
      relax(i, ix, iy - 1, cs);
      relax(i, ix - 1, iy - 1, diag);
      relax(i, ix + 1, iy - 1, diag);
    }
  for (int iy = ny - 1; iy >= 0; iy--) // Backward
    for (int ix = nx - 1; ix >= 0; ix--) {
      int i = iy * nx + ix;
      relax(i, ix + 1, iy, cs);
      relax(i, ix, iy + 1, cs);
      relax(i, ix + 1, iy + 1, diag);
      relax(i, ix - 1, iy + 1, diag);
    }
  return d;
}

} // namespace

double rainPelagic(Grid& top, Strata& strata, double cellside,
  double time, double duration, double sealevel, const PelagicInput& in,
  Grid& rained) {
  int nx = (int)top.n_rows, ny = (int)top.n_cols, n = nx * ny;
  if (rained.n_rows != top.n_rows || rained.n_cols != top.n_cols)
    rained.zeros(size(top));
  int nsed = strata.types();
  if (n == 0 || !(duration > 0))
    return 0;
  double factor = in.time_curve.empty() ? 1.0 :
    in.time_curve.bends(time - 0.5 * duration, time + 0.5 * duration) ?
      in.time_curve.mean(time - 0.5 * duration, time + 0.5 * duration) :
      in.time_curve.value(time, 1.0);
  if (!(factor > 0))
    return 0;
  std::vector<double> pel = parts(in.composition, nsed);
  std::vector<double> hemi = in.hemipelagic_composition.empty() ? pel :
    parts(in.hemipelagic_composition, nsed);
  std::vector<bool> carb(nsed, false);
  for (double id : in.carbonate) {
    int is = (int)id - 1;
    if (is >= 0 && is < nsed)
      carb[is] = true;
  }
  double ccd = in.ccd, lyso = in.lysocline > 0 ? in.lysocline : in.ccd;
  double cs = cellside, area = cs * cs, total = 0;
  std::vector<double> dist;
  if (in.hemipelagic > 0)
    dist = shoreDistance(top, sealevel, cs);
  double span = in.full_depth - in.min_depth;
  std::vector<double> load(nsed);
  for (int i = 0; i < n; i++) {
    double h = sealevel - top[i]; // Water depth
    if (!(h > in.min_depth))
      continue;
    double ramp = span > 0 ? (h - in.min_depth) / span : 1.0;
    if (ramp > 1)
      ramp = 1;
    double near = 0; // Hemipelagic rain here (m/ka)
    if (in.hemipelagic > 0 && dist[i] >= 0)
      near = in.hemipelagic * dm::exp(-dist[i] / in.shore_length);
    double keep = 1; // Part of the carbonate that reaches the floor
    if (ccd > 0 && h > lyso)
      keep = h >= ccd || !(ccd > lyso) ? 0.0 : (ccd - h) / (ccd - lyso);
    double sum = 0;
    for (int is = 0; is < nsed; is++) {
      double r = in.rate * pel[is] + near * hemi[is];
      if (carb[is])
        r *= keep;
      load[is] = (double)(r * factor * ramp * duration);
      sum += load[is];
    }
    if (!(sum > kTiny))
      continue;
    strata.settle(i, load.data());
    top[i] += sum;
    rained[i] += sum;
    total += (double)sum * area;
  }
  return total;
}

} // namespace stdsa

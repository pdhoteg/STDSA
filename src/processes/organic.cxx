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
    Organic matter
\*---------------------------------------------------------------------------*/

#include "organic.h"

#include <queue>
#include <vector>

namespace stdsa {

namespace {

const double kMinRate = 0.2; // cm/ka: slower, the floor is a hardground
const double kAnoxicRate = 1.0; // cm/ka of half the anoxic burial
const int kDx[4] = {1, -1, 0, 0};
const int kDy[4] = {0, 0, 1, -1};

/// Node in the priority flood: lower level first, then lower index
struct Item {
  double level;
  int node;
  bool operator<(const Item& o) const { // Reversed: std::priority_queue
    return level > o.level || (level == o.level && node > o.node);
  }
};

} // namespace

void bottomOxygen(const Grid& top, double sealevel, const OrganicInput& in,
  Grid& oxygen) {
  int nx = (int)top.n_rows, ny = (int)top.n_cols, n = nx * ny;
  oxygen.ones(nx, ny);
  for (int i = 0; i < n; i++) {
    double h = sealevel - top[i];
    if (!(h > 0))
      oxygen[i] = 0; // Land: no bottom water
    else if (in.omz_bottom > in.omz_top && h >= in.omz_top &&
        h <= in.omz_bottom)
      oxygen[i] = 0;
  }
  if (!(in.stagnant_depth > 0) || n == 0)
    return;
  // Spill level: the lowest level at which the water of a node reaches
  // the grid edge (priority flood from the edges)
  std::vector<double> spill(n, 0.0);
  std::vector<char> seen(n, 0);
  std::priority_queue<Item> queue;
  for (int i = 0; i < n; i++) {
    int ix = i % nx, iy = i / nx;
    if (ix == 0 || iy == 0 || ix == nx - 1 || iy == ny - 1) {
      queue.push({top[i], i});
      seen[i] = 1;
    }
  }
  while (!queue.empty()) {
    Item c = queue.top();
    queue.pop();
    spill[c.node] = c.level;
    int ix = c.node % nx, iy = c.node / nx;
    for (int d = 0; d < 4; d++) {
      int jx = ix + kDx[d], jy = iy + kDy[d];
      if (jx < 0 || jx >= nx || jy < 0 || jy >= ny)
        continue;
      int j = jy * nx + jx;
      if (seen[j])
        continue;
      seen[j] = 1;
      queue.push({top[j] > c.level ? top[j] : c.level, j});
    }
  }
  for (int i = 0; i < n; i++) {
    double h = sealevel - top[i];
    if (!(h > 0))
      continue;
    double level = spill[i] < sealevel ? spill[i] : sealevel;
    double trapped = level - top[i]; // Water below the sill
    if (trapped > 0) {
      double o = 1.0 - trapped / in.stagnant_depth;
      if (o < 0)
        o = 0;
      if (o < oxygen[i])
        oxygen[i] = o;
    }
  }
}

void buriedCarbon(const Grid& top, const Grid& deposit, const Grid& oxygen,
  double time, double duration, double sealevel, const OrganicInput& in,
  Grid& carbon) {
  int nx = (int)top.n_rows, ny = (int)top.n_cols, n = nx * ny;
  if (carbon.n_rows != top.n_rows || carbon.n_cols != top.n_cols)
    carbon.zeros(nx, ny);
  if (!(duration > 0))
    return;
  double factor = in.time_curve.empty() ? 1.0 :
    in.time_curve.bends(time - 0.5 * duration, time + 0.5 * duration) ?
      in.time_curve.mean(time - 0.5 * duration, time + 0.5 * duration) :
      in.time_curve.value(time, 1.0);
  if (!(factor > 0))
    return;
  bool mapped = in.productivity_map.n_rows == top.n_rows &&
    in.productivity_map.n_cols == top.n_cols;
  for (int i = 0; i < n; i++) {
    double h = sealevel - top[i], dz = deposit[i];
    if (!(h > 0) || !(dz > 0))
      continue;
    double p = (double)in.productivity * factor *
      (mapped ? in.productivity_map[i] : 1.0);
    if (!(p > 0))
      continue;
    // gC/m2/a at the floor. Suess's fit is of the open ocean; in water
    // shallower than about 33 m it would pass more than was produced
    double flux = std::min(p, p / (0.0238 * h + 0.212));
    double rate = dz / duration * 100.0; // cm/ka
    if (rate < kMinRate) // Its organic matter is oxidised on the floor
      continue;
    double r2 = (double)in.burial_rate * in.burial_rate;
    double oxic = in.burial_max * rate * rate / (rate * rate + r2);
    double anoxic = in.anoxic_efficiency * rate / (rate + kAnoxicRate);
    if (anoxic < oxic)
      anoxic = oxic;
    double o = oxygen[i];
    double eff = o * oxic + (1 - o) * anoxic;
    // g/m2 over the step (duration in ka: 1000 a per ka)
    carbon[i] += (double)(flux * eff * duration * 1000.0);
  }
}

} // namespace stdsa

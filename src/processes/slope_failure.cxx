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
    Slope failure
\*---------------------------------------------------------------------------*/

#include "slope_failure.h"
#include "../core/detmath.h"
#include "../model/stability.h"

#include <algorithm>
#include <numeric>
#include <vector>

namespace stdsa {

namespace {

const int kMaxPasses = 100; // Passes over the grid in one call, at most
const float kMinFail = 0.01F; // Smallest thickness (m) that fails
const float kTiny = 1.0E-6F; // Load (m) left over that is laid down
const int kDx[4] = {1, -1, 0, 0};
const int kDy[4] = {0, 0, 1, -1};

double tanDeg(double deg) {
  double a = deg * 3.14159265358979323846 / 180.0;
  return dm::sin(a) / dm::cos(a);
}

/// The grid and what failSlopes works with
struct Slopes {
  Grid& top;
  ColumnGrid& columns;
  Grid& change;
  int nx, ny;
  double cs;

  /// Lowest of the four neighbours of node i (-1 if none; ties: the first
  /// in the order +x, -x, +y, -y)
  int lowest(int i) const {
    int ix = i % nx, iy = i / nx, best = -1;
    float zbest = 0;
    for (int d = 0; d < 4; d++) {
      int jx = ix + kDx[d], jy = iy + kDy[d];
      if (jx < 0 || jx >= nx || jy < 0 || jy >= ny)
        continue;
      float z = top(jx, jy);
      if (best < 0 || z < zbest) {
        best = jy * nx + jx;
        zbest = z;
      }
    }
    return best;
  }

  /// Lay load (m over one cell) down along the path from node start:
  /// the load moves to the lowest neighbour while the slope to it is
  /// above tanr; where it is not, the node is filled until it is, and the
  /// rest moves on
  void runOut(std::vector<float>& load, int start, double tanr) {
    float rest = SedColumn::sum(load.data());
    if (rest <= 0)
      return;
    int cur = start;
    int n = nx * ny;
    std::vector<float> part(load.size());
    for (int moves = 0; moves < 4 * n && rest > kTiny; moves++) {
      int ix = cur % nx, iy = cur / nx;
      int k = lowest(cur);
      if (k < 0)
        break;
      double zcur = top(ix, iy), zlow = top(k % nx, k / nx);
      if ((zcur - zlow) / cs > tanr) {
        cur = k; // Still moving
        continue;
      }
      double cap = zlow + tanr * cs - zcur; // Fill up to the runout slope
      if (cap > 0) {
        float dep = (float)std::min<double>(cap, rest);
        SedColumn& col = columns(ix, iy);
        if (dep >= rest) {
          col.depositAll(load.data());
          dep = rest;
          rest = 0;
        }
        else {
          std::fill(part.begin(), part.end(), 0.0F);
          SedColumn::addMult(part.data(), load.data(), dep / rest);
          SedColumn::addMult(load.data(), part.data(), -1.0F);
          col.depositAll(part.data());
          rest = SedColumn::sum(load.data());
        }
        top(ix, iy) += dep;
        change(ix, iy) += dep;
      }
      cur = k;
    }
    // What is left (path limit, tiny rest) stays where the path ended
    float left = SedColumn::sum(load.data());
    if (left > 0) {
      int ix = cur % nx, iy = cur / nx;
      columns(ix, iy).depositAll(load.data());
      top(ix, iy) += left;
      change(ix, iy) += left;
    }
  }
};

} // namespace

void failSlopes(Grid& top, ColumnGrid& columns, float cellside,
  float sealevel, const Vec& diameters, const SlopeFailureInput& in,
  Grid& change, SlopeFailureTotals& totals, Stability* st) {
  int nx = (int)top.n_rows, ny = (int)top.n_cols;
  if (change.n_rows != top.n_rows || change.n_cols != top.n_cols)
    change.zeros(size(top));
  int nsed = SedColumn::numSediments();
  if (nx < 1 || ny < 1 || (int)in.critical_angle.n_elem != nsed)
    return;
  Slopes g{top, columns, change, nx, ny, cellside};
  std::vector<double> tanc(nsed);
  std::vector<bool> fine(nsed, false);
  for (int is = 0; is < nsed; is++) {
    tanc[is] = tanDeg(in.critical_angle(is));
    fine[is] = in.fine_diameter > 0 && diameters(is) < in.fine_diameter;
  }
  bool turbidites = std::find(fine.begin(), fine.end(), true) != fine.end();
  double tanr = tanDeg(in.runout_angle);
  double tant = tanDeg(in.turbidite_angle);
  double area = (double)cellside * cellside;

  int n = nx * ny;
  std::vector<int> order(n);
  std::vector<float> load(nsed), fines(nsed);
  bool settled = false;
  int most = st != nullptr ? st->cap(kMaxPasses) : kMaxPasses;
  int pass = 0;
  for (; pass < most && !settled; pass++) {
    // Highest first; equal heights by node index
    std::iota(order.begin(), order.end(), 0);
    std::sort(order.begin(), order.end(), [&](int a, int b) {
      float za = top[a], zb = top[b];
      return za > zb || (za == zb && a < b);
    });
    settled = true;
    for (int i : order) {
      int ix = i % nx, iy = i / nx;
      if (in.submarine_only && top(ix, iy) >= sealevel)
        continue;
      int j = g.lowest(i);
      if (j < 0)
        continue;
      double drop = (double)top(ix, iy) - top(j % nx, j / nx);
      if (drop <= 0)
        continue;
      SedColumn& col = columns(ix, iy);
      double tc = 0; // Critical slope of the top layer
      for (int is = 0; is < nsed; is++)
        tc += col.significantTopFrac(is) * tanc[is];
      double h = drop - tc * cellside; // Ground above the critical slope
      if (!in.bedrock) { // Deposits only
        double avail = 0;
        for (int layer = 1; layer < (int)col.nLayers(); layer++)
          avail += col.thickAt(layer);
        h = std::min(h, avail);
      }
      if (h < kMinFail)
        continue;
      std::fill(load.begin(), load.end(), 0.0F);
      float left = col.erodeThickness(load.data(), (float)h);
      float lost = (float)h - left;
      if (lost <= 0)
        continue;
      top(ix, iy) -= lost;
      change(ix, iy) -= lost;
      totals.failed += (double)lost * area;
      totals.events += 1;
      settled = false;
      if (turbidites) {
        for (int is = 0; is < nsed; is++) {
          fines[is] = fine[is] ? load[is] : 0.0F;
          if (fine[is])
            load[is] = 0;
        }
        totals.turbidite += (double)SedColumn::sum(fines.data()) * area;
      }
      g.runOut(load, j, tanr);
      if (turbidites)
        g.runOut(fines, j, tant);
    }
  }
  if (!settled)
    totals.unsettled++;
  if (st != nullptr)
    st->passes(Scheme::SlopeFailure, pass, !settled);
}

} // namespace stdsa

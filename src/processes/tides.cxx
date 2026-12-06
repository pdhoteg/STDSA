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
    Tides
\*---------------------------------------------------------------------------*/

#include "tides.h"
#include "sheet_flow.h"
#include "../core/grid_ops.h"
#include "../model/stability.h"

#include <algorithm>
#include <cmath>
#include <queue>
#include <vector>

namespace stdsa {

namespace {

const int kMaxPasses = 2000; // Spreading passes of the load, at most
const float kTinyLoad = 1.0E-7F; // Load (m) below which it is laid down
const float kMinDepth = 0.1F; // Smallest mean water depth (m)
const int kSharePasses = 4; // Passes of lateral sharing of the flow
const double kPi = 3.14159265358979323846;
const double kGravity = 9.81; // m/s2
const int kDx[4] = {1, -1, 0, 0};
const int kDy[4] = {0, 0, 1, -1};

/// Node in the priority flood: lower level first, then lower index
struct Item {
  float level;
  int node;
  bool operator<(const Item& o) const { // Reversed: std::priority_queue
    return level > o.level || (level == o.level && node > o.node);
  }
};

} // namespace

void moveByTides(Grid& top, ColumnGrid& columns, float cellside,
  float timebeg, float timeend, float sealevel, const Vec& diameters,
  const TideInput& in, Grid& velocity, TideTotals& totals,
  Stability* st) {
  int nx = (int)top.n_rows, ny = (int)top.n_cols, n = nx * ny;
  velocity.zeros(nx, ny);
  int nsed = SedColumn::numSediments();
  float duration = timeend - timebeg;
  if (n == 0 || !(duration > 0) || (int)in.critical_velocity.n_elem != nsed)
    return;
  float range = in.range;
  if (!in.time_curve.empty())
    range *= interpolateValue(in.time_curve, 0.5F * (timebeg + timeend),
      1.0F);
  if (!(range > 0))
    return;
  float hw = sealevel + 0.5F * range, lw = sealevel - 0.5F * range;
  float open = sealevel - in.open_depth;
  double cs = cellside, area = cs * cs;
  double half = in.period * 3600.0 / 2.0; // Half period (s)

  // Prism of each wet node; the open sea has none
  std::vector<double> prism(n, 0.0), flow(n, 0.0);
  std::vector<int> rank(n, -1), order;
  std::vector<char> seen(n, 0), sea(n, 0); // sea: the open sea
  order.reserve(n);
  std::priority_queue<Item> queue;
  for (int i = 0; i < n; i++) {
    float z = top[i];
    if (z >= hw)
      continue;
    if (z < open) {
      queue.push({z, i});
      seen[i] = 1;
      sea[i] = 1;
    }
    else
      prism[i] = area * (hw - (z > lw ? z : lw));
  }
  if (queue.empty()) // No open sea: the wet nodes on the edges
    for (int i = 0; i < n; i++) {
      int ix = i % nx, iy = i / nx;
      if (top[i] < hw && (ix == 0 || iy == 0 || ix == nx - 1 ||
          iy == ny - 1)) {
        queue.push({top[i], i});
        seen[i] = 1;
        sea[i] = 1;
      }
    }
  while (!queue.empty()) {
    Item c = queue.top();
    queue.pop();
    rank[c.node] = (int)order.size();
    order.push_back(c.node);
    int ix = c.node % nx, iy = c.node / nx;
    for (int d = 0; d < 4; d++) {
      int jx = ix + kDx[d], jy = iy + kDy[d];
      if (jx < 0 || jx >= nx || jy < 0 || jy >= ny)
        continue;
      int j = jy * nx + jx;
      if (seen[j] || top[j] >= hw)
        continue;
      seen[j] = 1;
      queue.push({top[j] > c.level ? top[j] : c.level, j});
    }
  }
  // Mean water depth over the tide
  std::vector<float> depth(n, 0.0F);
  for (int i : order) {
    float z = top[i];
    float h = 0.5F * (hw - (z > lw ? z : lw)) + (z < lw ? lw - z : 0.0F);
    depth[i] = h < kMinDepth ? kMinDepth : h;
  }
  // Drain the prisms back along the flood order: each node sends its flow
  // to the neighbours flooded before it, in proportion to their depth; the
  // open sea takes it in
  for (size_t k = order.size(); k-- > 0;) {
    int i = order[k];
    if (sea[i])
      continue;
    flow[i] += prism[i];
    int ix = i % nx, iy = i / nx, nb[4], m = 0;
    double w[4], sum = 0;
    for (int d = 0; d < 4; d++) {
      int jx = ix + kDx[d], jy = iy + kDy[d];
      if (jx < 0 || jx >= nx || jy < 0 || jy >= ny)
        continue;
      int j = jy * nx + jx;
      if (rank[j] < 0 || rank[j] >= rank[i])
        continue;
      double h = depth[j];
      nb[m] = j;
      w[m] = h;
      sum += w[m++];
    }
    for (int q = 0; q < m; q++)
      flow[nb[q]] += flow[i] * (w[q] / sum);
  }
  // The flow shares itself with the wet neighbours across the channel
  // (lateral exchange: a channel is wider than one node)
  std::vector<double> spread(n);
  for (int pass = 0; pass < kSharePasses; pass++) {
    spread = flow;
    for (int i : order) {
      if (sea[i])
        continue;
      int ix = i % nx, iy = i / nx;
      for (int d = 0; d < 4; d++) {
        int jx = ix + kDx[d], jy = iy + kDy[d];
        if (jx < 0 || jx >= nx || jy < 0 || jy >= ny)
          continue;
        int j = jy * nx + jx;
        if (rank[j] < 0 || sea[j])
          continue;
        spread[i] += 0.2 * (flow[j] - flow[i]);
      }
    }
    flow.swap(spread);
  }
  // Peak velocity over the mean depth of the cross-section
  // (at most the critical velocity sqrt(g h): tidal flow is subcritical)
  for (int i : order) {
    if (sea[i])
      continue; // No currents modelled in the open sea
    double u = kPi / 2 * flow[i] / half / (cs * depth[i]);
    double ucrit = std::sqrt(kGravity * depth[i]);
    velocity[i] = (float)(u < ucrit ? u : ucrit);
  }

  // Erosion where the current is above the critical velocity, down to the
  // depth at which the flow would just reach it (the channel cross-section
  // comes to fit the prism it carries)
  std::vector<std::vector<float>> load(nsed, std::vector<float>(n, 0.0F));
  std::vector<float> want(nsed);
  bool any = false;
  for (int i : order) {
    float u = velocity[i];
    if (sea[i] || !(u > 0))
      continue;
    SedColumn& col = columns(i % nx, i / nx);
    double qpeak = kPi / 2 * flow[i] / half / cs; // Peak flow per metre
    float total = 0, room = 0;
    for (int is = 0; is < nsed; is++) {
      want[is] = 0;
      float uc = in.critical_velocity(is);
      if (!(u > uc))
        continue;
      want[is] = in.factor * col.significantTopFrac(is) *
        (u * u / (uc * uc) - 1.0F) * duration;
      if (!(want[is] > 0))
        want[is] = 0;
      total += want[is];
      float r = (float)(qpeak / uc) - depth[i]; // To the equilibrium depth
      if (r > room)
        room = r;
    }
    if (!(total > 0) || !(room > 0))
      continue;
    float scale = total > room ? room / total : 1.0F;
    float lost = 0;
    for (int is = 0; is < nsed; is++) {
      float w = want[is] * scale;
      if (!(w > 0))
        continue;
      float take = 0; // From the deposits, top down
      for (int layer = (int)col.nLayers() - 1; layer >= 1 && take < w;
          layer--) {
        float* sed = col[layer];
        float t = w - take < sed[is] ? w - take : sed[is];
        sed[is] -= t;
        take += t;
      }
      if (take < w && col.nLayers() >= 1) { // The basement supplies it
        const float* base = col[0];
        if (base[is] > 0)
          take = w;
      }
      load[is][i] += take;
      lost += take;
    }
    if (lost > 0) { // Emptied layers stay (later deposits of the step)
      top[i] -= lost;
      totals.eroded += (double)lost * area;
      any = true;
    }
  }
  if (!any)
    return;

  // Spread the load over the wet nodes; it settles where the water is
  // quiet, a part each pass (passes stand for the excursion)
  float step = (float)(cs / in.excursion); // Part of a half period per pass
  if (step > 1)
    step = 1;
  std::vector<float> next(n), sed(nsed, 0.0F);
  int passes_used = 0;
  bool unsettled = false;
  for (int is = 0; is < nsed; is++) {
    std::vector<float>& c = load[is];
    float uc = in.critical_velocity(is);
    double ws = settlingVelocity(diameters(is));
    std::vector<float> settle(n, 1.0F); // Part laid down per pass
    for (int i : order) {
      float u = velocity[i];
      float quiet = u < uc ? 1.0F - u * u / (uc * uc) : 0.0F;
      double reach = ws * half / depth[i]; // Part settling in a half period
      settle[i] = quiet * (float)(reach < 1 ? reach : 1.0) * step;
    }
    int most = st != nullptr ? st->cap(kMaxPasses) : kMaxPasses;
    int pass = 0;
    bool done = false;
    for (; pass < most && !done; pass++) {
      double moving = 0;
      std::fill(next.begin(), next.end(), 0.0F);
      for (int i : order) {
        float l = c[i];
        if (l <= 0)
          continue;
        float dep = top[i] < hw ? l * settle[i] : 0.0F; // Not above HW
        if (dep > 0) {
          sed[is] = dep;
          columns(i % nx, i / nx).depositAll(sed.data());
          sed[is] = 0;
          top[i] += dep;
          l -= dep;
        }
        // The rest: a fifth stays, a fifth to each wet neighbour
        int ix = i % nx, iy = i / nx;
        float part = l / 5.0F, kept = l;
        for (int d = 0; d < 4; d++) {
          int jx = ix + kDx[d], jy = iy + kDy[d];
          if (jx < 0 || jx >= nx || jy < 0 || jy >= ny)
            continue;
          int j = jy * nx + jx;
          if (!seen[j])
            continue;
          next[j] += part;
          kept -= part;
        }
        next[i] += kept;
        moving += l;
      }
      c.swap(next);
      done = moving < kTinyLoad * n;
    }
    passes_used = std::max(passes_used, pass);
    unsettled = unsettled || !done;
    for (int i : order) // What is still moving settles where it is
      if (c[i] > 0) {
        sed[is] = c[i];
        columns(i % nx, i / nx).depositAll(sed.data());
        sed[is] = 0;
        top[i] += c[i];
        c[i] = 0;
      }
  }
  if (st != nullptr)
    st->passes(Scheme::Tides, passes_used, unsettled);
}

} // namespace stdsa

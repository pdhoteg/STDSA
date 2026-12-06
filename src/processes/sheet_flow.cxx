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
    Sheet flow: unconfined flow from source maps over the land surface, the
    sediment it erodes and deposits, and the plume where it reaches the sea
\*---------------------------------------------------------------------------*/

#include "sheet_flow.h"
#include "../model/stability.h"
#include "../core/detmath.h"
#include "../core/grid_ops.h"

#include <algorithm>
#include <cmath>
#include <queue>
#include <vector>

using namespace std;

namespace stdsa {

namespace {

constexpr float kManning = 0.03F; // Manning's n of the flow
constexpr float kMinSlope = 1.0E-4F; // For the flow depth on flat ground
constexpr float kMaxThickIncrement = 0.25F; // m eroded or deposited per
                                            // increment, at most
constexpr float kMaxStreamIncrement = 1.0F; // The same for stream power
constexpr int kMaxIncrements = 500;
constexpr int kFillRadius = 30; // Cells searched around an entry
constexpr float kPlumeReach = 4.0F; // Plume window in plume lengths

// Neighbours: W, E, S, N, SW, SE, NW, NE
const int kDx[8] = {-1, 1, 0, 0, -1, 1, -1, 1};
const int kDy[8] = {0, 0, -1, 1, -1, -1, 1, 1};
const float kDist[8] = {1, 1, 1, 1, 1.41421356F, 1.41421356F, 1.41421356F,
  1.41421356F};

/// Water routing over the land: nodes from high to low, each sending its
/// water to its lower neighbours in proportion to the slope, or all of it
/// down the steepest one (steepest: channelled flow)
struct Routing {
  vector<int> order; // Land nodes, highest first
  vector<char> land; // Whether a node is in order
  vector<float> q; // Discharge (m3/s)
  vector<float> slope; // Mean downhill slope (m/m)
  vector<int> recv; // 8 receivers per node: node, -1 off the grid, -2 none
  vector<float> frac; // 8 fractions per node
  vector<float> z; // Steepest: routing surface (depressions filled)
  vector<float> len; // Steepest: distance to the receiver (m)
};

/// The land surface with its depressions filled to their spill level
/// (priority flood from the sea, or from the grid edges if there is no
/// sea), rising by a small amount along each flow path so that the water
/// runs on through lakes
void fillDepressions(const Grid& top, float sealevel, bool edges,
  Grid& filled) {
  const float kRise = 1.0E-3F; // m per node across a lake
  int nx = (int)top.n_rows;
  int ny = (int)top.n_cols;
  filled = top;
  vector<char> done((size_t)nx * ny, 0);
  using Item = pair<float, int>;
  priority_queue<Item, vector<Item>, greater<Item>> open;
  for (int iy = 0; iy < ny; iy++)
    for (int ix = 0; ix < nx; ix++) {
      int i = iy * nx + ix;
      if (top[i] < sealevel || (edges && (ix == 0 || iy == 0 ||
        ix == nx - 1 || iy == ny - 1))) {
        done[i] = 1;
        open.push({top[i], i});
      }
    }
  while (!open.empty()) {
    int i = open.top().second;
    open.pop();
    int ix = i % nx, iy = i / nx;
    for (int k = 0; k < 8; k++) {
      int jx = ix + kDx[k], jy = iy + kDy[k];
      if (jx < 0 || jx >= nx || jy < 0 || jy >= ny)
        continue;
      int j = jy * nx + jx;
      if (done[j])
        continue;
      done[j] = 1;
      filled[j] = max(top[j], filled[i] + kRise);
      open.push({filled[j], j});
    }
  }
}

void route(const Grid& top0, float sealevel, const Grid& src, float cellside,
  Routing& r, bool steepest = false) {
  // Channelled flow runs on through the depressions to the sea; it leaves
  // over the grid edges only if there is no sea
  Grid filled;
  bool edges = !steepest || top0.min() >= sealevel;
  if (steepest)
    fillDepressions(top0, sealevel, edges, filled);
  const Grid& top = steepest ? filled : top0;
  int nx = (int)top.n_rows;
  int ny = (int)top.n_cols;
  int n = nx * ny;
  if (steepest) {
    r.z.assign(top.begin(), top.end());
    r.len.assign(n, cellside);
  }
  r.order.clear();
  r.land.assign(n, 0);
  for (int i = 0; i < n; i++) {
    if (top[i] >= sealevel) {
      r.order.push_back(i);
      r.land[i] = 1;
    }
  }
  sort(r.order.begin(), r.order.end(), [&top](int a, int b) {
    return top[a] > top[b] || (top[a] == top[b] && a < b);
  });
  r.q.assign(n, 0.0F);
  r.slope.assign(n, 0.0F);
  r.recv.assign(8 * (size_t)n, -2);
  r.frac.assign(8 * (size_t)n, 0.0F);
  for (int i = 0; i < n; i++)
    if (top[i] >= sealevel && src[i] > 0)
      r.q[i] = src[i];

  for (int i : r.order) {
    int ix = i % nx;
    int iy = i / nx;
    float zc = top[i];
    float s[8];
    float ssum = 0, s2sum = 0;
    for (int k = 0; k < 8; k++) {
      s[k] = 0;
      int jx = ix + kDx[k], jy = iy + kDy[k];
      float zj;
      int j;
      if (jx >= 0 && jx < nx && jy >= 0 && jy < ny) {
        j = jy * nx + jx;
        zj = top[j];
      }
      else if (!edges)
        continue;
      else { // Off the grid: the slope goes on as on the opposite side
        j = -1;
        int ox = ix - kDx[k], oy = iy - kDy[k];
        if (ox >= 0 && ox < nx && oy >= 0 && oy < ny)
          zj = 2.0F * zc - top[oy * nx + ox];
        else
          zj = zc;
      }
      if (zj < zc) {
        s[k] = (zc - zj) / (kDist[k] * cellside);
        r.recv[8 * (size_t)i + k] = j;
        ssum += s[k];
        s2sum += s[k] * s[k];
      }
    }
    if (ssum <= 0) // A pit: the water stays (ponds and evaporates)
      continue;
    if (steepest) { // All down the steepest neighbour
      int kmax = 0;
      for (int k = 1; k < 8; k++)
        if (s[k] > s[kmax])
          kmax = k;
      for (int k = 0; k < 8; k++)
        if (k != kmax)
          s[k] = 0;
      ssum = s[kmax];
      s2sum = ssum * ssum;
      r.len[i] = kDist[kmax] * cellside;
    }
    r.slope[i] = s2sum / ssum;
    float qi = r.q[i];
    for (int k = 0; k < 8; k++) {
      if (s[k] <= 0)
        continue;
      float f = s[k] / ssum;
      r.frac[8 * (size_t)i + k] = f;
      int j = r.recv[8 * (size_t)i + k];
      if (j >= 0 && r.land[j])
        r.q[j] += qi * f;
    }
  }
}

/// Incision (m) of each node in dt (ka) by the stream-power law, solved
/// implicitly down the steepest paths (stable for any dt): from the outlets
/// up, each node is lowered toward its lowered receiver by
/// h - h0 + F (h - hr)^n = 0, F = k dt q^m / L^n (times sed_k where
/// deposits lie on the basement, as flagged in soft)
void streamIncision(const Routing& r, const vector<char>& soft,
  const ErosionLaw& law, float dt, vector<float>& e) {
  e.assign(r.q.size(), 0.0F);
  for (auto it = r.order.rbegin(); it != r.order.rend(); ++it) {
    int i = *it;
    if (r.slope[i] <= 0)
      continue;
    int j = -2;
    for (int k = 0; k < 8; k++)
      if (r.frac[8 * (size_t)i + k] > 0)
        j = r.recv[8 * (size_t)i + k];
    double h0 = r.z[i];
    double hr = h0 - (double)r.slope[i] * r.len[i];
    if (j >= 0 && r.land[j])
      hr -= e[j];
    double f = (double)law.k * dt * dm::pow(r.q[i], law.m) /
      dm::pow(r.len[i], law.n) * (soft[i] ? law.sed_k :
      law.rock_k != nullptr ? (*law.rock_k)[i] : 1.0F);
    double h;
    if (law.n == 1)
      h = (h0 + f * hr) / (1.0 + f);
    else { // Newton, from the old height
      h = h0;
      for (int it2 = 0; it2 < 20; it2++) {
        double d = max(h - hr, 0.0);
        double g = h - h0 + f * dm::pow(d, law.n);
        double dg = 1.0 + f * law.n * (d > 0 ? dm::pow(d, law.n - 1) : 0.0);
        double hn = max(hr, h - g / dg);
        if (fabs(hn - h) < 1.0E-6)
          break;
        h = hn;
      }
    }
    e[i] = (float)max(0.0, h0 - h);
  }
}

} // namespace

float settlingVelocity(float diam) {
  // Ferguson and Church (2004), natural grains
  const double r = 1.65, g = 9.81, nu = 1.0E-6, c1 = 18.0, c2 = 1.0;
  double d = (double)diam * 1.0E-3;
  if (d <= 0)
    return 0;
  return (float)(r * g * d * d /
    (c1 * nu + sqrt(0.75 * c2 * r * g * d * d * d)));
}

void sheetFlowSources(const SheetFlowInput& in, float time, int nx, int ny,
  Grid& src) {
  src.zeros(nx, ny);
  for (size_t ig = 0; ig < in.factor.n_elem; ig++) {
    if (in.factor(ig) <= 0 || ig >= in.map.n_slices ||
      in.map.n_rows != (unsigned)nx || in.map.n_cols != (unsigned)ny)
      continue;
    float mult = in.factor(ig);
    if (ig < in.time_curve.size() && !in.time_curve[ig].empty())
      mult *= interpolateValue(in.time_curve[ig], time, 1.0F);
    src += in.map.slice(ig) * mult;
  }
}

void moveBySheetFlow(Grid& top, ColumnGrid& columns, float cellside,
  float timebeg, float timeend, float sealevel, const Vec& diameters,
  const SheetFlowInput& in, Grid& discharge, Grid& depth, double& lost,
  double& to_sea, Stability* st) {
  Grid src;
  sheetFlowSources(in, (timebeg + timeend) / 2.0F, (int)top.n_rows,
    (int)top.n_cols, src);
  moveByOverlandFlow(top, columns, cellside, timebeg, timeend, sealevel,
    diameters, src, in.sed_factor, in.plume_length, nullptr, discharge,
    depth, lost, to_sea, st);
}

void moveByOverlandFlow(Grid& top, ColumnGrid& columns, float cellside,
  float timebeg, float timeend, float sealevel, const Vec& diameters,
  const Grid& src, float sed_factor, float plume_length,
  const ErosionLaw* law, Grid& discharge, Grid& depth, double& lost,
  double& to_sea, Stability* st) {
  int nx = (int)top.n_rows;
  int ny = (int)top.n_cols;
  int n = nx * ny;
  discharge.zeros(nx, ny);
  depth.zeros(nx, ny);
  float duration = timeend - timebeg;
  if (duration <= 0 || src.max() <= 0)
    return;

  int nsed = SedColumn::numSediments();
  double cellarea = (double)cellside * cellside;
  float maxtrans = SedColumn::maxTrans();

  // Plume length of each sediment: the finest goes plume_length, the
  // others less as they settle faster. Short ones fill next to the entry.
  vector<float> plume(nsed, 0.0F);
  vector<bool> coarse(nsed, true);
  {
    float wmin = 0;
    for (int is = 0; is < nsed; is++) {
      float w = settlingVelocity(is < (int)diameters.n_elem ? diameters(is) :
        1.0F);
      wmin = (is == 0 || w < wmin) ? w : wmin;
    }
    for (int is = 0; is < nsed; is++) {
      float w = settlingVelocity(is < (int)diameters.n_elem ? diameters(is) :
        1.0F);
      plume[is] = w > 0 ? plume_length * wmin / w : plume_length;
      coarse[is] = plume[is] < 2.0F * cellside;
    }
  }

  // Number of increments from the largest capacity at the start
  Routing r;
  bool steepest = law != nullptr;
  route(top, sealevel, src, cellside, r, steepest);
  float capmax = 0;
  if (!law) {
    for (int i : r.order)
      capmax = max(capmax, r.q[i] * r.slope[i]);
    capmax *= sed_factor * duration / (float)cellarea;
  }
  vector<char> soft; // Deposits on the basement at the start
  if (law) {
    soft.assign(n, 0);
    for (int i = 0; i < n; i++) {
      const SedColumn& col = columns(i % nx, i / nx);
      for (int l = (int)col.nLayers() - 1; l >= 1 && !soft[i]; l--)
        soft[i] = col.thickAt(l) > 0;
    }
  }
  if (law) { // No more than the stream-power incision
    vector<float> e;
    streamIncision(r, soft, *law, duration, e);
    for (int i : r.order)
      capmax = max(capmax, min(r.q[i] * r.slope[i] * sed_factor * duration /
        (float)cellarea, e[i]));
  }
  // Stream power: the implicit incision is stable, so larger increments
  float maxinc = law ? kMaxStreamIncrement : kMaxThickIncrement;
  int nsteps = (int)ceil(capmax / maxinc);
  int most = st != nullptr ? st->cap(kMaxIncrements) : kMaxIncrements;
  nsteps = min(max(nsteps, 1), most);
  if (st != nullptr)
    st->record(law ? Scheme::StreamPower : Scheme::SheetFlow, nsteps, 0, 0,
      ceil(capmax / maxinc));
  float dt = duration / (float)nsteps;
  float capcoeff = sed_factor * dt / (float)cellarea / maxtrans;

  // Offsets around an entry, nearest first
  vector<int> offx, offy;
  {
    vector<pair<int, int>> offs;
    for (int dy = -kFillRadius; dy <= kFillRadius; dy++)
      for (int dx = -kFillRadius; dx <= kFillRadius; dx++)
        if (dx * dx + dy * dy <= kFillRadius * kFillRadius)
          offs.push_back({dx * dx + dy * dy, (dy + kFillRadius) *
            (2 * kFillRadius + 1) + dx + kFillRadius});
    sort(offs.begin(), offs.end());
    for (auto& o : offs) {
      offx.push_back(o.second % (2 * kFillRadius + 1) - kFillRadius);
      offy.push_back(o.second / (2 * kFillRadius + 1) - kFillRadius);
    }
  }

  vector<float> loads((size_t)n * nsed);
  vector<float> fines((size_t)n * nsed, 0.0F); // Fine load into the sea
  vector<float> part(nsed), coarsepart(nsed);
  vector<float> incision; // Stream-power incision of the increment (m)

  columns.addEmptyLayer();
  columns.addEmptyLayer();

  for (int inct = 0; inct < nsteps; inct++) {
    if (inct > 0)
      route(top, sealevel, src, cellside, r, steepest);
    if (law)
      streamIncision(r, soft, *law, dt, incision);
    fill(loads.begin(), loads.end(), 0.0F);
    for (int i : r.order) {
      int ix = i % nx;
      int iy = i / nx;
      float* load = &loads[(size_t)i * nsed];
      SedColumn& col = columns(ix, iy);
      if (r.slope[i] <= 0) { // A pit: all of the load stays
        top[i] += col.depositAll(load);
        continue;
      }
      // Erode up to the capacity, or deposit what is above it
      float capacity_eq = capcoeff * r.q[i] * r.slope[i];
      float load_eq = SedColumn::equivOf(load);
      if (load_eq > capacity_eq) {
        float excess = load_eq - capacity_eq;
        top[i] += col.deposit(load, excess, maxinc);
      }
      else if (capacity_eq > load_eq) {
        float limit = maxinc;
        if (law) // Detachment limit: the stream-power incision
          limit = min(limit, incision[i]);
        if (limit > 0)
          top[i] += col.erode(load, capacity_eq - load_eq, law == nullptr, limit);
      }
      if (SedColumn::sum(load) <= 0)
        continue;
      // Pass on to the lower neighbours
      for (int k = 0; k < 8; k++) {
        float f = r.frac[8 * (size_t)i + k];
        if (f <= 0)
          continue;
        int j = r.recv[8 * (size_t)i + k];
        SedColumn::copy(part.data(), load);
        SedColumn::mult(part.data(), f);
        if (j < 0) { // Over the edge
          for (int is = 0; is < nsed; is++)
            lost += (double)part[is] * cellarea;
          continue;
        }
        if (r.land[j]) { // Land, further down
          SedColumn::add(&loads[(size_t)j * nsed], part.data());
          continue;
        }
        // Into the sea: coarse grains fill the water around the entry up
        // to sea level, fine ones are kept for the plume
        float coarsesum = 0;
        for (int is = 0; is < nsed; is++) {
          to_sea += (double)part[is] * cellarea;
          coarsepart[is] = coarse[is] ? part[is] : 0.0F;
          coarsesum += coarsepart[is];
          if (!coarse[is])
            fines[(size_t)j * nsed + is] += part[is];
        }
        if (coarsesum <= 0)
          continue;
        int jx = j % nx, jy = j / nx;
        for (size_t io = 0; io < offx.size() && coarsesum > 0; io++) {
          int kx = jx + offx[io], ky = jy + offy[io];
          if (kx < 0 || kx >= nx || ky < 0 || ky >= ny)
            continue;
          float room = sealevel - top(kx, ky);
          if (room <= 0)
            continue;
          float put = min(room, coarsesum);
          SedColumn::copy(part.data(), coarsepart.data());
          SedColumn::mult(part.data(), put / coarsesum);
          for (int is = 0; is < nsed; is++)
            coarsepart[is] -= part[is];
          coarsesum -= put;
          top(kx, ky) += columns(kx, ky).depositAll(part.data());
        }
        if (coarsesum > 0) // No room left near the entry
          for (int is = 0; is < nsed; is++)
            lost += (double)coarsepart[is] * cellarea;
      }
    }
    if (inct == nsteps - 1) {
      for (int i : r.order) {
        discharge[i] = r.q[i];
        if (r.q[i] > 0) {
          float s = max(r.slope[i], kMinSlope);
          depth[i] = (float)dm::pow(kManning * r.q[i] / cellside /
            sqrt(s), 0.6);
        }
      }
    }
  }

  // The plume: the fine load of the step spreads from each entry over the
  // sea, thinning with distance. Its share that falls over the grid edge
  // is lost; land gets none.
  vector<char> wetmask(n);
  for (int i = 0; i < n; i++)
    wetmask[i] = top[i] < sealevel ? 1 : 0;
  for (int is = 0; is < nsed; is++) {
    if (coarse[is])
      continue;
    float lcells = plume[is] / cellside;
    int rad = (int)ceil(kPlumeReach * lcells);
    rad = min(rad, max(nx, ny));
    int side = 2 * rad + 1;
    vector<float> kern((size_t)side * side);
    for (int dy = -rad; dy <= rad; dy++)
      for (int dx = -rad; dx <= rad; dx++)
        kern[(size_t)(dy + rad) * side + dx + rad] =
          (float)dm::exp(-sqrt((double)(dx * dx + dy * dy)) / lcells);
    for (int j = 0; j < n; j++) {
      float amount = fines[(size_t)j * nsed + is];
      if (amount <= 0)
        continue;
      int jx = j % nx, jy = j / nx;
      double wet = 0, off = 0;
      for (int dy = -rad; dy <= rad; dy++) {
        int ky = jy + dy;
        for (int dx = -rad; dx <= rad; dx++) {
          int kx = jx + dx;
          float w = kern[(size_t)(dy + rad) * side + dx + rad];
          if (kx < 0 || kx >= nx || ky < 0 || ky >= ny)
            off += w;
          else if (wetmask[ky * nx + kx])
            wet += w;
        }
      }
      if (wet + off <= 0)
        continue;
      lost += (double)amount * off / (wet + off) * cellarea;
      if (wet <= 0)
        continue;
      float scale = (float)(amount / (wet + off));
      for (int dy = -rad; dy <= rad; dy++) {
        int ky = jy + dy;
        if (ky < 0 || ky >= ny)
          continue;
        for (int dx = -rad; dx <= rad; dx++) {
          int kx = jx + dx;
          if (kx < 0 || kx >= nx || !wetmask[ky * nx + kx])
            continue;
          float th = kern[(size_t)(dy + rad) * side + dx + rad] * scale;
          SedColumn& col = columns(kx, ky);
          col.sedTop()[is] += th;
          top(kx, ky) += th;
        }
      }
    }
  }

  // The moved sediment, in the working top layer, goes into the layer below
  columns.mergeTopLayer();
  columns.removeTopLayer();
}

} // namespace stdsa

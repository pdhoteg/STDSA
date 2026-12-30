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
#include "../core/loads.h"

#include <algorithm>

#include <cmath>
#include <limits>
#include <vector>

using namespace std;

namespace stdsa {

namespace {

constexpr double kManning = 0.03; // Manning's n of the flow
constexpr double kMinSlope = 1.0E-4; // For the flow depth on flat ground
constexpr double kMaxThickIncrement = 0.25; // m eroded or deposited per
                                            // increment, at most
constexpr double kMaxStreamIncrement = 1.0; // The same for stream power
constexpr int kMaxIncrements = 500;
constexpr int kFillRadius = 30; // Cells searched around an entry
constexpr double kPlumeReach = 4.0; // Plume window in plume lengths

// Neighbours: W, E, S, N, SW, SE, NW, NE
const int kDx[8] = {-1, 1, 0, 0, -1, 1, -1, 1};

/// Queue that gives the smallest (height, node) first. The keys are all
/// different, so the order in which they come out is fixed by the keys
/// alone. A heap with 4 children per entry needs fewer moves than a binary
/// one, as most of the work of taking out is going down the heap.
class LowestFirst {
public:
  using Item = pair<double, int>;
  bool empty() const { return heap_.empty(); }
  void reserve(size_t n) { heap_.reserve(n); }
  void push(Item item) {
    size_t i = heap_.size();
    heap_.push_back(item);
    while (i > 0) {
      size_t parent = (i - 1) / 4;
      if (!(item < heap_[parent]))
        break;
      heap_[i] = heap_[parent];
      i = parent;
    }
    heap_[i] = item;
  }
  /// Takes out the smallest
  Item pop() {
    Item top = heap_[0];
    Item last = heap_.back();
    heap_.pop_back();
    size_t n = heap_.size();
    if (n == 0)
      return top;
    size_t i = 0;
    for (;;) {
      size_t first = 4 * i + 1;
      if (first >= n)
        break;
      size_t least = first;
      size_t end = min(first + 4, n);
      for (size_t c = first + 1; c < end; c++)
        if (heap_[c] < heap_[least])
          least = c;
      if (!(heap_[least] < last))
        break;
      heap_[i] = heap_[least];
      i = least;
    }
    heap_[i] = last;
    return top;
  }

private:
  vector<Item> heap_;
};
const int kDy[8] = {0, 0, -1, 1, -1, -1, 1, 1};
const double kDist[8] = {1, 1, 1, 1, 1.41421356, 1.41421356, 1.41421356,
  1.41421356};

/// Water routing over the land: nodes from high to low, each sending its
/// water to its lower neighbours in proportion to the slope, or all of it
/// down the steepest one (steepest: channelled flow)
struct Routing {
  vector<int> order; // Land nodes, highest first
  vector<char> land; // Whether a node is in order
  vector<double> q; // Discharge (m3/s)
  vector<double> slope; // Mean downhill slope (m/m)
  vector<int> recv; // 8 receivers per node: node, -1 off the grid, -2 none
  vector<double> frac; // 8 fractions per node
  vector<double> z; // Steepest: routing surface (depressions filled)
  vector<double> len; // Steepest: distance to the receiver (m)
};

/// The land surface with its depressions filled to their spill level
/// (priority flood from the sea, or from the grid edges if there is no
/// sea), rising by a small amount along each flow path so that the water
/// runs on through lakes
void fillDepressions(const Grid& top, double sealevel, bool edges,
  Grid& filled) {
  const double kRise = 1.0E-3; // m per node across a lake
  int nx = (int)top.n_rows;
  int ny = (int)top.n_cols;
  filled = top;
  vector<char> done((size_t)nx * ny, 0);
  LowestFirst open;
  open.reserve((size_t)nx * ny);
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
    int i = open.pop().second;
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

void route(const Grid& top0, double sealevel, const Grid& src, double cellside,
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
  r.q.assign(n, 0.0);
  r.slope.assign(n, 0.0);
  r.recv.assign(8 * (size_t)n, -2);
  r.frac.assign(8 * (size_t)n, 0.0);
  for (int i = 0; i < n; i++)
    if (top[i] >= sealevel && src[i] > 0)
      r.q[i] = src[i];

  for (int i : r.order) {
    int ix = i % nx;
    int iy = i / nx;
    double zc = top[i];
    double s[8];
    double ssum = 0, s2sum = 0;
    for (int k = 0; k < 8; k++) {
      s[k] = 0;
      int jx = ix + kDx[k], jy = iy + kDy[k];
      double zj;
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
          zj = 2.0 * zc - top[oy * nx + ox];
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
    double qi = r.q[i];
    for (int k = 0; k < 8; k++) {
      if (s[k] <= 0)
        continue;
      double f = s[k] / ssum;
      r.frac[8 * (size_t)i + k] = f;
      int j = r.recv[8 * (size_t)i + k];
      if (j >= 0 && r.land[j])
        r.q[j] += qi * f;
    }
  }
}

/// Height that a node of height h0 comes to when it is cut implicitly
/// toward the height hr of its receiver: h - h0 + f (h - hr)^n = 0
double cutToward(double h0, double hr, double f, double n) {
  if (n == 1)
    return (h0 + f * hr) / (1.0 + f);
  // Newton, from the old height; the root lies between low and high
  double low = hr, high = h0;
  double h = h0;
  for (int tries = 0; tries < 200; tries++) {
    double d = max(h - hr, 0.0);
    double g = h - h0 + f * dm::pow(d, n);
    (g > 0 ? high : low) = h;
    double dg = 1.0 + f * n * (d > 0 ? dm::pow(d, n - 1) : 0.0);
    double hn = h - g / dg;
    if (!(hn > low) || !(hn < high)) // Newton leaves the bracket
      hn = 0.5 * (low + high);
    if (fabs(hn - h) < 1.0E-9 || high - low < 1.0E-9)
      return hn;
    h = hn;
  }
  return h;
}

/// Incision (m) of each node in dt (ka) by the stream-power law, solved
/// implicitly down the steepest paths (stable for any dt): from the outlets
/// up, each node is lowered toward its lowered receiver, by F = k dt q^m /
/// L^n. The deposits go first, at their own erodibility (sed_k); where they
/// no longer cover the whole bed the rock takes part by its share of it,
/// and what is left of the time cuts the bare rock at the rate of the rock
void streamIncision(const Routing& r, const Strata& strata,
  const ErosionLaw& law, double dt, vector<double>& e) {
  const int kThinSlabs = 8; // Slabs of the deposits that let rock through
  e.assign(r.q.size(), 0.0);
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
    const double rock = law.rock_k != nullptr ? (*law.rock_k)[i] : 1.0;
    // F of the erodibility 1 in the whole time
    const double f = (double)law.k * dt * dm::pow(r.q[i], law.m) /
      dm::pow(r.len[i], law.n);
    const double deposits = strata.deposits(i);
    const double thin = min(deposits, strata.activeDepth());
    double h = h0, share = 1; // Share of the time still to go
    for (int slab = deposits > thin ? -1 : 0; slab <= kThinSlabs; slab++) {
      const bool bare = slab == kThinSlabs;
      const double thick = slab < 0 ? deposits - thin : thin / kThinSlabs;
      if (!bare && !(thick > 0))
        continue;
      const double cover = bare ? 0.0 : slab < 0 ? 1.0 :
        thin * (1 - (slab + 0.5) / kThinSlabs) / strata.activeDepth();
      const double k = cover * law.sed_k + (1 - cover) * rock;
      const double low = cutToward(h, hr, f * share * k, law.n);
      if (bare || h - low <= thick) {
        h = low;
        break;
      }
      // The slab goes in a part of the time
      h -= thick;
      share -= thick / (f * k * dm::pow(h - hr, law.n));
      if (!(share > 0))
        break;
    }
    e[i] = max(0.0, h0 - h);
  }
}

/// The largest cut (m) of stream power in dt (ka) over all nodes: the
/// incision, or what the flow can carry if that is less (per_ka * dt * q *
/// slope). incision: work space
double largestCut(const Routing& r, const Strata& strata,
  const ErosionLaw& law, double dt, double per_ka, vector<double>& incision) {
  streamIncision(r, strata, law, dt, incision);
  double most = 0;
  for (int i : r.order)
    most = max(most, min(r.q[i] * r.slope[i] * per_ka * dt, incision[i]));
  return most;
}

/// The longest increment (ka), left at most, in which no node is cut by
/// more than thickest (m). The implicit incision grows less than in
/// proportion to the time, so shortening by the ratio nears it from above
double followedIncrement(const Routing& r, const Strata& strata,
  const ErosionLaw& law, double left, double per_ka, double thickest,
  vector<double>& incision) {
  double dt = left;
  for (int tries = 0; tries < 30; tries++) {
    const double cut = largestCut(r, strata, law, dt, per_ka, incision);
    if (cut <= 1.01 * thickest)
      break;
    dt *= thickest / cut;
  }
  return dt;
}

/// How far (m) a flow can cut into the bed of a node before its load comes
/// to its capacity; 0 or less if the load is at or above it. Grains that
/// cannot move take no capacity. If the bed gives nothing that can move,
/// only its strength limits the cut, and the fall has no limit.
double largestFall(const Strata& strata, long node, const double* load,
  double capacity, const Vec& mobility) {
  const int types = strata.types();
  vector<double> bed(types);
  strata.surface(node, bed.data());
  double used = 0, per_metre = 0; // Capacity for the load, for 1 m of bed
  for (int k = 0; k < types; k++) {
    if (!(mobility(k) > 0))
      continue;
    used += load[k] / mobility(k);
    per_metre += bed[k] / mobility(k);
  }
  if (!(per_metre > 0))
    return capacity > used ? numeric_limits<double>::infinity() : 0.0;
  return (capacity - used) / per_metre;
}

} // namespace

double settlingVelocity(double diam) {
  // Ferguson and Church (2004), natural grains
  const double r = 1.65, g = 9.81, nu = 1.0E-6, c1 = 18.0, c2 = 1.0;
  double d = (double)diam * 1.0E-3;
  if (d <= 0)
    return 0;
  return (double)(r * g * d * d /
    (c1 * nu + sqrt(0.75 * c2 * r * g * d * d * d)));
}

void sheetFlowSources(const SheetFlowInput& in, double begin, double end,
  int nx, int ny,
  Grid& src) {
  src.zeros(nx, ny);
  for (size_t ig = 0; ig < in.factor.n_elem; ig++) {
    if (in.factor(ig) <= 0 || ig >= in.map.n_slices ||
      in.map.n_rows != (unsigned)nx || in.map.n_cols != (unsigned)ny)
      continue;
    double mult = in.factor(ig);
    if (ig < in.time_curve.size() && !in.time_curve[ig].empty())
      mult *= in.time_curve[ig].stepMean(begin, end, 1.0);
    src += in.map.slice(ig) * mult;
  }
}

void moveBySheetFlow(Grid& top, Strata& strata, const Vec& mobility,
  double cellside,
  double timebeg, double timeend, double sealevel, const Vec& settling,
  const SheetFlowInput& in, Grid& discharge, Grid& depth, double& lost,
  double& to_sea, Stability* st) {
  Grid src;
  sheetFlowSources(in, timebeg, timeend, (int)top.n_rows,
    (int)top.n_cols, src);
  moveByOverlandFlow(top, strata, mobility, cellside, timebeg, timeend, sealevel,
    settling, src, in.sed_factor, in.plume_length, nullptr, discharge,
    depth, lost, to_sea, st);
}

void moveByOverlandFlow(Grid& top, Strata& strata, const Vec& mobility,
  double cellside,
  double timebeg, double timeend, double sealevel, const Vec& settling,
  const Grid& src, double sed_factor, double plume_length,
  const ErosionLaw* law, Grid& discharge, Grid& depth, double& lost,
  double& to_sea, Stability* st) {
  int nx = (int)top.n_rows;
  int ny = (int)top.n_cols;
  int n = nx * ny;
  discharge.zeros(nx, ny);
  depth.zeros(nx, ny);
  double duration = timeend - timebeg;
  if (duration <= 0 || src.max() <= 0)
    return;

  int nsed = strata.types();
  double cellarea = (double)cellside * cellside;
  // The capacity holds for the reference sand of flow_mobility.h; the class
  // that moves most easily sets how much the bed can change
  const double per_ka = sed_factor / cellarea;
  const double most_per_ka = per_ka * mobility.max();

  // Plume length of each sediment: the finest goes plume_length, the
  // others less as they settle faster. Short ones fill next to the entry.
  vector<double> plume(nsed, 0.0);
  vector<bool> coarse(nsed, true);
  {
    double wmin = 0;
    for (int is = 0; is < nsed; is++) {
      double w = settling(is);
      wmin = (is == 0 || w < wmin) ? w : wmin;
    }
    for (int is = 0; is < nsed; is++) {
      double w = settling(is);
      plume[is] = w > 0 ? plume_length * wmin / w : plume_length;
      coarse[is] = plume[is] < 2.0 * cellside;
    }
  }

  // Number of increments from the largest capacity at the start
  Routing r;
  bool steepest = law != nullptr;
  route(top, sealevel, src, cellside, r, steepest);
  double capmax = 0;
  if (!law) {
    for (int i : r.order)
      capmax = max(capmax, r.q[i] * r.slope[i]);
    capmax *= most_per_ka * duration;
  }
  if (law) { // No more than the stream-power incision
    vector<double> e;
    streamIncision(r, strata, *law, duration, e);
    for (int i : r.order)
      capmax = max(capmax, min(r.q[i] * r.slope[i] * most_per_ka * duration,
        e[i]));
  }
  // Stream power: the implicit incision is stable, so larger increments
  double maxinc = law ? kMaxStreamIncrement : kMaxThickIncrement;
  int nsteps = (int)ceil(capmax / maxinc);
  int most = st != nullptr ? st->cap(kMaxIncrements) : kMaxIncrements;
  nsteps = min(max(nsteps, 1), most);
  // With rock units the increments follow the rock: each is as long as the
  // fastest incision allows, and the rock is looked up before it
  const bool follow = law && law->look_up_rock;
  if (st != nullptr && !follow)
    st->record(law ? Scheme::StreamPower : Scheme::SheetFlow, nsteps, 0, 0,
      ceil(capmax / maxinc));
  double dt = duration / (double)nsteps;
  double capcoeff = per_ka * dt;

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

  vector<double> loads((size_t)n * nsed);
  vector<double> fines((size_t)n * nsed, 0.0); // Fine load into the sea
  vector<double> part(nsed), coarsepart(nsed), lagpart(nsed);
  vector<double> incision; // Stream-power incision of the increment (m)

  double left = duration; // Time still to go (ka)
  double needed = 0; // Increments that the largest cut asks for
  int used = 0;
  for (bool last = false; !last; used++) {
    if (used > 0)
      route(top, sealevel, src, cellside, r, steepest);
    if (follow) {
      if (law->look_up_rock)
        law->look_up_rock();
      dt = used < most - 1 ? followedIncrement(r, strata, *law, left,
        most_per_ka, maxinc, incision) : left;
      capcoeff = per_ka * dt;
      last = dt >= left;
      needed += last ? max(1.0, ceil(largestCut(r, strata, *law, dt,
        most_per_ka, incision) / maxinc - 0.02)) : 1.0;
      left -= dt;
    }
    else
      last = used == nsteps - 1;
    if (law)
      streamIncision(r, strata, *law, dt, incision);
    fill(loads.begin(), loads.end(), 0.0);
    for (int i : r.order) {
      double* load = &loads[(size_t)i * nsed];
      if (r.slope[i] <= 0) { // A pit: all of the load stays
        if (loadSum(load, nsed) > 0)
          top[i] += strata.settle(i, load);
        continue;
      }
      double capacity = capcoeff * r.q[i] * r.slope[i];
      double fall = law ? min(maxinc, incision[i]) : maxinc;
      if (law && fall < largestFall(strata, i, load, capacity, mobility))
      {
        // The strength of the bed is the limit: the flow keeps its load and
        // cuts the bed by the incision. Grains that cannot move stay behind
        // at the node as a lag.
        top[i] += strata.cut(i, fall, true, load).dz;
        bool lag = false;
        for (int is = 0; is < nsed; is++) {
          lagpart[is] = mobility(is) > 0 ? 0.0 : load[is];
          load[is] -= lagpart[is];
          lag = lag || lagpart[is] > 0;
        }
        if (lag)
          top[i] += strata.settle(i, lagpart.data());
      }
      else // Exchange with the bed up to the capacity of the flow
        top[i] += strata.exchange(i, load, capacity, mobility.memptr(),
          {maxinc, fall, true}).dz;
      if (loadSum(load, nsed) <= 0)
        continue;
      // Pass on to the lower neighbours
      for (int k = 0; k < 8; k++) {
        double f = r.frac[8 * (size_t)i + k];
        if (f <= 0)
          continue;
        int j = r.recv[8 * (size_t)i + k];
        for (int is = 0; is < nsed; is++)
          part[is] = load[is] * f;
        if (j < 0) { // Over the edge
          for (int is = 0; is < nsed; is++)
            lost += (double)part[is] * cellarea;
          continue;
        }
        if (r.land[j]) { // Land, further down
          addLoad(&loads[(size_t)j * nsed], part.data(), nsed);
          continue;
        }
        // Into the sea: coarse grains fill the water around the entry up
        // to sea level, fine ones are kept for the plume
        double coarsesum = 0;
        for (int is = 0; is < nsed; is++) {
          to_sea += (double)part[is] * cellarea;
          coarsepart[is] = coarse[is] ? part[is] : 0.0;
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
          double room = sealevel - top(kx, ky);
          if (room <= 0)
            continue;
          double put = min(room, coarsesum);
          for (int is = 0; is < nsed; is++) {
            part[is] = put < coarsesum ? coarsepart[is] * (put / coarsesum) :
              coarsepart[is];
            coarsepart[is] -= part[is];
          }
          coarsesum -= put;
          top(kx, ky) += strata.settle((long)ky * nx + kx, part.data());
        }
        if (coarsesum > 0) // No room left near the entry
          for (int is = 0; is < nsed; is++)
            lost += (double)coarsepart[is] * cellarea;
      }
    }
    if (last) {
      for (int i : r.order) {
        discharge[i] = r.q[i];
        if (r.q[i] > 0) {
          double s = max(r.slope[i], kMinSlope);
          depth[i] = (double)dm::pow(kManning * r.q[i] / cellside /
            sqrt(s), 0.6);
        }
      }
    }
  }

  if (st != nullptr && follow)
    st->record(Scheme::StreamPower, used, 0, 0, needed);

  // The plume: the fine load of the step spreads from each entry over the
  // sea, thinning with distance. Its share that falls over the grid edge
  // is lost; land gets none.
  vector<char> wetmask(n);
  for (int i = 0; i < n; i++)
    wetmask[i] = top[i] < sealevel ? 1 : 0;
  vector<double> rain((size_t)n * nsed, 0.0); // On each node, all entries
  for (int is = 0; is < nsed; is++) {
    if (coarse[is])
      continue;
    double lcells = plume[is] / cellside;
    int rad = (int)ceil(kPlumeReach * lcells);
    rad = min(rad, max(nx, ny));
    int side = 2 * rad + 1;
    vector<double> kern((size_t)side * side);
    for (int dy = -rad; dy <= rad; dy++)
      for (int dx = -rad; dx <= rad; dx++)
        kern[(size_t)(dy + rad) * side + dx + rad] =
          (double)dm::exp(-sqrt((double)(dx * dx + dy * dy)) / lcells);
    for (int j = 0; j < n; j++) {
      double amount = fines[(size_t)j * nsed + is];
      if (amount <= 0)
        continue;
      int jx = j % nx, jy = j / nx;
      double wet = 0, off = 0;
      for (int dy = -rad; dy <= rad; dy++) {
        int ky = jy + dy;
        for (int dx = -rad; dx <= rad; dx++) {
          int kx = jx + dx;
          double w = kern[(size_t)(dy + rad) * side + dx + rad];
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
      double scale = (double)(amount / (wet + off));
      for (int dy = -rad; dy <= rad; dy++) {
        int ky = jy + dy;
        if (ky < 0 || ky >= ny)
          continue;
        for (int dx = -rad; dx <= rad; dx++) {
          int kx = jx + dx;
          if (kx < 0 || kx >= nx || !wetmask[ky * nx + kx])
            continue;
          double th = kern[(size_t)(dy + rad) * side + dx + rad] * scale;
          rain[((size_t)ky * nx + kx) * nsed + is] += th;
        }
      }
    }
  }

  for (int i = 0; i < n; i++) {
    const double* load = &rain[(size_t)i * nsed];
    if (loadSum(load, nsed) > 0)
      top[i] += strata.settle(i, load);
  }
}

} // namespace stdsa

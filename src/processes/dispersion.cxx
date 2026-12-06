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
    Slope and wave dispersion of sediment (diffusion)
\*---------------------------------------------------------------------------*/

#include "dispersion.h"
#include "../core/grid_ops.h"
#include "../model/stability.h"

#include <algorithm>
#include <cassert>
#include <cmath>
#include <iostream>

using namespace std;

namespace stdsa {

// Find number of inflow and outflow ties for each node
// Find nodes with no inflows and at least one outflow
// and list them in nodesnext.
// Use this when flow is gradient of top and has no loops
void countNodeTypes(const Grid& top,
  IntGrid& pending_in, // number of unprocessed inflows, pre dimensioned (result)
  IntGrid& pending_out, // number of unprocessed outflows, pre dimensioned (result)
  vector<Node>& nodesnext) { // next nodes down (result)
  int ny = (int)top.n_cols;
  int nx = (int)top.n_rows;
  nodesnext.clear();
  for (int iy = 0;  iy < ny; iy++) {
    for (int ix = 0; ix < nx; ix++) {
      int ninflow = 0;
      int noutflow = 0;
      numIOFlows(top, ix, iy, ninflow, noutflow);
      pending_in(ix, iy) = ninflow;
      pending_out(ix, iy) = noutflow;
      if (noutflow > 0 && ninflow == 0)
        nodesnext.push_back(Node(ix, iy));
    }
  }
}

namespace {

constexpr float kSlopeCoeff = 100.0F; // Slope coefficient
/// Explicit limit of the diffusion number of the five-point scheme
constexpr double kExplicitLimit = 0.25;

/// Number of time increments that keeps the explicit scheme stable for the
/// largest dispersion coefficient: a diffusion number of at most 1/4 per
/// increment (rounded up), at least 5
int stableIncrements(float duration, float max_coeff, float cellside) {
  float r4 = 4 * duration * kSlopeCoeff * SedColumn::maxTrans() *
    max_coeff / (cellside * cellside);
  float n = std::ceil(r4);
  if (!(n < 1.0e8F)) // Also a non-number
    return n > 0 ? 100000000 : 5;
  int nsteps = (int)n;
  return nsteps < 5 ? 5 : nsteps;
}

/// Increments with a largest diffusion number of an increment set by
/// [stability] (never fewer than stableIncrements)
int increments(float duration, float max_coeff, float cellside,
  const Stability* st) {
  int nsteps = stableIncrements(duration, max_coeff, cellside);
  if (st == nullptr || !(st->diffusionNumber() > 0))
    return nsteps;
  double r = (double)duration * kSlopeCoeff * SedColumn::maxTrans() *
    max_coeff / ((double)cellside * cellside);
  double need = std::ceil(r / st->diffusionNumber());
  return need > nsteps ? (need > 1.0e8 ? 100000000 : (int)need) : nsteps;
}

/// Ties between neighbours (along x and y) that one increment turned the
/// other way round by more than 1 cm
void countReversals(const Grid& before, const Grid& after, Stability* st) {
  const double kTurn = 0.01; // m
  long long ties = 0, reversed = 0;
  double worst = 0;
  int nx = (int)before.n_rows, ny = (int)before.n_cols;
  auto tie = [&](int i, int j) {
    double d0 = (double)before[i] - before[j];
    double d1 = (double)after[i] - after[j];
    ties++;
    if (d0 * d1 < 0 && std::fabs(d1) > kTurn) {
      reversed++;
      worst = std::max(worst, std::fabs(d1));
    }
  };
  for (int y = 0; y < ny; y++)
    for (int x = 0; x < nx; x++) {
      int i = x + y * nx;
      if (x + 1 < nx)
        tie(i, i + 1);
      if (y + 1 < ny)
        tie(i, i + nx);
    }
  st->reversals(ties, reversed, worst);
}

/// Add a layer of its own for the sediment moved here, so that it stays
/// apart from the deposits of earlier processes in this step (later erosion
/// takes it first), and an empty working layer at top, merged into the first
/// one and removed at the end
void addDispersionLayers(ColumnGrid& columns) {
  columns.addEmptyLayer();
  columns.addEmptyLayer();
}

} // namespace

// Move sediments according to dispersion
bool disperseSediment(Grid& top, // top (updated)
  ColumnGrid& columns, // sediments (updated)
  const float cellside, // cell side in m
  const float timebeg, const float timeend, // times in ka
  const Curve& time_sealevel_curve, // sea level curve
  const DispersionInput& in, // dispersion keywords
  Stability* st) { // increments and their record (none: as before)

  // Check
  size_t numgroups = in.factor.size();
  if (in.level_curve.size() != numgroups ||
    in.time_curve.size() != numgroups ||
    in.map.n_slices != numgroups) {
    cerr << "ERROR: dispersion: settings do not match the number of groups" << endl;
    return false;
  }

  if (isAllZero(in.factor))
    return true; // Nothing to do, but no error

  float duration = timeend - timebeg;
  float time = (timebeg + timeend) / 2.0F;
  float sealevel_start = interpolateValue(time_sealevel_curve, timebeg, 0.0F);
  float sealevel_end = interpolateValue(time_sealevel_curve, timeend, 0.0F);

  // Number of increments from the largest coefficient
  float max_disp_sum = 0; // Sum of maximum dispersion coefficients
  vector<float> factors(numgroups, 0); // Each group: factor times time curve
  for (int igroup = 0; igroup < numgroups; igroup++) {
    float max_disp_level = maxCurveVal(in.level_curve[igroup]);
    if (max_disp_level <= 0)
      max_disp_level = 1.0F;
    float max_disp_map = maxElement(in.map.slice(igroup));
    if (max_disp_map <= 0)
      max_disp_map = 1.0F;
    factors[igroup] = in.factor(igroup) * interpolateValue(in.time_curve[igroup], time, 1.0F);
    max_disp_sum += factors[igroup] * max_disp_level * max_disp_map;
  }
  int nsteps = increments(duration, max_disp_sum, cellside, st);

  // Coefficient from geometry and time, to be multiplied by coefficient from data
  float coeff = duration * kSlopeCoeff / (cellside * cellside * nsteps);

  addDispersionLayers(columns);

  // Coefficient map of one group: level curve (of the elevation relative
  // to sea level), map, time curve and factor
  auto groupMap = [&](int igroup, float sealevelused) {
    Grid group_map;
    if (!in.level_curve[igroup].empty()) {
      group_map = top - sealevelused;
      mapMatrixFromCurve(in.level_curve[igroup], group_map);
    }
    else {
      group_map.ones(size(top));
    }
    if (!in.map.empty())
      group_map %= in.map.slice(igroup);
    if (!in.time_curve[igroup].empty())
      group_map *= interpolateValue(in.time_curve[igroup], time, 1.0F);
    group_map *= in.factor(igroup);
    return group_map;
  };

  // Groups without a level curve do not depend on sea level: their maps
  // are made once
  vector<Grid> fixed_maps(numgroups);
  bool all_fixed = true;
  for (int igroup = 0; igroup < (int)numgroups; igroup++) {
    if (in.level_curve[igroup].empty())
      fixed_maps[igroup] = groupMap(igroup, 0.0F);
    else
      all_fixed = false;
  }

  Grid topnew = top; // New top
  Grid coeffs_map, before;
  double number = 0; // Largest diffusion number of an increment
  for (int inct = 0; inct < nsteps; inct++) {
    // Sea level in the middle of this increment
    float sealevelused = sealevel_start +
      (sealevel_end - sealevel_start) / ((float)nsteps) * ((float)inct + 0.5F);

    // Sum of the group coefficient maps
    if (inct == 0 || !all_fixed) {
      coeffs_map.zeros(size(top));
      for (int igroup = 0; igroup < (int)numgroups; igroup++) {
        if (in.level_curve[igroup].empty())
          coeffs_map += fixed_maps[igroup];
        else
          coeffs_map += groupMap(igroup, sealevelused);
      }
    }

    if (st != nullptr) {
      if (inct == 0 || !all_fixed)
        number = std::max(number, (double)coeff * coeffs_map.max() *
          SedColumn::maxTrans());
      before = topnew;
    }
    dispersionIncrement(topnew, columns, coeffs_map, coeff);
    if (st != nullptr)
      countReversals(before, topnew, st);
  }
  if (st != nullptr)
    st->record(Scheme::Dispersion, nsteps, number, kExplicitLimit, 0);

  columns.removeTopLayer(); // Remove the previously added working top
  topnew -= top;
  top += topnew;

  return true;
}

// Move sediments according to wave energy: the wave energy map acts as the
// surface that drives the dispersion
bool disperseByWaves(Grid& top, // top (updated)
  ColumnGrid& columns, // sediments (updated)
  const float cellside, // cell side in m
  const float timebeg, const float timeend, // times in ka
  const float wave_sed_factor, // factor
  const Grid& wave_energy_map, // wave energy map
  Stability* st) { // increments and their record

  if (wave_energy_map.empty())
    return false;

  float duration = timeend - timebeg;
  int nsteps = increments(duration,
    wave_energy_map.max() * wave_sed_factor, cellside, st);
  float coeff = duration * kSlopeCoeff / (cellside * cellside * nsteps);

  addDispersionLayers(columns);

  Grid topnew = wave_energy_map;
  for (int inct = 0; inct < nsteps; inct++)
    dispersionIncrement(topnew, columns, wave_energy_map, coeff * wave_sed_factor);
  if (st != nullptr)
    st->record(Scheme::WaveDispersion, nsteps, (double)coeff *
      wave_sed_factor * wave_energy_map.max() * SedColumn::maxTrans(),
      kExplicitLimit, 0);

  columns.removeTopLayer(); // Remove the working top layer
  topnew -= wave_energy_map;
  top += topnew;

  return true;
}

namespace {

/// Buffers of dispersionIncrement, kept between calls
struct IncrementWork {
  Grid topnew;
  IntGrid pending_in; // Inflows of each node not processed yet
  IntGrid pending_out; // Outflows of each node not processed yet
  vector<Node> nodestodo; // Nodes processed in this round
  vector<Node> nodesnext; // Nodes processed in the next round
  vector<float> load; // Thickness of each sediment eroded at each node
                      // of a round
  vector<float> diff; // Level differences of each node of a round (4)
  vector<float> equiv; // Equivalent to send through each tie (4)
  vector<float> partialload; // Part of load sent through one tie
};

IncrementWork& incrementWork() {
  static thread_local IncrementWork work;
  return work;
}

} // namespace

/// Process a single increment of sediment movement
///
/// Nodes are processed from the highest down: a node is processed once all
/// its inflows are; it erodes what its outflows carry (in proportion to the
/// level differences) and deposits it into the top layer of its lower
/// neighbours.
bool dispersionIncrement(Grid& topused, // top (updated)
  ColumnGrid& columns, // sediments (updated)
  const Grid& coeffs_map, // map of dispersion coefficients
  const float coeff,  // coefficient
  bool merge) { // whether to merge down (true except for channels)

  int ny = topused.n_cols;
  int nx = topused.n_rows;

  IncrementWork& w = incrementWork();
  w.topnew = topused;
  w.pending_in.set_size(size(topused));
  w.pending_out.set_size(size(topused));
  w.partialload.resize(SedColumn::numSediments());
  Grid& topnew = w.topnew;
  IntGrid& pending_in = w.pending_in;
  IntGrid& pending_out = w.pending_out;
  float* partialload = w.partialload.data();

  // X Y coordinate differences of neighbors
  const int ixdif[4] = {-1, 0, 1, 0};
  const int iydif[4] = {0, -1, 0, 1};

  // Nodes with outflows and no inflows start
  countNodeTypes(topused, pending_in, pending_out, w.nodestodo);

  // A node of a round has all its inflows done in earlier rounds, and
  // sends only to nodes of later rounds: the nodes of a round erode their
  // own columns at the same time; their loads then go to the neighbours
  // in the order of the round, which keeps the result bytes the same
  int nsed = SedColumn::numSediments();
  int round = 0;
  while (!w.nodestodo.empty()) { // One round of nodes
    w.nodesnext.clear();
    long n = (long)w.nodestodo.size();
    w.load.resize((size_t)n * nsed);
    w.diff.resize((size_t)n * 4);
    w.equiv.resize((size_t)n * 4);
    float* loads = w.load.data();
    float* diffs = w.diff.data();
    float* equivs = w.equiv.data();
    const Node* todo = w.nodestodo.data();
#pragma omp parallel for schedule(static) if (n >= 256)
    for (long k = 0; k < n; k++) {
      int ix = todo[k].x;
      int iy = todo[k].y;
      float coeff_center = 1.0F;
      if (!coeffs_map.empty())
        coeff_center = coeffs_map(ix, iy);
      // Equivalent to send through each outflow tie (all inflows are in)
      float* diff4 = diffs + 4 * k;
      float* equiv4 = equivs + 4 * k;
      getAdjacentDelt4(topused, ix, iy, diff4);
      for (int it = 0; it < 4; it++) {
        if (diff4[it] < 0) // Outflows only
          equiv4[it] = diff4[it] * coeff * coeff_center; // Negative or 0
        else
          equiv4[it] = 0;
      }
      float equivtot = sum4(equiv4);
      // Erode
      float* load = loads + (size_t)k * nsed;
      SedColumn::fill(load);
      if (equivtot < 0)
        topnew(ix, iy) += columns(ix, iy).erode(load, -equivtot, true);
    }
    for (long k = 0; k < n; k++) {
      int ix = todo[k].x;
      int iy = todo[k].y;
      const float* diff4 = diffs + 4 * k;
      const float* equiv4 = equivs + 4 * k;
      const float* load = loads + (size_t)k * nsed;
      float equivtot = sum4(equiv4);
      // Distribute to the lower neighbours
      for (int it = 0; it < 4; it++) {
        if (diff4[it] >= 0) // Outflows only
          continue;
        int iyto = iy + iydif[it];
        int ixto = ix + ixdif[it];
        if (iyto < 0 || iyto >= ny ||
          ixto < 0 || ixto >= nx)
          continue; // Cannot happen: no flow through the boundary
        if (equivtot < 0) { // Deposit into the neighbour's working layer
          SedColumn::copy(partialload, load);
          SedColumn::mult(partialload, equiv4[it] / equivtot);
          topnew(ixto, iyto) +=
            columns(ixto, iyto).depositAll(partialload);
        }
        // One inflow of the neighbour done
        if (pending_in(ixto, iyto) > 0)
          pending_in(ixto, iyto)--;
        if (pending_in(ixto, iyto) == 0 && pending_out(ixto, iyto) > 0)
          w.nodesnext.push_back(Node(ixto, iyto));
      }
      pending_out(ix, iy) = 0;
    }
    w.nodestodo.swap(w.nodesnext);
    round++;
    assert(round < ny * nx);
  }
  (void)round;

  // All outflows processed, all nodes reached
  assert(countNonZerosIn(pending_out) == 0 ||
    countZerosIn(pending_in) == ny * nx);

  int iybad, ixbad;
  if (hasInf(topnew, iybad, ixbad)) {
    cerr << "WARNING: dispersion: top has a non-number at row " <<
      iybad << ", column " << ixbad << endl;
    cerr << "  Use a smaller dispersion factor" << endl;
    topnew(ixbad, iybad) = topused(ixbad, iybad);
  }

  if (merge)
    columns.mergeTopLayer();
  topused.swap(topnew);
  return true;
}

} // namespace stdsa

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
    In-situ growth of sediment (carbonates, aggradation)
\*---------------------------------------------------------------------------*/

#include "growth.h"
#include "../core/grid_ops.h"

#include <iostream>

using namespace std;

namespace stdsa {

/// Grow or accumulate sediments in situ
bool growSediment(Grid& top, // top (updated)
  ColumnGrid& columns, // sediments (updated)
  float timebeg, float timeend, // times in ka
  const Curve& time_sealevel_curve, // sea level curve
  const GrowthInput& in, // growth settings
  const Grid& energy_map, // wave energy (empty: no effect)
  const Grid& turbidity_map) { // turbidity (empty: no effect)

  float duration = timeend - timebeg;
  float timeavg = (timebeg + timeend) / 2.0F;

  // Check
  size_t numgroups = in.factor.size();
  if (in.sed_id.n_rows != numgroups ||
    in.level_curve.size() != numgroups ||
    in.map.n_slices != numgroups ||
    in.time_curve.size() != numgroups ||
    in.energy_curve.size() != numgroups ||
    in.clarity_curve.size() != numgroups) {
    cerr << "ERROR: growth: settings do not match the number of groups" << endl;
    return false;
  }

  vector<float> factors(numgroups, 0); // Nonmap factors for each group
  
  for (int igroup = 0; igroup < numgroups; igroup++) {
    factors[igroup] += in.factor[igroup] * duration *
      interpolateValue(in.time_curve[igroup], timeavg, 1.0F);
  }
  vector<float> load = SedColumn::emptyLoad();

  int nsteps = 100;
  float topmin = top.min();
  float topmax = top.max();

  int nx = top.n_rows;
  int ny = top.n_cols;

  float toprange = topmax - topmin;
  if (toprange > 0) {
    int ncells = max(nx, ny);
    float searate = maxCurveRate(time_sealevel_curve);
    nsteps = (int)(ncells * searate * duration / toprange * 2);
  }
  // Limit nsteps
  if (nsteps < 1)
    nsteps = 1;
  if (nsteps > 1000)
    nsteps = 1000;

  for (int inct = 0; inct < nsteps; inct++) {

    float time = timebeg + duration / nsteps * (inct + 0.5F);
    float sea = interpolateValue(time_sealevel_curve, time, 0.0F);

    for (int iy = 0; iy < ny; iy++) {
      for (int ix = 0; ix < nx; ix++) {
        float rel_level = top(ix, iy) - sea;
        SedColumn::fill(load.data()); // One value per sed ID
        for (int igroup = 0; igroup < numgroups; igroup++) {
          int id1 = (int)(in.sed_id[igroup] + 0.5F) - 1; // Sed ID
          // Multiply all entries for this group, starting with fraction of nsteps
          float load_group = factors[igroup] / (float)nsteps;
          // Growth according to depth:
          load_group *= interpolateValue(in.level_curve[igroup], rel_level, 1.0F);
          // Growth according to map
          if (in.map.n_slices > 0 && in.map.n_rows == nx && in.map.n_cols == ny)
            load_group *= in.map(ix, iy, igroup); // [igroup] [iy] [ix] ;
          // Growth according to wave energy:
          if (energy_map.n_rows ==nx && energy_map.n_cols == ny) {
            float energy_w = energy_map(ix, iy);
            load_group *= interpolateValue(in.energy_curve[igroup], energy_w, 1.0F);
          }
          // Growth according to water clarity (turbidity):
          if (turbidity_map.n_rows == nx && turbidity_map.n_cols == ny)
            load_group *= interpolateValue(in.clarity_curve[igroup],
              turbidity_map(ix, iy), 1.0F);
          // Now add to the load for all groups
          load[id1] += load_group;
        }
        float totalload = SedColumn::sum(load.data());
        if (totalload >= 0) {
          columns(ix, iy).aggrade(load.data());
          top(ix, iy) += totalload;
        }
      } // for (int ix = 0; ix < columns[iy].size(); ix++)
    } // for (int iy = 0; iy < columns.size(); iy++)
  } // for (int inct = 0; inct < nsteps; inct++)


  return true;
}

bool growthUsesClarity(const GrowthInput& in) {
  for (size_t ig = 0; ig < in.factor.n_elem; ig++)
    if (in.factor(ig) != 0 && ig < in.clarity_curve.size() &&
      !in.clarity_curve[ig].empty())
      return true;
  return false;
}

void clasticThickness(const ColumnGrid& columns, const GrowthInput& in,
  Grid& thick) {
  int nsed = SedColumn::numSediments();
  vector<bool> grown(nsed, false);
  for (size_t ig = 0; ig < in.sed_id.n_elem; ig++) {
    int id1 = (int)(in.sed_id[ig] + 0.5F) - 1;
    if (id1 >= 0 && id1 < nsed)
      grown[id1] = true;
  }
  int nx = columns.numCols();
  int ny = columns.numRows();
  thick.zeros(nx, ny);
  for (int iy = 0; iy < ny; iy++) {
    for (int ix = 0; ix < nx; ix++) {
      const SedColumn& col = columns(ix, iy);
      double sum = 0;
      for (int layer = 1; layer < (int)col.nLayers(); layer++)
        for (int is = 0; is < nsed; is++)
          if (!grown[is])
            sum += col[layer][is];
      thick(ix, iy) = (float)sum;
    }
  }
}

void turbidityMap(const ColumnGrid& columns, const GrowthInput& in,
  const Grid& top, float sealevel, const Grid& before, float duration,
  Grid& turbidity) {
  const int kPasses = 25; // Smoothing: about 350 m (3.5 cells) around
  clasticThickness(columns, in, turbidity);
  if (duration <= 0 || before.n_elem != turbidity.n_elem) {
    turbidity.zeros();
    return;
  }
  for (size_t i = 0; i < turbidity.n_elem; i++) {
    float rate = (turbidity[i] - before[i]) / duration;
    turbidity[i] = (top[i] < sealevel && rate > 0) ? rate : 0.0F;
  }
  for (int i = 0; i < kPasses; i++)
    turbidity = smooth5(turbidity);
}

} // namespace stdsa

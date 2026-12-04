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
  const GrowthInput& in, // growth keywords
  const Grid& erg_map, // wave energy (empty: no effect)
  const Grid& clarity_map) { // NOT USED YET

  float timeinc = timeend - timebeg;
  float timeavg = (timebeg + timeend) / 2.0F;

  // Check
  size_t numgroups = in.factor.size();
  if (in.sed_id.n_rows != numgroups ||
    in.level_curve.size() != numgroups ||
    in.map.n_slices != numgroups ||
    in.time_curve.size() != numgroups ||
    in.erg_curve.size() != numgroups ||
    in.clarity_curve.size() != numgroups) {
    cerr << "ERROR: GROWTH module: Incompatible number of parameters" << endl;
    return false;
  }

  vector<float> factors(numgroups, 0); // Nonmap factors for each group
  
  for (int igroup = 0; igroup < numgroups; igroup++) {
    factors[igroup] += in.factor[igroup] * timeinc *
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
    nsteps = (int)(ncells * searate * timeinc / toprange * 2);
  }
  // Limit nsteps
  if (nsteps < 1)
    nsteps = 1;
  if (nsteps > 1000)
    nsteps = 1000;

  for (int inct = 0; inct < nsteps; inct++) {

    float time = timebeg + timeinc / nsteps * (inct + 0.5F);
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
          if (erg_map.n_rows ==nx && erg_map.n_cols == ny) {
            float erg = erg_map(ix, iy);
            load_group *= interpolateValue(in.erg_curve[igroup], erg, 1.0F);
          }
          // Growth according to clarity: (NOT IMPLEMENTED)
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

} // namespace stdsa

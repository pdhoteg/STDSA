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
    Bedrock units
\*---------------------------------------------------------------------------*/

#include "bedrock.h"

#include <ostream>

using namespace std;

namespace stdsa {

bool BedrockUnits::setup(const BedrockUnitInput& in,
  const ColumnGrid& columns, ostream& log) {
  in_ = in;
  int nx = columns.numCols(), ny = columns.numRows();
  int nsed = SedColumn::numSediments();
  base_.clear();
  for (size_t u = 0; u < in.size(); u++) {
    const Grid* m = u < in.base_map.size() && !in.base_map[u].empty() ?
      &in.base_map[u] : nullptr;
    if (m && ((int)m->n_rows != nx || (int)m->n_cols != ny)) {
      log << "ERROR: [[bedrock_unit]] " << u + 1 << ": the base map is " <<
        m->n_rows << " x " << m->n_cols << " nodes, the grid " << nx <<
        " x " << ny << endl;
      return false;
    }
    base_.push_back(m ? *m : Grid(nx, ny, arma::fill::value(in.base[u])));
    if (!(in.erodibility(u) >= 0)) {
      log << "ERROR: [[bedrock_unit]] " << u + 1 << ": erodibility must be "
        "0 or more" << endl;
      return false;
    }
    if (u < in.fractions.size() && !in.fractions[u].empty()) {
      const Vec& f = in.fractions[u];
      if ((int)f.n_elem != nsed || arma::any(f < 0) ||
          !(arma::accu(f) > 0)) {
        log << "ERROR: [[bedrock_unit]] " << u + 1 << ": fractions needs " <<
          nsed << " values, 0 or more, not all 0" << endl;
        return false;
      }
    }
  }
  start_.assign((size_t)nx * ny, vector<float>(nsed, 0.0F));
  for (int iy = 0; iy < ny; iy++)
    for (int ix = 0; ix < nx; ix++) {
      const SedColumn& col = columns(ix, iy);
      if (col.nLayers() == 0)
        continue;
      SedColumn::normalize(start_[(size_t)iy * nx + ix].data(), col[0]);
    }
  return true;
}

void BedrockUnits::update(const Grid& top, const Grid& tectonics,
  ColumnGrid& columns, Grid& unit, Grid& erodibility) const {
  int nx = columns.numCols(), ny = columns.numRows();
  int nsed = SedColumn::numSediments();
  unit.zeros(nx, ny);
  erodibility.ones(nx, ny);
  vector<float> frac(nsed);
  for (int iy = 0; iy < ny; iy++)
    for (int ix = 0; ix < nx; ix++) {
      SedColumn& col = columns(ix, iy);
      double deposit = 0;
      for (int l = 1; l < (int)col.nLayers(); l++)
        deposit += col.thickAt(l);
      double z = (double)top(ix, iy) - deposit;
      if (!tectonics.empty())
        z -= tectonics(ix, iy);
      int best = -1;
      for (size_t u = 0; u < base_.size(); u++) {
        float b = base_[u](ix, iy);
        if (b <= z && (best < 0 || b > base_[best](ix, iy)))
          best = (int)u;
      }
      const float* f = start_[(size_t)iy * nx + ix].data();
      if (best >= 0) {
        unit(ix, iy) = (float)(best + 1);
        erodibility(ix, iy) = in_.erodibility(best);
        if ((size_t)best < in_.fractions.size() &&
            !in_.fractions[best].empty()) {
          const Vec& v = in_.fractions[best];
          float sum = arma::accu(v);
          for (int is = 0; is < nsed; is++)
            frac[is] = v(is) / sum;
          f = frac.data();
        }
      }
      if (col.nLayers() > 0)
        columns.setBasementFractions(ix, iy, f);
    }
}

} // namespace stdsa

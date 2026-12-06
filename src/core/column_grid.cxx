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
    Grid of sediment columns (the stratigraphy)
\*---------------------------------------------------------------------------*/

#include "column_grid.h"

#include <iostream>

using namespace std;

namespace stdsa {

namespace {
const float kBasementThickness = 1E30F;
}

void ColumnGrid::allocate(int nx, int ny) {
  nx_ = nx;
  ny_ = ny;
  cols_.assign((size_t)nx * ny, SedColumn());
}

void ColumnGrid::createBasement(int nx, int ny, const Vec& fracs) {
  allocate(nx, ny);
  float sum = 0.0F;
  for (float frac : fracs)
    sum += frac;
  if (sum <= 0.0F)
    return; // All 0
  int nsed = SedColumn::numSediments();
  for (SedColumn& col : cols_) {
    float* base = col[0];
    for (int is = 0; is < nsed; is++)
      base[is] = fracs[is] / sum * kBasementThickness;
  }
}

void ColumnGrid::createBasement(int nx, int ny, const Volume& sed) {
  allocate(nx, ny);
  int nsed = SedColumn::numSediments();
  for (int iy = 0; iy < ny; iy++) {
    for (int ix = 0; ix < nx; ix++) {
      float* base = (*this)(ix, iy)[0];
      for (int is = 0; is < nsed; is++)
        base[is] = kBasementThickness * sed(ix, iy, is);
    }
  }
}

void ColumnGrid::setBasementFractions(int ix, int iy, const float* fracs) {
  float* base = (*this)(ix, iy)[0];
  for (int is = 0; is < SedColumn::numSediments(); is++)
    base[is] = fracs[is] * kBasementThickness;
}

void ColumnGrid::addEmptyLayer() {
  for (SedColumn& col : cols_)
    col.push_back();
}

void ColumnGrid::removeTopLayer() {
  for (SedColumn& col : cols_)
    col.remove_back();
}

void ColumnGrid::addLayerFromTops(const Grid& oldtop, const Grid& top,
  const Volume& fracs) {
  addEmptyLayer();
  int nsed = SedColumn::numSediments();
  vector<float> frac(nsed);
  for (int iy = 0; iy < ny_; iy++) {
    for (int ix = 0; ix < nx_; ix++) {
      for (int is = 0; is < nsed; is++)
        frac[is] = fracs(ix, iy, is);
      (*this)(ix, iy).newTop(oldtop(ix, iy), top(ix, iy), frac.data());
    }
  }
}

void ColumnGrid::mergeTopLayer() {
  for (SedColumn& col : cols_) {
    int nlayers = (int)col.nLayers();
    if (nlayers <= 1)
      continue;
    SedColumn::add(col[nlayers - 2], col.sedTop());
    SedColumn::fill(col.sedTop(), 0);
  }
}

void ColumnGrid::gather(const std::vector<int>& src) {
  std::vector<SedColumn> old = cols_;
  for (size_t i = 0; i < cols_.size() && i < src.size(); i++)
    cols_[i] = old[src[i]];
}

void print(const ColumnGrid& columns) {
  for (int iy = 0; iy < columns.numRows(); iy++) {
    for (int ix = 0; ix < columns.numCols(); ix++) {
      const SedColumn& col = columns(ix, iy);
      cout << iy << " " << ix << ":";
      for (int layer = 0; layer < (int)col.nLayers(); layer++) {
        for (int is = 0; is < SedColumn::numSediments(); is++)
          cout << " " << col[layer][is];
        cout << "   ";
      }
      cout << endl;
    }
    cout << endl;
  }
}

} // namespace stdsa

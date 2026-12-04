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
    Rank and conversion of raw grid-file values
\*---------------------------------------------------------------------------*/

#include "grid_data.h"

using namespace std;

namespace stdsa {

// Find the used rank of a mod (ignore highest single-element dimensions)
// (result 0 to 4) and find elements in each dimension
int rankUsed(const  float  val, int& nx, int& ny, int& nz, int& nw) {
  nw = 0;
  nz = 0;
  ny = 0;
  nx = 0;
  return 0;
}
int rankUsed(const    Vec& vec, int& nx, int& ny, int& nz, int& nw) {
  nw = 0;
  nz = 0;
  ny = 0;
  nx = (int)vec.n_rows;
  if (nx <= 0)
    return 0;
  if (nx > 1)
    return 1;
  return 0;
}
int rankUsed(const  Grid& lay, int& nx, int& ny, int& nz, int& nw) {
  nw = 0;
  nz = 0;
  ny = (int)lay.n_cols;
  nx = (int)lay.n_rows;
  int nprod = nx * ny;
  if (nprod <= 0)
    return 0;
  else {
    if (ny > 1)
      return 2;
    if (nx > 1)
      return 1;
  }
  return 0;
}
int rankUsed(const Volume& vol, int& nx, int& ny, int& nz, int& nw) {
  nw = 0;
  nz = (int)vol.n_slices;
  ny = (int)vol.n_cols;
  nx = (int)vol.n_rows;
  int nprod = nx * ny * nz;
  if (nprod <= 0)
    return 0;
  else {
    if (nz > 1)
      return 3;
    if (ny > 1)
      return 2;
    if (nx > 1)
      return 1;
  }
  return 0;
}
int rankUsed(const GridData& mod, int &nx, int &ny, int &nz, int &nw) {
  nw = (int)mod.size();
  nz = 0;
  ny = 0;
  nx = 0;
  if (nw > 0) {
    const Volume &vol = mod.front();
    nz = (int)vol.n_slices;
    ny = (int)vol.n_cols;
    nx = (int)vol.n_rows;
  }
  int nprod = nx * ny * nz * nw;
  if (nprod <= 0)
    return 0;
  else {
    if (nw > 1)
      return 4;
    if (nz > 1)
      return 3;
    if (ny > 1)
      return 2;
    if (nx > 1)
      return 1;
  }
  return 0;
}
int rankUsed(const  Curve& cur, int& nx, int& ny, int& nz, int& nw) {
  nw = 0;
  nz = 0;
  ny = (int)cur.size(); // Rows
  nx = 2; // Columns (must be 2)
  int nprod = nx * ny;
  if (nprod <= 0)
    return 0;
  else {
    if (ny > 1)
      return 2;
    if (nx > 1)
      return 1;
  }
  return 0;
}
int rankUsed(const CurveList& vcur, int& nx, int& ny, int& nz, int& nw) {
  nw = 0;
  nz = (int)vcur.size();
  ny = nz > 0 ? (int)vcur.front().size() : 0; // Rows
  nx = nz > 0 ? 2 : 0; // Columns (must be 2)
  int nprod = nx * ny * nz;
  if (nprod <= 0)
    return 0;
  else {
    if (nz > 1)
      return 3;
    if (ny > 1)
      return 2;
    if (nx > 1)
      return 1;
  }
  return 0;
}
int rankUsed(const TableList& vtab, int& nx, int& ny, int& nz, int& nw) {
  nw = 0;
  nz = (int)vtab.size();
  ny = nz > 0 ? (int)vtab.front().n_cols : 0;
  nx = nz > 0 ? (int)vtab.front().n_rows : 0;
  int nprod = nx * ny * nz;
  if (nprod <= 0)
    return 0;
  else {
    if (nz > 1)
      return 3;
    if (ny > 1)
      return 2;
    if (nx > 1)
      return 1;
  }
  return 0;
}

bool convert(const GridData& mod, float& val) {
  int nx, ny, nz, nw;
  if (mod.empty())
    return false;
  if (rankUsed(mod, nx, ny, nz, nw) > 0)
    return false;
  val = mod[0](0, 0, 0);
  return true;
}
bool convert(const GridData& mod, Vec& vec) {
  int nx, ny, nz, nw;
  if (mod.empty())
    return false;
  if (rankUsed(mod, nx, ny, nz, nw) <= 1) { // != 1
    vec = mod[0].slice(0).col(0);
    return true;
  }
  else if (nz == 1 && ny == 1 && nx == 1) {
    vec.resize(nw);
    for (int i = 0; i < nw; i++) {
      vec(i) = mod[i](0, 0, 0);
    }
  }
  return false;
}
bool convert(const GridData& mod, Grid& lay) {
  int nx, ny, nz, nw;
  if (mod.empty())
    return false;
  if (rankUsed(mod, nx, ny, nz, nw) <= 2) { // != 2
    lay = mod[0].slice(0);
    return true;
  }
  else if (nz == 1 && ny == 1) { // Array of nw elements
    lay.resize(nx, nw);
    for (int i = 0; i < nw; i++) {
      lay.col(i) = mod[i].slice(0).col(0);
    }
    return true;
  }
  return false;
}
bool convert(const GridData& mod, Volume& vol) {
  int nx, ny, nz, nw;
  if (mod.empty())
    return false;
  if (rankUsed(mod, nx, ny, nz, nw) <= 3) {
    vol = mod[0];
    return true;
  }
  else if (nz == 1) { // Array of nw elements
    vol.resize(nx, ny, nw);
    for (int i = 0; i < nw; i++) {
      vol.slice(i) = mod[i];
    }
    return true;
  }
  return false;
}
bool convert(const GridData& mod, Curve& cur) {
  int nx, ny, nz, nw;
  if (mod.empty())
    return false;
  if (rankUsed(mod, nx, ny, nz, nw) > 2)
    return false;
  if (nx != 2)
    return false;
  cur.resize(ny);
  for (int iy = 0; iy < ny; ++iy)
    cur[iy] = Point(mod[0].slice(0)(0, iy),
      mod[0].slice(0)(1, iy));
  return true;
}

/// Convert raw keyword data to a vector of curves: one curve per layer
/// (layers are separated by a blank line), all of the same length
bool convert(const GridData& mod, CurveList& vcur) {
  int nx, ny, nz, nw;
  if (mod.empty())
    return false;
  int rank = rankUsed(mod, nx, ny, nz, nw);
  if (rank < 2 || rank > 3)
    return false;
  if (nx != 2)
    return false;
  vcur.resize(nz);
  for (int iz = 0; iz < nz; iz++) {
    const Grid& layer = mod[0].slice(iz);
    vcur[iz].resize(ny);
    for (int iy = 0; iy < ny; ++iy)
      vcur[iz][iy] = Point(layer(0, iy), layer(1, iy));
  }
  return true;
}

bool convert(const GridData& mod, TableList& vtab) {
  int nx, ny, nz, nw;
  if (mod.empty())
    return false;
  if (rankUsed(mod, nx, ny, nz, nw) > 3)
    return false;
  vtab.resize(nz);
  if (nx < 3)
    return false; // Tables must have 3 or more columns
  for (int iz = 0; iz < nz; iz++)  
    vtab[iz] = mod.front().slice(iz); // Each slice is a table
  return true;
}

/// Increment the highest dimension by 1
void incrementHighDim(Vec& vec) {
  int nx, ny, nz, nw;
  int irank = rankUsed(vec, nx, ny, nz, nw);
  vec.resize(nx + 1);
}
void incrementHighDim(Grid& lay) {
  int nx, ny, nz, nw;
  int irank = rankUsed(lay, nx, ny, nz, nw);
  lay.resize(nx, ny + 1);
}
void incrementHighDim(Volume& vol) {
  int nx, ny, nz, nw;
  int irank = rankUsed(vol, nx, ny, nz, nw);
  vol.resize(nx, ny, nz + 1);
}
void incrementHighDim(GridData& mod) {
  int nx, ny, nz, nw;
  int irank = rankUsed(mod, nx, ny, nz, nw);
  if (nw > 0)
    mod.emplace_back(mod.back()); // Append copy of last volume
  else
    mod.push_back(Volume()); // Append empty volume
}
void incrementHighDim(Curve& cur) {
  int nx, ny, nz, nw;
  int irank = rankUsed(cur, nx, ny, nz, nw);
  cur.resize(ny + 1);
}
void incrementHighDim(CurveList& vcur) {
  int nx, ny, nz, nw;
  int irank = rankUsed(vcur, nx, ny, nz, nw);
  vcur.resize(nz + 1);
}
void incrementHighDim(TableList& vtab) {
  int nx, ny, nz, nw;
  int irank = rankUsed(vtab, nx, ny, nz, nw);
  vtab.resize(nz + 1);
}

/// Remove an element from a vector, a row from a layer
/// or a layer from a volume
void removeHighDim(Vec& vec, int ipos) {
  if (vec.empty())
    return;
  if (ipos < 0 || ipos >= vec.n_rows)
    return;
  for (int i = ipos; i < vec.n_rows - 1; i++)
    vec(ipos) = vec(ipos + 1);
  vec.resize(vec.n_rows - 1);
}
void removeHighDim(Grid& lay, int ipos) {
  if (lay.empty())
    return;
  if (ipos < 0 || ipos >= lay.n_cols)
    return;
  for (int i = ipos; i < lay.n_cols - 1; i++)
    lay.col(ipos) = lay.col(ipos + 1);
  lay.resize(lay.n_rows, lay.n_cols - 1);
}
void removeHighDim(Volume& vol, int ipos) {
  if (vol.empty())
    return;
  if (ipos < 0 || ipos >= vol.n_slices)
    return;
  for (int i = ipos; i < vol.n_slices - 1; i++)
    vol.slice(ipos) = vol.slice(ipos + 1);
  vol.resize(vol.n_rows, vol.n_cols, vol.n_slices - 1);
}

/// Create a new layer on top of a volume (copy the last layer)
bool newLayer(Volume& volume) {
  int nx, ny, nz, nw;
  int ir = rankUsed(volume, nx, ny, nz, nw);
  if (nz <= 0)
    return false;
  volume.resize(nx, ny, nz + 1);
  volume.slice(nz) = volume.slice(nz - 1);
  return true;
}

/// Append a model to another (must have same volume dimensions)
bool appendData(GridData& mod, const GridData& modtoapp) {
  if (modtoapp.empty())
    return true;
  if (mod.empty()) {
    mod = modtoapp;
    return true;
  }
  if (mod.front().size() != modtoapp.front().size()) {
    std::cerr << "ERROR: Attempting to append unequal models" << std::endl;
    std::cerr << "       Probably repeated parameter with different dimensions"
      << std::endl;
    return false;
  }
  mod.insert(mod.end(), modtoapp.begin(), modtoapp.end());
  return true;
}

} // namespace stdsa

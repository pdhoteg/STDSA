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

    One SedColumn per grid node (ix, iy); all columns have the same number of
    layers.
\*---------------------------------------------------------------------------*/

#pragma once

#include <iosfwd>
#include <string>
#include <vector>

#include "sediment_column.h"

namespace stdsa {

class ColumnGrid {
public:
  ColumnGrid() = default;

  int numCols() const { return nx_; } // Nodes W-E (ix)
  int numRows() const { return ny_; } // Nodes S-N (iy)

  SedColumn& operator()(int ix, int iy) { return cols_[index(ix, iy)]; }
  const SedColumn& operator()(int ix, int iy) const {
    return cols_[index(ix, iy)];
  }

  /// Basement of thickness 1E30 with fractions fracs at every node (all 0
  /// if fracs adds to 0 or less)
  void createBasement(int nx, int ny, const Vec& fracs);

  /// Basement of thickness 1E30 with fractions sed(ix, iy, is)
  void createBasement(int nx, int ny, const Volume& sed);

  /// Basement of node (ix, iy) of thickness 1E30 with fractions fracs
  /// (adding to 1)
  void setBasementFractions(int ix, int iy, const float* fracs);

  /// Add an empty top layer to every column
  void addEmptyLayer();

  /// Remove the top layer of every column
  void removeTopLayer();

  /// Add a top layer that moves every column top from oldtop to top:
  /// erosion, or deposition with fractions fracs(ix, iy, is)
  void addLayerFromTops(const Grid& oldtop, const Grid& top,
    const Volume& fracs);

  /// Merge the top layer into the one below it and empty it
  void mergeTopLayer();

  /// Every node takes the column of node src[iy * nx + ix]
  void gather(const std::vector<int>& src);

private:
  size_t index(int ix, int iy) const { return (size_t)iy * nx_ + ix; }
  void allocate(int nx, int ny);

  int nx_ = 0;
  int ny_ = 0;
  std::vector<SedColumn> cols_; // Row by row (iy), ix fastest
};

/// Print all layers of all columns to stdout (debugging)
void print(const ColumnGrid& columns);

} // namespace stdsa

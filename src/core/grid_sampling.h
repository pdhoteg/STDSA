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
    Height and slope of a grid at any position between its nodes

    A position is given in cells: x from 0 to nx - 1 (west to east) and y
    from 0 to ny - 1 (south to north). A position outside the grid is first
    moved to the nearest point of its edge. Between the four nodes of a cell
    the surface is bilinear. The functions are called for single positions
    in the innermost loops, so they stand here where they can be inlined.
\*---------------------------------------------------------------------------*/

#pragma once

#include <cassert>

#include "core/types.h"

namespace stdsa {

/// Slope in metres per metre. It points uphill
struct Gradient {
  double x, y;
};

namespace sampling {

/// Place on one axis of the grid: between node `low` and node `high`
struct Place {
  arma::uword low, high;
  double part;               // 0 at `low`, 1 at `high`
};

/// Place of position p on an axis with n nodes. A position on a node belongs
/// to the cell above it, except at the last node. NaN stays NaN in `part`
inline Place place(double p, arma::uword n) {
  if (n == 1) return {0, 0, 0.0};   // the value does not vary on this axis
  const arma::uword last = n - 1;
  if (p >= static_cast<double>(last)) return {last - 1, last, 1.0};
  if (p <= 0) return {0, 1, 0.0};
  const arma::uword low = p > 0 ? static_cast<arma::uword>(p) : 0;
  return {low, low + 1, p - static_cast<double>(low)};
}

} // namespace sampling

/// Height at position (x, y), in cells. The grid must not be empty
template <class T>
inline double sampleHeight(const arma::Mat<T>& z, double x, double y) {
  assert(!z.is_empty());
  const sampling::Place i = sampling::place(x, z.n_rows);
  const sampling::Place j = sampling::place(y, z.n_cols);
  const double z00 = z.at(i.low, j.low);
  const double z10 = z.at(i.high, j.low);
  const double z01 = z.at(i.low, j.high);
  const double z11 = z.at(i.high, j.high);
  const double u = i.part;
  const double v = j.part;
  return (1 - u) * (1 - v) * z00 + u * (1 - v) * z10 + (1 - u) * v * z01 +
         u * v * z11;
}

/// Gradient at position (x, y), in cells, for cells of `cellside` metres.
/// The grid must not be empty
template <class T>
inline Gradient sampleGradient(const arma::Mat<T>& z, double x, double y,
                               double cellside) {
  assert(!z.is_empty());
  const sampling::Place i = sampling::place(x, z.n_rows);
  const sampling::Place j = sampling::place(y, z.n_cols);
  const double z00 = z.at(i.low, j.low);
  const double z10 = z.at(i.high, j.low);
  const double z01 = z.at(i.low, j.high);
  const double z11 = z.at(i.high, j.high);
  const double u = i.part;
  const double v = j.part;
  return {((1 - v) * (z10 - z00) + v * (z11 - z01)) / cellside,
          ((1 - u) * (z01 - z00) + u * (z11 - z10)) / cellside};
}

extern template double sampleHeight(const arma::Mat<double>&, double, double);
extern template Gradient sampleGradient(const arma::Mat<double>&, double,
                                        double, double);

} // namespace stdsa

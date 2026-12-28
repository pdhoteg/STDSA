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
    Tests of the grid checks

    The program is built twice: with the usual options, and with the file
    under test compiled with -Ofast, which lets the compiler assume that NaN
    and infinity do not occur.
\*---------------------------------------------------------------------------*/

#include <limits>

#include "check.h"
#include "core/grid_checks.h"

using stdsa::allZero;
using stdsa::firstNonFinite;
using stdsa::Node;

namespace {

template <class T>
void testNonFinite() {
  using Limits = std::numeric_limits<T>;
  // 53 x 41 = 2173 nodes: more than two of the blocks that are taken at once
  arma::Mat<T> grid(53, 41, arma::fill::value(T(-7)));
  const Node nodes[3] = {Node(0, 0), Node(27, 19), Node(52, 40)};
  Node where(-5, -5);
  CHECK(!firstNonFinite(grid, where) && where == Node(-5, -5));
  for (const T bad : {Limits::quiet_NaN(), Limits::infinity(),
                      -Limits::infinity()}) {
    for (const Node& node : nodes) {
      grid(node.x, node.y) = bad;
      CHECK(firstNonFinite(grid, where) && where == node);
      grid(node.x, node.y) = 0;
    }
  }
  // Two bad nodes: the row counts before the place in the row
  grid(1, 30) = Limits::quiet_NaN();
  grid(50, 29) = Limits::infinity();
  CHECK(firstNonFinite(grid, where) && where == Node(50, 29));
  grid(49, 29) = -Limits::infinity();
  CHECK(firstNonFinite(grid, where) && where == Node(49, 29));

  grid.fill(Limits::max());
  grid(3, 3) = Limits::lowest();
  grid(4, 4) = Limits::denorm_min();
  CHECK(!firstNonFinite(grid, where));
  CHECK(!firstNonFinite(arma::Mat<T>(), where));
}

template <class T>
void testAllZero() {
  using Limits = std::numeric_limits<T>;
  arma::Mat<T> grid(53, 41, arma::fill::zeros);
  CHECK(allZero(grid));
  grid.fill(T(-0.0));
  CHECK(allZero(grid));
  for (const T value : {Limits::denorm_min(), -Limits::denorm_min(),
                        Limits::quiet_NaN(), T(1)}) {
    for (const Node& node : {Node(0, 0), Node(27, 19), Node(52, 40)}) {
      grid(node.x, node.y) = value;
      CHECK(!allZero(grid));
      grid(node.x, node.y) = 0;
    }
  }
  CHECK(allZero(grid));
  CHECK(allZero(arma::Mat<T>()));
}

} // namespace

int main() {
  testNonFinite<double>();
  testAllZero<double>();
  return test::result();
}

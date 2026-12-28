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
    Basic data types shared by all modules

    Grids are Armadillo matrices indexed (ix, iy): ix runs West to East
    (n_rows of the matrix), iy runs South to North (n_cols). Node (ix, iy) is
    at x = ix * cellside, y = iy * cellside.
\*---------------------------------------------------------------------------*/

#pragma once

#include <vector>
#include <armadillo>

namespace stdsa {

using Vec = arma::Col<double>;            // Vector of values
using Grid = arma::Mat<double>;           // 2D grid of nodes
using IntGrid = arma::Mat<int>;          // 2D grid of integers
using ByteGrid = arma::Mat<unsigned char>; // 2D grid of flags
using Volume = arma::Cube<double>;        // Stack of grids
using TableList = std::vector<Grid>;     // One table per process group

/// Pair of values: a position (x, y) in grid units, or a curve point
struct Point {
  double x = 0.0;
  double y = 0.0;

  Point() = default;
  Point(double px, double py) : x(px), y(py) {}

  Point& operator+=(const Point& p) { x += p.x; y += p.y; return *this; }
  Point& operator-=(const Point& p) { x -= p.x; y -= p.y; return *this; }
  Point& operator*=(double f) { x *= f; y *= f; return *this; }
  Point& operator/=(double f) { x /= f; y /= f; return *this; }
};

inline Point operator+(Point a, const Point& b) { return a += b; }
inline Point operator-(Point a, const Point& b) { return a -= b; }
inline Point operator-(const Point& a) { return Point(-a.x, -a.y); }
inline Point operator*(Point a, double f) { return a *= f; }
inline Point operator*(double f, Point a) { return a *= f; }
inline Point operator/(Point a, double f) { return a /= f; }
inline bool operator==(const Point& a, const Point& b) {
  return a.x == b.x && a.y == b.y;
}
inline bool operator!=(const Point& a, const Point& b) { return !(a == b); }

using Curve = std::vector<Point>;        // Curve: (x, y) points by x
using CurveList = std::vector<Curve>;    // One curve per process group

/// Grid node (ix, iy)
struct Node {
  int x = -1;
  int y = -1;

  Node() = default;
  Node(int ix, int iy) : x(ix), y(iy) {}

  Node& operator+=(const Node& n) { x += n.x; y += n.y; return *this; }
};

inline Node operator+(Node a, const Node& b) { return a += b; }
inline bool operator==(const Node& a, const Node& b) {
  return a.x == b.x && a.y == b.y;
}
inline bool operator!=(const Node& a, const Node& b) { return !(a == b); }

/// Order of nodes by row (iy), then column (ix)
struct NodeLess {
  bool operator()(const Node& a, const Node& b) const {
    return a.y < b.y || (a.y == b.y && a.x < b.x);
  }
};

} // namespace stdsa

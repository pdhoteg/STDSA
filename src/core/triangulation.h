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
    Delaunay triangulation of scattered points and
    linear interpolation on it (used to import surfaces)
\*---------------------------------------------------------------------------*/

#pragma once

#include <cstddef>
#include <cstdint>
#include <vector>

namespace stdsa {

/// Delaunay triangulation (Bowyer-Watson) of scattered points (x, y, z).
/// The points are snapped to an integer lattice of at most 2^26 steps over
/// the data extent (about 1.5 mm for a 100 km area), so that the geometric
/// tests are exact: the triangulation does not depend on rounding, handles
/// points of a regular grid (many points on one circle) and is the same on
/// every platform.
class Triangulation {
public:
  /// Build from points. A point at the same (snapped) position as an
  /// earlier one is skipped. Return the number of points used.
  size_t build(const std::vector<double>& x, const std::vector<double>& y,
    const std::vector<double>& z);
  /// Linear interpolation at (px, py); false if outside the convex hull
  bool interpolate(double px, double py, double& val) const;
  /// Value of the nearest data point
  double nearest(double px, double py) const;
  /// Number of triangles (including the ones on the outer helper vertices)
  size_t numTriangles() const { return tris_.size(); }

private:
  struct Tri {
    int v[3]; // Vertices, counterclockwise
    int n[3]; // Neighbour opposite v[k] (-1 if none)
  };
  std::vector<int64_t> ix_, iy_; // Snapped coordinates; last 3 = helpers
  std::vector<double> z_; // Values of the data points
  std::vector<Tri> tris_;
  int npts_ = 0; // Number of data points used
  double x0_ = 0.0, y0_ = 0.0, step_ = 1.0; // Lattice origin and step
  mutable int hint_ = 0; // Start triangle of the next search
  // k-d tree for the nearest-point search: the used points, ordered so
  // that each range [lo, hi) is split at its middle element
  std::vector<int> kd_;
  void buildKd(int lo, int hi, int depth);
  void nearestKd(int lo, int hi, int depth, double qx, double qy,
    double& best, int& ibest) const;

  int64_t snapX(double x) const;
  int64_t snapY(double y) const;
  int orient(int a, int b, int64_t px, int64_t py) const;
  bool inCircle(const Tri& t, int64_t px, int64_t py) const;
  int locate(int64_t px, int64_t py, int start) const;
  void insert(int ip, std::vector<int>& mark, int& stamp);
  bool isHelper(int iv) const { return iv >= npts_; }
};

} // namespace stdsa

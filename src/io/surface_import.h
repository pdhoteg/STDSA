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
    Import of a surface (e.g. the bathymetry) from
    scattered UTM points or a grid file, resampled on the model grid
\*---------------------------------------------------------------------------*/

#pragma once

#include <iosfwd>
#include <string>
#include <vector>
#include "../core/types.h"

namespace stdsa {

/// Model grid in world (e.g. UTM) coordinates. Node (ix, iy) is at
///   x = xorigin + (ix cos(r) + iy sin(r)) * cellside
///   y = yorigin + (-ix sin(r) + iy cos(r)) * cellside
/// with r = rotation in degrees clockwise.
struct GridGeometry {
  double xorigin = 0.0;
  double yorigin = 0.0;
  double cellside = 100.0;
  double rotation = 0.0;
  int nx = 0;
  int ny = 0;
  /// World coordinates of node (ix, iy)
  void nodeXY(double ix, double iy, double& x, double& y) const;
  /// Grid coordinates (in cells, may be fractional) of a world point
  void gridXY(double x, double y, double& gx, double& gy) const;
};

/// Read points (x, y, z) from a file:
/// - IRAP classic ASCII grid (first number -996): the defined nodes;
///   null value 9999900
/// - otherwise X Y Z text (also EarthVision .evg): the first three numbers
///   of each line (separated by blanks, tabs, commas or semicolons); lines
///   starting with # or ! and lines not starting with a number are skipped;
///   points with |z| >= 9999900 (null) are skipped
/// z is multiplied by zfactor (-1 for depths positive downwards).
bool readSurfacePoints(const std::string& path, double zfactor,
  std::vector<double>& x, std::vector<double>& y, std::vector<double>& z,
  std::ostream& ostr);

/// Complete the grid from the data extent: the origin if fitorigin is set
/// (lowest grid corner of the data), nx and ny where they are 0
bool fitGeometry(const std::vector<double>& x, const std::vector<double>& y,
  bool fitorigin, GridGeometry& geom, std::ostream& ostr);

/// Resample the points on the grid: linear interpolation in the Delaunay
/// triangulation; nodes outside the data (convex hull) get the value of
/// the nearest point and are counted in a warning
bool regridSurface(const std::vector<double>& x, const std::vector<double>& y,
  const std::vector<double>& z, const GridGeometry& geom, Grid& grid,
  std::ostream& ostr);

/// A named line (e.g. a fault trace) in world coordinates
struct Polyline {
  std::string name;
  std::vector<double> x, y;
};

/// Read lines (e.g. fault traces from an interpretation) from a text file:
/// - CSV or text with a header line naming the columns: x (or easting,
///   east, x_utm), y (or northing, north, y_utm) and optionally the line
///   (name, fault, fault_name, id, line, polyline, segment, stick); the
///   rows of one line follow each other
/// - otherwise X Y [Z] rows (blanks, tabs, commas or semicolons), lines
///   separated by a blank line, a line starting with > (GMT; the text
///   after it names the line) or a row 999 999 (Petrel and IRAP lines)
/// Lines starting with # or ! are skipped. Unnamed lines are named by
/// their number from 1. err gets the reason of a failure.
bool readPolylines(const std::string& path, std::vector<Polyline>& lines,
  std::string& err);

/// All three: read a file and resample it on the grid
bool importSurface(const std::string& path, double zfactor, bool fitorigin,
  GridGeometry& geom, Grid& grid, std::ostream& ostr);

} // namespace stdsa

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
    Import of a surface from scattered UTM points or a
    grid file, resampled on the model grid
\*---------------------------------------------------------------------------*/

#include "surface_import.h"
#include "../core/detmath.h"
#include "../core/triangulation.h"

#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <sstream>

namespace stdsa {

namespace {

const double kNull = 9999900.0; // IRAP null value
const double kPi = 3.14159265358979323846;

bool isNull(double z) {
  return !std::isfinite(z) || std::fabs(z) >= kNull;
}

/// Read the next number of a stream, false at the end or on a non-number
bool nextNumber(std::istream& is, double& v) {
  std::string tok;
  if (!(is >> tok))
    return false;
  char* end = nullptr;
  v = std::strtod(tok.c_str(), &end);
  return end != tok.c_str() && *end == 0;
}

bool readIrap(std::istream& is, double zfactor, std::vector<double>& x,
  std::vector<double>& y, std::vector<double>& z, std::ostream& ostr) {
  double head[19]; // -996 ny xinc yinc xmin xmax ymin ymax nx rot xrot yrot + 7
  for (double& h : head)
    if (!nextNumber(is, h)) {
      ostr << "ERROR: Incomplete IRAP header" << std::endl;
      return false;
    }
  int ny = (int)head[1], nx = (int)head[8];
  double xinc = head[2], yinc = head[3], xmin = head[4], ymin = head[6];
  double rot = head[9] * kPi / 180.0, xrot = head[10], yrot = head[11];
  if (nx < 1 || ny < 1) {
    ostr << "ERROR: IRAP grid size " << nx << " x " << ny << std::endl;
    return false;
  }
  double c = dm::cos(rot), s = dm::sin(rot);
  ostr << "IRAP grid: " << nx << " x " << ny << " nodes, increments " <<
    xinc << " " << yinc << ", rotation " << head[9] << std::endl;
  size_t nnull = 0;
  for (int iy = 0; iy < ny; iy++) {
    for (int ix = 0; ix < nx; ix++) {
      double v;
      if (!nextNumber(is, v)) {
        ostr << "ERROR: IRAP grid has fewer than " << (size_t)nx * ny <<
          " values" << std::endl;
        return false;
      }
      if (isNull(v)) {
        nnull++;
        continue;
      }
      // Node position, rotated counterclockwise about (xrot, yrot)
      double dx = xmin + ix * xinc - xrot, dy = ymin + iy * yinc - yrot;
      x.push_back(xrot + dx * c - dy * s);
      y.push_back(yrot + dx * s + dy * c);
      z.push_back(v * zfactor);
    }
  }
  ostr << "  null nodes skipped: " << nnull << std::endl;
  return true;
}

bool readXyz(std::istream& is, double zfactor, std::vector<double>& x,
  std::vector<double>& y, std::vector<double>& z, std::ostream& ostr) {
  std::string line;
  size_t nskip = 0, nnull = 0;
  while (std::getline(is, line)) {
    size_t i0 = line.find_first_not_of(" \t\r");
    if (i0 == std::string::npos || line[i0] == '#' || line[i0] == '!')
      continue;
    for (char& ch : line)
      if (ch == ',' || ch == ';' || ch == '\t' || ch == '\r')
        ch = ' ';
    std::istringstream ls(line);
    double v[3];
    if (!nextNumber(ls, v[0]) || !nextNumber(ls, v[1]) ||
      !nextNumber(ls, v[2])) {
      nskip++; // Header or text line
      continue;
    }
    if (isNull(v[2]) || !std::isfinite(v[0]) || !std::isfinite(v[1])) {
      nnull++;
      continue;
    }
    x.push_back(v[0]);
    y.push_back(v[1]);
    z.push_back(v[2] * zfactor);
  }
  if (nskip > 0)
    ostr << "  text lines skipped: " << nskip << std::endl;
  if (nnull > 0)
    ostr << "  null points skipped: " << nnull << std::endl;
  return true;
}

} // namespace

void GridGeometry::nodeXY(double ix, double iy, double& x, double& y) const {
  double r = -rotation * kPi / 180.0; // Counterclockwise
  double c = dm::cos(r), s = dm::sin(r);
  x = xorigin + (ix * c - iy * s) * cellside;
  y = yorigin + (ix * s + iy * c) * cellside;
}

void GridGeometry::gridXY(double x, double y, double& gx, double& gy) const {
  double r = -rotation * kPi / 180.0;
  double c = dm::cos(r), s = dm::sin(r);
  double dx = x - xorigin, dy = y - yorigin;
  gx = (dx * c + dy * s) / cellside;
  gy = (-dx * s + dy * c) / cellside;
}

bool readSurfacePoints(const std::string& path, double zfactor,
  std::vector<double>& x, std::vector<double>& y, std::vector<double>& z,
  std::ostream& ostr) {
  x.clear();
  y.clear();
  z.clear();
  std::ifstream is(path);
  if (!is) {
    ostr << "ERROR: Unable to open surface file '" << path << "'" <<
      std::endl;
    return false;
  }
  ostr << "Importing surface file '" << path << "'" << std::endl;
  // IRAP classic ASCII grid starts with -996
  std::string first;
  is >> first;
  is.clear();
  is.seekg(0);
  bool ok = first == "-996" ? readIrap(is, zfactor, x, y, z, ostr) :
    readXyz(is, zfactor, x, y, z, ostr);
  if (!ok)
    return false;
  if (x.empty()) {
    ostr << "ERROR: No points found in '" << path << "'" << std::endl;
    return false;
  }
  double zmin = *std::min_element(z.begin(), z.end());
  double zmax = *std::max_element(z.begin(), z.end());
  ostr << "  points read: " << x.size() << ", z from " << zmin << " to " <<
    zmax << std::endl;
  return true;
}

bool fitGeometry(const std::vector<double>& x, const std::vector<double>& y,
  bool fitorigin, GridGeometry& geom, std::ostream& ostr) {
  if (geom.cellside <= 0.0) {
    ostr << "ERROR: CELLSIDE must be positive" << std::endl;
    return false;
  }
  if (x.empty())
    return false;
  // Data extent in grid coordinates
  double gxmin, gxmax, gymin, gymax;
  for (size_t i = 0; i < x.size(); i++) {
    double gx, gy;
    geom.gridXY(x[i], y[i], gx, gy);
    if (i == 0) {
      gxmin = gxmax = gx;
      gymin = gymax = gy;
    }
    gxmin = std::min(gxmin, gx);
    gxmax = std::max(gxmax, gx);
    gymin = std::min(gymin, gy);
    gymax = std::max(gymax, gy);
  }
  if (fitorigin) {
    double x0, y0;
    geom.nodeXY(gxmin, gymin, x0, y0);
    geom.xorigin = x0;
    geom.yorigin = y0;
    gxmax -= gxmin;
    gymax -= gymin;
  }
  const double eps = 1e-6; // Tolerance in cells
  if (geom.nx <= 0) {
    if (gxmax < -eps) {
      ostr << "ERROR: Surface data lie before XORIGIN; set NX" << std::endl;
      return false;
    }
    geom.nx = (int)std::floor(gxmax + eps) + 1;
  }
  if (geom.ny <= 0) {
    if (gymax < -eps) {
      ostr << "ERROR: Surface data lie before YORIGIN; set NY" << std::endl;
      return false;
    }
    geom.ny = (int)std::floor(gymax + eps) + 1;
  }
  return true;
}

bool regridSurface(const std::vector<double>& x, const std::vector<double>& y,
  const std::vector<double>& z, const GridGeometry& geom, Grid& grid,
  std::ostream& ostr) {
  if (geom.nx < 1 || geom.ny < 1) {
    ostr << "ERROR: Grid size " << geom.nx << " x " << geom.ny << std::endl;
    return false;
  }
  Triangulation tri;
  size_t nused = tri.build(x, y, z);
  if (nused < x.size())
    ostr << "  points at the same position skipped: " << x.size() - nused <<
      std::endl;
  grid.set_size(geom.nx, geom.ny);
  size_t nfill = 0;
  for (int iy = 0; iy < geom.ny; iy++) {
    for (int ix = 0; ix < geom.nx; ix++) {
      double wx, wy, val;
      geom.nodeXY(ix, iy, wx, wy);
      if (!tri.interpolate(wx, wy, val)) {
        val = tri.nearest(wx, wy);
        nfill++;
      }
      grid(ix, iy) = (float)val;
    }
  }
  ostr << "  grid: " << geom.nx << " x " << geom.ny << " nodes, cell side " <<
    geom.cellside << ", origin " << std::fixed << std::setprecision(2) <<
    geom.xorigin << " " << geom.yorigin << std::defaultfloat <<
    std::setprecision(6) << ", rotation " << geom.rotation << std::endl;
  ostr << "  z on grid from " << grid.min() << " to " << grid.max() << std::endl;
  if (nfill > 0)
    ostr << "WARNING: " << nfill << " of " << (size_t)geom.nx * geom.ny <<
      " grid nodes lie outside the surface data; they take the value of the"
      " nearest point" << std::endl;
  return true;
}

bool importSurface(const std::string& path, double zfactor, bool fitorigin,
  GridGeometry& geom, Grid& grid, std::ostream& ostr) {
  std::vector<double> x, y, z;
  if (!readSurfacePoints(path, zfactor, x, y, z, ostr))
    return false;
  if (!fitGeometry(x, y, fitorigin, geom, ostr))
    return false;
  return regridSurface(x, y, z, geom, grid, ostr);
}

} // namespace stdsa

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
#include <cctype>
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
      grid(ix, iy) = (double)val;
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

namespace {

// Fields of a row: split at commas, semicolons or tabs (empty fields
// kept) if it has any, else at blanks
std::vector<std::string> splitFields(const std::string& line) {
  std::vector<std::string> out;
  bool delim = line.find_first_of(",;\t") != std::string::npos;
  std::string cur;
  bool any = false;
  auto push = [&]() {
    size_t b = cur.find_first_not_of(" \r");
    size_t e = cur.find_last_not_of(" \r");
    out.push_back(b == std::string::npos ? "" : cur.substr(b, e + 1 - b));
    cur.clear();
    any = false;
  };
  for (char c : line) {
    bool sep = delim ? (c == ',' || c == ';' || c == '\t') :
      (c == ' ' || c == '\r');
    if (sep) {
      if (delim || any)
        push();
    }
    else {
      cur += c;
      any = true;
    }
  }
  if (any || (delim && !cur.empty()))
    push();
  return out;
}

bool toDouble(const std::string& s, double& v) {
  if (s.empty())
    return false;
  char* end = nullptr;
  v = std::strtod(s.c_str(), &end);
  return end != s.c_str() && *end == '\0';
}

std::string lowerText(std::string s) {
  for (char& c : s)
    c = (char)std::tolower((unsigned char)c);
  if (s.size() >= 2 && s.front() == '"' && s.back() == '"')
    s = s.substr(1, s.size() - 2);
  return s;
}

std::string unquote(std::string s) {
  if (s.size() >= 2 && s.front() == '"' && s.back() == '"')
    s = s.substr(1, s.size() - 2);
  return s;
}

} // namespace

bool readPolylines(const std::string& path, std::vector<Polyline>& lines,
  std::string& err) {
  lines.clear();
  std::ifstream is(path);
  if (!is) {
    err = "cannot open '" + path + "'";
    return false;
  }
  std::string line;
  int ix = -1, iy = -1, iname = -1; // Header columns
  bool header = false, first = true, open = false;
  std::string name; // Of the line being read
  auto start = [&](const std::string& n) {
    if (open && !lines.empty() && lines.back().x.empty())
      lines.back().name = n.empty() ? lines.back().name : n;
    else {
      lines.push_back(Polyline());
      lines.back().name = n;
    }
    open = true;
  };
  int nline = 0;
  while (std::getline(is, line)) {
    nline++;
    size_t b = line.find_first_not_of(" \t\r");
    if (b == std::string::npos) { // Blank: ends a line
      open = false;
      continue;
    }
    char c0 = line[b];
    if (c0 == '#' || c0 == '!')
      continue;
    if (c0 == '>') { // GMT segment header
      std::string n = line.substr(b + 1);
      size_t e = n.find_last_not_of(" \t\r");
      n = e == std::string::npos ? "" : n.substr(n.find_first_not_of(" \t"),
        e + 1 - n.find_first_not_of(" \t"));
      open = false;
      start(n);
      continue;
    }
    std::vector<std::string> f = splitFields(line.substr(b));
    if (first) {
      first = false;
      double v;
      if (!f.empty() && !toDouble(f[0], v)) { // Header line
        header = true;
        for (size_t k = 0; k < f.size(); k++) {
          std::string h = lowerText(f[k]);
          if (ix < 0 && (h == "x" || h == "easting" || h == "east" ||
              h == "x_utm" || h == "xcoord" || h == "x_coord"))
            ix = (int)k;
          else if (iy < 0 && (h == "y" || h == "northing" || h == "north" ||
              h == "y_utm" || h == "ycoord" || h == "y_coord"))
            iy = (int)k;
          else if (iname < 0 && (h == "name" || h == "fault" ||
              h == "fault_name" || h == "id" || h == "line" ||
              h == "polyline" || h == "segment" || h == "stick"))
            iname = (int)k;
        }
        if (ix < 0 || iy < 0) {
          err = path + ": the header names no x and y columns (x or "
            "easting, y or northing)";
          return false;
        }
        continue;
      }
    }
    double x, y;
    std::string n;
    if (header) {
      if ((int)f.size() <= std::max(ix, iy) || !toDouble(f[ix], x) ||
          !toDouble(f[iy], y)) {
        err = path + ": line " + std::to_string(nline) + ": no x and y";
        return false;
      }
      if (iname >= 0 && (int)f.size() > iname)
        n = unquote(f[iname]);
      if (!open || (iname >= 0 && n != lines.back().name)) {
        open = false;
        start(n);
      }
    }
    else {
      if (f.size() < 2 || !toDouble(f[0], x) || !toDouble(f[1], y)) {
        err = path + ": line " + std::to_string(nline) + ": expected X Y "
          "[Z] numbers";
        return false;
      }
      if (x == 999.0 && y == 999.0) { // Petrel and IRAP line separator
        open = false;
        continue;
      }
      if (!open)
        start("");
    }
    Polyline& p = lines.back();
    if (!p.x.empty() && p.x.back() == x && p.y.back() == y)
      continue; // Repeated point
    p.x.push_back(x);
    p.y.push_back(y);
  }
  // Drop empty lines; number the unnamed ones
  std::vector<Polyline> kept;
  for (Polyline& p : lines)
    if (!p.x.empty())
      kept.push_back(std::move(p));
  for (size_t i = 0; i < kept.size(); i++)
    if (kept[i].name.empty())
      kept[i].name = std::to_string(i + 1);
  lines.swap(kept);
  if (lines.empty()) {
    err = path + ": no lines found";
    return false;
  }
  return true;
}

} // namespace stdsa

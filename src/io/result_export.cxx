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
    Export of STDSA results (VTK .vts/.pvd, NetCDF; the reservoir and
    mapping formats are in reservoir_export.cxx)
\*---------------------------------------------------------------------------*/

#include "result_export.h"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <limits>
#include <sstream>

#include "../core/detmath.h"
#include "grid_data.h"
#include "grid_reader.h"
#include "surface_names.h"

namespace stdsa {

namespace {

const float kNaN = std::numeric_limits<float>::quiet_NaN();

std::string lower(std::string s) {
  for (char& c : s)
    c = (char)std::tolower((unsigned char)c);
  return s;
}

std::string extensionOf(const std::string& path) {
  return lower(std::filesystem::path(path).extension().string());
}

std::string fmt(double v) {
  char buf[40];
  std::snprintf(buf, sizeof buf, "%.9g", v);
  return buf;
}

/// Time or sea level (read as float): 7 significant digits
std::string fmtF(double v) {
  char buf[40];
  std::snprintf(buf, sizeof buf, "%.7g", v);
  return buf;
}

std::string xmlEscape(const std::string& s) {
  std::string out;
  for (char c : s) {
    switch (c) {
    case '&': out += "&amp;"; break;
    case '<': out += "&lt;"; break;
    case '>': out += "&gt;"; break;
    case '"': out += "&quot;"; break;
    default: out += c;
    }
  }
  return out;
}

////////////////////////////////////////////////////////////////////////////////
// Geometry and layers

/// World coordinates of the grid nodes
struct NodeXY {
  std::vector<double> x, y; // index ix + nx * iy
};

NodeXY nodeXY(const ResultSteps& r) {
  NodeXY p;
  const double pi = 3.14159265358979323846;
  double rot = -r.rotation * pi / 180.0; // Clockwise rotation
  double c = dm::cos(rot);
  double s = dm::sin(rot);
  p.x.resize((size_t)r.nx * r.ny);
  p.y.resize(p.x.size());
  for (int iy = 0; iy < r.ny; iy++)
    for (int ix = 0; ix < r.nx; ix++) {
      size_t i = (size_t)ix + (size_t)r.nx * iy;
      p.x[i] = (ix * c - iy * s) * r.cellside + r.xorigin;
      p.y[i] = (ix * s + iy * c) * r.cellside + r.yorigin;
    }
  return p;
}

/// Surfaces 0..last as eroded by the surfaces up to step last, and lowered
/// by compaction: at the end of the run by HORIZON_SHIFT; at the end of an
/// earlier step by the part of it that came before (the lowering of
/// surface k less that of surface last, the part after). With lateral
/// motion the shift is that of the horizon moved to each node (either
/// sign; earlier steps approximately)
std::vector<Grid> erodedSurfaces(const ResultSteps& r, int last) {
  std::vector<Grid> z(last + 1);
  bool shifted = (int)r.shift.size() > last;
  bool lateral = (int)r.dx.size() > last;
  auto at = [&](int k) {
    if (!shifted)
      return r.surface[k];
    if (lateral)
      return Grid(r.surface[k] - (r.shift[k] - r.shift[last]));
    return Grid(r.surface[k] -
      arma::clamp(r.shift[k] - r.shift[last], 0.0F, 1e30F));
  };
  z[last] = at(last);
  for (int k = last - 1; k >= 0; k--)
    z[k] = arma::min(at(k), z[k + 1]);
  return z;
}

/// A map of layer L as it lies at the end of step last: with lateral
/// motion, each node holds the value written at the node the layer came
/// from (its motion less that of the layer of step last)
Grid movedLayer(const ResultSteps& r, const Grid& g, int L, int last) {
  Grid out(size(g));
  for (int iy = 0; iy < (int)g.n_cols; iy++)
    for (int ix = 0; ix < (int)g.n_rows; ix++) {
      double mx = (double)r.dx[L](ix, iy) - r.dx[last](ix, iy);
      double my = (double)r.dy[L](ix, iy) - r.dy[last](ix, iy);
      int sx = ix - (int)std::floor(mx / r.cellside + 0.5);
      int sy = iy - (int)std::floor(my / r.cellside + 0.5);
      sx = std::min(std::max(sx, 0), (int)g.n_rows - 1);
      sy = std::min(std::max(sy, 0), (int)g.n_cols - 1);
      out(ix, iy) = g(sx, sy);
    }
  return out;
}

/// Mean of the finite corner values of a cell
float cellMean(const Grid& g, int ix, int iy) {
  int ix1 = std::min(ix + 1, (int)g.n_rows - 1);
  int iy1 = std::min(iy + 1, (int)g.n_cols - 1);
  float v[4] = {g(ix, iy), g(ix1, iy), g(ix, iy1), g(ix1, iy1)};
  double sum = 0.0;
  int n = 0;
  for (float x : v)
    if (std::isfinite(x)) {
      sum += x;
      n++;
    }
  return n > 0 ? (float)(sum / n) : kNaN;
}

/// Number of sediment fractions SED1..SEDn in the maps
int numSeds(const ResultSteps& r) {
  int n = 0;
  while (std::find(r.names.begin(), r.names.end(),
    "SED" + std::to_string(n + 1)) != r.names.end())
    n++;
  return n;
}

////////////////////////////////////////////////////////////////////////////////
// Little- and big-endian output

void putLE(std::vector<char>& b, const void* p, size_t n) {
  // Values are stored in host order; write them little-endian
  const unsigned char* c = (const unsigned char*)p;
  uint16_t one = 1;
  bool le = *(const unsigned char*)&one == 1;
  for (size_t i = 0; i < n; i++)
    b.push_back((char)c[le ? i : n - 1 - i]);
}

void putBE(std::vector<char>& b, const void* p, size_t n) {
  const unsigned char* c = (const unsigned char*)p;
  uint16_t one = 1;
  bool le = *(const unsigned char*)&one == 1;
  for (size_t i = 0; i < n; i++)
    b.push_back((char)c[le ? n - 1 - i : i]);
}

bool writeFile(const std::string& path, const std::string& head,
  const std::vector<char>& data, const std::string& tail, std::string& err) {
  std::filesystem::path p(path);
  if (p.has_parent_path()) {
    std::error_code ec;
    std::filesystem::create_directories(p.parent_path(), ec);
  }
  std::ofstream f(path, std::ios::binary);
  if (!f) {
    err = "cannot write '" + path + "'";
    return false;
  }
  f.write(head.data(), (std::streamsize)head.size());
  f.write(data.data(), (std::streamsize)data.size());
  f.write(tail.data(), (std::streamsize)tail.size());
  if (!f) {
    err = "cannot write '" + path + "'";
    return false;
  }
  return true;
}

////////////////////////////////////////////////////////////////////////////////
// VTK structured grid (.vts)

struct VtkArray {
  std::string name;
  std::string type; // Float32, Float64, Int32
  int ncomp = 1;
  std::vector<char> bytes;
};

VtkArray floatArray(const std::string& name, const std::vector<float>& v) {
  VtkArray a{name, "Float32", 1, {}};
  a.bytes.reserve(v.size() * 4);
  for (float x : v)
    putLE(a.bytes, &x, 4);
  return a;
}

VtkArray intArray(const std::string& name, const std::vector<int32_t>& v) {
  VtkArray a{name, "Int32", 1, {}};
  a.bytes.reserve(v.size() * 4);
  for (int32_t x : v)
    putLE(a.bytes, &x, 4);
  return a;
}

struct VtsGrid {
  int nx = 0, ny = 0, nz = 0; // Points in each direction
  std::vector<double> points; // x, y, z of each point, i fastest
  std::vector<VtkArray> pointData;
  std::vector<VtkArray> cellData;
  std::vector<std::pair<std::string, double>> fieldData;
};

bool writeVts(const std::string& path, const VtsGrid& g, std::string& err) {
  VtkArray pts{"Points", "Float64", 3, {}};
  pts.bytes.reserve(g.points.size() * 8);
  for (double x : g.points)
    putLE(pts.bytes, &x, 8);

  std::string extent = "0 " + std::to_string(g.nx - 1) + " 0 " +
    std::to_string(g.ny - 1) + " 0 " + std::to_string(g.nz - 1);
  std::ostringstream h;
  std::vector<char> data;
  uint64_t offset = 0;
  auto arrayTag = [&](const VtkArray& a) {
    h << "        <DataArray type=\"" << a.type << "\" Name=\"" <<
      xmlEscape(a.name) << "\"";
    if (a.ncomp > 1)
      h << " NumberOfComponents=\"" << a.ncomp << "\"";
    h << " format=\"appended\" offset=\"" << offset << "\"/>\n";
    uint64_t n = a.bytes.size();
    putLE(data, &n, 8);
    data.insert(data.end(), a.bytes.begin(), a.bytes.end());
    offset += 8 + n;
  };

  h << "<?xml version=\"1.0\"?>\n"
    "<VTKFile type=\"StructuredGrid\" version=\"1.0\" "
    "byte_order=\"LittleEndian\" header_type=\"UInt64\">\n"
    "  <StructuredGrid WholeExtent=\"" << extent << "\">\n";
  if (!g.fieldData.empty()) {
    h << "    <FieldData>\n";
    for (const auto& f : g.fieldData)
      h << "      <DataArray type=\"Float64\" Name=\"" << xmlEscape(f.first) <<
        "\" NumberOfTuples=\"1\" format=\"ascii\">" << fmtF(f.second) <<
        "</DataArray>\n";
    h << "    </FieldData>\n";
  }
  h << "    <Piece Extent=\"" << extent << "\">\n";
  h << "      <PointData" << (g.pointData.empty() ? "" :
    " Scalars=\"" + xmlEscape(g.pointData[0].name) + "\"") << ">\n";
  for (const auto& a : g.pointData)
    arrayTag(a);
  h << "      </PointData>\n";
  h << "      <CellData>\n";
  for (const auto& a : g.cellData)
    arrayTag(a);
  h << "      </CellData>\n";
  h << "      <Points>\n";
  arrayTag(pts);
  h << "      </Points>\n";
  h << "    </Piece>\n  </StructuredGrid>\n  <AppendedData encoding=\"raw\">\n_";
  return writeFile(path, h.str(), data, "\n  </AppendedData>\n</VTKFile>\n",
    err);
}

/// 3D grid of the state at the end of step last (0: the bathymetry)
VtsGrid stateGrid(const ResultSteps& r, const NodeXY& xy, int last) {
  VtsGrid g;
  std::vector<Grid> z = erodedSurfaces(r, last);
  g.nx = r.nx;
  g.ny = r.ny;
  g.nz = last + 1;
  size_t nxy = (size_t)r.nx * r.ny;
  g.points.reserve(nxy * g.nz * 3);
  std::vector<float> elev;
  elev.reserve(nxy * g.nz);
  for (int k = 0; k < g.nz; k++)
    for (int iy = 0; iy < r.ny; iy++)
      for (int ix = 0; ix < r.nx; ix++) {
        size_t i = (size_t)ix + (size_t)r.nx * iy;
        g.points.push_back(xy.x[i]);
        g.points.push_back(xy.y[i]);
        g.points.push_back(z[k](ix, iy));
        elev.push_back(z[k](ix, iy));
      }
  g.pointData.push_back(floatArray("ELEVATION", elev));

  // Cells: layer L = k + 1 between surfaces k and k + 1 (step 0: one
  // layer of flat cells holding the base values)
  int cx = std::max(r.nx - 1, 1);
  int cy = std::max(r.ny - 1, 1);
  int ncz = std::max(g.nz - 1, 1);
  size_t ncell = (size_t)cx * cy * ncz;
  std::vector<int> layerOf(ncz);
  for (int k = 0; k < ncz; k++)
    layerOf[k] = last == 0 ? 0 : k + 1;

  std::vector<float> thick, dtime;
  std::vector<int32_t> layer;
  thick.reserve(ncell);
  dtime.reserve(ncell);
  layer.reserve(ncell);
  for (int k = 0; k < ncz; k++) {
    int L = layerOf[k];
    for (int iy = 0; iy < cy; iy++)
      for (int ix = 0; ix < cx; ix++) {
        if (L == 0)
          thick.push_back(0.0F);
        else {
          int ix1 = std::min(ix + 1, r.nx - 1);
          int iy1 = std::min(iy + 1, r.ny - 1);
          float sum = z[L](ix, iy) - z[L - 1](ix, iy) +
            z[L](ix1, iy) - z[L - 1](ix1, iy) +
            z[L](ix, iy1) - z[L - 1](ix, iy1) +
            z[L](ix1, iy1) - z[L - 1](ix1, iy1);
          thick.push_back(sum / 4.0F);
        }
        dtime.push_back((float)r.time[L]);
        layer.push_back(L);
      }
  }

  // With lateral motion, layer L at a node holds what was written at the
  // node it came from (its motion less that of the layer of step last)
  bool lateral = (int)r.dx.size() > last && (int)r.dy.size() > last;
  auto moved = [&](const Grid& g, int L) {
    return movedLayer(r, g, L, last);
  };
  std::map<std::string, std::vector<float>> cellv;
  for (const auto& name : r.names) {
    std::vector<float>& v = cellv[name];
    v.reserve(ncell);
    for (int k = 0; k < ncz; k++) {
      int L = layerOf[k];
      const auto& m = r.maps[L];
      auto it = m.find(name);
      Grid g;
      if (it != m.end() && lateral && L > 0)
        g = moved(it->second, L);
      const Grid& gm = g.empty() && it != m.end() ? it->second : g;
      for (int iy = 0; iy < cy; iy++)
        for (int ix = 0; ix < cx; ix++)
          v.push_back(it == m.end() ? kNaN : cellMean(gm, ix, iy));
    }
  }
  for (const auto& name : r.names)
    g.cellData.push_back(floatArray(name, cellv[name]));
  g.cellData.push_back(floatArray("THICKNESS", thick));
  g.cellData.push_back(floatArray("DEPOSITION_TIME", dtime));
  g.cellData.push_back(intArray("LAYER", layer));

  // Dominant sediment and mean diameter
  int nsed = numSeds(r);
  if (nsed > 0) {
    std::vector<int32_t> dom(ncell, 0);
    std::vector<float> diam(ncell, kNaN);
    bool hasDiam = (int)r.diameters.n_elem >= nsed;
    for (size_t c = 0; c < ncell; c++) {
      double best = 0.0, sum = 0.0, sumd = 0.0;
      for (int is = 0; is < nsed; is++) {
        float f = cellv["SED" + std::to_string(is + 1)][c];
        if (!std::isfinite(f))
          continue;
        if (f > best) {
          best = f;
          dom[c] = is + 1;
        }
        sum += f;
        if (hasDiam)
          sumd += f * r.diameters(is);
      }
      if (hasDiam && sum > 0.0)
        diam[c] = (float)(sumd / sum);
    }
    g.cellData.push_back(intArray("DOMINANT_SED", dom));
    if (hasDiam)
      g.cellData.push_back(floatArray("MEAN_DIAMETER", diam));
  }

  g.fieldData.push_back({"TIME", r.time[last]});
  g.fieldData.push_back({"SEALEVEL", r.sealevel[last]});
  return g;
}

/// Sea-level plane over the grid at the end of step last
VtsGrid seaGrid(const ResultSteps& r, const NodeXY& xy, int last) {
  VtsGrid g;
  g.nx = 2;
  g.ny = 2;
  g.nz = 1;
  int cx[2] = {0, r.nx - 1};
  int cy[2] = {0, r.ny - 1};
  for (int j = 0; j < 2; j++)
    for (int i = 0; i < 2; i++) {
      size_t n = (size_t)cx[i] + (size_t)r.nx * cy[j];
      g.points.push_back(xy.x[n]);
      g.points.push_back(xy.y[n]);
      g.points.push_back(r.sealevel[last]);
    }
  g.fieldData.push_back({"TIME", r.time[last]});
  g.fieldData.push_back({"SEALEVEL", r.sealevel[last]});
  return g;
}

bool exportVts(const ResultSteps& r, const std::string& path,
  std::string& err) {
  NodeXY xy = nodeXY(r);
  return writeVts(path, stateGrid(r, xy, (int)r.time.size() - 1), err);
}

bool exportPvd(const ResultSteps& r, const std::string& path, int every,
  std::string& err) {
  NodeXY xy = nodeXY(r);
  std::filesystem::path p(path);
  std::string stem = p.stem().string();
  std::string dirname = stem + "_vts";
  std::filesystem::path dir = p.parent_path() / dirname;
  int nt = (int)r.time.size();
  int width = std::max(4, (int)std::to_string(nt - 1).size());
  if (every < 1)
    every = 1;

  std::ostringstream h;
  h << "<?xml version=\"1.0\"?>\n"
    "<VTKFile type=\"Collection\" version=\"1.0\" "
    "byte_order=\"LittleEndian\">\n  <Collection>\n";
  for (int t = 0; t < nt; t++) {
    if (t % every != 0 && t != nt - 1)
      continue;
    std::string num = std::to_string(t);
    num = std::string(width - num.size(), '0') + num;
    std::string fmodel = stem + "_" + num + ".vts";
    std::string fsea = stem + "_sea_" + num + ".vts";
    if (!writeVts((dir / fmodel).string(), stateGrid(r, xy, t), err) ||
        !writeVts((dir / fsea).string(), seaGrid(r, xy, t), err))
      return false;
    h << "    <DataSet timestep=\"" << fmtF(r.time[t]) << "\" part=\"0\" "
      "file=\"" << xmlEscape(dirname + "/" + fmodel) << "\" name=\"model\"/>\n";
    h << "    <DataSet timestep=\"" << fmtF(r.time[t]) << "\" part=\"1\" "
      "file=\"" << xmlEscape(dirname + "/" + fsea) << "\" name=\"sealevel\"/>\n";
  }
  h << "  </Collection>\n</VTKFile>\n";
  return writeFile(path, h.str(), {}, "", err);
}

////////////////////////////////////////////////////////////////////////////////
// NetCDF classic, 64-bit offset (CDF-2)

enum NcType : uint32_t { NC_CHAR = 2, NC_FLOAT = 5, NC_DOUBLE = 6 };

struct NcAttr {
  std::string name;
  NcType type;
  std::string text; // NC_CHAR
  std::vector<double> values; // NC_FLOAT or NC_DOUBLE
};

struct NcVar {
  std::string name;
  std::vector<int> dims;
  std::vector<NcAttr> attrs;
  NcType type;
  std::vector<char> data; // Big-endian values
};

NcAttr textAttr(const std::string& n, const std::string& t) {
  return {n, NC_CHAR, t, {}};
}
NcAttr numAttr(const std::string& n, NcType ty, std::vector<double> v) {
  return {n, ty, "", std::move(v)};
}

void ncPut32(std::vector<char>& b, uint32_t v) { putBE(b, &v, 4); }
void ncPut64(std::vector<char>& b, uint64_t v) { putBE(b, &v, 8); }
void ncPad(std::vector<char>& b) {
  while (b.size() % 4)
    b.push_back(0);
}
void ncName(std::vector<char>& b, const std::string& s) {
  ncPut32(b, (uint32_t)s.size());
  b.insert(b.end(), s.begin(), s.end());
  ncPad(b);
}
void ncAttrs(std::vector<char>& b, const std::vector<NcAttr>& attrs) {
  if (attrs.empty()) {
    ncPut32(b, 0);
    ncPut32(b, 0);
    return;
  }
  ncPut32(b, 0x0C); // NC_ATTRIBUTE
  ncPut32(b, (uint32_t)attrs.size());
  for (const auto& a : attrs) {
    ncName(b, a.name);
    ncPut32(b, a.type);
    if (a.type == NC_CHAR) {
      ncPut32(b, (uint32_t)a.text.size());
      b.insert(b.end(), a.text.begin(), a.text.end());
    }
    else {
      ncPut32(b, (uint32_t)a.values.size());
      for (double v : a.values) {
        if (a.type == NC_FLOAT) {
          float f = (float)v;
          putBE(b, &f, 4);
        }
        else
          putBE(b, &v, 8);
      }
    }
    ncPad(b);
  }
}

bool writeNetcdf(const std::string& path,
  const std::vector<std::pair<std::string, int>>& dims,
  const std::vector<NcAttr>& gattrs, std::vector<NcVar>& vars,
  std::string& err) {
  auto header = [&](const std::vector<uint64_t>& begins) {
    std::vector<char> b = {'C', 'D', 'F', 2};
    ncPut32(b, 0); // numrecs (no record variables)
    ncPut32(b, 0x0A); // NC_DIMENSION
    ncPut32(b, (uint32_t)dims.size());
    for (const auto& d : dims) {
      ncName(b, d.first);
      ncPut32(b, (uint32_t)d.second);
    }
    ncAttrs(b, gattrs);
    ncPut32(b, 0x0B); // NC_VARIABLE
    ncPut32(b, (uint32_t)vars.size());
    for (size_t i = 0; i < vars.size(); i++) {
      const NcVar& v = vars[i];
      ncName(b, v.name);
      ncPut32(b, (uint32_t)v.dims.size());
      for (int d : v.dims)
        ncPut32(b, (uint32_t)d);
      ncAttrs(b, v.attrs);
      ncPut32(b, v.type);
      ncPut32(b, (uint32_t)v.data.size()); // vsize (multiple of 4)
      ncPut64(b, begins[i]);
    }
    return b;
  };
  for (auto& v : vars) {
    if (v.data.size() >= 0xFFFFFFFCull) {
      err = "NetCDF variable '" + v.name + "' is too large (4 GB)";
      return false;
    }
    ncPad(v.data);
  }
  std::vector<uint64_t> begins(vars.size(), 0);
  uint64_t pos = header(begins).size();
  for (size_t i = 0; i < vars.size(); i++) {
    begins[i] = pos;
    pos += vars[i].data.size();
  }
  std::vector<char> b = header(begins);
  for (const auto& v : vars)
    b.insert(b.end(), v.data.begin(), v.data.end());
  return writeFile(path, "", b, "", err);
}

bool exportNetcdf(const ResultSteps& r, const std::string& path,
  std::string& err) {
  int nt = (int)r.time.size();
  NodeXY xy = nodeXY(r);
  std::vector<Grid> z = erodedSurfaces(r, nt - 1);
  enum { DX = 0, DY = 1, DT = 2 };
  std::vector<std::pair<std::string, int>> dims = {
    {"x", r.nx}, {"y", r.ny}, {"time", nt}};

  std::vector<NcAttr> g = {
    textAttr("Conventions", "CF-1.8"),
    textAttr("title", r.title),
    textAttr("source", "STDSA"),
    textAttr("comment", "x, y: distances along the grid axes from the grid "
      "origin; x_world, y_world: world coordinates. surface: surface at the "
      "end of each time step (step 0: bathymetry), as written; horizon: the "
      "same surface eroded by the later ones; thickness: final thickness of "
      "the layer deposited in the step. Other variables are the maps of the "
      "result file."),
    numAttr("cellside", NC_DOUBLE, {r.cellside}),
    numAttr("xorigin", NC_DOUBLE, {r.xorigin}),
    numAttr("yorigin", NC_DOUBLE, {r.yorigin}),
    numAttr("rotation", NC_DOUBLE, {r.rotation})};
  if (r.diameters.n_elem > 0) {
    std::vector<double> d(r.diameters.begin(), r.diameters.end());
    g.push_back(numAttr("sed_diameters", NC_FLOAT, d));
  }

  std::vector<NcVar> vars;
  auto vecVar = [&](const std::string& name, int dim,
    const std::vector<double>& v, std::vector<NcAttr> attrs) {
    NcVar var{name, {dim}, std::move(attrs), NC_DOUBLE, {}};
    for (double x : v)
      putBE(var.data, &x, 8);
    vars.push_back(std::move(var));
  };
  std::vector<double> xs(r.nx), ys(r.ny);
  for (int i = 0; i < r.nx; i++)
    xs[i] = i * r.cellside;
  for (int i = 0; i < r.ny; i++)
    ys[i] = i * r.cellside;
  vecVar("x", DX, xs, {textAttr("long_name", "distance along the grid "
    "rows from the grid origin"), textAttr("units", "m"),
    textAttr("axis", "X")});
  vecVar("y", DY, ys, {textAttr("long_name", "distance along the grid "
    "columns from the grid origin"), textAttr("units", "m"),
    textAttr("axis", "Y")});
  vecVar("time", DT, r.time, {textAttr("long_name", "time"),
    textAttr("units", "ka"), textAttr("axis", "T")});

  auto xyVar = [&](const std::string& name, const std::vector<double>& v,
    const std::string& longname) {
    NcVar var{name, {DY, DX}, {textAttr("long_name", longname),
      textAttr("units", "m")}, NC_DOUBLE, {}};
    for (double x : v)
      putBE(var.data, &x, 8);
    vars.push_back(std::move(var));
  };
  xyVar("x_world", xy.x, "x world coordinate (easting)");
  xyVar("y_world", xy.y, "y world coordinate (northing)");

  {
    NcVar var{"sealevel", {DT}, {textAttr("long_name", "sea level"),
      textAttr("units", "m")}, NC_FLOAT, {}};
    for (double s : r.sealevel) {
      float f = (float)s;
      putBE(var.data, &f, 4);
    }
    vars.push_back(std::move(var));
  }

  // Maps (time, y, x)
  auto mapVar = [&](const std::string& name, std::vector<NcAttr> attrs,
    auto value) {
    attrs.push_back(textAttr("coordinates", "x_world y_world"));
    attrs.push_back(numAttr("_FillValue", NC_FLOAT, {kNaN}));
    NcVar var{name, {DT, DY, DX}, std::move(attrs), NC_FLOAT, {}};
    var.data.reserve((size_t)nt * r.nx * r.ny * 4);
    for (int t = 0; t < nt; t++)
      for (int iy = 0; iy < r.ny; iy++)
        for (int ix = 0; ix < r.nx; ix++) {
          float f = value(t, ix, iy);
          putBE(var.data, &f, 4);
        }
    vars.push_back(std::move(var));
  };
  mapVar("surface", {textAttr("long_name", "surface at the end of the "
    "time step (step 0: bathymetry)"), textAttr("units", "m")},
    [&](int t, int ix, int iy) { return r.surface[t](ix, iy); });
  mapVar("horizon", {textAttr("long_name", "surface of the time step "
    "eroded by the later surfaces"), textAttr("units", "m")},
    [&](int t, int ix, int iy) { return z[t](ix, iy); });
  mapVar("thickness", {textAttr("long_name", "final thickness of the "
    "layer deposited in the time step"), textAttr("units", "m")},
    [&](int t, int ix, int iy) {
      return t == 0 ? 0.0F : z[t](ix, iy) - z[t - 1](ix, iy);
    });
  for (const auto& name : r.names) {
    mapVar(name, {textAttr("long_name", name + " of the result file")},
      [&](int t, int ix, int iy) {
        auto it = r.maps[t].find(name);
        return it == r.maps[t].end() ? kNaN : it->second(ix, iy);
      });
  }
  return writeNetcdf(path, dims, g, vars, err);
}

} // namespace

////////////////////////////////////////////////////////////////////////////////

bool readResultSteps(const std::string& path, ResultSteps& res,
  std::string& err) {
  res = ResultSteps();
  if (!std::filesystem::exists(path)) {
    err = "result file '" + path + "' not found";
    return false;
  }
  bool ok;
  GridReader reader(std::filesystem::path(path), ok);
  if (!ok) {
    err = "cannot read result file '" + path + "'";
    return false;
  }
  std::string key;
  GridData mod;
  std::vector<std::string> svals;
  while (reader.readNextKeyVal(key, mod, svals)) {
    if (key == "TITLE") {
      res.title.clear();
      for (const auto& s : svals)
        res.title += (res.title.empty() ? "" : " ") + s;
      continue;
    }
    if (key == "SED_DIAMETERS") {
      convert(mod, res.diameters);
      continue;
    }
    float val;
    if (key == "CELLSIDE" || key == "XORIGIN" || key == "YORIGIN" ||
        key == "ROTATION") {
      if (convert(mod, val))
        (key == "CELLSIDE" ? res.cellside : key == "XORIGIN" ? res.xorigin :
          key == "YORIGIN" ? res.yorigin : res.rotation) = val;
      continue;
    }
    if (key == "TIME") {
      if (!convert(mod, val)) {
        err = "bad TIME in '" + path + "'";
        return false;
      }
      res.time.push_back(val);
      res.sealevel.push_back(0.0);
      res.surface.emplace_back();
      res.maps.emplace_back();
      continue;
    }
    if (res.time.empty())
      continue; // Before the first step (N_REALIZATIONS, ...)
    if (key == "HORIZON_SHIFT" || key == "HORIZON_DX" ||
        key == "HORIZON_DY") {
      std::vector<Grid>& out = key == "HORIZON_SHIFT" ? res.shift :
        key == "HORIZON_DX" ? res.dx : res.dy;
      Volume v;
      if (convert(mod, v)) {
        out.clear();
        for (size_t k = 0; k < v.n_slices; k++)
          out.push_back(v.slice(k));
      }
      continue;
    }
    if (key == "NET_BODY") { // [[facies]]: body rank per step, at the end
      Volume v;
      if (convert(mod, v)) {
        res.net_body.clear();
        for (size_t k = 0; k < v.n_slices; k++)
          res.net_body.push_back(v.slice(k));
      }
      continue;
    }
    if (key == "SEALEVEL") {
      if (convert(mod, val))
        res.sealevel.back() = val;
      continue;
    }
    Grid grid;
    if (mod.empty() || !convert(mod, grid) || grid.n_elem < 1)
      continue;
    if (key == kSurfaceKeyword) {
      if (res.nx == 0) {
        res.nx = (int)grid.n_rows;
        res.ny = (int)grid.n_cols;
      }
      res.surface.back() = grid;
      continue;
    }
    res.maps.back()[key] = grid;
    if (std::find(res.names.begin(), res.names.end(), key) == res.names.end())
      res.names.push_back(key);
  }

  if (res.time.empty()) {
    err = "'" + path + "' is not a STDSA result (no TIME)";
    return false;
  }
  for (size_t t = 0; t < res.time.size(); t++) {
    const Grid& s = res.surface[t];
    if (s.n_elem == 0) {
      err = "'" + path + "': no surface at TIME = " + fmt(res.time[t]);
      return false;
    }
    if ((int)s.n_rows != res.nx || (int)s.n_cols != res.ny) {
      err = "'" + path + "': the surface at TIME = " + fmt(res.time[t]) +
        " has another size than the bathymetry";
      return false;
    }
  }
  // Keep the maps with the size of the surfaces
  std::vector<std::string> names;
  for (const auto& name : res.names) {
    bool keep = true;
    for (const auto& m : res.maps) {
      auto it = m.find(name);
      if (it != m.end() && ((int)it->second.n_rows != res.nx ||
          (int)it->second.n_cols != res.ny))
        keep = false;
    }
    if (keep)
      names.push_back(name);
    else
      for (auto& m : res.maps)
        m.erase(name);
  }
  res.names = names;
  return true;
}

std::vector<Grid> resultHorizons(const ResultSteps& res, int last) {
  return erodedSurfaces(res, last);
}

Grid resultLayerMap(const ResultSteps& res, const std::string& name, int L,
  int last) {
  const auto& m = res.maps[L];
  auto it = m.find(name);
  if (it == m.end())
    return Grid();
  bool lateral = (int)res.dx.size() > last && (int)res.dy.size() > last;
  if (lateral && L > 0)
    return movedLayer(res, it->second, L, last);
  return it->second;
}

void resultWorldXY(const ResultSteps& res, double gx, double gy, double& x,
  double& y) {
  const double pi = 3.14159265358979323846;
  double rot = -res.rotation * pi / 180.0; // Clockwise rotation
  double c = dm::cos(rot);
  double s = dm::sin(rot);
  x = (gx * c - gy * s) * res.cellside + res.xorigin;
  y = (gx * s + gy * c) * res.cellside + res.yorigin;
}

bool isExportPath(const std::string& path) {
  std::string e = extensionOf(path);
  return e == ".pvd" || e == ".vts" || e == ".nc" || e == ".grdecl" ||
    e == ".zmap" || e == ".cps" || e == ".csv" || e == ".xyz";
}

bool exportResult(const ResultSteps& res, const std::string& outpath,
  int every, std::string& err, const ExportOptions& opt) {
  std::string e = extensionOf(outpath);
  if (e == ".pvd")
    return exportPvd(res, outpath, every, err);
  if (e == ".vts")
    return exportVts(res, outpath, err);
  if (e == ".nc")
    return exportNetcdf(res, outpath, err);
  if (e == ".grdecl")
    return exportGrdecl(res, outpath, opt, err);
  if (e == ".zmap" || e == ".cps")
    return exportHorizonGrids(res, outpath, err);
  if (e == ".csv")
    return exportCsv(res, outpath, opt, err);
  if (e == ".xyz")
    return exportXyz(res, outpath, err);
  err = "export file '" + outpath + "' must end in " + kExportNames;
  return false;
}

bool exportResultFile(const std::string& inpath, const std::string& outpath,
  int every, std::string& err, const ExportOptions& opt) {
  if (!isExportPath(outpath)) {
    err = "export file '" + outpath + "' must end in " + kExportNames;
    return false;
  }
  ResultSteps res;
  if (!readResultSteps(inpath, res, err))
    return false;
  return exportResult(res, outpath, every, err, opt);
}

} // namespace stdsa

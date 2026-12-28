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
    Export of the final state of a STDSA result to reservoir and mapping
    formats: Eclipse corner-point grid (.grdecl), ZMAP+ (.zmap) and CPS-3
    (.cps) horizon grids, a table of the layers (.csv) and the horizons as
    points (.xyz)

    Layers and horizons are those of the end of the run: horizon k is the
    surface written at the end of step k (k = 0: the bathymetry), eroded by
    the later surfaces and lowered by compaction; layer L lies between
    horizons L - 1 and L and holds the deposit of step L. Depths in the
    corner-point grid are below elevation 0, positive down.
\*---------------------------------------------------------------------------*/

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <filesystem>
#include <fstream>
#include <sstream>

#include "result_export.h"

namespace stdsa {

namespace {

const double kMinActive = 0.01; // Thinnest active cell (m)
const double kNull = 1.0e30; // Null value of ZMAP+ and CPS-3

std::string num(const char* f, double v) {
  char buf[48];
  std::snprintf(buf, sizeof buf, f, v);
  return buf;
}

bool openOut(const std::string& path, std::ofstream& f, std::string& err) {
  std::filesystem::path p(path);
  if (p.has_parent_path()) {
    std::error_code ec;
    std::filesystem::create_directories(p.parent_path(), ec);
  }
  f.open(path, std::ios::binary);
  if (!f) {
    err = "cannot write '" + path + "'";
    return false;
  }
  return true;
}

bool closeOut(const std::string& path, std::ofstream& f, std::string& err) {
  f.close();
  if (!f) {
    err = "cannot write '" + path + "'";
    return false;
  }
  return true;
}

/// One keyword of a GRDECL file: values written six to a line, runs of
/// equal values as n*value
void keyword(std::ostream& o, const std::string& name,
  const std::vector<std::string>& v) {
  o << name << "\n";
  int on_line = 0;
  for (size_t i = 0; i < v.size();) {
    size_t j = i + 1;
    while (j < v.size() && v[j] == v[i])
      j++;
    if (j - i > 1)
      o << " " << j - i << "*" << v[i];
    else
      o << " " << v[i];
    if (++on_line == 6) {
      o << "\n";
      on_line = 0;
    }
    i = j;
  }
  if (on_line > 0)
    o << "\n";
  o << "/\n\n";
}

int numSedMaps(const ResultSteps& r) {
  int n = 0;
  while (std::find(r.names.begin(), r.names.end(),
    "SED" + std::to_string(n + 1)) != r.names.end())
    n++;
  return n;
}

/// Mean porosity of a layer from depth d1 to d2 below the final surface:
/// the fraction-weighted mean of phi0 exp(-z / c) over the layer
double layerPorosity(const ExportOptions& opt, const std::vector<double>& f,
  double d1, double d2) {
  double sum = 0, phi = 0;
  for (size_t i = 0; i < f.size(); i++) {
    if (!(f[i] > 0))
      continue;
    double p0 = opt.porosity(i);
    double p = p0;
    if (!opt.decay.empty()) {
      double c = opt.decay(i);
      double a = std::max(d1, 0.0), b = std::max(d2, 0.0);
      if (b - a > 1e-6)
        p = p0 * c / (b - a) * (std::exp(-a / c) - std::exp(-b / c));
      else
        p = p0 * std::exp(-a / c);
    }
    phi += f[i] * p;
    sum += f[i];
  }
  return sum > 0 ? phi / sum : 0.0;
}

/// Values of the layers at the nodes: the final horizons and every map of
/// every layer, as the layers lie at the end of the run
struct Layers {
  int nx = 0, ny = 0, nz = 0; // nz layers (steps 1..nz)
  std::vector<Grid> z; // Horizons 0..nz
  int nsed = 0;
  std::vector<std::vector<Grid>> sed; // [is][L]
  bool porosity = false;
  std::vector<Grid> poro; // [L]

  Layers(const ResultSteps& r, const ExportOptions& opt) {
    nx = r.nx;
    ny = r.ny;
    int last = (int)r.time.size() - 1;
    nz = last;
    z = resultHorizons(r, last);
    nsed = numSedMaps(r);
    sed.resize(nsed);
    for (int is = 0; is < nsed; is++) {
      sed[is].resize(nz + 1);
      for (int L = 1; L <= nz; L++)
        sed[is][L] = resultLayerMap(r, "SED" + std::to_string(is + 1), L,
          last);
    }
    porosity = nsed > 0 && (int)opt.porosity.n_elem == nsed &&
      (opt.decay.empty() || (int)opt.decay.n_elem == nsed);
    if (!porosity)
      return;
    poro.assign(nz + 1, Grid());
    std::vector<double> f(nsed);
    for (int L = 1; L <= nz; L++) {
      poro[L].set_size(nx, ny);
      for (int iy = 0; iy < ny; iy++)
        for (int ix = 0; ix < nx; ix++) {
          for (int is = 0; is < nsed; is++) {
            const Grid& g = sed[is][L];
            f[is] = g.empty() ? 0.0 : (double)g(ix, iy);
          }
          double top = z[nz](ix, iy);
          poro[L](ix, iy) = (double)layerPorosity(opt, f,
            top - z[L](ix, iy), top - z[L - 1](ix, iy));
        }
    }
  }
  double thickness(int L, int ix, int iy) const {
    return (double)z[L](ix, iy) - z[L - 1](ix, iy);
  }
};

/// File name of horizon k in a folder of grids: <stem>_0003.<ext>
std::string horizonName(const std::string& stem, int k, int nk,
  const std::string& ext) {
  int width = std::max(4, (int)std::to_string(nk - 1).size());
  std::string n = std::to_string(k);
  return stem + "_" + std::string(width - n.size(), '0') + n + ext;
}

bool writeZmap(const ResultSteps& r, const Grid& g, const std::string& name,
  const std::string& what, const std::string& path, std::string& err) {
  std::ofstream f;
  if (!openOut(path, f, err))
    return false;
  double xmax = r.xorigin + (r.nx - 1) * r.cellside;
  double ymax = r.yorigin + (r.ny - 1) * r.cellside;
  f << "! " << r.title << "\n! " << what << "\n";
  f << "@" << name << " HEADER, GRID, 5\n";
  f << "15, 1.0E+30, , 4, 1\n";
  f << r.ny << ", " << r.nx << ", " << num("%.4f", r.xorigin) << ", " <<
    num("%.4f", xmax) << ", " << num("%.4f", r.yorigin) << ", " <<
    num("%.4f", ymax) << "\n";
  f << "0.0, 0.0, 0.0\n@\n";
  // Column by column from the west, each from the north down
  for (int ix = 0; ix < r.nx; ix++) {
    int on_line = 0;
    for (int iy = r.ny - 1; iy >= 0; iy--) {
      double v = g(ix, iy);
      f << num("%15.4f", std::isfinite(v) ? v : kNull);
      if (++on_line == 5) {
        f << "\n";
        on_line = 0;
      }
    }
    if (on_line > 0)
      f << "\n";
  }
  return closeOut(path, f, err);
}

bool writeCps(const ResultSteps& r, const Grid& g, const std::string& name,
  const std::string& path, std::string& err) {
  std::ofstream f;
  if (!openOut(path, f, err))
    return false;
  double xmax = r.xorigin + (r.nx - 1) * r.cellside;
  double ymax = r.yorigin + (r.ny - 1) * r.cellside;
  double zmin = kNull, zmax = -kNull;
  for (double v : g)
    if (std::isfinite(v)) {
      zmin = std::min(zmin, (double)v);
      zmax = std::max(zmax, (double)v);
    }
  if (zmin > zmax)
    zmin = zmax = 0;
  f << "FSASCI 0 1 COMPUTED 0 1.0E+30\nFSATTR 0 0\n";
  f << "FSLIMI " << num("%.4f", r.xorigin) << " " << num("%.4f", xmax) <<
    " " << num("%.4f", r.yorigin) << " " << num("%.4f", ymax) << " " <<
    num("%.4f", zmin) << " " << num("%.4f", zmax) << "\n";
  f << "FSNROW " << r.ny << " " << r.nx << "\n";
  f << "FSXINC " << num("%.4f", r.cellside) << " " <<
    num("%.4f", r.cellside) << "\n";
  f << "->" << name << "\n";
  // Row by row from the north, each from the west
  for (int iy = r.ny - 1; iy >= 0; iy--) {
    int on_line = 0;
    for (int ix = 0; ix < r.nx; ix++) {
      double v = g(ix, iy);
      f << num(" %.4f", std::isfinite(v) ? v : kNull);
      if (++on_line == 5) {
        f << "\n";
        on_line = 0;
      }
    }
    if (on_line > 0)
      f << "\n";
  }
  return closeOut(path, f, err);
}

std::string lowerExt(const std::string& path) {
  std::string e = std::filesystem::path(path).extension().string();
  for (char& c : e)
    c = (char)std::tolower((unsigned char)c);
  return e;
}

} // namespace

////////////////////////////////////////////////////////////////////////////////
// Eclipse corner-point grid

bool exportGrdecl(const ResultSteps& r, const std::string& path,
  const ExportOptions& opt, std::string& err) {
  int last = (int)r.time.size() - 1;
  if (last < 1) {
    err = "'" + path + "': the result has no step (no layer to export)";
    return false;
  }
  Layers ly(r, opt);
  int nx = r.nx, ny = r.ny, nz = ly.nz;

  // Corner depths of every horizon: the mean of the horizon at the (up to
  // four) nodes around the corner, below elevation 0
  int cx = nx + 1, cy = ny + 1;
  std::vector<std::vector<double>> corner(nz + 1,
    std::vector<double>((size_t)cx * cy));
  for (int k = 0; k <= nz; k++)
    for (int j = 0; j < cy; j++)
      for (int i = 0; i < cx; i++) {
        double sum = 0;
        int n = 0;
        for (int iy = std::max(j - 1, 0); iy <= std::min(j, ny - 1); iy++)
          for (int ix = std::max(i - 1, 0); ix <= std::min(i, nx - 1); ix++) {
            sum += ly.z[k](ix, iy);
            n++;
          }
        corner[k][(size_t)i + (size_t)cx * j] = -sum / n;
      }

  std::ofstream f;
  if (!openOut(path, f, err))
    return false;
  f << "-- " << r.title << "\n";
  f << "-- STDSA corner-point grid of the final state: " << nx << " x " <<
    ny << " cells (one per grid node, I west-east along the grid rows, J\n"
    "-- south-north), " << nz << " layers (one per step; K = 1 the last "
    "step, at the top);\n-- cell side " << num("%g", r.cellside) <<
    " m; depths in m below elevation 0 (positive down)\n";
  int nsed = ly.nsed;
  for (int is = 0; is < nsed; is++)
    f << "-- SED" << is + 1 << ": fraction of grain class " << is + 1 <<
      (is < (int)r.diameters.n_elem ? " (" + num("%g", r.diameters(is)) +
      " mm)" : "") << " in the deposit of the step\n";
  std::vector<std::string> prov;
  for (const auto& n : r.names)
    if (n.rfind("PROV_", 0) == 0)
      prov.push_back(n);
  for (size_t p = 0; p < prov.size(); p++)
    f << "-- PROV" << p + 1 << ": " << prov[p] << "\n";
  f << "\nMAPUNITS\n METRES /\n\nGRIDUNIT\n METRES /\n\n";
  f << "SPECGRID\n " << nx << " " << ny << " " << nz << " 1 F /\n\n";

  // Pillars: vertical lines at the cell corners from the top horizon to
  // the base
  std::vector<std::string> v;
  v.reserve((size_t)cx * cy * 6);
  for (int j = 0; j < cy; j++)
    for (int i = 0; i < cx; i++) {
      double x, y;
      resultWorldXY(r, i - 0.5, j - 0.5, x, y);
      size_t c = (size_t)i + (size_t)cx * j;
      double top = corner[nz][c], base = corner[0][c];
      if (base - top < 1.0)
        base = top + 1.0;
      std::string sx = num("%.3f", x), sy = num("%.3f", y);
      v.push_back(sx);
      v.push_back(sy);
      v.push_back(num("%.3f", top));
      v.push_back(sx);
      v.push_back(sy);
      v.push_back(num("%.3f", base));
    }
  keyword(f, "COORD", v);

  // Corner depths: per layer from the top, the top face then the base
  // face; per face row by row, each row the near then the far corners,
  // two per cell
  v.clear();
  v.reserve((size_t)8 * nx * ny * nz);
  for (int K = 1; K <= nz; K++) {
    int L = nz - K + 1;
    for (int face = 0; face < 2; face++) {
      const std::vector<double>& h = corner[face == 0 ? L : L - 1];
      for (int J = 0; J < ny; J++)
        for (int side = 0; side < 2; side++)
          for (int I = 0; I < nx; I++)
            for (int e = 0; e < 2; e++)
              v.push_back(num("%.3f",
                h[(size_t)(I + e) + (size_t)cx * (J + side)]));
    }
  }
  keyword(f, "ZCORN", v);

  // Cell values: K from the top, then J, then I
  auto cells = [&](auto value) {
    std::vector<std::string> out;
    out.reserve((size_t)nx * ny * nz);
    for (int K = 1; K <= nz; K++) {
      int L = nz - K + 1;
      for (int J = 0; J < ny; J++)
        for (int I = 0; I < nx; I++)
          out.push_back(ly.thickness(L, I, J) >= kMinActive ?
            value(L, I, J) : std::string("0"));
    }
    return out;
  };
  auto finite = [](const char* fmt, double x) {
    return std::isfinite(x) ? num(fmt, x) : std::string("0");
  };
  keyword(f, "ACTNUM", cells([](int, int, int) { return std::string("1"); }));
  if (ly.porosity)
    keyword(f, "PORO", cells([&](int L, int I, int J) {
      return finite("%.4f", ly.poro[L](I, J));
    }));
  std::vector<Grid> mp(nz + 1);
  auto mapOf = [&](const std::string& name) {
    for (int L = 1; L <= nz; L++)
      mp[L] = resultLayerMap(r, name, L, last);
  };
  auto mapValue = [&](const char* fmt) {
    return [&, fmt](int L, int I, int J) {
      return mp[L].empty() ? std::string("0") : finite(fmt, mp[L](I, J));
    };
  };
  for (int is = 0; is < nsed; is++) {
    mapOf("SED" + std::to_string(is + 1));
    keyword(f, "SED" + std::to_string(is + 1), cells(mapValue("%.4f")));
  }
  if (nsed > 0) {
    bool hasDiam = (int)r.diameters.n_elem >= nsed;
    std::vector<std::string> dom, diam;
    for (int K = 1; K <= nz; K++) {
      int L = nz - K + 1;
      for (int J = 0; J < ny; J++)
        for (int I = 0; I < nx; I++) {
          if (ly.thickness(L, I, J) < kMinActive) {
            dom.push_back("0");
            diam.push_back("0");
            continue;
          }
          double best = 0, sum = 0, sumd = 0;
          int d = 0;
          for (int is = 0; is < nsed; is++) {
            const Grid& g = ly.sed[is][L];
            double x = g.empty() ? 0.0 : (double)g(I, J);
            if (!std::isfinite(x))
              continue;
            if (x > best) {
              best = x;
              d = is + 1;
            }
            sum += x;
            if (hasDiam)
              sumd += x * r.diameters(is);
          }
          dom.push_back(std::to_string(d));
          diam.push_back(sum > 0 ? num("%.4f", sumd / sum) : "0");
        }
    }
    keyword(f, "DOMSED", dom);
    if (hasDiam)
      keyword(f, "MEANDIAM", diam);
  }
  keyword(f, "DEPTIME", cells([&](int L, int, int) {
    return num("%.7g", r.time[L]);
  }));
  keyword(f, "LAYER", cells([](int L, int, int) {
    return std::to_string(L);
  }));
  if (std::find(r.names.begin(), r.names.end(), "FACIES") != r.names.end()) {
    mapOf("FACIES");
    keyword(f, "FACIES", cells(mapValue("%.0f")));
  }
  const int older = nz - (int)r.net_body.size(); // Layers of the result
                                                 // continued from: no body
  if (!r.net_body.empty() && older >= 0) {
    // Written at the end of the run: already where the layers lie
    for (int L = 1; L <= nz; L++)
      if (L > older)
        mp[L] = r.net_body[L - 1 - older];
      else
        mp[L].zeros(size(r.net_body[0]));
    keyword(f, "NTG", cells([&](int L, int I, int J) {
      return mp[L](I, J) > 0 ? std::string("1") : std::string("0");
    }));
    keyword(f, "NETBODY", cells(mapValue("%.0f")));
  }
  for (size_t p = 0; p < prov.size(); p++) {
    mapOf(prov[p]);
    keyword(f, "PROV" + std::to_string(p + 1), cells(mapValue("%.4f")));
  }
  return closeOut(path, f, err);
}

////////////////////////////////////////////////////////////////////////////////
// ZMAP+ and CPS-3 grids of the horizons

bool exportHorizonGrids(const ResultSteps& r, const std::string& path,
  std::string& err) {
  if (r.rotation != 0) {
    err = "'" + path + "': ZMAP+ and CPS-3 grids cannot be rotated (the "
      "grid has ROTATION " + num("%g", r.rotation) + "); export .xyz or "
      ".csv instead";
    return false;
  }
  std::string ext = lowerExt(path);
  bool zmap = ext == ".zmap";
  int last = (int)r.time.size() - 1;
  std::vector<Grid> z = resultHorizons(r, last);
  std::filesystem::path p(path);
  std::string stem = p.stem().string();
  std::filesystem::path dir = p.parent_path() /
    (stem + (zmap ? "_zmap" : "_cps"));
  auto one = [&](int k, const std::string& file) {
    std::string name = "HORIZON_" + std::to_string(k);
    std::string what = "horizon " + std::to_string(k) + (k == 0 ?
      " (bathymetry)" : " (top of the deposit of step " + std::to_string(k) +
      ")") + ", time " + num("%.7g", r.time[k]) + " ka, elevation (m) at "
      "the end of the run";
    return zmap ? writeZmap(r, z[k], name, what, file, err) :
      writeCps(r, z[k], name, file, err);
  };
  if (!one(last, path))
    return false;
  for (int k = 0; k <= last; k++)
    if (!one(k, (dir / horizonName(stem, k, last + 1, ext)).string()))
      return false;
  return true;
}

////////////////////////////////////////////////////////////////////////////////
// Table of the layers and points of the horizons

bool exportCsv(const ResultSteps& r, const std::string& path,
  const ExportOptions& opt, std::string& err) {
  int last = (int)r.time.size() - 1;
  if (last < 1) {
    err = "'" + path + "': the result has no step (no layer to export)";
    return false;
  }
  Layers ly(r, opt);
  std::ofstream f;
  if (!openOut(path, f, err))
    return false;
  f << "ix,iy,x,y,layer,time_ka,top,base,thickness";
  if (ly.porosity)
    f << ",porosity";
  for (const auto& n : r.names)
    f << "," << n;
  const int older = ly.nz - (int)r.net_body.size();
  bool body = !r.net_body.empty() && older >= 0;
  if (body)
    f << ",NET_BODY";
  f << "\n";
  std::vector<Grid> maps(r.names.size());
  for (int L = 1; L <= ly.nz; L++) {
    for (size_t m = 0; m < r.names.size(); m++)
      maps[m] = resultLayerMap(r, r.names[m], L, last);
    for (int iy = 0; iy < r.ny; iy++)
      for (int ix = 0; ix < r.nx; ix++) {
        double x, y;
        resultWorldXY(r, ix, iy, x, y);
        double top = ly.z[L](ix, iy), base = ly.z[L - 1](ix, iy);
        f << ix << "," << iy << "," << num("%.3f", x) << "," <<
          num("%.3f", y) << "," << L << "," << num("%.7g", r.time[L]) <<
          "," << num("%.4f", top) << "," << num("%.4f", base) << "," <<
          num("%.4f", top - base);
        if (ly.porosity)
          f << "," << num("%.4f", ly.poro[L](ix, iy));
        for (size_t m = 0; m < maps.size(); m++) {
          f << ",";
          if (!maps[m].empty() && std::isfinite(maps[m](ix, iy)))
            f << num("%.7g", maps[m](ix, iy));
        }
        if (body)
          f << "," << num("%.0f", L > older ?
            r.net_body[L - 1 - older](ix, iy) : 0.0);
        f << "\n";
      }
  }
  return closeOut(path, f, err);
}

bool exportXyz(const ResultSteps& r, const std::string& path,
  std::string& err) {
  int last = (int)r.time.size() - 1;
  std::vector<Grid> z = resultHorizons(r, last);
  std::ofstream f;
  if (!openOut(path, f, err))
    return false;
  for (int k = 0; k <= last; k++)
    for (int iy = 0; iy < r.ny; iy++)
      for (int ix = 0; ix < r.nx; ix++) {
        double x, y;
        resultWorldXY(r, ix, iy, x, y);
        f << num("%.3f", x) << " " << num("%.3f", y) << " " <<
          num("%.4f", z[k](ix, iy)) << " " << k << "\n";
      }
  return closeOut(path, f, err);
}

} // namespace stdsa

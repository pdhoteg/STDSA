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
    Run files (.toml) and map files (.grid, .gridb)
\*---------------------------------------------------------------------------*/

#include "run_file.h"
#include "../model/checkpoint.h"
#include "grid_file.h"
#include "result_export.h"
#include "surface_names.h"
#include "surface_import.h"
#include "toml.h"
#include "../core/grid_checks.h"
#include "../core/number_text.h"
#include "../model/model_input.h"
#include "../processes/wave_settings.h"

#include <cctype>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <functional>
#include <set>
#include <sstream>

namespace stdsa {

using toml::Value;

bool hasExtension(const std::string& path, const std::string& ext) {
  std::string e = std::filesystem::path(path).extension().string();
  for (auto& c : e)
    c = (char)std::tolower((unsigned char)c);
  return e == ext;
}

bool isGridPath(const std::string& path) {
  return hasExtension(path, ".grid") || hasExtension(path, ".gridb");
}

std::string runFolder(const std::string& runfile) {
  const char* env = std::getenv("STDSA_RUN_RELATIVE");
  if (!env || !*env)
    return "";
  std::filesystem::path dir = std::filesystem::path(runfile).parent_path();
  if (dir.empty())
    dir = ".";
  std::error_code ec;
  return std::filesystem::canonical(dir, ec).string();
}

std::string runPath(const std::string& p, const std::string& dir) {
  namespace fs = std::filesystem;
  if (p.empty()) return p;
  // An absolute path takes the place of the folder; without a folder the path
  // stays relative to where the program runs
  return (fs::path(dir) / p).lexically_normal().string();
}

namespace {

/// A number of the run file
double toNumber(const std::string& text) {
  return std::strtod(text.c_str(), nullptr);
}

bool sameNumber(const std::string& a, const std::string& b) {
  return std::strtof(a.c_str(), nullptr) == std::strtof(b.c_str(), nullptr);
}

std::string trim(const std::string& s) {
  size_t a = s.find_first_not_of(" \t\r");
  if (a == std::string::npos)
    return "";
  size_t b = s.find_last_not_of(" \t\r");
  return s.substr(a, b - a + 1);
}

std::string lower(std::string s) {
  for (auto& c : s)
    c = (char)std::tolower((unsigned char)c);
  return s;
}

using Names = std::vector<std::pair<const char*, double>>;
const Names kFaultTypes = {{"normal", 1}, {"reverse", 2}, {"dextral", 3},
  {"sinistral", 4}, {"rake", 5}};
const Names kFaultTapers = {{"elliptical", 1}, {"bell", 2}, {"none", 3}};
const Names kFaultProfiles = {{"decay", 1}, {"inclined_shear", 2},
  {"trishear", 3}, {"elastic", 4}, {"fault_bend", 5},
  {"detachment_fold", 6}};
const Names kSequenceRules = {{"slip", 1}, {"taper", 2}};

/// Geometry keys of [grid] and of map headers, with their defaults
struct GeomKey {
  const char* key;
  const char* header;
  const char* defval;
};
const std::vector<GeomKey> kGeomKeys = {
  {"cellside", "CELLSIDE", "100"}, {"xorigin", "XORIGIN", "0"},
  {"yorigin", "YORIGIN", "0"}, {"rotation", "ROTATION", "0"},
  {"nx", "NX", ""}, {"ny", "NY", ""}};

/// Reads the tables of a run file into ModelInput
class RunReader {
public:
  RunReader(const std::string& dir, ModelInput& in) : dir_(dir), in_(in) {}

  std::string err;

  bool read(Value root);

private:
  std::string dir_;
  ModelInput& in_;
  // Model grid: header name -> value text, and where it was set
  std::map<std::string, std::string> geom_;
  std::map<std::string, std::string> geomFrom_;

  bool fail(const Value& v, const std::string& msg) {
    err = v.where() + ": " + msg;
    return false;
  }
  bool fail(const std::string& msg) {
    err = msg;
    return false;
  }
  std::string path(const std::string& p) const {
    std::filesystem::path path(p);
    if (path.is_absolute() || dir_.empty())
      return p;
    return (std::filesystem::path(dir_) / path).string();
  }

  // Tables -----------------------------------------------------------------

  bool checkKeys(const Value& tab, const std::string& tname,
      const std::set<std::string>& known) {
    for (const auto& f : tab.fields)
      if (!known.count(f.first))
        return fail(f.second, "unknown key '" + f.first + "'" +
          (tname.empty() ? "" : " in [" + tname + "]"));
    return true;
  }

  // Merge the keys of include = "file.toml" (or a list of files) into tab;
  // keys already in tab win
  bool mergeIncludes(Value& tab, int depth = 0) {
    Value* inc = tab.find("include");
    if (!inc)
      return true;
    std::vector<Value> files;
    if (inc->isString())
      files.push_back(*inc);
    else if (inc->isArray())
      files = inc->items;
    else
      return fail(*inc, "include must be a file name or a list of names");
    for (size_t i = 0; i < tab.fields.size(); i++)
      if (tab.fields[i].first == "include") {
        tab.fields.erase(tab.fields.begin() + i);
        break;
      }
    for (const auto& f : files) {
      if (!f.isString())
        return fail(f, "include must list file names");
      Value sub;
      std::string e;
      if (!toml::parseFile(path(f.text), sub, e))
        return fail(f, e);
      if (depth >= 20)
        return fail(f, "include: '" + f.text + "' includes itself, or more "
          "than 20 files include each other");
      if (!mergeIncludes(sub, depth + 1))
        return false;
      for (const auto& sf : sub.fields)
        if (!tab.find(sf.first))
          tab.fields.push_back(sf);
    }
    return true;
  }

  // A single table [name], includes merged, keys checked
  bool single(const Value& v, const std::string& name,
      const std::set<std::string>& keys, Value& tab) {
    if (!v.isTable() || v.tableArray)
      return fail(v, name + " must be one table [" + name + "]");
    tab = v;
    return mergeIncludes(tab) && checkKeys(tab, name, keys);
  }

  // Values -----------------------------------------------------------------

  bool number(const Value& v, const std::string& what, double& out) {
    if (!v.isNumber())
      return fail(v, what + " must be a number, not " + v.kindName());
    out = toNumber(v.text);
    return true;
  }

  bool text(const Value& v, const std::string& what, std::string& out) {
    if (!v.isString())
      return fail(v, what + " must be a string");
    out = v.text;
    return true;
  }

  bool flag(const Value& v, const std::string& what, double& out) {
    if (!v.isBool())
      return fail(v, what + " must be true or false");
    out = v.text == "true" ? 1.0 : 0.0;
    return true;
  }

  bool choice(const Value& v, const std::string& what, const Names& names,
      double& out) {
    if (v.isNumber()) {
      out = toNumber(v.text);
      return true;
    }
    if (!v.isString())
      return fail(v, what + " must be a name or a number");
    std::string list;
    for (const auto& n : names) {
      if (lower(v.text) == n.first) {
        out = n.second;
        return true;
      }
      list += std::string(list.empty() ? "" : ", ") + n.first;
    }
    return fail(v, what + " must be one of: " + list);
  }

  bool vector(const Value& v, const std::string& what, Vec& out) {
    if (!v.isArray() || v.items.empty())
      return fail(v, what + " must be an array of numbers");
    out.set_size(v.items.size());
    for (size_t i = 0; i < v.items.size(); i++) {
      if (!v.items[i].isNumber())
        return fail(v.items[i], what + " must hold numbers only");
      out(i) = toNumber(v.items[i].text);
    }
    return true;
  }

  // Rows of numbers: [[a, b], [c, d]] or [a, b] (one row), as a Grid of
  // (column, row)
  bool rows(const Value& v, const std::string& what, Grid& out) {
    if (!v.isArray() || v.items.empty())
      return fail(v, what +
        " must be an array of rows, e.g. [[0, 1], [10, 2]]");
    std::vector<const Value*> rs;
    if (v.items.front().isArray())
      for (const auto& r : v.items)
        rs.push_back(&r);
    else
      rs.push_back(&v);
    size_t ncol = 0;
    for (const Value* r : rs) {
      if (!r->isArray() || r->items.empty())
        return fail(*r, what + ": every row must be an array of numbers");
      if (ncol == 0)
        ncol = r->items.size();
      else if (r->items.size() != ncol)
        return fail(*r, what + ": all rows must have the same length");
    }
    out.set_size(ncol, rs.size());
    for (size_t j = 0; j < rs.size(); j++)
      for (size_t i = 0; i < ncol; i++) {
        const Value& x = rs[j]->items[i];
        if (!x.isNumber())
          return fail(x, what + ": rows must hold numbers only");
        out(i, j) = toNumber(x.text);
      }
    return true;
  }

  // A table: rows, or { include = "file.toml" } holding one array
  bool table(const Value& v, const std::string& what, Grid& out) {
    if (!v.isTable())
      return rows(v, what, out);
    const Value* inc = v.find("include");
    if (!inc || v.fields.size() != 1 || !inc->isString())
      return fail(v, what + ": use rows [[...], ...] or "
        "{ include = \"file.toml\" }");
    Value sub;
    std::string e;
    if (!toml::parseFile(path(inc->text), sub, e))
      return fail(*inc, e);
    if (sub.fields.size() != 1 || !sub.fields.front().second.isArray())
      return fail(*inc, "'" + inc->text +
        "' must hold exactly one key with an array, e.g. curve = [[0, 1]]");
    return rows(sub.fields.front().second,
      what + " (from " + inc->text + ")", out);
  }

  // A table of at least mincols columns
  bool table(const Value& v, const std::string& what, size_t mincols,
      Grid& out) {
    if (!table(v, what, out))
      return false;
    if (out.n_rows < mincols)
      return fail(v, what + " needs " + std::to_string(mincols) +
        " or more values per row");
    return true;
  }

  // A fault trace: rows [x, y] (m, model coordinates) or a line of an
  // interpretation file in world coordinates: { file = "faults.csv",
  // name = "F1" } (name: the line's name or number; not needed when the
  // file holds one line)
  bool trace(const Value& v, Curve& out) {
    if (!v.isTable())
      return points(v, "trace", out);
    const Value* f = v.find("file");
    if (!checkKeys(v, "trace", {"file", "name"}) || !f || !f->isString())
      return fail(v, "trace must be rows [x, y] (m, model coordinates) or "
        "{ file = \"faults.csv\", name = \"F1\" } (world coordinates)");
    GridGeometry g;
    if (!placedGrid(v, "trace", false, g))
      return false;
    std::vector<Polyline> lines;
    std::string e;
    if (!readPolylines(path(f->text), lines, e))
      return fail(*f, e);
    std::string names;
    for (size_t i = 0; i < lines.size() && i < 20; i++)
      names += std::string(i ? ", " : "") + "\"" + lines[i].name + "\"";
    const Polyline* p = nullptr;
    const Value* n = v.find("name");
    if (n) {
      std::string want = n->text;
      for (const Polyline& l : lines)
        if (l.name == want && !p)
          p = &l;
      if (!p && n->isNumber()) {
        int k = std::atoi(want.c_str());
        if (k >= 1 && k <= (int)lines.size())
          p = &lines[k - 1];
      }
      if (!p)
        return fail(*n, "'" + f->text + "' has no line '" + want +
          "' (it has " + names + ")");
    }
    else if (lines.size() == 1)
      p = &lines[0];
    else
      return fail(v, "'" + f->text + "' holds " +
        std::to_string(lines.size()) + " lines: give name (" + names + ")");
    if (p->x.size() < 2)
      return fail(v, "line '" + p->name + "' of '" + f->text + "' has " +
        "fewer than 2 points");
    out.resize(p->x.size());
    for (size_t i = 0; i < p->x.size(); i++) {
      double gx, gy;
      g.gridXY(p->x[i], p->y[i], gx, gy);
      out[i] = Point((double)(gx * g.cellside), (double)(gy * g.cellside));
    }
    in_.import_notes.push_back("fault trace '" + p->name + "' from '" +
      f->text + "' (" + std::to_string(p->x.size()) + " points)");
    return true;
  }

  // Points: rows of (x, y)
  bool points(const Value& v, const std::string& what, Curve& out) {
    Grid t;
    if (!table(v, what, t))
      return false;
    if (t.n_rows != 2)
      return fail(v, what + " must have rows of two values (x, y)");
    out.resize(t.n_cols);
    for (size_t j = 0; j < t.n_cols; j++)
      out[j] = Point(t(0, j), t(1, j));
    return true;
  }

  // A curve: points with x in ascending order (two at the same x: a step)
  bool curve(const Value& v, const std::string& what, Curve& out,
      PiecewiseCurve& made) {
    std::string e;
    if (!points(v, what, out))
      return false;
    return PiecewiseCurve::make(out, made, e) || fail(v, what + ": " + e);
  }
  bool curve(const Value& v, const std::string& what, PiecewiseCurve& out) {
    Curve p;
    return curve(v, what, p, out);
  }
  bool curve(const Value& v, const std::string& what, Curve& out) {
    PiecewiseCurve made; // Only to check the points
    return curve(v, what, out, made);
  }

  // Maps -------------------------------------------------------------------

  // Compare the header of a map with the model grid; with adopt, take the
  // geometry the model grid does not have yet from the map
  bool checkMapHeader(const RunMap& m, bool adopt) {
    for (const auto& h : m.header) {
      if (h.first == "NX" || h.first == "NY")
        continue; // Checked against the values in readGridMap
      const std::string given = numberText(h.second);
      auto it = geom_.find(h.first);
      std::string have, from;
      if (it != geom_.end()) {
        have = it->second;
        from = geomFrom_[h.first];
      }
      else if (adopt) {
        geom_[h.first] = given;
        geomFrom_[h.first] = m.from;
        continue;
      }
      else {
        for (const auto& gk : kGeomKeys)
          if (h.first == gk.header)
            have = gk.defval;
        from = "the default";
      }
      if (!sameNumber(have, given))
        return fail(m.from + ": " + h.first + " = " + given +
          " differs from " + h.first + " = " + have + " (" + from + ")");
    }
    for (const char* k : {"NX", "NY"}) {
      int n = std::string(k) == "NX" ? (int)m.values.n_rows :
        (int)m.values.n_cols;
      auto it = geom_.find(k);
      if (it != geom_.end()) {
        if (toNumber(it->second) != n)
          return fail(m.from + ": the grid has " + k + " = " +
            std::to_string(n) + ", the model has " + k + " = " + it->second +
            " (" + geomFrom_[k] + ")");
      }
      else if (adopt) {
        geom_[k] = std::to_string(n);
        geomFrom_[k] = m.from;
      }
    }
    return true;
  }

  // Geometry of the model grid from the result of continue_from: maps are
  // checked against it, points and lines in world coordinates placed with
  // it. A result that cannot be read is reported when the run is set up
  void takeGeometry(const std::string& file) {
    GridFileReader reader;
    GridRecord record;
    std::string e;
    if (!reader.open(file, e))
      return;
    while (reader.next(record, e) == GridFileReader::Next::record) {
      const std::string key = canonicalKeyword(record.name());
      double val = 0;
      if (key == kSurfaceKeyword) {
        Grid g;
        if (record.grid(g, e)) {
          geom_["NX"] = std::to_string(g.n_rows);
          geom_["NY"] = std::to_string(g.n_cols);
          geomFrom_["NX"] = geomFrom_["NY"] = "the continue_from file";
        }
        return;
      }
      for (const auto& gk : kGeomKeys)
        if (key == gk.header && key != "NX" && key != "NY" &&
            record.number(val, e)) {
          geom_[key] = numberText(val);
          geomFrom_[key] = "the continue_from file";
        }
    }
  }

  // The model grid in world coordinates, for points and lines read from
  // interpretation files; with needsize also its number of nodes
  bool placedGrid(const Value& v, const std::string& what, bool needsize,
      GridGeometry& g) {
    const BathymetryImport& imp = in_.bathymetry_import;
    bool size = geom_.count("NX") && geom_.count("NY");
    if (!imp.file.empty() && (imp.fit_origin || (needsize && !size)))
      return fail(v, what + ": points and lines from a file need the grid "
        "placed first; the bathymetry is imported from points, so give "
        "xorigin, yorigin, nx and ny in [grid]");
    if (needsize && !size)
      return fail(v, what + ": points from a file need nx and ny (in "
        "[grid] or from a .grid bathymetry)");
    auto num = [&](const char* k, double d) {
      return geom_.count(k) ? (double)toNumber(geom_[k]) : d;
    };
    g.cellside = num("CELLSIDE", 100);
    g.xorigin = num("XORIGIN", 0);
    g.yorigin = num("YORIGIN", 0);
    g.rotation = num("ROTATION", 0);
    g.nx = size ? (int)num("NX", 0) : 0;
    g.ny = size ? (int)num("NY", 0) : 0;
    return true;
  }

  // A map from scattered points or an IRAP grid in world coordinates,
  // resampled on the model grid
  bool importMap(const Value& v, const std::string& file, double zfactor,
      const std::string& what, Grid& out) {
    GridGeometry g;
    if (!placedGrid(v, what, true, g))
      return false;
    std::vector<double> x, y, z;
    std::ostringstream log;
    Grid grid;
    if (!readSurfacePoints(path(file), zfactor, x, y, z, log) ||
        !regridSurface(x, y, z, g, grid, log)) {
      std::string text = log.str(), last;
      std::istringstream ls(text);
      for (std::string l; std::getline(ls, l);)
        if (l.find("ERROR") != std::string::npos)
          last = l;
      return fail(v, what + ": " + (last.empty() ? "cannot import '" +
        file + "'" : last));
    }
    in_.import_notes.push_back(what + " map from '" + file + "' (" +
      std::to_string(x.size()) + " points)");
    std::istringstream ls(log.str());
    for (std::string l; std::getline(ls, l);)
      if (l.find("WARNING") != std::string::npos)
        in_.import_notes.push_back("  " + what + ": " + l);
    out = grid;
    return true;
  }

  // A map: "file.grid", { values = [[...], ...] }, or points in world
  // coordinates: "points.xyz" (X Y Z, CSV, IRAP) or { file = "...",
  // z_factor = -1 }
  bool map(const Value& v, const std::string& what, bool adopt, Grid& out) {
    RunMap m;
    if (v.isString() && !isGridPath(v.text))
      return importMap(v, v.text, 1.0, what, out);
    if (v.isTable() && v.find("file")) {
      const Value* f = v.find("file");
      double zf = 1;
      if (!checkKeys(v, what, {"file", "z_factor"}) || !f->isString())
        return fail(v, what + " must be { file = \"points.xyz\", "
          "z_factor = ... }");
      if (const Value* z = v.find("z_factor")) {
        double zz = 1;
        if (!number(*z, "z_factor", zz))
          return false;
        zf = zz;
      }
      if (isGridPath(f->text))
        return fail(*f, what + ": a .grid map is given as \"file.grid\"; "
          "{ file = ... } is for points");
      return importMap(*f, f->text, zf, what, out);
    }
    if (v.isString()) {
      std::string e;
      if (!readRunMap(path(v.text), m, e))
        return fail(v, e);
      m.from = v.text;
    }
    else if (v.isTable() && v.find("values") && v.fields.size() == 1) {
      if (!rows(*v.find("values"), what, m.values))
        return false;
      m.from = v.where();
    }
    else
      return fail(v, what + " must be a .grid file name, "
        "{ values = [[...], ...] } (rows south to north) or points in world "
        "coordinates (\"points.xyz\" or { file = ..., z_factor = ... })");
    if (!checkMapHeader(m, adopt))
      return false;
    out = m.values;
    return true;
  }

  // Run tables -------------------------------------------------------------

  bool readRun(const Value& root);
  bool readGrid(const Value& v);
  bool readBathymetry(const Value& v);
  bool readTime(const Value& v, bool continued);
  bool readStructure(const Value& v);
  bool readFlexure(const Value& v);
  bool readStreamPower(const Value& v);
  bool readHillslope(const Value& v);
  bool readSlopeFailure(const Value& v);
  bool readKarst(const Value& v);
  bool readCementation(const Value& v);
  bool readTide(const Value& v);
  bool readPelagic(const Value& v);
  bool readOrganic(const Value& v);
  bool readSalt(const Value& v);
  bool readMaps(const Value& v);
  bool readThrustSequence(const Value& v);
  bool readThermal(const Value& v);
  bool readWaveCurrents(const Value& v);
  bool readLongshoreDrift(const Value& v);
  bool readOverwash(const Value& v);
  bool readWaveMud(const Value& v);
  bool readCompaction(const Value& v);
  bool readBackstrip(const Value& v);
  bool readSynthetic(const Value& root);
  bool readProvenance(const Value& v);
  bool readFacies(const Value& root);
  bool readCheckpoint(const Value& v);
  bool readStability(const Value& v);
  bool readBudget(const Value& v);
  bool readSequence(const Value& v);

  // Process groups: [name] or [[name]], one entry per group
  using GroupFn = std::function<bool(const Value&, size_t)>;
  bool readGroups(const Value& root, const std::string& name,
      const std::set<std::string>& keys, const char* required,
      const std::function<void(size_t)>& resize, const GroupFn& one);
  bool readProcesses(const Value& root);
};

bool RunReader::read(Value root) {
  if (!mergeIncludes(root))
    return false;
  std::set<std::string> known = {"title", "output", "output_bits",
    "postprocess", "export", "export_every", "continue_from", "grid", "bathymetry", "sediments", "start_layer",
    "time", "initial_tectonics", "structure", "flexure", "thermal",
    "stream_power", "hillslope", "slope_failure", "karst", "cementation", "pelagic", "organic", "salt", "backstrip", "bedrock_unit", "maps", "thrust_sequence",
    "synthetic", "seismic", "depth_migration", "well", "provenance", "facies", "checkpoint",
    "stability", "budget", "sequence",
    "wave_currents", "longshore_drift", "overwash", "wave_mud", "compaction", "dispersion", "growth",
    "channel", "turbidity_current", "wave", "tectonics", "fault",
    "sheet_flow", "tide"};
  if (!checkKeys(root, "", known))
    return false;
  return readRun(root);
}

bool RunReader::readRun(const Value& root) {
  const Value* v;
  if ((v = root.find("title")) && !text(*v, "title", in_.title))
    return false;
  if ((v = root.find("output")) && !text(*v, "output", in_.outfile))
    return false;
  if ((v = root.find("output_bits"))) {
    double bits = 0;
    if (!number(*v, "output_bits", bits))
      return false;
    if (bits != 32 && bits != 64)
      return fail(*v, "output_bits must be 32 or 64");
    in_.output_size = bits == 64 ? ValueSize::bits64 : ValueSize::bits32;
  }
  if ((v = root.find("postprocess")) &&
      !text(*v, "postprocess", in_.postprocess))
    return false;
  // Export of the result: "file" or ["file", ...] (.pvd, .vts, .nc,
  // .grdecl, .zmap, .cps, .csv or .xyz)
  if ((v = root.find("export"))) {
    std::vector<const Value*> names;
    if (v->isString())
      names.push_back(v);
    else if (v->isArray() && !v->items.empty())
      for (const auto& x : v->items)
        names.push_back(&x);
    else
      return fail(*v, std::string("export must be a file name or an array "
        "of file names (") + kExportNames + ")");
    for (const Value* x : names) {
      if (!x->isString())
        return fail(*x, "export must hold file names (strings)");
      if (!isExportPath(x->text))
        return fail(*x, "export file '" + x->text + "' must end in " +
          kExportNames);
      in_.exports.push_back(x->text);
    }
  }
  if ((v = root.find("export_every")) &&
      !number(*v, "export_every", in_.export_every))
    return false;

  const Value* cont = root.find("continue_from");
  if (cont) {
    if (!cont->isString())
      return fail(*cont, "continue_from must be the name of a STDSA "
        "result file (.grid or .gridb)");
    if (const Value* s = root.find("sediments"))
      for (const char* k : {"diameters", "base_fractions"})
        if (s->isTable() && s->find(k))
          return fail(*s->find(k), std::string("[sediments] ") + k +
            " is taken from the continue_from file; remove it");
    for (const char* t : {"grid", "bathymetry"})
      if (root.find(t))
        return fail(*root.find(t), std::string("[") + t +
          "] is taken from the continue_from file; remove it");
    if (root.find("initial_tectonics"))
      return fail(*root.find("initial_tectonics"), "initial_tectonics is "
        "taken from the continue_from file; remove it");
    if (root.find("start_layer"))
      return fail(*root.find("start_layer"), "[[start_layer]] cannot be used "
        "with continue_from: the layers of that result are the ground");
    in_.continue_from = cont->text;
    takeGeometry(runPath(cont->text, dir_));
  }

  // Sediments
  Value sed;
  if ((v = root.find("sediments"))) {
    if (!v->isTable())
      return fail(*v, "sediments must be a table [sediments]");
    sed = *v;
    if (!mergeIncludes(sed) ||
        !checkKeys(sed, "sediments", {"diameters", "base_fractions",
          "active_layer", "roughness", "settling_velocity"}))
      return false;
    if ((v = sed.find("diameters")) &&
        !vector(*v, "diameters", in_.sed_diameters))
      return false;
    if ((v = sed.find("roughness")) &&
        !vector(*v, "roughness", in_.sed_roughness))
      return false;
    if ((v = sed.find("settling_velocity")) &&
        !vector(*v, "settling_velocity", in_.sed_settling))
      return false;
    if ((v = sed.find("active_layer"))) {
      if (!number(*v, "active_layer", in_.active_layer))
        return false;
      if (!std::isfinite(in_.active_layer) || !(in_.active_layer > 0))
        return fail(*v, "[sediments] active_layer must be above 0");
    }
  }

  if ((v = root.find("grid")) && !readGrid(*v))
    return false;
  if ((v = root.find("bathymetry")) && !readBathymetry(*v))
    return false;

  // Model grid
  auto geom = [&](const char* k, double& out) {
    if (geom_.count(k))
      out = toNumber(geom_[k]);
  };
  geom("CELLSIDE", in_.cellside);
  geom("XORIGIN", in_.xorigin);
  geom("YORIGIN", in_.yorigin);
  geom("ROTATION", in_.rotation);

  // Base sediment fractions: numbers or maps
  auto numberOrMap = [&](const Value& x, const char* what, Grid& g) {
    g.set_size(1, 1);
    if (!x.isNumber())
      return map(x, what, false, g);
    g(0, 0) = toNumber(x.text);
    return true;
  };
  auto fractions = [&](const Value& list, const char* what,
    std::vector<Grid>& out) {
    if (!list.isArray() || list.items.empty())
      return fail(list, std::string(what) + " must be an array (a number or "
        "a .grid file for each sediment)");
    for (const Value& x : list.items) {
      Grid g;
      if (!numberOrMap(x, what, g))
        return false;
      out.push_back(g);
    }
    return true;
  };
  if ((v = sed.find("base_fractions")) &&
      !fractions(*v, "base_fractions", in_.base_fractions))
    return false;

  // Loose layers under the start surface
  if (!readGroups(root, "start_layer", {"thickness", "fractions"},
      "thickness",
      [&](size_t n) { in_.start_layers.assign(n, StartLayerInput()); },
      [&](const Value& t, size_t i) {
        const Value* parts = t.find("fractions");
        if (!parts)
          return fail(t, "[[start_layer]] needs fractions (a number or a "
            ".grid file for each sediment)");
        StartLayerInput& layer = in_.start_layers[i];
        return numberOrMap(*t.find("thickness"), "thickness",
          layer.thickness) && fractions(*parts, "fractions",
          layer.fractions);
      }))
    return false;

  // Uplift of the initial state (m)
  if ((v = root.find("initial_tectonics")) &&
      !map(*v, "initial_tectonics", false, in_.tectonics))
    return false;

  if ((v = root.find("time")) && !readTime(*v, cont != nullptr))
    return false;
  if ((v = root.find("structure")) && !readStructure(*v))
    return false;
  if ((v = root.find("flexure")) && !readFlexure(*v))
    return false;
  if ((v = root.find("stream_power")) && !readStreamPower(*v))
    return false;
  if ((v = root.find("hillslope")) && !readHillslope(*v))
    return false;
  if ((v = root.find("slope_failure")) && !readSlopeFailure(*v))
    return false;
  if ((v = root.find("karst")) && !readKarst(*v))
    return false;
  if ((v = root.find("cementation")) && !readCementation(*v))
    return false;
  if ((v = root.find("tide")) && !readTide(*v))
    return false;
  if ((v = root.find("pelagic")) && !readPelagic(*v))
    return false;
  if ((v = root.find("organic")) && !readOrganic(*v))
    return false;
  if ((v = root.find("salt")) && !readSalt(*v))
    return false;
  if ((v = root.find("maps")) && !readMaps(*v))
    return false;
  if ((v = root.find("thrust_sequence")) && !readThrustSequence(*v))
    return false;
  if ((v = root.find("thermal")) && !readThermal(*v))
    return false;
  if (!readProcesses(root))
    return false;
  if ((v = root.find("wave_currents")) && !readWaveCurrents(*v))
    return false;
  if ((v = root.find("longshore_drift")) && !readLongshoreDrift(*v))
    return false;
  if ((v = root.find("overwash")) && !readOverwash(*v))
    return false;
  if ((v = root.find("wave_mud")) && !readWaveMud(*v))
    return false;
  if ((v = root.find("compaction")) && !readCompaction(*v))
    return false;
  if ((v = root.find("backstrip")) && !readBackstrip(*v))
    return false;
  if (!readSynthetic(root))
    return false;
  if ((v = root.find("provenance")) && !readProvenance(*v))
    return false;
  if (!readFacies(root))
    return false;
  if ((v = root.find("checkpoint")) && !readCheckpoint(*v))
    return false;
  if ((v = root.find("stability")) && !readStability(*v))
    return false;
  if ((v = root.find("budget")) && !readBudget(*v))
    return false;
  if ((v = root.find("sequence")) && !readSequence(*v))
    return false;

  // Paths used by the run
  in_.outfile = runPath(in_.outfile, dir_);
  in_.continue_from = runPath(in_.continue_from, dir_);
  in_.bathymetry_import.file = runPath(in_.bathymetry_import.file, dir_);
  for (auto& e : in_.exports)
    e = runPath(e, dir_);
  in_.budget_file = runPath(in_.budget_file, dir_);
  in_.sequence.file = runPath(in_.sequence.file, dir_);
  return true;
}

bool RunReader::readGrid(const Value& v) {
  if (!v.isTable())
    return fail(v, "grid must be a table [grid]");
  Value tab = v;
  std::set<std::string> keys;
  for (const auto& k : kGeomKeys)
    keys.insert(k.key);
  if (!mergeIncludes(tab) || !checkKeys(tab, "grid", keys))
    return false;
  for (const auto& k : kGeomKeys) {
    const Value* x = tab.find(k.key);
    if (!x)
      continue;
    if (!x->isNumber())
      return fail(*x, std::string(k.key) + " must be a number, not " +
        x->kindName());
    geom_[k.header] = x->text;
    geomFrom_[k.header] = "[grid] in " + x->file;
  }
  return true;
}

bool RunReader::readBathymetry(const Value& v) {
  if (!v.isTable())
    return fail(v, "bathymetry must be a table [bathymetry]");
  Value b = v;
  if (!mergeIncludes(b) ||
      !checkKeys(b, "bathymetry", {"file", "values", "plane", "z_factor"}))
    return false;
  int nsrc = (b.find("file") ? 1 : 0) + (b.find("values") ? 1 : 0) +
    (b.find("plane") ? 1 : 0);
  if (nsrc != 1)
    return fail(b, "[bathymetry] needs exactly one of file, values, plane");
  const Value* x;
  double zfactor = 1;
  if ((x = b.find("z_factor"))) {
    if (!number(*x, "z_factor", zfactor))
      return false;
    if (!b.find("file") || isGridPath(b.find("file")->text))
      return fail(*x, "z_factor applies to imported X Y Z, .evg or IRAP "
        "files only");
  }
  if ((x = b.find("file"))) {
    if (!x->isString())
      return fail(*x, "file must be a file name");
    if (isGridPath(x->text))
      return map(*x, "bathymetry", true, in_.top);
    // Imported: gridded when the initial state is built
    BathymetryImport& imp = in_.bathymetry_import;
    imp.file = x->text;
    imp.z_factor = zfactor;
    if (geom_.count("NX"))
      imp.nx = (int)toNumber(geom_["NX"]);
    if (geom_.count("NY"))
      imp.ny = (int)toNumber(geom_["NY"]);
    imp.fit_origin = !geom_.count("XORIGIN") && !geom_.count("YORIGIN");
    return true;
  }
  if ((x = b.find("values"))) {
    Value t;
    t.kind = Value::Kind::Table;
    t.file = x->file;
    t.line = x->line;
    t.fields.emplace_back("values", *x);
    return map(t, "bathymetry values", true, in_.top);
  }
  // A plane through z0 at the first node
  const Value& p = *b.find("plane");
  if (!p.isTable() || !checkKeys(p, "bathymetry plane",
      {"z0", "slope_x", "slope_y"}) || !p.find("z0"))
    return fail(p, "plane must be { z0 = ..., slope_x = ..., "
      "slope_y = ... } (m, m/m along the grid axes)");
  for (const char* k : {"NX", "NY", "CELLSIDE"})
    if (!geom_.count(k))
      return fail(p, std::string("plane needs ") + lower(k) + " in [grid]");
  double z[3] = {0, 0, 0};
  const char* keys[3] = {"z0", "slope_x", "slope_y"};
  for (int i = 0; i < 3; i++) {
    const Value* k = p.find(keys[i]);
    if (!k)
      continue;
    if (!k->isNumber())
      return fail(*k, std::string(keys[i]) + " must be a number, not " +
        k->kindName());
    z[i] = std::strtod(k->text.c_str(), nullptr);
  }
  double cs = std::strtod(geom_["CELLSIDE"].c_str(), nullptr);
  const double nodes[2] = {(double)toNumber(geom_["NX"]),
    (double)toNumber(geom_["NY"])};
  for (double n : nodes)
    if (n != std::floor(n) || n > 1e6)
      return fail(p, "plane needs whole numbers for nx and ny");
  int nx = (int)nodes[0], ny = (int)nodes[1];
  if (nx < 1 || ny < 1)
    return fail(p, "plane needs nx and ny of 1 or more");
  // Elevations rounded to 9 digits, as in a .grid file
  in_.top.set_size(nx, ny);
  char buf[64];
  for (int iy = 0; iy < ny; iy++)
    for (int ix = 0; ix < nx; ix++) {
      std::snprintf(buf, sizeof(buf), "%.9g",
        z[0] + z[1] * ix * cs + z[2] * iy * cs);
      in_.top(ix, iy) = toNumber(buf);
    }
  return true;
}

bool RunReader::readTime(const Value& v, bool continued) {
  if (!v.isTable())
    return fail(v, "time must be a table [time]");
  if (continued && v.find("start"))
    return fail(*v.find("start"), "start is taken from the "
      "continue_from file; remove it");
  Value t;
  if (!single(v, "time", {"start", "sealevel", "step_duration",
      "step_count", "rounds", "sealevel_curve"}, t))
    return false;
  const Value* x;
  if ((x = t.find("start")) && !number(*x, "start", in_.time))
    return false;
  if ((x = t.find("sealevel"))) {
    if (!number(*x, "sealevel", in_.sealevel))
      return false;
    in_.sealevel_given = true;
  }
  if ((x = t.find("step_duration")) &&
      !number(*x, "step_duration", in_.step_duration))
    return false;
  if ((x = t.find("rounds"))) {
    if (!number(*x, "rounds", in_.rounds))
      return false;
    if (!(in_.rounds >= 1 && in_.rounds <= 1000) ||
        in_.rounds != std::floor(in_.rounds))
      return fail(*x, "rounds must be a whole number from 1 to 1000");
  }
  if ((x = t.find("step_count")) &&
      !number(*x, "step_count", in_.step_count))
    return false;
  if ((x = t.find("sealevel_curve")) &&
      !curve(*x, "sealevel_curve", in_.sealevel_curve,
        in_.sea_level_curve))
    return false;
  return true;
}

bool RunReader::readStructure(const Value& v) {
  Value t;
  for (const char* gone : {"order", "substeps"})
    if (v.isTable() && v.find(gone))
      return fail(v, std::string("[structure] ") + gone + " is no longer a "
        "setting: the crust moves in the middle of each round; use [time] "
        "rounds to let the processes meet more often in a step");
  if (!single(v, "structure", {"fold_layers",
      "fold_depth_step", "stack_thrusts"}, t))
    return false;
  const Value* x;
  double on = 0;
  if ((x = t.find("fold_layers"))) {
    if (!flag(*x, "fold_layers", on))
      return false;
    in_.fold_layers = on != 0;
  }
  if ((x = t.find("fold_depth_step")) &&
      !number(*x, "fold_depth_step", in_.fold_depth_step))
    return false;
  if ((x = t.find("stack_thrusts"))) {
    if (!flag(*x, "stack_thrusts", on))
      return false;
    in_.stack_thrusts = on != 0;
  }
  return true;
}

bool RunReader::readFlexure(const Value& v) {
  if (!v.isTable() || v.tableArray)
    return fail(v, "flexure must be one table [flexure]");
  Value t = v;
  if (!mergeIncludes(t))
    return false;
  const Value* te = t.find("elastic_thickness");
  if (!te)
    return fail(t, "[flexure] needs elastic_thickness (m; 0: local "
      "isostasy)");
  if (te->isNumber() && std::strtod(te->text.c_str(), nullptr) < 0)
    return fail(*te, "elastic_thickness must be 0 (local isostasy) or "
      "more");
  FlexureInput& f = in_.flexure;
  const std::vector<std::pair<const char*, double*>> keys = {
    {"elastic_thickness", &f.te}, {"mantle_density", &f.mantle_density},
    {"sediment_density", &f.sed_density},
    {"water_density", &f.water_density},
    {"tectonic_density", &f.tect_density}, {"youngs_modulus", &f.young},
    {"poisson_ratio", &f.poisson}};
  std::set<std::string> known;
  for (const auto& k : keys)
    known.insert(k.first);
  if (!checkKeys(t, "flexure", known))
    return false;
  for (const auto& k : keys)
    if (const Value* x = t.find(k.first))
      if (!number(*x, k.first, *k.second))
        return false;
  return true;
}

bool RunReader::readStreamPower(const Value& v) {
  if (!v.isTable() || v.tableArray)
    return fail(v, "stream_power must be one table [stream_power]");
  Value t = v;
  if (!mergeIncludes(t))
    return false;
  const Value* k = t.find("erodibility");
  if (!k || !k->isNumber() || !(std::strtod(k->text.c_str(), nullptr) > 0))
    return fail(t, "[stream_power] needs erodibility above 0");
  StreamPowerInput& s = in_.stream;
  const std::vector<std::pair<const char*, double*>> keys = {
    {"erodibility", &s.k}, {"m", &s.m}, {"n", &s.n},
    {"runoff", &s.runoff}, {"transport", &s.transport},
    {"sediment_erodibility", &s.sed_k}, {"plume_length", &s.plume_length},
    {"rain_gradient", &s.rain_gradient}, {"wind_azimuth", &s.wind_azimuth},
    {"windward_factor", &s.windward}};
  std::set<std::string> known;
  for (const auto& kk : keys)
    known.insert(kk.first);
  if (!checkKeys(t, "stream_power", known))
    return false;
  for (const auto& kk : keys)
    if (const Value* x = t.find(kk.first))
      if (!number(*x, kk.first, *kk.second))
        return false;
  return true;
}

bool RunReader::readHillslope(const Value& v) {
  Value t;
  if (!single(v, "hillslope", {"diffusivity", "critical_slope"}, t))
    return false;
  HillslopeInput& h = in_.hillslope;
  const Value* x = t.find("diffusivity");
  if (!x)
    return fail(t, "[hillslope] needs diffusivity (m2/ka)");
  if (!number(*x, "diffusivity", h.diffusivity))
    return false;
  if ((x = t.find("critical_slope")) &&
      !number(*x, "critical_slope", h.critical_slope))
    return false;
  return true;
}

bool RunReader::readSlopeFailure(const Value& v) {
  Value t;
  if (!single(v, "slope_failure", {"critical_angle", "runout_angle",
      "fine_diameter", "turbidite_angle", "bedrock", "submarine_only"}, t))
    return false;
  SlopeFailureInput& f = in_.slope_failure;
  const Value* x = t.find("critical_angle");
  if (!x)
    return fail(t, "[slope_failure] needs critical_angle (degrees, one "
      "value per sediment)");
  if (!vector(*x, "critical_angle", f.critical_angle))
    return false;
  const std::pair<const char*, double*> keys[] = {
    {"runout_angle", &f.runout_angle}, {"fine_diameter", &f.fine_diameter},
    {"turbidite_angle", &f.turbidite_angle}};
  for (const auto& k : keys)
    if ((x = t.find(k.first)) && !number(*x, k.first, *k.second))
      return false;
  double on = 0;
  if ((x = t.find("bedrock")) && !flag(*x, "bedrock", on))
    return false;
  f.bedrock = on != 0;
  on = 0;
  if ((x = t.find("submarine_only")) && !flag(*x, "submarine_only", on))
    return false;
  f.submarine_only = on != 0;
  return true;
}

bool RunReader::readKarst(const Value& v) {
  Value t;
  if (!single(v, "karst", {"rate", "soluble", "cover", "time_curve"}, t))
    return false;
  KarstInput& k = in_.karst;
  const Value* x = t.find("rate");
  if (!x)
    return fail(t, "[karst] needs rate (m of soluble sediment dissolved "
      "per ka above the sea)");
  if (!number(*x, "rate", k.rate))
    return false;
  if (!(x = t.find("soluble")))
    return fail(t, "[karst] needs soluble (the sediments that dissolve, "
      "1 = SED1, ...)");
  if (!vector(*x, "soluble", k.soluble))
    return false;
  if ((x = t.find("cover")) && !number(*x, "cover", k.cover))
    return false;
  if ((x = t.find("time_curve")) && !curve(*x, "time_curve", k.time_curve))
    return false;
  return true;
}

bool RunReader::readCementation(const Value& v) {
  Value t;
  if (!single(v, "cementation", {"from", "to", "marine_rate",
      "marine_depth", "marine_max_depth", "meteoric_rate", "meteoric_depth",
      "time_curve"}, t))
    return false;
  CementationInput& c = in_.cementation;
  const Value* x;
  if (!(x = t.find("from")))
    return fail(t, "[cementation] needs from (the sediments that are "
      "cemented, 1 = SED1, ...)");
  if (!vector(*x, "from", c.from))
    return false;
  if (!(x = t.find("to")))
    return fail(t, "[cementation] needs to (the cemented sediment of each "
      "in from)");
  if (!vector(*x, "to", c.to))
    return false;
  if (!t.find("marine_rate") && !t.find("meteoric_rate"))
    return fail(t, "[cementation] needs marine_rate or meteoric_rate "
      "(part cemented per ka)");
  return (!(x = t.find("marine_rate")) ||
      number(*x, "marine_rate", c.marine_rate)) &&
    (!(x = t.find("marine_depth")) ||
      number(*x, "marine_depth", c.marine_depth)) &&
    (!(x = t.find("marine_max_depth")) ||
      number(*x, "marine_max_depth", c.marine_max_depth)) &&
    (!(x = t.find("meteoric_rate")) ||
      number(*x, "meteoric_rate", c.meteoric_rate)) &&
    (!(x = t.find("meteoric_depth")) ||
      number(*x, "meteoric_depth", c.meteoric_depth)) &&
    (!(x = t.find("time_curve")) ||
      curve(*x, "time_curve", c.time_curve));
}

bool RunReader::readPelagic(const Value& v) {
  Value t;
  if (!single(v, "pelagic", {"rate", "composition", "hemipelagic",
      "hemipelagic_composition", "shore_length", "min_depth", "full_depth",
      "carbonate", "lysocline", "ccd", "time_curve"}, t))
    return false;
  PelagicInput& p = in_.pelagic;
  const Value* x;
  if ((x = t.find("rate")) && !number(*x, "rate", p.rate))
    return false;
  if ((x = t.find("hemipelagic")) && !number(*x, "hemipelagic",
      p.hemipelagic))
    return false;
  if (!t.find("rate") && !t.find("hemipelagic"))
    return fail(t, "[pelagic] needs rate (pelagic rain, m/ka) or "
      "hemipelagic (rain at the shore, m/ka)");
  if (!(x = t.find("composition")))
    return fail(t, "[pelagic] needs composition (parts of each sediment "
      "in the rain)");
  if (!vector(*x, "composition", p.composition))
    return false;
  if ((x = t.find("hemipelagic_composition")) &&
      !vector(*x, "hemipelagic_composition", p.hemipelagic_composition))
    return false;
  if ((x = t.find("shore_length")) && !number(*x, "shore_length",
      p.shore_length))
    return false;
  if ((x = t.find("min_depth")) && !number(*x, "min_depth", p.min_depth))
    return false;
  if ((x = t.find("full_depth")) && !number(*x, "full_depth", p.full_depth))
    return false;
  if ((x = t.find("carbonate")) && !vector(*x, "carbonate", p.carbonate))
    return false;
  if ((x = t.find("lysocline")) && !number(*x, "lysocline", p.lysocline))
    return false;
  if ((x = t.find("ccd")) && !number(*x, "ccd", p.ccd))
    return false;
  if ((x = t.find("time_curve")) && !curve(*x, "time_curve", p.time_curve))
    return false;
  return true;
}

bool RunReader::readOrganic(const Value& v) {
  Value t;
  if (!single(v, "organic", {"productivity", "productivity_map",
      "burial_max", "burial_rate", "anoxic_efficiency",
      "omz_top", "omz_bottom", "stagnant_depth", "dry_density",
      "time_curve"}, t))
    return false;
  OrganicInput& o = in_.organic;
  const Value* x;
  if (!(x = t.find("productivity")))
    return fail(t, "[organic] needs productivity (primary production, "
      "gC/m2/a)");
  if (!number(*x, "productivity", o.productivity))
    return false;
  if ((x = t.find("productivity_map")) &&
      !map(*x, "productivity_map", false, o.productivity_map))
    return false;
  const std::pair<const char*, double*> nums[] = {
    {"burial_max", &o.burial_max}, {"burial_rate", &o.burial_rate},
    {"anoxic_efficiency", &o.anoxic_efficiency}, {"omz_top", &o.omz_top},
    {"omz_bottom", &o.omz_bottom}, {"stagnant_depth", &o.stagnant_depth},
    {"dry_density", &o.dry_density}};
  for (const auto& k : nums)
    if ((x = t.find(k.first)) && !number(*x, k.first, *k.second))
      return false;
  if ((x = t.find("time_curve")) && !curve(*x, "time_curve", o.time_curve))
    return false;
  return true;
}

bool RunReader::readSalt(const Value& v) {
  Value t;
  if (!single(v, "salt", {"thickness", "roof", "viscosity", "salt_density",
      "overburden_density", "water_density", "load_spread"}, t))
    return false;
  SaltInput& a = in_.salt;
  const Value* x;
  // A number, or a map
  auto field = [&](const char* key, double& value, Grid& m) {
    if (!(x = t.find(key)))
      return true;
    return x->isNumber() ? number(*x, key, value) : map(*x, key, false, m);
  };
  if (!t.find("thickness"))
    return fail(t, "[salt] needs thickness (m, a number or a map)");
  if (!field("thickness", a.thickness, a.thickness_map) ||
      !field("roof", a.roof, a.roof_map))
    return false;
  const std::pair<const char*, double*> nums[] = {
    {"viscosity", &a.viscosity}, {"salt_density", &a.salt_density},
    {"overburden_density", &a.overburden_density},
    {"water_density", &a.water_density},
    {"load_spread", &a.load_spread}};
  for (const auto& k : nums)
    if ((x = t.find(k.first)) && !number(*x, k.first, *k.second))
      return false;
  return true;
}

bool RunReader::readTide(const Value& v) {
  Value t;
  if (!single(v, "tide", {"range", "factor", "critical_velocity", "period",
      "open_depth", "excursion", "time_curve"}, t))
    return false;
  TideInput& d = in_.tide;
  const Value* x;
  if (!(x = t.find("range")) || !number(*x, "range", d.range))
    return x ? false : fail(t, "[tide] needs range (tidal range, m)");
  if (!(x = t.find("factor")) || !number(*x, "factor", d.factor))
    return x ? false : fail(t, "[tide] needs factor (erosion rate, m/ka)");
  if (!(x = t.find("critical_velocity")) ||
      !vector(*x, "critical_velocity", d.critical_velocity))
    return x ? false : fail(t, "[tide] needs critical_velocity (m/s, one "
      "value per sediment)");
  const std::pair<const char*, double*> keys[] = {{"period", &d.period},
    {"open_depth", &d.open_depth}, {"excursion", &d.excursion}};
  for (const auto& k : keys)
    if ((x = t.find(k.first)) && !number(*x, k.first, *k.second))
      return false;
  if ((x = t.find("time_curve")) && !curve(*x, "time_curve", d.time_curve))
    return false;
  return true;
}

bool RunReader::readMaps(const Value& v) {
  Value t;
  if (!single(v, "maps", {"erosion"}, t))
    return false;
  const Value* x;
  double on = 0;
  if ((x = t.find("erosion")) && !flag(*x, "erosion", on))
    return false;
  in_.map_erosion = on != 0;
  return true;
}

bool RunReader::readThrustSequence(const Value& v) {
  Value t;
  if (!single(v, "thrust_sequence", {"faults", "rule", "slip",
      "critical_taper"}, t))
    return false;
  ThrustSequenceInput& q = in_.thrust_seq;
  const Value* x;
  if (!(x = t.find("faults")) || !vector(*x, "faults", q.faults))
    return x ? false : fail(t, "[thrust_sequence] needs faults (fault "
      "numbers in their order)");
  if (!(x = t.find("rule")))
    return fail(t, "[thrust_sequence] needs rule (\"slip\" or "
      "\"taper\")");
  if (!choice(*x, "rule", kSequenceRules, q.rule))
    return false;
  if (q.rule != 1 && q.rule != 2)
    return fail(*x, "rule must be \"slip\" or \"taper\"");
  if ((x = t.find("slip"))) {
    if (x->isNumber()) {
      q.slip.set_size(1);
      q.slip(0) = toNumber(x->text);
    }
    else if (!vector(*x, "slip", q.slip))
      return false;
  }
  if (q.rule == 1 && q.slip.empty())
    return fail(t, "rule = \"slip\" needs slip (m)");
  if ((x = t.find("critical_taper")) &&
      !number(*x, "critical_taper", q.critical_taper))
    return false;
  return true;
}

bool RunReader::readThermal(const Value& v) {
  if (!v.isTable() || v.tableArray)
    return fail(v, "thermal must be one table [thermal]");
  Value t = v;
  if (!mergeIncludes(t))
    return false;
  for (const char* k : {"beta", "rift_end"})
    if (!t.find(k))
      return fail(t, std::string("[thermal] needs ") + k);
  if (!checkKeys(t, "thermal", {"beta", "rift_end", "time_constant", "e0"}))
    return false;
  ThermalInput& th = in_.thermal;
  const Value* x;
  if (!map(*t.find("beta"), "beta", false, th.beta) ||
      !number(*t.find("rift_end"), "rift_end", th.rift_end))
    return false;
  if ((x = t.find("time_constant")) && !number(*x, "time_constant", th.tau))
    return false;
  if ((x = t.find("e0")) && !number(*x, "e0", th.e0))
    return false;
  return true;
}

bool RunReader::readWaveCurrents(const Value& v) {
  // The old keys are refused with their own message
  if (v.isTable())
    for (const auto& f : v.fields) {
      std::string why = refusedWaveKey("[wave_currents]", f.first);
      if (!why.empty())
        return fail(f.second, why);
    }
  Value t;
  if (!single(v, "wave_currents", {"mixing"}, t))
    return false;
  WaveCurrentInput& w = in_.wave_currents;
  w.on = true;
  const Value* x = t.find("mixing");
  if (x && !number(*x, "[wave_currents] mixing", w.mixing))
    return false;
  return true;
}

bool RunReader::readLongshoreDrift(const Value& v) {
  Value t;
  if (!single(v, "longshore_drift", {"active_depth", "sand_balance"}, t))
    return false;
  LongshoreDriftInput& d = in_.longshore_drift;
  d.on = true;
  const Value* x = t.find("active_depth");
  if (x && !number(*x, "[longshore_drift] active_depth", d.active_depth))
    return false;
  x = t.find("sand_balance");
  d.balance_given = x != nullptr;
  return !x || number(*x, "[longshore_drift] sand_balance", d.sand_balance);
}

bool RunReader::readOverwash(const Value& v) {
  Value t;
  if (!single(v, "overwash", {"width", "crest_height", "rate"}, t))
    return false;
  OverwashInput& o = in_.overwash;
  o.on = true;
  const Value* x = t.find("width");
  if (x && !number(*x, "[overwash] width", o.width))
    return false;
  x = t.find("crest_height");
  if (x && !number(*x, "[overwash] crest_height", o.crest_height))
    return false;
  x = t.find("rate");
  return !x || number(*x, "[overwash] rate", o.rate);
}

bool RunReader::readWaveMud(const Value& v) {
  Value t;
  if (!single(v, "wave_mud",
              {"height", "period", "critical_stress", "mud_strength"}, t))
    return false;
  WaveMudInput& m = in_.wave_mud;
  m.on = true;
  const Value *height = t.find("height"), *period = t.find("period");
  if (!height != !period)
    return fail(t, "[wave_mud] needs height and period together, or neither");
  if (height && !number(*height, "[wave_mud] height", m.height))
    return false;
  if (period && !number(*period, "[wave_mud] period", m.period))
    return false;
  // 0 stands for a value that is not given
  if (height && !(m.height > 0 && m.period > 0))
    return fail(t, "[wave_mud] height and period must be above 0");
  const Value* x = t.find("critical_stress");
  if (x && !number(*x, "[wave_mud] critical_stress", m.critical_stress))
    return false;
  x = t.find("mud_strength");
  return !x || number(*x, "[wave_mud] mud_strength", m.mud_strength);
}

bool RunReader::readCompaction(const Value& v) {
  Value t;
  if (!single(v, "compaction", {"porosity", "decay_length",
      "grain_density"}, t))
    return false;
  if (const Value* x = t.find("grain_density")) {
    double g = 0;
    if (x->isNumber()) {
      if (!number(*x, "[compaction] grain_density", g))
        return false;
      in_.compaction.grain_density = Vec{g};
    }
    else if (!vector(*x, "[compaction] grain_density",
        in_.compaction.grain_density))
      return false;
  }
  for (const char* k : {"porosity", "decay_length"})
    if (!t.find(k))
      return fail(t, std::string("[compaction] needs ") + k +
        " (one value per sediment)");
  return vector(*t.find("porosity"), "porosity", in_.compaction.porosity) &&
    vector(*t.find("decay_length"), "decay_length", in_.compaction.decay);
}

bool RunReader::readBackstrip(const Value& v) {
  Value t;
  if (!single(v, "backstrip", {"grain_density", "mantle_density",
      "water_density"}, t))
    return false;
  BackstripInput& b = in_.backstrip;
  b.on = true;
  const Value* x;
  if ((x = t.find("grain_density"))) {
    if (x->isNumber()) {
      double g = 0;
      if (!number(*x, "grain_density", g))
        return false;
      b.grain_density = Vec{g};
    }
    else if (!vector(*x, "grain_density", b.grain_density))
      return false;
  }
  const std::pair<const char*, double*> nums[] = {
    {"mantle_density", &b.mantle_density},
    {"water_density", &b.water_density}};
  for (const auto& k : nums)
    if ((x = t.find(k.first)) && !number(*x, k.first, *k.second))
      return false;
  return true;
}

bool RunReader::readSynthetic(const Value& root) {
  SyntheticInput& sy = in_.synthetic;
  const Value* x;
  if ((x = root.find("synthetic"))) {
    Value t;
    if (!single(*x, "synthetic", {"matrix_velocity", "grain_density",
        "porosity", "decay_length", "fluid_velocity", "fluid_density",
        "basement_velocity", "basement_density", "replacement_velocity",
        "datum", "frequency", "sample_interval", "length", "well_step"}, t))
      return false;
    sy.on = true;
    if (!t.find("matrix_velocity"))
      return fail(t, "[synthetic] needs matrix_velocity (m/s: one value, "
        "or one per sediment)");
    const std::pair<const char*, Vec*> vecs[] = {
      {"matrix_velocity", &sy.matrix_velocity},
      {"grain_density", &sy.grain_density}, {"porosity", &sy.porosity},
      {"decay_length", &sy.decay}};
    for (const auto& k : vecs) {
      if (!(x = t.find(k.first)))
        continue;
      if (x->isNumber()) {
        double g = 0;
        if (!number(*x, k.first, g))
          return false;
        *k.second = Vec{g};
      }
      else if (!vector(*x, k.first, *k.second))
        return false;
    }
    if (t.find("decay_length") && !t.find("porosity"))
      return fail(*t.find("decay_length"), "[synthetic] decay_length needs "
        "porosity");
    const std::pair<const char*, double*> nums[] = {
      {"fluid_velocity", &sy.fluid_velocity},
      {"fluid_density", &sy.fluid_density},
      {"basement_velocity", &sy.basement_velocity},
      {"basement_density", &sy.basement_density},
      {"replacement_velocity", &sy.replacement_velocity},
      {"datum", &sy.datum}, {"frequency", &sy.frequency},
      {"sample_interval", &sy.sample_interval}, {"length", &sy.length},
      {"well_step", &sy.well_step}};
    for (const auto& k : nums)
      if ((x = t.find(k.first)) && !number(*x, k.first, *k.second))
        return false;
    sy.has_datum = t.find("datum") != nullptr;
  }
  // x = number or [min, max]
  auto range = [&](const Value& v, const char* what, double& a, double& b) {
    if (v.isNumber()) {
      if (!number(v, what, a))
        return false;
      b = a;
      return true;
    }
    if (!v.isArray() || v.items.size() != 2 || !v.items[0].isNumber() ||
        !v.items[1].isNumber())
      return fail(v, std::string(what) + " must be a number or [min, max]");
    a = toNumber(v.items[0].text);
    b = toNumber(v.items[1].text);
    if (b < a)
      return fail(v, std::string(what) + " = [min, max] with max < min");
    return true;
  };
  if ((x = root.find("depth_migration"))) {
    Value t;
    if (!single(*x, "depth_migration", {"depth_step", "depth",
        "velocity_scale", "reference_spacing", "max_references", "padding",
        "max_frequency"}, t))
      return false;
    DepthMigrationInput& dm = sy.migration;
    const std::pair<const char*, double*> nums[] = {
      {"depth_step", &dm.depth_step}, {"depth", &dm.depth},
      {"velocity_scale", &dm.velocity_scale},
      {"reference_spacing", &dm.reference_spacing},
      {"max_references", &dm.max_references}, {"padding", &dm.padding},
      {"max_frequency", &dm.max_frequency}};
    for (const auto& k : nums)
      if ((x = t.find(k.first)) && !number(*x, k.first, *k.second))
        return false;
    if (!sy.on)
      return fail(t, "[depth_migration] needs a [synthetic] table");
  }
  if (!readGroups(root, "seismic", {"file", "x", "y", "every",
      "depth_migration"}, "file",
      [&](size_t n) { sy.seismic.resize(n); },
      [&](const Value& t, size_t i) {
        SeismicSection& s = sy.seismic[i];
        double mig = 0;
        if (!text(*t.find("file"), "file", s.file))
          return false;
        if (!hasExtension(s.file, ".sgy") && !hasExtension(s.file, ".segy"))
          return fail(*t.find("file"), "[[seismic]] file must end in .sgy "
            "or .segy");
        s.has_x = t.find("x") != nullptr;
        s.has_y = t.find("y") != nullptr;
        return (!s.has_x || range(*t.find("x"), "x", s.x0, s.x1)) &&
          (!s.has_y || range(*t.find("y"), "y", s.y0, s.y1)) &&
          (!(x = t.find("every")) || number(*x, "every", s.every)) &&
          (!(x = t.find("depth_migration")) || flag(*x, "depth_migration",
            mig)) && ((s.depth_migration = mig > 0), true);
      }))
    return false;
  if (!readGroups(root, "well", {"name", "x", "y", "file"}, "name",
      [&](size_t n) { sy.wells.resize(n); },
      [&](const Value& t, size_t i) {
        SyntheticWell& w = sy.wells[i];
        for (const char* k : {"x", "y"})
          if (!t.find(k))
            return fail(t, std::string("[[well]] needs ") + k +
              " (m from the grid origin)");
        if (!text(*t.find("name"), "name", w.name) ||
            !number(*t.find("x"), "x", w.x) ||
            !number(*t.find("y"), "y", w.y) ||
            ((x = t.find("file")) && !text(*x, "file", w.file)))
          return false;
        if (w.name.empty() || w.name.find_first_of("/\\") !=
            std::string::npos)
          return fail(*t.find("name"), "[[well]] name must be a plain, "
            "non-empty name");
        if (!w.file.empty() && !hasExtension(w.file, ".las"))
          return fail(*t.find("file"), "[[well]] file must end in .las");
        return true;
      }))
    return false;
  if (!sy.on && (!sy.seismic.empty() || !sy.wells.empty()))
    return fail(*root.find(sy.seismic.empty() ? "well" : "seismic"),
      "[[seismic]] and [[well]] need a [synthetic] table (the velocities "
      "and the wavelet)");
  return true;
}

bool RunReader::readProvenance(const Value& v) {
  Value t;
  if (!single(v, "provenance", {"basement", "channel",
      "turbidity_current", "growth", "pelagic",
      "bedrock_unit"}, t))
    return false;
  ProvenanceInput& p = in_.provenance;
  p.on = true;
  const Value* x;
  // A name, or an array of names
  auto names = [&](const char* key, std::vector<std::string>& out) {
    if (!(x = t.find(key)))
      return true;
    out.clear();
    if (x->isArray()) {
      for (const Value& e : x->items) {
        if (!e.isString())
          return fail(e, std::string(key) + " must be a name or an array of "
            "names");
        out.push_back(e.text);
      }
      if (out.empty())
        return fail(*x, std::string(key) + " must not be empty");
      return true;
    }
    out.emplace_back();
    return text(*x, key, out.back());
  };
  if ((x = t.find("basement")) && !text(*x, "basement", p.basement))
    return false;
  if ((x = t.find("pelagic")) && !text(*x, "pelagic", p.pelagic))
    return false;
  if (!in_.continue_from.empty())
    return fail(t, "[provenance] cannot be used with continue_from (the "
      "result keeps no sources)");
  return names("channel", p.channel) &&
    names("turbidity_current", p.turbidity) && names("growth", p.growth) &&
    names("bedrock_unit", p.bedrock_unit);
}

bool RunReader::readCheckpoint(const Value& v) {
  Value t;
  if (!single(v, "checkpoint", {"every", "times", "keep"}, t))
    return false;
  CheckpointInput& c = in_.checkpoint;
  const Value* x;
  if ((x = t.find("every"))) {
    double n = 0;
    if (!number(*x, "every", n))
      return false;
    if (n < 1 || n != std::floor(n))
      return fail(*x, "[checkpoint] every must be a whole number of steps, "
        "1 or more");
    c.every = (int)n;
  }
  if ((x = t.find("times"))) {
    Vec times;
    if (!vector(*x, "times", times))
      return false;
    c.times.assign(times.begin(), times.end());
  }
  if ((x = t.find("keep"))) {
    std::string k;
    if (!text(*x, "keep", k))
      return false;
    if (k != "last" && k != "all")
      return fail(*x, "[checkpoint] keep must be \"last\" or \"all\"");
    c.keep_all = k == "all";
  }
  if (!c.on())
    return fail(t, "[checkpoint] needs every (steps) or times (ka)");
  return true;
}

bool RunReader::readStability(const Value& v) {
  Value t;
  if (!single(v, "stability", {"diffusion_number", "cap_factor", "on_limit",
      "height_tolerance", "wave_height_tolerance"},
      t))
    return false;
  StabilityInput& st = in_.stability;
  const Value* x;
  if ((x = t.find("diffusion_number"))) {
    if (!number(*x, "diffusion_number", st.diffusion_number))
      return false;
    if (!(st.diffusion_number > 0 && st.diffusion_number <= 0.25))
      return fail(*x, "[stability] diffusion_number must be above 0 and at "
        "most 0.25 (the explicit limit)");
  }
  if ((x = t.find("height_tolerance"))) {
    if (!number(*x, "height_tolerance", st.height_tolerance))
      return false;
    if (!(st.height_tolerance > 0 && st.height_tolerance <= 100))
      return fail(*x, "[stability] height_tolerance must be above 0 and at "
        "most 100 (m)");
  }
  if ((x = t.find("wave_height_tolerance"))) {
    if (!number(*x, "wave_height_tolerance", st.wave_height_tolerance))
      return false;
    if (!(st.wave_height_tolerance > 0 && st.wave_height_tolerance <= 100))
      return fail(*x, "[stability] wave_height_tolerance must be above 0 and "
        "at most 100 (m)");
  }
  if ((x = t.find("cap_factor"))) {
    if (!number(*x, "cap_factor", st.cap_factor))
      return false;
    if (!(st.cap_factor >= 1 && st.cap_factor <= 1000))
      return fail(*x, "[stability] cap_factor must be from 1 to 1000");
  }
  if ((x = t.find("on_limit"))) {
    std::string k;
    if (!text(*x, "on_limit", k))
      return false;
    if (k != "warn" && k != "stop")
      return fail(*x, "[stability] on_limit must be \"warn\" or \"stop\"");
    st.stop = k == "stop";
  }
  return true;
}

bool RunReader::readBudget(const Value& v) {
  Value t;
  if (!single(v, "budget", {"file"}, t))
    return false;
  const Value* x = t.find("file");
  if (!x)
    return fail(t, "[budget] needs file (a .csv file name)");
  if (!text(*x, "file", in_.budget_file))
    return false;
  if (in_.budget_file.empty())
    return fail(*x, "[budget] file must not be empty");
  return true;
}

bool RunReader::readSequence(const Value& v) {
  Value t;
  if (!single(v, "sequence", {"file", "still_move"}, t))
    return false;
  SequenceInput& q = in_.sequence;
  q.on = true;
  const Value* x;
  if ((x = t.find("file")) && !text(*x, "file", q.file))
    return false;
  if ((x = t.find("still_move"))) {
    if (!number(*x, "still_move", q.still_move))
      return false;
    if (!(q.still_move >= 0))
      return fail(*x, "[sequence] still_move must be 0 or more (m)");
  }
  return true;
}

bool RunReader::readFacies(const Value& root) {
  std::vector<FaciesClass>& cls = in_.facies.classes;
  // [min, max]
  auto range = [&](const Value& v, const char* what, double& a, double& b) {
    if (!v.isArray() || v.items.size() != 2 || !v.items[0].isNumber() ||
        !v.items[1].isNumber())
      return fail(v, std::string("[[facies]] ") + what + " must be [min, "
        "max]");
    a = toNumber(v.items[0].text);
    b = toNumber(v.items[1].text);
    if (b < a)
      return fail(v, std::string("[[facies]] ") + what + " = [min, max] "
        "with max < min");
    return true;
  };
  return readGroups(root, "facies", {"name", "water_depth", "sediments",
      "fraction", "thickness", "net"}, "name",
    [&](size_t n) { cls.resize(n); },
    [&](const Value& t, size_t i) {
      FaciesClass& f = cls[i];
      const Value* x;
      if (!text(*t.find("name"), "name", f.name))
        return false;
      if (f.name.empty() || f.name.find_first_of(" \t/\\,") !=
          std::string::npos)
        return fail(*t.find("name"), "[[facies]] name must be a non-empty "
          "name without spaces, commas or slashes");
      if ((x = t.find("water_depth"))) {
        f.has_depth = true;
        if (!range(*x, "water_depth", f.depth_min, f.depth_max))
          return false;
      }
      if ((x = t.find("thickness"))) {
        f.has_thickness = true;
        if (!range(*x, "thickness", f.thickness_min, f.thickness_max))
          return false;
      }
      if (t.find("sediments") && !t.find("fraction"))
        return fail(*t.find("sediments"), "[[facies]] sediments needs "
          "fraction = [min, max] (part of the deposit made of them)");
      if ((x = t.find("fraction"))) {
        if (!t.find("sediments"))
          return fail(*x, "[[facies]] fraction needs sediments (the grain "
            "classes counted, 1 = SED1, ...)");
        f.has_fraction = true;
        if (!range(*x, "fraction", f.fraction_min, f.fraction_max))
          return false;
        Vec s;
        if (!vector(*t.find("sediments"), "sediments", s))
          return false;
        for (double k : s) {
          if (k != std::floor(k))
            return fail(*t.find("sediments"), "[[facies]] sediments must "
              "be whole numbers (1 = SED1, ...)");
          f.sediments.push_back((int)k);
        }
      }
      double net = 0;
      if ((x = t.find("net")) && !flag(*x, "net", net))
        return false;
      f.net = net > 0;
      return true;
    });
}

bool RunReader::readGroups(const Value& root, const std::string& name,
    const std::set<std::string>& keys, const char* required,
    const std::function<void(size_t)>& resize, const GroupFn& one) {
  const Value* v = root.find(name);
  if (!v)
    return true;
  std::vector<Value> tabs;
  if (v->isTable())
    tabs.push_back(*v);
  else if (v->isArray() && v->tableArray)
    tabs = v->items;
  else
    return fail(*v, name + " must be a table [" + name + "] or tables [[" +
      name + "]]");
  for (auto& t : tabs) {
    if (!mergeIncludes(t) || !checkKeys(t, name, keys))
      return false;
    if (!t.find(required))
      return fail(t, "[" + name + "] needs " + required);
  }
  resize(tabs.size());
  for (size_t ig = 0; ig < tabs.size(); ig++)
    if (!one(tabs[ig], ig))
      return false;
  return true;
}

/// Maps of the groups of a process as one volume (one slice per group;
/// none given: no rows and columns)
bool groupMaps(const std::vector<Grid>& maps, Volume& vol, std::string& err) {
  arma::uword nx = 0, ny = 0;
  for (const Grid& m : maps)
    if (!m.empty()) {
      nx = m.n_rows;
      ny = m.n_cols;
      break;
    }
  vol.ones(nx, ny, maps.size()); // A group without a map: uniform (x 1)
  for (size_t i = 0; i < maps.size(); i++) {
    if (maps[i].empty())
      continue;
    if (maps[i].n_rows != nx || maps[i].n_cols != ny) {
      err = "the maps of the groups differ in size";
      return false;
    }
    vol.slice(i) = maps[i];
  }
  return true;
}

bool RunReader::readProcesses(const Value& root) {
  std::vector<Grid> maps;
  auto mapsOf = [&](size_t n) { maps.assign(n, Grid()); };
  const Value* x;

  // Dispersion
  std::vector<SlopeDispersionGroup>& d = in_.disp;
  if (const Value* dv = root.find("dispersion")) {
    // The old key is refused with its own message, before the check of
    // the keys
    std::vector<Value> tabs;
    if (dv->isTable())
      tabs.push_back(*dv);
    else if (dv->isArray() && dv->tableArray)
      tabs = dv->items;
    for (size_t i = 0; i < tabs.size(); i++)
      if (const Value* f = tabs[i].find("factor"))
        return fail(*f, slopeFactorRefused((int)i + 1));
  }
  if (!readGroups(root, "dispersion",
      {"diffusivity", "level_curve", "time_curve", "map"}, "diffusivity",
      [&](size_t n) { d.assign(n, SlopeDispersionGroup()); },
      [&](const Value& t, size_t i) {
        const Value& dv = *t.find("diffusivity");
        if (dv.isNumber()) {
          d[i].diffusivity.assign(1, toNumber(dv.text));
        } else {
          Vec v;
          if (!vector(dv, "diffusivity", v))
            return false;
          d[i].diffusivity.assign(v.begin(), v.end());
        }
        return (!(x = t.find("level_curve")) ||
            curve(*x, "level_curve", d[i].level_curve)) &&
          (!(x = t.find("time_curve")) ||
            curve(*x, "time_curve", d[i].time_curve)) &&
          (!(x = t.find("map")) || map(*x, "map", false, d[i].map));
      }))
    return false;

  // Growth
  GrowthInput& g = in_.growth;
  // A table of named numbers, each with a default
  using Numbers = std::vector<std::pair<const char*, double*>>;
  auto numbersOf = [&](const Value& v, const std::string& name,
      const Numbers& numbers) {
    if (!v.isTable())
      return fail(v, name + " must be a table, { key = number, ... }");
    std::set<std::string> keys;
    for (const auto& n : numbers)
      keys.insert(n.first);
    if (!checkKeys(v, name, keys))
      return false;
    for (const auto& n : numbers) {
      const Value* y = v.find(n.first);
      if (y && !number(*y, n.first, *n.second))
        return false;
    }
    return true;
  };
  auto pieces = [&](const Value& t, const char* name, PiecewiseCurve& c) {
    const Value* v = t.find(name);
    Curve points;
    std::string e;
    if (!v)
      return true;
    if (!curve(*v, name, points))
      return false;
    return PiecewiseCurve::make(points, c, e) ||
      fail(*v, std::string(name) + ": " + e);
  };
  if (!readGroups(root, "growth", {"factor", "sed_id", "level_curve",
      "time_curve", "energy_curve", "orbital_curve", "clarity_curve", "map",
      "factory", "light", "water_motion", "clarity_distance"},
      "factor",
      [&](size_t n) { g.groups.assign(n, GrowthSettings());
        g.sed_id.assign(n, 0.0); },
      [&](const Value& t, size_t i) {
        GrowthSettings& b = g.groups[i];
        if (!number(*t.find("factor"), "factor", b.factor) ||
            ((x = t.find("sed_id")) && !number(*x, "sed_id", g.sed_id[i])) ||
            ((x = t.find("factory")) && !text(*x, "factory", b.factory)) ||
            ((x = t.find("map")) && !map(*x, "map", false, b.map)))
          return false;
        if ((x = t.find("light"))) {
          b.light.emplace();
          if (!numbersOf(*x, "light", {{"extinction", &b.light->extinction},
              {"surface", &b.light->surface},
              {"saturation", &b.light->saturation},
              {"tidal_depth", &b.light->tidal_depth}}))
            return false;
        }
        if ((x = t.find("water_motion"))) {
          b.water_motion.emplace();
          if (!numbersOf(*x, "water_motion",
              {{"full_transfer", &b.water_motion->full_transfer},
              {"still_water", &b.water_motion->still_water},
              {"roughness", &b.water_motion->roughness}}))
            return false;
        }
        if ((x = t.find("clarity_distance"))) {
          b.clarity_distance = 0;
          if (!number(*x, "clarity_distance", *b.clarity_distance))
            return false;
        }
        if (!pieces(t, "level_curve", b.level_curve) ||
            !pieces(t, "time_curve", b.time_curve) ||
            !pieces(t, "clarity_curve", b.clarity_curve) ||
            !pieces(t, "energy_curve", b.energy_curve) ||
            !pieces(t, "orbital_curve", b.orbital_curve))
          return false;
        GrowthFactors factors; // Only to check the settings
        std::vector<std::string> notes;
        std::string e;
        return completeGrowth(b, root.find("wave") != nullptr, factors,
          notes, e) || fail(t, "[[growth]]: " + e);
      }))
    return false;
  if (!g.groups.empty()) {
    double distance = 0;
    std::string e;
    if (!clarityDistance(g.groups, distance, e))
      return fail(*root.find("growth"), "[[growth]]: " + e);
  }

  // Rows of a table of sources
  auto rowsOf = [&](const Value& v, size_t least,
      std::vector<std::vector<double>>& out) {
    Grid grid;
    if (!table(v, "sources", least, grid))
      return false;
    out.assign(grid.n_cols, std::vector<double>());
    for (arma::uword j = 0; j < grid.n_cols; j++)
      out[j].assign(grid.colptr(j), grid.colptr(j) + grid.n_rows);
    return true;
  };

  // Rivers
  if (!readGroups(root, "channel", {"factor", "rework_factor",
      "event_period", "event_duration", "sources", "time_curve",
      "water_curve", "flood_share", "ridge_width", "breakout_height",
      "mud_with_sand", "rock_erodibility", "open_edge"}, "sources",
      [&](size_t n) { in_.rivers.assign(n, RiverGroup()); },
      [&](const Value& t, size_t i) {
        RiverGroup& r = in_.rivers[i];
        r.name = "[[channel]] group " + std::to_string(i + 1);
        r.has_factor = t.find("factor") != nullptr;
        r.has_rework_factor = t.find("rework_factor") != nullptr;
        std::string e;
        if (!checkChannelEvents(t.find("event_period") != nullptr,
            t.find("event_duration") != nullptr, e))
          return fail(t, r.name + ": " + e);
        auto value = [&](const char* key, double& out) {
          const Value* v = t.find(key);
          return !v || number(*v, key, out);
        };
        return value("flood_share", r.flood_share) &&
          value("ridge_width", r.ridge_width) &&
          value("breakout_height", r.breakout_height) &&
          value("mud_with_sand", r.mud_with_sand) &&
          value("rock_erodibility", r.rock_erodibility) &&
          (!(x = t.find("open_edge")) ||
            text(*x, "open_edge", r.open_edge)) &&
          (!(x = t.find("water_curve")) ||
            curve(*x, "water_curve", r.water_curve)) &&
          rowsOf(*t.find("sources"), 3, r.sources) &&
          (!(x = t.find("time_curve")) ||
            curve(*x, "time_curve", r.time_curve));
      }))
    return false;

  // Turbidity currents
  if (!readGroups(root, "turbidity_current", {"sources", "event_period",
      "event_duration", "time_curve", "drag", "mud_strength", "mud_erosion",
      "full_duration"}, "sources",
      [&](size_t n) { in_.turbidity.assign(n, TurbidityGroup()); },
      [&](const Value& t, size_t i) {
        TurbidityGroup& g = in_.turbidity[i];
        auto value = [&](const char* key, double& out) {
          const Value* v = t.find(key);
          return !v || number(*v, key, out);
        };
        double full = 0;
        if (!rowsOf(*t.find("sources"), 4, g.sources) ||
            !value("event_period", g.event_period) ||
            !value("event_duration", g.event_duration) ||
            !value("drag", g.drag) ||
            !value("mud_strength", g.mud_strength) ||
            !value("mud_erosion", g.mud_erosion) ||
            ((x = t.find("full_duration")) &&
             !flag(*x, "full_duration", full)) ||
            ((x = t.find("time_curve")) &&
             !curve(*x, "time_curve", g.time_curve)))
          return false;
        g.full_duration = full != 0;
        return true;
      }))
    return false;

  // Waves: the old keys are refused with their own message, before the
  // check of the keys
  if (const Value* wv = root.find("wave")) {
    std::vector<Value> tabs;
    if (wv->isTable())
      tabs.push_back(*wv);
    else if (wv->isArray() && wv->tableArray)
      tabs = wv->items;
    for (size_t i = 0; i < tabs.size(); i++)
      for (const auto& f : tabs[i].fields) {
        std::string why = refusedWaveKey("[[wave]] " + std::to_string(i + 1),
          f.first);
        if (!why.empty())
          return fail(f.second, why);
      }
  }
  WaveInput& w = in_.wave;
  if (!readGroups(root, "wave", {"sources", "time_curve", "move_sediment"},
      "sources",
      [&](size_t n) { w.groups.assign(n, WaveGroup()); },
      [&](const Value& t, size_t i) {
        WaveGroup& g = w.groups[i];
        Grid rows;
        if (!table(*t.find("sources"), "sources", 3, rows))
          return false;
        std::vector<std::vector<double>> r(rows.n_cols);
        for (arma::uword j = 0; j < rows.n_cols; j++)
          for (arma::uword k = 0; k < rows.n_rows; k++)
            r[j].push_back(rows(k, j));
        std::string e;
        if (!waveSources("[[wave]] " + std::to_string(i + 1), r, g.sources,
            e))
          return fail(*t.find("sources"), e);
        double on = 1;
        if ((x = t.find("move_sediment")) && !flag(*x, "move_sediment", on))
          return false;
        g.move_sediment = on != 0;
        return !(x = t.find("time_curve")) ||
          curve(*x, "time_curve", g.time_curve);
      }))
    return false;
  if (!w.groups.empty()) {
    std::vector<WaveCondition> all;
    for (const WaveGroup& g : w.groups)
      all.insert(all.end(), g.sources.begin(), g.sources.end());
    std::string e;
    if (!checkShares(all, e))
      return fail(*root.find("wave"), e);
  }

  // Vertical tectonics
  if (!readGroups(root, "tectonics", {"factor", "map", "time_curve"},
      "factor", [&](size_t n) { in_.tect.assign(n, Movement()); },
      [&](const Value& t, size_t i) {
        Movement& m = in_.tect[i];
        return number(*t.find("factor"), "factor", m.rate) &&
          (!(x = t.find("map")) || map(*x, "map", false, m.map)) &&
          pieces(t, "time_curve", m.time);
      }))
    return false;

  // Bedrock units
  BedrockUnitInput& bu = in_.bedrock;
  if (!readGroups(root, "bedrock_unit", {"base", "erodibility",
      "fractions"}, "erodibility",
      [&](size_t n) { bu.base.assign(n, 0.0); bu.base_map.assign(n,
        Grid()); bu.erodibility.zeros(n); bu.fractions.assign(n, Vec()); },
      [&](const Value& t, size_t i) {
        if (!(x = t.find("base")))
          return fail(t, "[[bedrock_unit]] needs base (elevation of its "
            "base, m: a number or a map)");
        if (!(x->isNumber() ? number(*x, "base", bu.base[i]) :
            map(*x, "base", false, bu.base_map[i])))
          return false;
        return number(*t.find("erodibility"), "erodibility",
          bu.erodibility(i)) && (!(x = t.find("fractions")) ||
          vector(*x, "fractions", bu.fractions[i]));
      }))
    return false;

  // Faults
  FaultInput& f = in_.fault;
  const std::vector<std::pair<const char*, Vec*>> fnum = {
    {"factor", &f.factor}, {"rake", &f.rake}, {"dip", &f.dip},
    {"hw_side", &f.hw_side}, {"strike", &f.strike},
    {"hw_decay", &f.hw_decay}, {"fw_decay", &f.fw_decay},
    {"fw_ratio", &f.fw_ratio}, {"link_to", &f.link},
    {"link_threshold", &f.link_threshold},
    {"lateral_decay", &f.lateral_decay},
    {"detachment_depth", &f.detach_depth},
    {"shear_angle", &f.shear_angle}, {"tip_depth", &f.tip_depth},
    {"trishear_angle", &f.trishear_angle},
    {"propagation", &f.propagation}, {"bottom_depth", &f.bottom_depth},
    {"flat_depth", &f.flat_depth}, {"fold_width", &f.fold_width}};
  std::set<std::string> fkeys = {"type", "taper", "profile", "lateral",
    "trace", "time_curve"};
  for (const auto& k : fnum)
    fkeys.insert(k.first);
  if (!readGroups(root, "fault", fkeys, "factor",
      [&](size_t n) {
        for (const auto& k : fnum)
          k.second->zeros(n);
        f.type.zeros(n); f.taper.zeros(n); f.profile.zeros(n);
        f.lateral.zeros(n); f.trace.resize(n); f.time_curve.resize(n); },
      [&](const Value& t, size_t i) {
        for (const auto& k : fnum)
          if ((x = t.find(k.first)) && !number(*x, k.first, (*k.second)(i)))
            return false;
        return (!(x = t.find("type")) ||
            choice(*x, "type", kFaultTypes, f.type(i))) &&
          (!(x = t.find("taper")) ||
            choice(*x, "taper", kFaultTapers, f.taper(i))) &&
          (!(x = t.find("profile")) ||
            choice(*x, "profile", kFaultProfiles, f.profile(i))) &&
          (!(x = t.find("lateral")) || flag(*x, "lateral", f.lateral(i))) &&
          (!(x = t.find("trace")) || trace(*x, f.trace[i])) &&
          (!(x = t.find("time_curve")) ||
            curve(*x, "time_curve", f.time_curve[i]));
      }))
    return false;

  // Sheet flow (sed_factor and plume_length: one for all groups)
  SheetFlowInput& s = in_.sflow;
  const Value* once[2] = {nullptr, nullptr};
  const char* oncekeys[2] = {"sed_factor", "plume_length"};
  if (!readGroups(root, "sheet_flow", {"factor", "sed_factor",
      "plume_length", "time_curve", "map"}, "factor",
      [&](size_t n) { s.factor.zeros(n); s.time_curve.resize(n);
        mapsOf(n); },
      [&](const Value& t, size_t i) {
        for (int k = 0; k < 2; k++) {
          const Value* y = t.find(oncekeys[k]);
          if (!y)
            continue;
          if (once[k])
            return fail(*y, std::string(oncekeys[k]) + " of [[sheet_flow]] "
              "is one value for all groups; it is already given at " +
              once[k]->where());
          once[k] = y;
          if (!number(*y, oncekeys[k], k == 0 ? s.sed_factor :
              s.plume_length))
            return false;
        }
        if (!t.find("map"))
          return fail(t, "[sheet_flow] needs map (the sources)");
        return number(*t.find("factor"), "factor", s.factor(i)) &&
          map(*t.find("map"), "map", false, maps[i]) &&
          (!(x = t.find("time_curve")) ||
            curve(*x, "time_curve", s.time_curve[i]));
      }))
    return false;
  if (!s.factor.empty())
    if (!groupMaps(maps, s.map, err))
      return false;
  return true;
}

} // namespace

bool readRunMap(const std::string& path, RunMap& map, std::string& err) {
  GridMap read;
  if (!readGridMap(path, read, err))
    return false;
  map.from = path;
  map.header = std::move(read.header);
  map.values = arma::conv_to<Grid>::from(read.values);
  Node bad;
  if (firstNonFinite(map.values, bad)) {
    err = path + ": the value " + numberText(read.values(bad.x, bad.y)) +
      " is too large for a map";
    return false;
  }
  return true;
}

bool applySetting(Value& root, const std::string& setting,
  std::string& err) {
  size_t eq = setting.find('=');
  std::string path = trim(setting.substr(0, eq));
  if (eq == std::string::npos || path.empty()) {
    err = "setting '" + setting + "' is not path=value";
    return false;
  }
  std::string where = "setting '" + setting + "'";
  Value parsed;
  if (!toml::parseText("v = " + setting.substr(eq + 1), where, parsed,
      err) || parsed.fields.size() != 1) {
    if (err.empty())
      err = where + ": not one TOML value";
    return false;
  }
  Value value = parsed.fields.front().second;
  // Walk the path: names separated by '.', each with indices [n]
  Value* cur = &root;
  size_t pos = 0;
  while (true) {
    size_t end = path.find('.', pos);
    std::string part = path.substr(pos, end == std::string::npos ?
      std::string::npos : end - pos);
    size_t br = part.find('[');
    std::string name = trim(part.substr(0, br));
    if (name.empty() || !cur->isTable()) {
      err = where + ": '" + path.substr(0, pos + part.size()) +
        "' does not name a key of a table";
      return false;
    }
    bool last = end == std::string::npos;
    Value* next = cur->find(name);
    if (!next) {
      if (!last || br != std::string::npos) {
        err = where + ": no '" + name + "' in the run file";
        return false;
      }
      cur->fields.emplace_back(name, Value());
      next = &cur->fields.back().second;
    }
    while (br != std::string::npos) {
      size_t cl = part.find(']', br);
      char* stop = nullptr;
      std::string num = cl == std::string::npos ? "" :
        part.substr(br + 1, cl - br - 1);
      long k = std::strtol(num.c_str(), &stop, 10);
      if (num.empty() || *stop != '\0' || k < 1 || !next->isArray() ||
          k > (long)next->items.size()) {
        err = where + ": '" + part.substr(0, cl == std::string::npos ?
          std::string::npos : cl + 1) + "': no element [" + num + "] (" +
          (next->isArray() ? std::to_string(next->items.size()) +
          " there, counted from 1" : "not an array") + ")";
        return false;
      }
      next = &next->items[k - 1];
      br = part.find('[', cl);
    }
    if (last) {
      value.file = where;
      value.line = 1;
      *next = value;
      return true;
    }
    cur = next;
    pos = end + 1;
  }
}

namespace {

/// Value as text, without file and line
void canonical(const Value& v, std::string& out) {
  out += (char)('0' + (int)v.kind);
  out += v.text;
  out += '\x1f';
  if (v.isArray()) {
    out += std::to_string(v.items.size()) + (v.tableArray ? "T" : "A");
    for (const Value& e : v.items)
      canonical(e, out);
  }
  if (v.isTable()) {
    out += std::to_string(v.fields.size()) + "{";
    for (const auto& f : v.fields) {
      out += f.first;
      out += '=';
      canonical(f.second, out);
    }
  }
  out += '\x1e';
}

} // namespace

bool runFingerprint(const std::string& path,
  const std::vector<std::string>& settings, uint64_t& hash,
  std::string& err) {
  Value root;
  if (!toml::parseFile(path, root, err))
    return false;
  for (const std::string& setting : settings)
    if (!applySetting(root, setting, err))
      return false;
  auto drop = [](Value& t, const std::string& key) {
    auto& f = t.fields;
    f.erase(std::remove_if(f.begin(), f.end(),
      [&](const std::pair<std::string, Value>& e) { return e.first == key; }),
      f.end());
  };
  drop(root, "checkpoint");
  drop(root, "output"); // The result is checked by its bytes
  if (Value* time = root.find("time"))
    if (time->isTable())
      drop(*time, "step_count");
  std::string text;
  canonical(root, text);
  hash = hashBytes(text.data(), text.size());
  return true;
}

bool readRunFile(const std::string& path, ModelInput& in, std::string& err,
  const std::vector<std::string>& settings) {
  if (!hasExtension(path, ".toml")) {
    err = "'" + path + "' is not a .toml file; STDSA run files are TOML "
      "files (see FILE_FORMATS.md)";
    return false;
  }
  Value root;
  if (!toml::parseFile(path, root, err))
    return false;
  for (const std::string& setting : settings)
    if (!applySetting(root, setting, err))
      return false;
  in = ModelInput();
  in.run_dir = runFolder(path);
  RunReader reader(in.run_dir, in);
  if (!reader.read(root)) {
    err = reader.err;
    return false;
  }
  return true;
}

} // namespace stdsa

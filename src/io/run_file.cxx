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
#include "gridb.h"
#include "result_export.h"
#include "toml.h"
#include "../model/model_input.h"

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
  std::filesystem::path path(p);
  if (p.empty() || path.is_absolute())
    return p;
  if (dir.empty())
    return std::filesystem::weakly_canonical(path).string();
  return (std::filesystem::path(dir) / path).string();
}

namespace {

/// Numbers are converted as in the map files: to double, then to float
float toFloat(const std::string& text) {
  return (float)std::strtod(text.c_str(), nullptr);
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

using Names = std::vector<std::pair<const char*, float>>;
const Names kFaultTypes = {{"normal", 1}, {"reverse", 2}, {"dextral", 3},
  {"sinistral", 4}, {"rake", 5}};
const Names kFaultTapers = {{"elliptical", 1}, {"bell", 2}, {"none", 3}};
const Names kFaultProfiles = {{"decay", 1}, {"inclined_shear", 2},
  {"trishear", 3}, {"elastic", 4}, {"fault_bend", 5},
  {"detachment_fold", 6}};
const Names kStructOrders = {{"end", 0}, {"start", 1}};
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
  bool mergeIncludes(Value& tab) {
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
      if (!mergeIncludes(sub))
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

  bool number(const Value& v, const std::string& what, float& out) {
    if (!v.isNumber())
      return fail(v, what + " must be a number, not " + v.kindName());
    out = toFloat(v.text);
    return true;
  }

  bool text(const Value& v, const std::string& what, std::string& out) {
    if (!v.isString())
      return fail(v, what + " must be a string");
    out = v.text;
    return true;
  }

  bool flag(const Value& v, const std::string& what, float& out) {
    if (!v.isBool())
      return fail(v, what + " must be true or false");
    out = v.text == "true" ? 1.0F : 0.0F;
    return true;
  }

  bool choice(const Value& v, const std::string& what, const Names& names,
      float& out) {
    if (v.isNumber()) {
      out = toFloat(v.text);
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
      out(i) = toFloat(v.items[i].text);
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
        out(i, j) = toFloat(x.text);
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

  // A curve: rows of (x, y)
  bool curve(const Value& v, const std::string& what, Curve& out) {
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

  // Maps -------------------------------------------------------------------

  // Compare the header of a map with the model grid; with adopt, take the
  // geometry the model grid does not have yet from the map
  bool checkMapHeader(const MapFile& m, bool adopt) {
    for (const auto& h : m.header) {
      if (h.first == "NX" || h.first == "NY")
        continue; // Checked against the values in readMapFile
      auto it = geom_.find(h.first);
      std::string have, from;
      if (it != geom_.end()) {
        have = it->second;
        from = geomFrom_[h.first];
      }
      else if (adopt) {
        geom_[h.first] = h.second;
        geomFrom_[h.first] = m.path;
        continue;
      }
      else {
        for (const auto& gk : kGeomKeys)
          if (h.first == gk.header)
            have = gk.defval;
        from = "the default";
      }
      if (!sameNumber(have, h.second))
        return fail(m.path + ": " + h.first + " = " + h.second +
          " differs from " + h.first + " = " + have + " (" + from + ")");
    }
    for (const char* k : {"NX", "NY"}) {
      int n = std::string(k) == "NX" ? (int)m.values.n_rows :
        (int)m.values.n_cols;
      auto it = geom_.find(k);
      if (it != geom_.end()) {
        if (std::atoi(it->second.c_str()) != n)
          return fail(m.path + ": the grid has " + k + " = " +
            std::to_string(n) + ", the model has " + k + " = " + it->second +
            " (" + geomFrom_[k] + ")");
      }
      else if (adopt) {
        geom_[k] = std::to_string(n);
        geomFrom_[k] = m.path;
      }
    }
    return true;
  }

  // A map: "file.grid" or { values = [[...], ...] }
  bool map(const Value& v, const std::string& what, bool adopt, Grid& out) {
    MapFile m;
    if (v.isString()) {
      if (!isGridPath(v.text))
        return fail(v, what + ": grid files have the extension .grid "
          "(or .gridb, binary)");
      std::string e;
      if (!readMapFile(path(v.text), m, e))
        return fail(v, e);
      m.path = v.text;
    }
    else if (v.isTable() && v.find("values") && v.fields.size() == 1) {
      if (!rows(*v.find("values"), what, m.values))
        return false;
      m.path = v.where();
    }
    else
      return fail(v, what + " must be a .grid file name or "
        "{ values = [[...], ...] } (rows south to north)");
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
  bool readMaps(const Value& v);
  bool readThrustSequence(const Value& v);
  bool readThermal(const Value& v);
  bool readWaveCurrents(const Value& v);
  bool readCompaction(const Value& v);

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
  std::set<std::string> known = {"title", "output", "postprocess", "export",
    "export_every", "continue_from", "grid", "bathymetry", "sediments",
    "time", "initial_tectonics", "structure", "flexure", "thermal",
    "stream_power", "hillslope", "maps", "thrust_sequence",
    "wave_currents", "compaction", "dispersion", "growth",
    "channel", "wave", "tectonics", "fault", "sheet_flow", "tide"};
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
  if ((v = root.find("postprocess")) &&
      !text(*v, "postprocess", in_.postprocess))
    return false;
  // Export of the result: "file" or ["file", ...] (.pvd, .vts or .nc)
  if ((v = root.find("export"))) {
    std::vector<const Value*> names;
    if (v->isString())
      names.push_back(v);
    else if (v->isArray() && !v->items.empty())
      for (const auto& x : v->items)
        names.push_back(&x);
    else
      return fail(*v, "export must be a file name or an array of file "
        "names (.pvd, .vts or .nc)");
    for (const Value* x : names) {
      if (!x->isString())
        return fail(*x, "export must hold file names (strings)");
      if (!isExportPath(x->text))
        return fail(*x, "export file '" + x->text + "' must end in .pvd, "
          ".vts or .nc");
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
    for (const char* t : {"grid", "bathymetry", "sediments"})
      if (root.find(t))
        return fail(*root.find(t), std::string("[") + t +
          "] is taken from the continue_from file; remove it");
    if (root.find("initial_tectonics"))
      return fail(*root.find("initial_tectonics"), "initial_tectonics is "
        "taken from the continue_from file; remove it");
    in_.continue_from = cont->text;
  }

  // Sediments
  Value sed;
  if ((v = root.find("sediments"))) {
    if (!v->isTable())
      return fail(*v, "sediments must be a table [sediments]");
    sed = *v;
    if (!mergeIncludes(sed) ||
        !checkKeys(sed, "sediments", {"diameters", "base_fractions"}))
      return false;
    if ((v = sed.find("diameters")) &&
        !vector(*v, "diameters", in_.sed_diameters))
      return false;
  }

  if ((v = root.find("grid")) && !readGrid(*v))
    return false;
  if ((v = root.find("bathymetry")) && !readBathymetry(*v))
    return false;

  // Model grid
  auto geom = [&](const char* k, float& out) {
    if (geom_.count(k))
      out = toFloat(geom_[k]);
  };
  geom("CELLSIDE", in_.cellside);
  geom("XORIGIN", in_.xorigin);
  geom("YORIGIN", in_.yorigin);
  geom("ROTATION", in_.rotation);

  // Base sediment fractions: numbers or maps
  if ((v = sed.find("base_fractions"))) {
    if (!v->isArray() || v->items.empty())
      return fail(*v, "base_fractions must be an array (a number or a "
        ".grid file for each sediment)");
    for (const Value& x : v->items) {
      Grid g(1, 1);
      if (x.isNumber())
        g(0, 0) = toFloat(x.text);
      else if (!map(x, "base_fractions", false, g))
        return false;
      in_.base_fractions.push_back(g);
    }
  }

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
  if ((v = root.find("compaction")) && !readCompaction(*v))
    return false;

  // Paths used by the run
  in_.outfile = runPath(in_.outfile, dir_);
  in_.continue_from = runPath(in_.continue_from, dir_);
  in_.bathymetry_import.file = runPath(in_.bathymetry_import.file, dir_);
  for (auto& e : in_.exports)
    e = runPath(e, dir_);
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
  float zfactor = 1;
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
      imp.nx = (int)toFloat(geom_["NX"]);
    if (geom_.count("NY"))
      imp.ny = (int)toFloat(geom_["NY"]);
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
  int nx = std::atoi(geom_["NX"].c_str());
  int ny = std::atoi(geom_["NY"].c_str());
  if (nx < 1 || ny < 1)
    return fail(p, "plane needs nx and ny of 1 or more");
  // Elevations rounded to 9 digits, as in a .grid file
  in_.top.set_size(nx, ny);
  char buf[64];
  for (int iy = 0; iy < ny; iy++)
    for (int ix = 0; ix < nx; ix++) {
      std::snprintf(buf, sizeof(buf), "%.9g",
        z[0] + z[1] * ix * cs + z[2] * iy * cs);
      in_.top(ix, iy) = toFloat(buf);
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
      "step_count", "sealevel_curve"}, t))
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
  if ((x = t.find("step_count")) &&
      !number(*x, "step_count", in_.step_count))
    return false;
  if ((x = t.find("sealevel_curve")) &&
      !curve(*x, "sealevel_curve", in_.sealevel_curve))
    return false;
  return true;
}

bool RunReader::readStructure(const Value& v) {
  Value t;
  if (!single(v, "structure", {"order", "substeps", "fold_layers",
      "fold_depth_step", "stack_thrusts"}, t))
    return false;
  const Value* x;
  float on = 0;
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
  if ((x = t.find("order")) &&
      !choice(*x, "order", kStructOrders, in_.struct_order))
    return false;
  if ((x = t.find("substeps")) &&
      !number(*x, "substeps", in_.struct_substeps))
    return false;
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
  const std::vector<std::pair<const char*, float*>> keys = {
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
  const std::vector<std::pair<const char*, float*>> keys = {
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

bool RunReader::readMaps(const Value& v) {
  Value t;
  if (!single(v, "maps", {"erosion"}, t))
    return false;
  const Value* x;
  float on = 0;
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
      q.slip(0) = toFloat(x->text);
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
  Value t;
  if (!single(v, "wave_currents", {"factor", "sed_factor", "max_depth"}, t))
    return false;
  WaveCurrentInput& w = in_.wave_currents;
  const Value* x = t.find("factor");
  if (!x)
    return fail(t, "[wave_currents] needs factor");
  if (!number(*x, "[wave_currents] factor", w.factor))
    return false;
  if ((x = t.find("sed_factor")) && !number(*x, "sed_factor", w.sed_factor))
    return false;
  if ((x = t.find("max_depth")) && !number(*x, "max_depth", w.max_depth))
    return false;
  return true;
}

bool RunReader::readCompaction(const Value& v) {
  Value t;
  if (!single(v, "compaction", {"porosity", "decay_length"}, t))
    return false;
  for (const char* k : {"porosity", "decay_length"})
    if (!t.find(k))
      return fail(t, std::string("[compaction] needs ") + k +
        " (one value per sediment)");
  return vector(*t.find("porosity"), "porosity", in_.compaction.porosity) &&
    vector(*t.find("decay_length"), "decay_length", in_.compaction.decay);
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
  vol.zeros(nx, ny, maps.size());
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
  DispersionInput& d = in_.disp;
  if (!readGroups(root, "dispersion",
      {"factor", "level_curve", "time_curve", "map"}, "factor",
      [&](size_t n) { d.factor.zeros(n); d.level_curve.resize(n);
        d.time_curve.resize(n); mapsOf(n); },
      [&](const Value& t, size_t i) {
        return number(*t.find("factor"), "factor", d.factor(i)) &&
          (!(x = t.find("level_curve")) ||
            curve(*x, "level_curve", d.level_curve[i])) &&
          (!(x = t.find("time_curve")) ||
            curve(*x, "time_curve", d.time_curve[i])) &&
          (!(x = t.find("map")) || map(*x, "map", false, maps[i]));
      }))
    return false;
  if (!d.factor.empty())
    if (!groupMaps(maps, d.map, err))
      return false;

  // Growth
  GrowthInput& g = in_.growth;
  if (!readGroups(root, "growth", {"factor", "sed_id", "level_curve",
      "time_curve", "energy_curve", "clarity_curve", "map"}, "factor",
      [&](size_t n) { g.factor.zeros(n); g.sed_id.zeros(n);
        g.level_curve.resize(n); g.time_curve.resize(n);
        g.energy_curve.resize(n); g.clarity_curve.resize(n); mapsOf(n); },
      [&](const Value& t, size_t i) {
        return number(*t.find("factor"), "factor", g.factor(i)) &&
          (!(x = t.find("sed_id")) || number(*x, "sed_id", g.sed_id(i))) &&
          (!(x = t.find("level_curve")) ||
            curve(*x, "level_curve", g.level_curve[i])) &&
          (!(x = t.find("time_curve")) ||
            curve(*x, "time_curve", g.time_curve[i])) &&
          (!(x = t.find("energy_curve")) ||
            curve(*x, "energy_curve", g.energy_curve[i])) &&
          (!(x = t.find("clarity_curve")) ||
            curve(*x, "clarity_curve", g.clarity_curve[i])) &&
          (!(x = t.find("map")) || map(*x, "map", false, maps[i]));
      }))
    return false;
  if (!g.factor.empty())
    if (!groupMaps(maps, g.map, err))
      return false;

  // Channels
  ChannelInput& c = in_.channel;
  if (!readGroups(root, "channel", {"factor", "rework_factor",
      "event_period", "event_duration", "sources", "time_curve"}, "factor",
      [&](size_t n) { c.factor.zeros(n); c.rework_factor.zeros(n);
        c.event_period.zeros(n); c.event_duration.zeros(n);
        c.sources.resize(n); c.time_curve.resize(n); },
      [&](const Value& t, size_t i) {
        return number(*t.find("factor"), "factor", c.factor(i)) &&
          (!(x = t.find("rework_factor")) ||
            number(*x, "rework_factor", c.rework_factor(i))) &&
          (!(x = t.find("event_period")) ||
            number(*x, "event_period", c.event_period(i))) &&
          (!(x = t.find("event_duration")) ||
            number(*x, "event_duration", c.event_duration(i))) &&
          (!(x = t.find("sources")) ||
            table(*x, "sources", 3, c.sources[i])) &&
          (!(x = t.find("time_curve")) ||
            curve(*x, "time_curve", c.time_curve[i]));
      }))
    return false;

  // Waves (sed_factor: one for all groups, the last one given)
  WaveInput& w = in_.wave;
  if (!readGroups(root, "wave", {"factor", "sed_factor", "sources",
      "time_curve"}, "factor",
      [&](size_t n) { w.factor.zeros(n); w.sources.resize(n);
        w.time_curve.resize(n); },
      [&](const Value& t, size_t i) {
        return number(*t.find("factor"), "factor", w.factor(i)) &&
          (!(x = t.find("sed_factor")) ||
            number(*x, "sed_factor", w.sed_factor)) &&
          (!(x = t.find("sources")) ||
            table(*x, "sources", 3, w.sources[i])) &&
          (!(x = t.find("time_curve")) ||
            curve(*x, "time_curve", w.time_curve[i]));
      }))
    return false;

  // Vertical tectonics
  TectonicsInput& tc = in_.tect;
  if (!readGroups(root, "tectonics", {"factor", "map", "time_curve"},
      "factor",
      [&](size_t n) { tc.factor.zeros(n); tc.time_curve.resize(n);
        mapsOf(n); },
      [&](const Value& t, size_t i) {
        return number(*t.find("factor"), "factor", tc.factor(i)) &&
          (!(x = t.find("map")) || map(*x, "map", false, maps[i])) &&
          (!(x = t.find("time_curve")) ||
            curve(*x, "time_curve", tc.time_curve[i]));
      }))
    return false;
  if (!tc.factor.empty())
    if (!groupMaps(maps, tc.map, err))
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
          (!(x = t.find("trace")) || curve(*x, "trace", f.trace[i])) &&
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

  // Tides (read; the process is not implemented yet)
  TideInput& td = in_.tide;
  return readGroups(root, "tide", {"factor", "time_curve"}, "factor",
    [&](size_t n) { td.factor.zeros(n); td.time_curve.resize(n); },
    [&](const Value& t, size_t i) {
      return number(*t.find("factor"), "factor", td.factor(i)) &&
        (!(x = t.find("time_curve")) ||
          curve(*x, "time_curve", td.time_curve[i]));
    });
}

} // namespace

bool readMapFile(const std::string& path, MapFile& m, std::string& err) {
  m = MapFile();
  m.path = path;
  std::ifstream fin;
  std::istringstream sin;
  std::istream* inp = &fin;
  if (isGridbPath(path)) { // Binary: as text
    std::string text;
    if (!gridbToText(path, text, err))
      return false;
    sin.str(text);
    inp = &sin;
  }
  else {
    fin.open(path);
    if (!fin.good()) {
      err = "unable to open grid file '" + path + "'";
      return false;
    }
  }
  std::istream& in = *inp;
  static const std::set<std::string> hdr = {"NX", "NY", "CELLSIDE",
    "XORIGIN", "YORIGIN", "ROTATION"};
  std::vector<std::vector<float>> rows;
  std::string s;
  int ln = 0;
  bool data = false;
  auto addRow = [&](const std::string& r) {
    std::istringstream ss(r);
    std::string tok;
    std::vector<float> row;
    while (ss >> tok) {
      char* end = nullptr;
      double x = std::strtod(tok.c_str(), &end);
      if (*end != '\0') {
        err = path + ": row " + std::to_string(rows.size() + 1) + ": '" +
          tok + "' is not a number";
        return false;
      }
      row.push_back((float)x);
    }
    if (!rows.empty() && row.size() != rows.front().size()) {
      err = path + ": row " + std::to_string(rows.size() + 1) + " has " +
        std::to_string(row.size()) + " values, row 1 has " +
        std::to_string(rows.front().size());
      return false;
    }
    rows.push_back(row);
    return true;
  };
  while (std::getline(in, s)) {
    ln++;
    size_t c = s.find('!');
    if (c != std::string::npos)
      s.erase(c);
    s = trim(s);
    if (s.empty())
      continue;
    size_t eq = s.find('=');
    if (eq != std::string::npos) {
      if (data) {
        err = path + ":" + std::to_string(ln) +
          ": a .grid file holds one grid (found a second keyword)";
        return false;
      }
      std::string key = trim(s.substr(0, eq));
      std::string val = trim(s.substr(eq + 1));
      if (hdr.count(key)) {
        char* end = nullptr;
        std::strtod(val.c_str(), &end);
        if (val.empty() || *end != '\0') {
          err = path + ":" + std::to_string(ln) + ": " + key +
            " must be a number";
          return false;
        }
        m.header[key] = val;
        continue;
      }
      m.name = key;
      data = true;
      if (!val.empty() && !addRow(val))
        return false;
      continue;
    }
    if (!data) {
      err = path + ":" + std::to_string(ln) +
        ": values before the grid keyword (e.g. BATHYMETRY =)";
      return false;
    }
    if (!addRow(s))
      return false;
  }
  if (!data || rows.empty() || rows.front().empty()) {
    err = path + ": no grid found";
    return false;
  }
  int nx = (int)rows.front().size(), ny = (int)rows.size();
  for (const char* k : {"NX", "NY"}) {
    auto it = m.header.find(k);
    int n = std::string(k) == "NX" ? nx : ny;
    if (it != m.header.end() && std::atoi(it->second.c_str()) != n) {
      err = path + ": header " + k + " = " + it->second +
        " but the grid has " + std::to_string(n) +
        (std::string(k) == "NX" ? " values per row" : " rows");
      return false;
    }
  }
  m.values.set_size(nx, ny);
  for (int iy = 0; iy < ny; iy++)
    for (int ix = 0; ix < nx; ix++)
      m.values(ix, iy) = rows[iy][ix];
  return true;
}

bool readRunFile(const std::string& path, ModelInput& in, std::string& err) {
  if (!hasExtension(path, ".toml")) {
    err = "'" + path + "' is not a .toml file; STDSA run files are TOML "
      "files (see FILE_FORMATS.md)";
    return false;
  }
  Value root;
  if (!toml::parseFile(path, root, err))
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

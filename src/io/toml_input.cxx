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
    TOML run and parameter files, .grid files
\*---------------------------------------------------------------------------*/

#include "toml_input.h"
#include "toml.h"
#include "gridb.h"
#include "result_export.h"

#include <cctype>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <set>
#include <sstream>

namespace stdsa {

using toml::Value;

// .grid (text) or .gridb (binary) file
bool isGridPath(const std::string& path) {
  return hasExtension(path, ".grid") || hasExtension(path, ".gridb");
}

bool hasExtension(const std::string& path, const std::string& ext) {
  std::string e = std::filesystem::path(path).extension().string();
  for (auto& c : e)
    c = (char)std::tolower((unsigned char)c);
  return e == ext;
}

namespace {

// Path relative to parentstr (as GridInput::relPath does)
std::string resolvePath(const std::string& p, const std::string& parentstr) {
  std::filesystem::path path(p);
  if (path.is_absolute() || parentstr.empty())
    return p;
  return (std::filesystem::path(parentstr) / path).string();
}

std::string trim(const std::string& s) {
  size_t a = s.find_first_not_of(" \t\r");
  if (a == std::string::npos)
    return "";
  size_t b = s.find_last_not_of(" \t\r");
  return s.substr(a, b - a + 1);
}

bool sameNumber(const std::string& a, const std::string& b) {
  return std::strtof(a.c_str(), nullptr) == std::strtof(b.c_str(), nullptr);
}

std::string lower(std::string s) {
  for (auto& c : s)
    c = (char)std::tolower((unsigned char)c);
  return s;
}

// Kinds of values a key can hold
enum class K {
  Str,    // "text"
  Num,    // number
  Vec,    // [a, b, c]
  Table,  // [[a, b], [c, d]] or { include = "file.toml" }
  Grid,   // "file.grid" or { values = [[...], ...] }
  Enum    // name from a list (written as its number) or number
};

struct KeySpec {
  const char* key;
  const char* keyword;
  K kind;
  std::vector<std::pair<const char*, const char*>> names; // For Enum
};

const std::vector<std::pair<const char*, const char*>> kFaultTypes = {
  {"normal", "1"}, {"reverse", "2"}, {"dextral", "3"}, {"sinistral", "4"},
  {"rake", "5"}};
const std::vector<std::pair<const char*, const char*>> kFaultTapers = {
  {"elliptical", "1"}, {"bell", "2"}, {"none", "3"}};

struct GroupSpec {
  const char* table;
  std::vector<KeySpec> keys; // First key opens the group
};

// Process groups of a run, in the order they are written
const std::vector<GroupSpec> kGroups = {
  {"dispersion", {
    {"factor", "DISP_FACTOR", K::Num, {}},
    {"level_curve", "LEVEL_DISP_CURVE", K::Table, {}},
    {"time_curve", "TIME_DISP_CURVE", K::Table, {}},
    {"map", "DISP_MAP", K::Grid, {}}}},
  {"growth", {
    {"factor", "GROWTH_FACTOR", K::Num, {}},
    {"sed_id", "GROWTH_SED_ID", K::Num, {}},
    {"level_curve", "LEVEL_GROWTH_CURVE", K::Table, {}},
    {"time_curve", "TIME_GROWTH_CURVE", K::Table, {}},
    {"energy_curve", "ERG_GROWTH_CURVE", K::Table, {}},
    {"clarity_curve", "CLARITY_GROWTH_CURVE", K::Table, {}},
    {"map", "GROWTH_MAP", K::Grid, {}}}},
  {"channel", {
    {"factor", "CHANNEL_FACTOR", K::Num, {}},
    {"rework_factor", "CHANNEL_REWORK_FACTOR", K::Num, {}},
    {"event_period", "CHANNEL_EVENT_PERIOD", K::Num, {}},
    {"event_duration", "CHANNEL_EVENT_DURATION", K::Num, {}},
    {"sources", "CHANNEL_SOURCES", K::Table, {}},
    {"time_curve", "TIME_CHANNEL_CURVE", K::Table, {}}}},
  {"wave", {
    {"factor", "WAVE_FACTOR", K::Num, {}},
    {"sed_factor", "WAVE_SED_FACTOR", K::Num, {}},
    {"sources", "WAVE_SOURCES", K::Table, {}},
    {"time_curve", "TIME_WAVE_CURVE", K::Table, {}}}},
  {"tectonics", {
    {"factor", "TECT_FACTOR", K::Num, {}},
    {"map", "TECT_MAP", K::Grid, {}},
    {"time_curve", "TIME_TECT_CURVE", K::Table, {}}}},
  {"fault", {
    {"factor", "FAULT_FACTOR", K::Num, {}},
    {"type", "FAULT_TYPE", K::Enum, kFaultTypes},
    {"rake", "FAULT_RAKE", K::Num, {}},
    {"dip", "FAULT_DIP", K::Num, {}},
    {"hw_side", "FAULT_HW_SIDE", K::Num, {}},
    {"strike", "FAULT_STRIKE", K::Num, {}},
    {"hw_decay", "FAULT_HW_DECAY", K::Num, {}},
    {"fw_decay", "FAULT_FW_DECAY", K::Num, {}},
    {"fw_ratio", "FAULT_FW_RATIO", K::Num, {}},
    {"taper", "FAULT_TAPER", K::Enum, kFaultTapers},
    {"trace", "FAULT_TRACE", K::Table, {}},
    {"time_curve", "TIME_FAULT_CURVE", K::Table, {}}}},
  // Experimental: read, but the processes are not implemented yet
  {"sheet_flow", {
    {"factor", "SFLOW_FACTOR", K::Num, {}},
    {"sed_factor", "SFLOW_SED_FACTOR", K::Num, {}}, // One for all groups
    {"time_curve", "TIME_SFLOW_CURVE", K::Table, {}},
    {"map", "SFLOW_SOURCE_MAP", K::Grid, {}}}},
  {"tide", {
    {"factor", "TIDE_FACTOR", K::Num, {}},
    {"time_curve", "TIME_TIDE_CURVE", K::Table, {}}}},
};

// Grid geometry keys: TOML key, keyword, default
struct GeomKey {
  const char* key;
  const char* keyword;
  const char* defval;
};
const std::vector<GeomKey> kGeomKeys = {
  {"cellside", "CELLSIDE", "100"}, {"xorigin", "XORIGIN", "0"},
  {"yorigin", "YORIGIN", "0"}, {"rotation", "ROTATION", "0"},
  {"nx", "NX", ""}, {"ny", "NY", ""}};

class Writer {
public:
  explicit Writer(const std::string& parentstr) : parent_(parentstr) {}

  std::string text;
  std::string err;
  // Model grid: keyword -> value text, and where it was set
  std::map<std::string, std::string> geom;
  std::map<std::string, std::string> geomFrom;

  bool fail(const Value& v, const std::string& msg) {
    err = v.where() + ": " + msg;
    return false;
  }
  bool fail(const std::string& msg) {
    err = msg;
    return false;
  }

  std::string path(const std::string& p) const {
    return resolvePath(p, parent_);
  }

  // Check that all keys of a table are known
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
    Value incval = *inc;
    // Remove the include key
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

  bool number(const Value& v, const std::string& what, std::string& out) {
    if (!v.isNumber())
      return fail(v, what + " must be a number, not " + v.kindName());
    out = v.text;
    return true;
  }

  void line(const std::string& s) {
    text += s;
    text += '\n';
  }

  // Rows of numbers: [[a, b], [c, d]] or [a, b] (one row)
  bool rows(const Value& v, const std::string& what,
    std::vector<std::string>& out) {
    if (!v.isArray() || v.items.empty())
      return fail(v, what + " must be an array of rows, e.g. [[0, 1], [10, 2]]");
    bool nested = v.items.front().isArray();
    std::vector<const Value*> rs;
    if (nested)
      for (const auto& r : v.items)
        rs.push_back(&r);
    else
      rs.push_back(&v);
    for (const Value* r : rs) {
      if (!r->isArray() || r->items.empty())
        return fail(*r, what + ": every row must be an array of numbers");
      std::string s;
      for (const auto& x : r->items) {
        if (!x.isNumber())
          return fail(x, what + ": rows must hold numbers only");
        s += (s.empty() ? "  " : " ") + x.text;
      }
      out.push_back(s);
    }
    return true;
  }

  // A table value: rows, or { include = "file.toml" } holding one array
  bool table(const Value& v, const std::string& what,
    std::vector<std::string>& out) {
    if (v.isTable()) {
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
      return rows(sub.fields.front().second, what + " (from " + inc->text + ")",
        out);
    }
    return rows(v, what, out);
  }

  // Compare a .grid header with the model grid
  bool checkGridHeader(const GridFile& g, bool adopt) {
    for (const auto& h : g.header) {
      if (h.first == "NX" || h.first == "NY")
        continue; // Checked against the data in readGridFile
      auto it = geom.find(h.first);
      std::string have;
      std::string from;
      if (it != geom.end()) {
        have = it->second;
        from = geomFrom[h.first];
      }
      else if (adopt) {
        geom[h.first] = h.second;
        geomFrom[h.first] = g.path;
        continue;
      }
      else {
        for (const auto& gk : kGeomKeys)
          if (h.first == gk.keyword)
            have = gk.defval;
        from = "the default";
      }
      if (!sameNumber(have, h.second))
        return fail(g.path + ": " + h.first + " = " + h.second +
          " differs from " + h.first + " = " + have + " (" + from + ")");
    }
    // Size
    for (const char* k : {"NX", "NY"}) {
      auto it = geom.find(k);
      int n = std::string(k) == "NX" ? g.nx : g.ny;
      if (it != geom.end()) {
        if (std::atoi(it->second.c_str()) != n)
          return fail(g.path + ": the grid has " + k + " = " +
            std::to_string(n) + ", the model has " + k + " = " + it->second +
            " (" + geomFrom[k] + ")");
      }
      else if (adopt) {
        geom[k] = std::to_string(n);
        geomFrom[k] = g.path;
      }
    }
    return true;
  }

  // A grid value: "file.grid" or { values = [[...], ...] }
  bool grid(const Value& v, const std::string& what, bool adopt,
    std::vector<std::string>& out) {
    GridFile g;
    if (v.isString()) {
      if (!isGridPath(v.text))
        return fail(v, what + ": grid files have the extension .grid "
          "(or .gridb, binary)");
      std::string e;
      if (!readGridFile(path(v.text), g, e))
        return fail(v, e);
      g.path = v.text;
    }
    else if (v.isTable() && v.find("values") && v.fields.size() == 1) {
      if (!rows(*v.find("values"), what, g.rows))
        return false;
      g.ny = (int)g.rows.size();
      g.nx = (int)v.find("values")->items.front().items.size();
      for (const auto& r : v.find("values")->items)
        if ((int)r.items.size() != g.nx)
          return fail(r, what + ": all rows must have the same length");
      g.path = v.where();
    }
    else
      return fail(v, what + " must be a .grid file name or "
        "{ values = [[...], ...] } (rows south to north)");
    if (!checkGridHeader(g, adopt))
      return false;
    out = g.rows;
    return true;
  }

  void writeRows(const std::string& keyword, const std::vector<std::string>& r) {
    line(keyword + " =");
    for (const auto& s : r)
      line(s);
  }

  // Write one key of a group or parameter table
  bool writeKey(const KeySpec& ks, const Value& v, const std::string& keyword) {
    std::string t;
    std::vector<std::string> r;
    switch (ks.kind) {
    case K::Str:
      if (!v.isString())
        return fail(v, std::string(ks.key) + " must be a string");
      if (v.text.find('"') != std::string::npos)
        return fail(v, std::string(ks.key) + " must not contain '\"'");
      line(keyword + " = \"" + v.text + "\"");
      return true;
    case K::Num:
      if (!number(v, ks.key, t))
        return false;
      line(keyword + " = " + t);
      return true;
    case K::Vec:
      if (!v.isArray() || v.items.empty())
        return fail(v, std::string(ks.key) + " must be an array of numbers");
      for (const auto& x : v.items) {
        if (!x.isNumber())
          return fail(x, std::string(ks.key) + " must hold numbers only");
        t += " " + x.text;
      }
      line(keyword + " =" + t);
      return true;
    case K::Table:
      if (!table(v, ks.key, r))
        return false;
      writeRows(keyword, r);
      return true;
    case K::Grid:
      if (!grid(v, ks.key, false, r))
        return false;
      writeRows(keyword, r);
      return true;
    case K::Enum:
      if (v.isNumber())
        t = v.text;
      else if (v.isString()) {
        std::string names;
        for (const auto& n : ks.names) {
          if (lower(v.text) == n.first)
            t = n.second;
          names += std::string(names.empty() ? "" : ", ") + n.first;
        }
        if (t.empty())
          return fail(v, std::string(ks.key) + " must be one of: " + names);
      }
      else
        return fail(v, std::string(ks.key) + " must be a name or a number");
      line(keyword + " = " + t);
      return true;
    }
    return true;
  }

  // Write the keys of a table in the order of specs
  bool writeTable(Value tab, const std::string& tname,
    const std::vector<KeySpec>& specs) {
    if (!mergeIncludes(tab))
      return false;
    std::set<std::string> known;
    for (const auto& ks : specs)
      known.insert(ks.key);
    if (!checkKeys(tab, tname, known))
      return false;
    for (const auto& ks : specs) {
      const Value* v = tab.find(ks.key);
      if (v && !writeKey(ks, *v, ks.keyword))
        return false;
    }
    return true;
  }

private:
  std::string parent_;
};

// Tables of a group: [name] (one) or [[name]] (several)
bool groupTables(Writer& w, const Value& v, const std::string& name,
  std::vector<Value>& tabs) {
  if (v.isTable())
    tabs.push_back(v);
  else if (v.isArray() && v.tableArray)
    tabs = v.items;
  else
    return w.fail(v, name + " must be a table [" + name + "] or tables [[" +
      name + "]]");
  return true;
}

bool writeRun(Writer& w, Value root) {
  if (!w.mergeIncludes(root))
    return false;
  std::set<std::string> known = {"title", "output", "postprocess",
    "export", "export_every", "continue_from", "grid", "bathymetry", "sediments", "time",
    "initial_tectonics", "wave_currents"};
  for (const auto& g : kGroups)
    known.insert(g.table);
  if (!w.checkKeys(root, "", known))
    return false;

  const Value* v;
  if ((v = root.find("title")) && !w.writeKey({"title", "", K::Str, {}}, *v, "TITLE"))
    return false;
  if ((v = root.find("output")) && !w.writeKey({"output", "", K::Str, {}}, *v, "OUTFILE"))
    return false;
  if ((v = root.find("postprocess")) &&
      !w.writeKey({"postprocess", "", K::Str, {}}, *v, "POSTPROCESS"))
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
      return w.fail(*v, "export must be a file name or an array of file "
        "names (.pvd, .vts or .nc)");
    std::string t;
    for (const Value* x : names) {
      if (!x->isString() || x->text.find('"') != std::string::npos)
        return w.fail(*x, "export must hold file names (strings)");
      if (!isExportPath(x->text))
        return w.fail(*x, "export file '" + x->text + "' must end in .pvd, "
          ".vts or .nc");
      t += " \"" + x->text + "\"";
    }
    w.line("EXPORT =" + t);
  }
  if ((v = root.find("export_every")) &&
      !w.writeKey({"export_every", "", K::Num, {}}, *v, "EXPORT_EVERY"))
    return false;

  const Value* cont = root.find("continue_from");
  if (cont) {
    if (!cont->isString())
      return w.fail(*cont, "continue_from must be the name of a STDSA "
        "result file (.grid or .gridb)");
    for (const char* t : {"grid", "bathymetry", "sediments"})
      if (root.find(t))
        return w.fail(*root.find(t), std::string("[") + t +
          "] is taken from the continue_from file; remove it");
    if (root.find("initial_tectonics"))
      return w.fail(*root.find("initial_tectonics"), "initial_tectonics is "
        "taken from the continue_from file; remove it");
    w.line("INCLUDE = \"" + cont->text + "\"");
  }

  // Sediment diameters
  Value sed;
  if ((v = root.find("sediments"))) {
    if (!v->isTable())
      return w.fail(*v, "sediments must be a table [sediments]");
    sed = *v;
    if (!w.mergeIncludes(sed) ||
        !w.checkKeys(sed, "sediments", {"diameters", "base_fractions"}))
      return false;
    if ((v = sed.find("diameters")) &&
        !w.writeKey({"diameters", "", K::Vec, {}}, *v, "SED_DIAMETERS"))
      return false;
  }

  // Grid geometry
  Value grid;
  if ((v = root.find("grid"))) {
    if (!v->isTable())
      return w.fail(*v, "grid must be a table [grid]");
    grid = *v;
    std::set<std::string> gk;
    for (const auto& k : kGeomKeys)
      gk.insert(k.key);
    if (!w.mergeIncludes(grid) || !w.checkKeys(grid, "grid", gk))
      return false;
    for (const auto& k : kGeomKeys)
      if ((v = grid.find(k.key))) {
        std::string t;
        if (!w.number(*v, k.key, t))
          return false;
        w.geom[k.keyword] = t;
        w.geomFrom[k.keyword] = "[grid] in " + v->file;
      }
  }

  // Bathymetry
  std::vector<std::string> bathyRows;
  std::string bathyFile, zfactor;
  bool importFile = false;
  if ((v = root.find("bathymetry"))) {
    if (!v->isTable())
      return w.fail(*v, "bathymetry must be a table [bathymetry]");
    Value b = *v;
    if (!w.mergeIncludes(b) ||
        !w.checkKeys(b, "bathymetry", {"file", "values", "plane", "z_factor"}))
      return false;
    int nsrc = (b.find("file") ? 1 : 0) + (b.find("values") ? 1 : 0) +
      (b.find("plane") ? 1 : 0);
    if (nsrc != 1)
      return w.fail(b, "[bathymetry] needs exactly one of file, values, plane");
    if ((v = b.find("z_factor"))) {
      if (!w.number(*v, "z_factor", zfactor))
        return false;
      if (!b.find("file") || isGridPath(b.find("file")->text))
        return w.fail(*v, "z_factor applies to imported X Y Z, .evg or IRAP "
          "files only");
    }
    if ((v = b.find("file"))) {
      if (!v->isString())
        return w.fail(*v, "file must be a file name");
      if (isGridPath(v->text)) {
        if (!w.grid(*v, "bathymetry", true, bathyRows))
          return false;
      }
      else {
        importFile = true;
        bathyFile = v->text;
      }
    }
    else if ((v = b.find("values"))) {
      Value t;
      t.kind = Value::Kind::Table;
      t.file = v->file;
      t.line = v->line;
      t.fields.emplace_back("values", *v);
      if (!w.grid(t, "bathymetry values", true, bathyRows))
        return false;
    }
    else {
      const Value& p = *b.find("plane");
      if (!p.isTable() || !w.checkKeys(p, "bathymetry plane",
          {"z0", "slope_x", "slope_y"}) || !p.find("z0"))
        return w.fail(p, "plane must be { z0 = ..., slope_x = ..., "
          "slope_y = ... } (m, m/m along the grid axes)");
      for (const char* k : {"NX", "NY", "CELLSIDE"})
        if (!w.geom.count(k))
          return w.fail(p, std::string("plane needs ") + lower(k) +
            " in [grid]");
      std::string z0t, sxt = "0", syt = "0";
      if (!w.number(*p.find("z0"), "z0", z0t))
        return false;
      if (p.find("slope_x") && !w.number(*p.find("slope_x"), "slope_x", sxt))
        return false;
      if (p.find("slope_y") && !w.number(*p.find("slope_y"), "slope_y", syt))
        return false;
      double z0 = std::strtod(z0t.c_str(), nullptr);
      double sx = std::strtod(sxt.c_str(), nullptr);
      double sy = std::strtod(syt.c_str(), nullptr);
      double cs = std::strtod(w.geom["CELLSIDE"].c_str(), nullptr);
      int nx = std::atoi(w.geom["NX"].c_str());
      int ny = std::atoi(w.geom["NY"].c_str());
      if (nx < 1 || ny < 1)
        return w.fail(p, "plane needs nx and ny of 1 or more");
      char buf[64];
      for (int iy = 0; iy < ny; iy++) {
        std::string r;
        for (int ix = 0; ix < nx; ix++) {
          std::snprintf(buf, sizeof(buf), " %.9g",
            z0 + sx * ix * cs + sy * iy * cs);
          r += buf;
        }
        bathyRows.push_back(r);
      }
    }
  }

  // Write the grid geometry
  for (const auto& k : kGeomKeys) {
    std::string kw = k.keyword;
    if ((kw == "NX" || kw == "NY") && !importFile)
      continue; // Given by the grid itself
    if (w.geom.count(kw))
      w.line(kw + " = " + w.geom[kw]);
  }
  if (importFile) {
    w.line("BATHYMETRY_FILE = \"" + bathyFile + "\"");
    if (!zfactor.empty())
      w.line("BATHYMETRY_Z_FACTOR = " + zfactor);
  }
  else if (!bathyRows.empty())
    w.writeRows("BATHYMETRY", bathyRows);

  // Base sediment fractions: numbers or grids
  if ((v = sed.find("base_fractions"))) {
    if (!v->isArray() || v->items.empty())
      return w.fail(*v, "base_fractions must be an array (a number or a "
        ".grid file for each sediment)");
    for (size_t i = 0; i < v->items.size(); i++) {
      const Value& x = v->items[i];
      std::string kw = "SED" + std::to_string(i + 1);
      if (x.isNumber())
        w.line(kw + " = " + x.text);
      else {
        std::vector<std::string> r;
        if (!w.grid(x, "base_fractions", false, r))
          return false;
        w.writeRows(kw, r);
      }
    }
  }

  // Initial tectonics (uplift of the initial state, m)
  if ((v = root.find("initial_tectonics"))) {
    std::vector<std::string> r;
    if (!w.grid(*v, "initial_tectonics", false, r))
      return false;
    w.writeRows("TECTONICS", r);
  }

  // Time and sea level
  if ((v = root.find("time"))) {
    if (!v->isTable())
      return w.fail(*v, "time must be a table [time]");
    if (!w.writeTable(*v, "time", {
        {"start", "TIME", K::Num, {}},
        {"sealevel", "SEALEVEL", K::Num, {}},
        {"step_duration", "STEP_DURATION", K::Num, {}},
        {"step_count", "STEP_COUNT", K::Num, {}},
        {"sealevel_curve", "TIME_SEALEVEL_CURVE", K::Table, {}}}))
      return false;
  }

  // Processes
  for (const auto& g : kGroups) {
    if (!(v = root.find(g.table)))
      continue;
    std::vector<Value> tabs;
    if (!groupTables(w, *v, g.table, tabs))
      return false;
    const Value* once = nullptr; // sheet_flow sed_factor: one for all groups
    for (auto& t : tabs) {
      if (std::string(g.table) == "sheet_flow" && t.find("sed_factor")) {
        if (once)
          return w.fail(*t.find("sed_factor"), "sed_factor of [[sheet_flow]] "
            "is one value for all groups; it is already given at " +
            once->where());
        once = t.find("sed_factor");
      }
      if (!w.mergeIncludes(t))
        return false;
      if (!t.find(g.keys.front().key))
        return w.fail(t, std::string("[") + g.table + "] needs " +
          g.keys.front().key);
      if (!w.writeTable(t, g.table, g.keys))
        return false;
    }
  }

  // Wave-induced currents (experimental: read, not implemented yet)
  if ((v = root.find("wave_currents"))) {
    if (!v->isTable() || v->tableArray)
      return w.fail(*v, "wave_currents must be one table [wave_currents]");
    Value t = *v;
    if (!w.mergeIncludes(t) ||
        !w.checkKeys(t, "wave_currents", {"factor", "sed_factor"}))
      return false;
    const Value* f = t.find("factor");
    if (!f)
      return w.fail(t, "[wave_currents] needs factor");
    if (f->isNumber())
      w.line("WAVE_CUR_FACTOR = " + f->text);
    else if (!w.writeKey({"factor", "", K::Vec, {}}, *f, "WAVE_CUR_FACTOR"))
      return false;
    if ((f = t.find("sed_factor")) &&
        !w.writeKey({"sed_factor", "", K::Num, {}}, *f, "WAVE_CUR_SED_FACTOR"))
      return false;
  }
  return true;
}

} // namespace

bool readGridFile(const std::string& path, GridFile& g, std::string& err) {
  g = GridFile();
  g.path = path;
  std::ifstream fin;
  std::istringstream sin;
  std::istream* inp = &fin;
  if (isGridbPath(path)) { // Binary: read as keyword text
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
  std::string s;
  int ln = 0;
  bool data = false;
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
      static const std::set<std::string> hdr = {"NX", "NY", "CELLSIDE",
        "XORIGIN", "YORIGIN", "ROTATION"};
      if (hdr.count(key)) {
        char* end = nullptr;
        std::strtod(val.c_str(), &end);
        if (val.empty() || *end != '\0') {
          err = path + ":" + std::to_string(ln) + ": " + key +
            " must be a number";
          return false;
        }
        g.header[key] = val;
        continue;
      }
      g.name = key;
      data = true;
      if (!val.empty())
        g.rows.push_back("  " + val);
      continue;
    }
    if (!data) {
      err = path + ":" + std::to_string(ln) +
        ": values before the grid keyword (e.g. BATHYMETRY =)";
      return false;
    }
    g.rows.push_back("  " + s);
  }
  if (!data || g.rows.empty()) {
    err = path + ": no grid found";
    return false;
  }
  // Size check
  g.ny = (int)g.rows.size();
  for (size_t i = 0; i < g.rows.size(); i++) {
    std::istringstream ss(g.rows[i]);
    std::string tok;
    int n = 0;
    while (ss >> tok) {
      char* end = nullptr;
      std::strtod(tok.c_str(), &end);
      if (*end != '\0') {
        err = path + ": row " + std::to_string(i + 1) + ": '" + tok +
          "' is not a number";
        return false;
      }
      n++;
    }
    if (i == 0)
      g.nx = n;
    else if (n != g.nx) {
      err = path + ": row " + std::to_string(i + 1) + " has " +
        std::to_string(n) + " values, row 1 has " + std::to_string(g.nx);
      return false;
    }
  }
  for (const char* k : {"NX", "NY"}) {
    auto it = g.header.find(k);
    int n = std::string(k) == "NX" ? g.nx : g.ny;
    if (it != g.header.end() && std::atoi(it->second.c_str()) != n) {
      err = path + ": header " + k + " = " + it->second + " but the grid has " +
        std::to_string(n) + (std::string(k) == "NX" ? " values per row" :
        " rows");
      return false;
    }
  }
  return true;
}

bool tomlRunToKeywords(const std::string& path, const std::string& parentstr,
  std::string& text, std::string& err) {
  Value root;
  if (!toml::parseFile(path, root, err))
    return false;
  Writer w(parentstr);
  if (!writeRun(w, root)) {
    err = w.err;
    return false;
  }
  text = w.text;
  return true;
}

} // namespace stdsa

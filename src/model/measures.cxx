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
    Measures of a finished run
\*---------------------------------------------------------------------------*/

#include "measures.h"
#include "../core/strata.h"
#include "../io/run_file.h"

#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <limits>
#include <set>

namespace stdsa {

namespace {

using toml::Value;

const char* const kKinds[] = {"thickness", "volume", "fraction",
  "net_to_gross", "elevation", "shoreline", "thickness_misfit",
  "surface_misfit"};

bool number(const Value& v, const std::string& what, double& x,
    std::string& err) {
  if (!v.isNumber()) {
    err = v.where() + ": " + what + " must be a number, not " + v.kindName();
    return false;
  }
  x = (double)std::strtod(v.text.c_str(), nullptr);
  return true;
}

/// x = number or [min, max]
bool range(const Value& v, const std::string& what, double& a, double& b,
    std::string& err) {
  if (v.isNumber()) {
    if (!number(v, what, a, err))
      return false;
    b = a;
    return true;
  }
  if (!v.isArray() || v.items.size() != 2) {
    err = v.where() + ": " + what + " must be a number or [min, max]";
    return false;
  }
  if (!number(v.items[0], what, a, err) || !number(v.items[1], what, b, err))
    return false;
  if (b < a) {
    err = v.where() + ": " + what + " = [min, max] with max < min";
    return false;
  }
  return true;
}

/// Node range [i0, i1] of a region side (empty if i1 < i0)
void nodes(bool has, double a, double b, double cellside, int n, int& i0,
    int& i1) {
  if (!has) {
    i0 = 0;
    i1 = n - 1;
    return;
  }
  if (a == b) { // Nearest node
    int i = (int)std::floor(a / cellside + 0.5);
    i0 = i1 = i < 0 ? 0 : (i > n - 1 ? n - 1 : i);
    return;
  }
  i0 = (int)std::ceil(a / cellside - 1e-4);
  i1 = (int)std::floor(b / cellside + 1e-4);
  if (i0 < 0)
    i0 = 0;
  if (i1 > n - 1)
    i1 = n - 1;
}

} // namespace

bool readMeasures(const Value& root, std::vector<Measure>& measures,
    std::string& err, const std::string& dir) {
  measures.clear();
  const Value* list = root.find("measure");
  if (!list)
    return true;
  if (!list->isArray() || !list->tableArray) {
    err = list->where() + ": measures are [[measure]] tables";
    return false;
  }
  std::set<std::string> names;
  for (const Value& t : list->items) {
    Measure m;
    for (const auto& f : t.fields) {
      const std::string& k = f.first;
      const Value& v = f.second;
      if (k == "name" || k == "kind" || k == "from" || k == "map") {
        if (!v.isString()) {
          err = v.where() + ": " + k + " must be a string";
          return false;
        }
        (k == "name" ? m.name : k == "kind" ? m.kind : k == "from" ? m.from :
          m.map) = v.text;
      }
      else if (k == "sediments") {
        if (!v.isArray()) {
          err = v.where() + ": sediments must be an array of numbers";
          return false;
        }
        for (const Value& e : v.items) {
          double s;
          if (!number(e, "sediments", s, err))
            return false;
          if (s < 1 || s != std::floor(s)) {
            err = e.where() + ": sediments are numbered from 1";
            return false;
          }
          m.sediments.push_back((int)s);
        }
      }
      else if (k == "sources") {
        std::vector<Value> items = v.isArray() ? v.items :
          std::vector<Value>{v};
        for (const Value& e : items) {
          if (!e.isString()) {
            err = e.where() + ": sources must be a name or an array of "
              "names (of [provenance] sources)";
            return false;
          }
          m.sources.push_back(e.text);
        }
      }
      else if (k == "cutoff") {
        if (!number(v, k, m.cutoff, err))
          return false;
      }
      else if (k == "x") {
        if (!range(v, k, m.x0, m.x1, err))
          return false;
        m.has_x = true;
      }
      else if (k == "y") {
        if (!range(v, k, m.y0, m.y1, err))
          return false;
        m.has_y = true;
      }
      else {
        err = v.where() + ": unknown key '" + k + "' in [[measure]] (name, "
          "kind, sediments, sources, cutoff, from, map, x, y)";
        return false;
      }
    }
    if (m.name.empty() || m.kind.empty()) {
      err = t.where() + ": a [[measure]] needs name and kind";
      return false;
    }
    if (m.name.find_first_of(", \t\"") != std::string::npos ||
        !names.insert(m.name).second) {
      err = t.where() + ": measure name '" + m.name + "' is used twice or "
        "holds a comma, quote or space";
      return false;
    }
    bool known = false;
    for (const char* k : kKinds)
      known = known || m.kind == k;
    if (!known) {
      err = t.where() + ": kind must be \"thickness\", \"volume\", "
        "\"fraction\", \"net_to_gross\", \"elevation\", \"shoreline\", "
        "\"thickness_misfit\" or \"surface_misfit\"";
      return false;
    }
    bool misfit = m.kind == "thickness_misfit" || m.kind == "surface_misfit";
    if (misfit != !m.map.empty()) {
      err = t.where() + ": map is " + (misfit ? "needed by" : "only for") +
        " kind = \"thickness_misfit\" and \"surface_misfit\"";
      return false;
    }
    if (misfit) {
      RunMap f;
      if (!readRunMap(runPath(m.map, dir), f, err))
        return false;
      m.observed = std::move(f.values);
    }
    if (m.from != "west" && m.from != "east" && m.from != "south" &&
        m.from != "north") {
      err = t.where() + ": from must be \"west\", \"east\", \"south\" or "
        "\"north\"";
      return false;
    }
    measures.push_back(m);
  }
  return true;
}

bool readMeasureFile(const std::string& path, std::vector<Measure>& measures,
    std::string& err) {
  Value root;
  if (!toml::parseFile(path, root, err))
    return false;
  if (!readMeasures(root, measures, err, runFolder(path)))
    return false;
  if (measures.empty()) {
    err = path + ": no [[measure]] tables";
    return false;
  }
  return true;
}

std::vector<double> computeMeasures(const std::vector<Measure>& measures,
    const Strata& strata, const Grid& top, double cellside,
    double sealevel) {
  const double nan = std::numeric_limits<double>::quiet_NaN();
  int nx = strata.nx(), ny = strata.ny();
  int nsed = strata.types();
  std::vector<double> sed(nsed);
  std::vector<double> values;
  for (const Measure& m : measures) {
    int ix0, ix1, iy0, iy1;
    nodes(m.has_x, m.x0, m.x1, cellside, nx, ix0, ix1);
    nodes(m.has_y, m.y0, m.y1, cellside, ny, iy0, iy1);
    std::vector<bool> chosen(nsed, m.sediments.empty());
    for (int s : m.sediments)
      if (s <= nsed)
        chosen[s - 1] = true;
    if (ix1 < ix0 || iy1 < iy0) {
      values.push_back(nan);
      continue;
    }
    if (m.kind == "shoreline") {
      bool alongx = m.from == "west" || m.from == "east";
      bool reverse = m.from == "east" || m.from == "north";
      int a0 = alongx ? iy0 : ix0, a1 = alongx ? iy1 : ix1;
      int b0 = alongx ? ix0 : iy0, b1 = alongx ? ix1 : iy1;
      double sum = 0;
      int count = 0;
      for (int a = a0; a <= a1; a++)
        for (int k = 0; k <= b1 - b0; k++) {
          int b = reverse ? b1 - k : b0 + k;
          double z = alongx ? top(b, a) : top(a, b);
          if (z < sealevel) {
            sum += (double)b * cellside / 1000.0;
            count++;
            break;
          }
        }
      values.push_back(count > 0 ? sum / count : nan);
      continue;
    }
    bool misfit = m.kind == "thickness_misfit" || m.kind == "surface_misfit";
    if (misfit && (m.observed.n_rows != top.n_rows ||
        m.observed.n_cols != top.n_cols)) {
      values.push_back(nan);
      continue;
    }
    double area = (double)cellside * cellside;
    double all = 0, part = 0, net = 0, surface = 0, square = 0;
    int count = 0, mapped = 0;
    for (int iy = iy0; iy <= iy1; iy++)
      for (int ix = ix0; ix <= ix1; ix++) {
        surface += top(ix, iy);
        count++;
        double here = 0; // Deposit of the sediments listed at the node
        for (int layer = 1; layer <= strata.layers(); layer++) {
          strata.volumes((long)iy * nx + ix, layer, sed.data());
          double h = 0, c = 0;
          for (int is = 0; is < nsed; is++) {
            h += sed[is];
            if (chosen[is])
              c += sed[is];
          }
          all += h;
          part += c;
          here += c;
          if (h > 0 && c >= m.cutoff * h)
            net += h;
        }
        if (misfit && std::isfinite(m.observed(ix, iy))) {
          double d = (m.kind == "surface_misfit" ? top(ix, iy) : here) -
            m.observed(ix, iy);
          square += d * d;
          mapped++;
        }
      }
    double v = nan;
    if (m.kind == "thickness")
      v = part / count;
    else if (m.kind == "volume")
      v = part * area / 1e9;
    else if (m.kind == "fraction")
      v = all > 0 ? part / all : nan;
    else if (m.kind == "net_to_gross")
      v = all > 0 ? net / all : nan;
    else if (m.kind == "elevation")
      v = surface / count;
    else if (misfit)
      v = mapped > 0 ? std::sqrt(square / mapped) : nan;
    values.push_back(v);
  }
  return values;
}

std::string measureText(double v) {
  if (std::isnan(v))
    return "nan";
  char buf[32];
  std::snprintf(buf, sizeof buf, "%.6g", v);
  return buf;
}

bool writeMeasures(const std::string& path,
    const std::vector<Measure>& measures, const std::vector<double>& values) {
  std::ofstream out(path);
  if (!out)
    return false;
  out << "measure,value\n";
  for (size_t i = 0; i < measures.size() && i < values.size(); i++)
    out << measures[i].name << "," << measureText(values[i]) << "\n";
  out.close(); // A full disk may show only now
  return (bool)out;
}

} // namespace stdsa

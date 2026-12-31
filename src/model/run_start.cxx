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

\*---------------------------------------------------------------------------*/

#include "model/run_start.h"

#include <algorithm>
#include <cmath>
#include <cstring>

#include "core/grid_checks.h"
#include "core/number_text.h"
#include "io/surface_names.h"

namespace stdsa {

namespace {

/// Diameter of the one grain class of a run without [sediments], mm
constexpr double kDefaultDiameter = 0.25;

/// Greatest misfit between the columns and the last surface, m
constexpr double kStartTolerance = 1e-9;

std::string sizeText(arma::uword nx, arma::uword ny) {
  return std::to_string(nx) + " x " + std::to_string(ny);
}

std::string nodeText(long node, long nx) {
  return "node (" + std::to_string(node % nx) + ", " +
         std::to_string(node / nx) + ")";
}

/// Name of the fractions of a grain class, from 0
std::string fractionName(int k) { return "SED" + std::to_string(k + 1); }

/// Divides by the sum. False if a value is negative or not finite, or if
/// all are 0
bool normalise(std::vector<double>& parts) {
  double sum = 0;
  for (const double p : parts) {
    if (!std::isfinite(p) || p < 0) return false;
    sum += p;
  }
  if (!(sum > 0) || !std::isfinite(sum)) return false;
  for (double& p : parts) p /= sum;
  // What rounding leaves goes to the greatest part, so that the sum is 1
  double off = 1;
  for (const double p : parts) off -= p;
  *std::max_element(parts.begin(), parts.end()) += off;
  return true;
}

/// The fractions of the classes as fractions of the types of one source
std::vector<double> asTypes(const std::vector<double>& classes,
                            const GrainSources& sources) {
  std::vector<double> types(classes.size() * sources.count, 0.0);
  for (std::size_t k = 0; k < classes.size(); ++k)
    types[k * sources.count + sources.basement] = classes[k];
  return types;
}

/// Maps that describe a run and not one of its layers. They are made anew
/// or written only after the last step
bool isLeftBehind(const std::string& name) {
  static const char* const names[] = {
      "FACIES", "FAULT_BURIED", "EROSION", "EXHUMATION", "HORIZON_SHIFT",
      "HORIZON_DX", "HORIZON_DY", "BACKSTRIP_THICKNESS",
      "BACKSTRIP_SUBSIDENCE", "CEMENT_FRACTION", "NET_TO_GROSS",
      "NET_THICKNESS", "CONNECTED_FRACTION", "NET_BODY"};
  for (const char* n : names)
    if (name == n) return true;
  return name.compare(0, 5, "PROV_") == 0;
}

/// Maps of a place, which do not go with the columns
bool isOfPlace(const std::string& name) {
  static const char* const names[] = {
      "TECTONICS", "FAULT_THROW", "FLEX_DEFLECTION", "THERMAL_SUBS",
      "SALT_THICKNESS", "SALT_ROOF", "BEDROCK_UNIT_MAP"};
  for (const char* n : names)
    if (name == n) return true;
  return false;
}

const Grid* mapOf(const ResultSteps& result, int step,
                  const std::string& name) {
  const auto& maps = result.maps[step];
  const auto found = maps.find(name);
  return found == maps.end() ? nullptr : &found->second;
}

/// Node from which the layer of a node came, to the nearest cell
long sourceNode(const ResultSteps& result, int step, long node) {
  if (result.dx.empty() || result.dy.empty()) return node;
  const Grid& dx = result.dx[step];
  const Grid& dy = result.dy[step];
  if (dx.is_empty() || dy.is_empty()) return node;
  const long nx = result.nx, ny = result.ny;
  const long ix = node % nx - std::lround(dx[node] / result.cellside);
  const long iy = node / nx - std::lround(dy[node] / result.cellside);
  return std::clamp(ix, 0L, nx - 1) + std::clamp(iy, 0L, ny - 1) * nx;
}

Grid movedMap(const ResultSteps& result, int step, const Grid& map) {
  Grid moved(map.n_rows, map.n_cols);
  for (long n = 0; n < static_cast<long>(map.n_elem); ++n)
    moved[n] = map[sourceNode(result, step, n)];
  return moved;
}

/// A layer that rose by less than this was too thin for its composition to
/// be written: the result then holds that of the bed surface, m
constexpr double kThinLayer = 1e-6;

/// Composition of the active layer from what the last step has written.
/// `cover` is the part of the bed that deposits cover
void activeComposition(const std::vector<double>& written, bool of_bed,
                       double cover, const double* rock,
                       std::vector<double>& active) {
  active = written;
  if (!of_bed || cover >= 1) return;
  // The bed surface is a mixture of the active layer and of bare rock
  std::vector<double> parts(written.size());
  for (std::size_t k = 0; k < parts.size(); ++k)
    parts[k] = std::max(written[k] - (1 - cover) * rock[k], 0.0);
  if (normalise(parts)) active = parts;
}

/// Lays the layers between the surfaces into columns of bare rock. A surface
/// that lies below an earlier one has cut it. The top of the column is the
/// active layer. All in it is mixed, so it has the composition that the last
/// step has written, and the layers below keep theirs
bool buildColumns(const std::vector<StartLayer>& layers, double active_layer,
                  const GrainSources& sources, Strata& strata,
                  std::string& error) {
  const int count = static_cast<int>(layers.size()) - 1;
  const long nodes = static_cast<long>(strata.nx()) * strata.ny();
  const int classes = strata.classes(), types = strata.types();
  if (count == 0) return true;

  std::vector<double> rock(nodes * types), lost(nodes),
      active(nodes * types, 0.0);
  std::vector<std::vector<double>> volume(count), share(count);
  for (int j = 0; j < count; ++j) {
    volume[j].assign(nodes * types, 0.0);
    share[j].assign(nodes, 0.0);
  }
  std::vector<double> base(count + 1), parts(classes), mixed;
  // The columns keep the shares of the active layer as multiples of its last
  // bit, so that they add up without rounding
  const double bit = active_layer - std::nextafter(active_layer, 0.0);
  for (long n = 0; n < nodes; ++n) {
    std::copy_n(strata.rock(n), types, &rock[n * types]);
    // Where the surfaces lie after the later ones have cut them
    base[count] = layers[count].surface[n];
    for (int j = count - 1; j >= 0; --j)
      base[j] = std::min(base[j + 1], layers[j].surface[n]);
    lost[n] = layers[0].surface[n] - base[0];
    const double deposits = base[count] - base[0];
    if (!(deposits > 0)) continue;

    const auto composition = [&](int j) {
      for (int k = 0; k < classes; ++k) parts[k] = layers[j].fractions[k][n];
      normalise(parts);
    };
    composition(0);
    const std::vector<double> bare = parts;
    composition(count);
    const double rise =
        layers[count].surface[n] - layers[count - 1].surface[n];
    activeComposition(parts, rise < kThinLayer,
                      std::min(deposits / active_layer, 1.0), bare.data(),
                      mixed);
    double held = 0;
    for (int j = count; j >= 1; --j) {
      const double thickness = base[j] - base[j - 1];
      const bool full = held + thickness > active_layer;
      const double in = full ? active_layer - held
                             : std::round(thickness / bit) * bit;
      share[j - 1][n] = in;
      held += in;
      if (!full) continue;
      composition(j);
      const std::vector<double> below = asTypes(parts, sources);
      for (int t = 0; t < types; ++t)
        volume[j - 1][n * types + t] = (thickness - in) * below[t];
    }
    const std::vector<double> top = asTypes(mixed, sources);
    for (int t = 0; t < types; ++t) active[n * types + t] = held * top[t];
  }

  // In the order of Strata::visit()
  std::vector<const std::vector<double>*> arrays = {&rock, &lost, &active};
  for (int j = 0; j < count; ++j) {
    arrays.push_back(&volume[j]);
    arrays.push_back(&share[j]);
  }
  std::size_t next = 0;
  return strata.restore(
      count,
      [&](void* to, std::size_t bytes) {
        if (next == arrays.size() ||
            bytes != arrays[next]->size() * sizeof(double))
          return false;
        std::memcpy(to, arrays[next++]->data(), bytes);
        return true;
      },
      error);
}

bool columnsFor(int nx, int ny, int classes, const GrainSources& sources,
                double active_layer, Strata& strata, std::string& error) {
  if (nx < 1 || ny < 1) {
    error = "the surface has no nodes";
    return false;
  }
  return Strata::make(nx, ny, classes, sources.count, active_layer, strata,
                      error);
}

/// Value of a map at a node, or the one value for all nodes
double valueAt(const Grid& g, long node) {
  return g.n_elem == 1 ? g[0] : g[node];
}

/// Checks a value or map of the settings against the surface: its size, and
/// no value below 0
void checkParts(const Grid& f, const Grid& top, const std::string& name,
                std::vector<std::string>& faults) {
  if (f.n_elem != 1 && !top.is_empty() &&
      (f.n_rows != top.n_rows || f.n_cols != top.n_cols))
    faults.push_back(name + " is a map of " + sizeText(f.n_rows, f.n_cols) +
                     " nodes; the surface has " +
                     sizeText(top.n_rows, top.n_cols));
  for (const double v : f)
    if (!std::isfinite(v) || v < 0) {
      faults.push_back(name + " must be 0 or more everywhere");
      break;
    }
}

/// Lays the loose layers of the settings on the rock, the lowest one first,
/// and books them as layers of the start
bool layStartLayers(const ModelInput& in, const GrainSources& sources,
                    RunStart& made, std::string& error) {
  const int count = static_cast<int>(in.start_layers.size());
  const int classes = made.strata.classes(), types = made.strata.types();
  const long nodes = static_cast<long>(in.top.n_elem);
  const auto nx = in.top.n_rows, ny = in.top.n_cols;
  // The surfaces, from that of the settings down
  std::vector<Grid> surfaces(count + 1);
  surfaces[count] = in.top;
  for (int j = count; j >= 1; --j) {
    const Grid& thickness = in.start_layers[count - j].thickness;
    surfaces[j - 1] = surfaces[j];
    for (long n = 0; n < nodes; ++n)
      surfaces[j - 1][n] -= valueAt(thickness, n);
  }
  std::vector<double> parts(classes), volume(types), bed(types);
  for (int j = 0; j <= count; ++j) {
    StartLayer layer;
    // Their age is not known. The times of a result must rise, so each layer
    // is booked one step before the next
    layer.time = made.time - (count - j) * in.step_duration;
    layer.sealevel = made.sealevel;
    layer.surface = surfaces[j];
    layer.fractions.assign(classes, Grid(nx, ny));
    if (j > 0) made.strata.beginLayer();
    for (long n = 0; n < nodes; ++n) {
      double thickness = 0;
      if (j > 0) {
        const StartLayerInput& given = in.start_layers[count - j];
        for (int k = 0; k < classes; ++k)
          parts[k] = valueAt(given.fractions[k], n);
        // What the surfaces have between them, so that the columns add up
        thickness = surfaces[j][n] - surfaces[j - 1][n];
        if (!normalise(parts)) {
          error = "[[start_layer]] " + std::to_string(count - j + 1) +
                  ": no sediment at " + nodeText(n, nx);
          return false;
        }
        volume = asTypes(parts, sources);
        for (double& v : volume) v *= thickness;
        if (thickness > 0) made.strata.layDown(n, volume.data());
      }
      // As with every layer of a result: where it is missing, that of the bed
      if (thickness < kThinLayer) {
        made.strata.surface(n, bed.data());
        for (int k = 0; k < classes; ++k)
          parts[k] = bed[k * sources.count + sources.basement];
      }
      for (int k = 0; k < classes; ++k) layer.fractions[k][n] = parts[k];
    }
    made.layers.push_back(std::move(layer));
  }
  made.surfaces = std::move(surfaces);
  return true;
}

} // namespace

void checkStartInput(ModelInput& in, std::vector<std::string>& faults,
                     std::vector<std::string>& remarks) {
  const auto fault = [&](const std::string& text) { faults.push_back(text); };
  const std::size_t given = in.base_fractions.size();
  if (in.sed_diameters.is_empty()) {
    if (given > 1) {
      fault("[sediments] diameters: missing; base_fractions name " +
            std::to_string(given) + " sediments");
    }
    else {
      in.sed_diameters = Vec(1);
      in.sed_diameters[0] = kDefaultDiameter;
      remarks.push_back("no [sediments] diameters: one sediment of " +
                        numberText(kDefaultDiameter) + " mm");
    }
  }
  for (arma::uword k = 0; k < in.sed_diameters.n_elem; ++k)
    if (!std::isfinite(in.sed_diameters[k]) || !(in.sed_diameters[k] > 0))
      fault("[sediments] diameters: value " + std::to_string(k + 1) +
            " must be above 0");
  if (!std::isfinite(in.active_layer) || !(in.active_layer > 0))
    fault("[sediments] active_layer must be above 0");
  if (!std::isfinite(in.cellside) || !(in.cellside > 0))
    fault("[grid] cellside must be above 0");
  if (!in.top.is_empty()) {
    Node where;
    if (firstNonFinite(in.top, where))
      fault("the start surface has no finite height at node (" +
            std::to_string(where.x) + ", " + std::to_string(where.y) + ")");
  }

  if (given == 0) {
    if (in.continue_from.empty() && in.sed_diameters.n_elem > 1)
      remarks.push_back("no [sediments] base_fractions: the rock sheds equal "
                        "parts of all sediments");
  }
  else if (given != in.sed_diameters.n_elem && !in.sed_diameters.is_empty()) {
    fault("[sediments] base_fractions: " + std::to_string(given) +
          " values for " + std::to_string(in.sed_diameters.n_elem) +
          " diameters; give one for each sediment");
  }
  for (std::size_t k = 0; k < given; ++k) {
    checkParts(in.base_fractions[k], in.top,
               "[sediments] base_fractions: value " + std::to_string(k + 1),
               faults);
  }
  for (std::size_t j = 0; j < in.start_layers.size(); ++j) {
    const StartLayerInput& layer = in.start_layers[j];
    const std::string name = "[[start_layer]] " + std::to_string(j + 1);
    if (layer.thickness.is_empty())
      fault(name + ": thickness is missing");
    checkParts(layer.thickness, in.top, name + ": thickness", faults);
    if (layer.fractions.size() != in.sed_diameters.n_elem)
      fault(name + ": " + std::to_string(layer.fractions.size()) +
            " fractions for " + std::to_string(in.sed_diameters.n_elem) +
            " sediments; give one for each sediment");
    for (std::size_t k = 0; k < layer.fractions.size(); ++k)
      checkParts(layer.fractions[k], in.top,
                 name + ": fraction " + std::to_string(k + 1), faults);
  }
  if (!in.tectonics.is_empty() && !in.top.is_empty() &&
      (in.tectonics.n_rows != in.top.n_rows ||
       in.tectonics.n_cols != in.top.n_cols))
    fault("initial_tectonics is a map of " +
          sizeText(in.tectonics.n_rows, in.tectonics.n_cols) +
          " nodes; the surface has " +
          sizeText(in.top.n_rows, in.top.n_cols));
  Node where;
  if (!in.tectonics.is_empty() && firstNonFinite(in.tectonics, where))
    fault("initial_tectonics is not finite at node (" +
          std::to_string(where.x) + ", " + std::to_string(where.y) + ")");
}

bool startFromSurface(const ModelInput& in, const GrainSources& sources,
                      RunStart& start, std::string& error) {
  RunStart made;
  const int nx = static_cast<int>(in.top.n_rows);
  const int ny = static_cast<int>(in.top.n_cols);
  const int classes = static_cast<int>(in.sed_diameters.n_elem);
  if (!columnsFor(nx, ny, classes, sources, in.active_layer, made.strata,
                  error))
    return false;

  const bool equal = in.base_fractions.empty();
  if (!equal && static_cast<int>(in.base_fractions.size()) != classes) {
    error = "[sediments] base_fractions: " +
            std::to_string(in.base_fractions.size()) + " values for " +
            std::to_string(classes) + " sediments";
    return false;
  }
  for (const Grid& f : in.base_fractions)
    if (f.n_elem != 1 && (f.n_rows != in.top.n_rows ||
                          f.n_cols != in.top.n_cols)) {
      error = "[sediments] base_fractions: a map of " +
              sizeText(f.n_rows, f.n_cols) + " nodes does not fit the "
              "surface of " + sizeText(in.top.n_rows, in.top.n_cols);
      return false;
    }
  std::vector<double> parts(classes);
  for (long n = 0; n < static_cast<long>(in.top.n_elem); ++n) {
    for (int k = 0; k < classes; ++k) {
      if (equal) {
        parts[k] = 1;
        continue;
      }
      parts[k] = valueAt(in.base_fractions[k], n);
    }
    if (!normalise(parts)) {
      error = "[sediments] base_fractions: no sediment, or a negative part, "
              "at " + nodeText(n, nx);
      return false;
    }
    if (!made.strata.setRock(n, asTypes(parts, sources).data(), error))
      return false;
  }

  made.time = in.time;
  made.sealevel = in.sealevel;
  made.top = in.top;
  if (!in.tectonics.is_empty()) {
    made.tectonics = in.tectonics;
    made.top += in.tectonics;
  }
  if (in.start_layers.empty())
    made.surfaces.push_back(in.top);
  else if (!layStartLayers(in, sources, made, error))
    return false;
  start = std::move(made);
  return true;
}

bool checkResultSteps(const ResultSteps& result, std::string& error) {
  const std::size_t steps = result.surface.size();
  if (steps == 0) {
    error = "the result has no surface";
    return false;
  }
  if (result.time.size() != steps || result.sealevel.size() != steps ||
      result.maps.size() != steps) {
    error = "the result does not have a time, a sea level and maps for each "
            "of its " + std::to_string(steps) + " surfaces";
    return false;
  }
  if (!std::isfinite(result.cellside) || !(result.cellside > 0)) {
    error = "the cell side of the result is not above 0";
    return false;
  }
  const arma::uword nx = result.nx, ny = result.ny;
  const auto fits = [&](const Grid& g, const std::string& name,
                        std::size_t step) {
    const std::string at = name + " of step " + std::to_string(step);
    if (g.n_rows != nx || g.n_cols != ny) {
      error = at + " has " + sizeText(g.n_rows, g.n_cols) +
              " nodes instead of " + sizeText(nx, ny);
      return false;
    }
    Node where;
    if (firstNonFinite(g, where)) {
      error = at + " is not finite at node (" + std::to_string(where.x) +
              ", " + std::to_string(where.y) + ")";
      return false;
    }
    return true;
  };
  int classes = 0;
  while (result.maps[0].count(fractionName(classes))) ++classes;
  if (classes == 0) {
    error = "the result has no composition (SED1) of its first surface";
    return false;
  }
  if (static_cast<int>(result.diameters.n_elem) != classes) {
    error = "the result has " + std::to_string(result.diameters.n_elem) +
            " grain diameters for " + std::to_string(classes) + " sediments";
    return false;
  }
  for (const double d : result.diameters)
    if (!std::isfinite(d) || !(d > 0)) {
      error = "a grain diameter of the result is not above 0";
      return false;
    }
  for (std::size_t j = 0; j < steps; ++j) {
    const std::string step = "step " + std::to_string(j);
    if (!std::isfinite(result.time[j]) || !std::isfinite(result.sealevel[j])) {
      error = "the time or the sea level of " + step + " is not finite";
      return false;
    }
    if (j > 0 && result.time[j] < result.time[j - 1]) {
      error = "the time goes back from " + numberText(result.time[j - 1]) +
              " to " + numberText(result.time[j]) + " ka in " + step;
      return false;
    }
    if (!fits(result.surface[j], "the surface", j)) return false;
    for (int k = 0; k < classes; ++k)
      if (!result.maps[j].count(fractionName(k))) {
        error = step + " has no composition: " + fractionName(k) +
                " is missing";
        return false;
      }
    for (const auto& map : result.maps[j])
      if (!fits(map.second, map.first, j)) return false;
  }
  const auto fitList = [&](const std::vector<Grid>& list,
                           const std::string& name) {
    if (list.empty()) return true;
    if (list.size() != steps) {
      error = name + " has " + std::to_string(list.size()) +
              " maps for " + std::to_string(steps) + " surfaces";
      return false;
    }
    for (std::size_t j = 0; j < steps; ++j)
      if (!list[j].is_empty() && !fits(list[j], name, j)) return false;
    return true;
  };
  if (!fitList(result.shift, "HORIZON_SHIFT") ||
      !fitList(result.dx, "HORIZON_DX") || !fitList(result.dy, "HORIZON_DY"))
    return false;
  if (result.dx.empty() != result.dy.empty()) {
    error = "the result has only one of HORIZON_DX and HORIZON_DY";
    return false;
  }
  return true;
}

bool startFromResult(const ResultSteps& result, double active_layer,
                     const GrainSources& sources, RunStart& start,
                     std::string& error) {
  if (!checkResultSteps(result, error)) return false;
  RunStart made;
  const int steps = static_cast<int>(result.surface.size());
  const int classes = static_cast<int>(result.diameters.n_elem);
  const long nodes = static_cast<long>(result.nx) * result.ny;
  if (!columnsFor(result.nx, result.ny, classes, sources, active_layer,
                  made.strata, error))
    return false;

  for (int j = 0; j < steps; ++j) {
    StartLayer layer;
    layer.time = result.time[j];
    layer.sealevel = result.sealevel[j];
    layer.surface = result.surface[j];
    if (!result.shift.empty() && !result.shift[j].is_empty())
      layer.surface -= result.shift[j];
    layer.fractions.assign(classes, Grid(result.nx, result.ny));
    std::vector<double> parts(classes);
    for (long n = 0; n < nodes; ++n) {
      const long from = sourceNode(result, j, n);
      for (int k = 0; k < classes; ++k)
        parts[k] = (*mapOf(result, j, fractionName(k)))[from];
      for (int k = 0; k < classes; ++k) layer.fractions[k][n] = parts[k];
      if (!normalise(parts)) {
        error = "step " + std::to_string(j) + " has no valid composition at " +
                nodeText(from, result.nx);
        return false;
      }
      if (j > 0) continue;
      const std::vector<double> types = asTypes(parts, sources);
      if (!made.strata.setRock(n, types.data(), error)) return false;
    }

    for (const std::string& name : result.names) {
      const Grid* map = mapOf(result, j, name);
      if (!map || isLeftBehind(name)) continue;
      bool fraction = false;
      for (int k = 0; k < classes; ++k)
        fraction = fraction || name == fractionName(k);
      if (fraction) continue;
      layer.maps.push_back(
          {name, isOfPlace(name) ? *map : movedMap(result, j, *map)});
    }
    made.surfaces.push_back(layer.surface);
    made.layers.push_back(std::move(layer));
  }
  if (!buildColumns(made.layers, active_layer, sources, made.strata, error))
    return false;

  const StartLayer& last = made.layers.back();
  made.time = last.time;
  made.sealevel = last.sealevel;
  made.top = last.surface;
  const auto carry = [&](const char* name, Grid& to) {
    for (const StartMap& map : last.maps)
      if (map.name == name) to = map.values;
  };
  carry("TECTONICS", made.tectonics);
  if (!made.tectonics.is_empty()) made.top += made.tectonics;
  CarriedMaps& c = made.carried;
  carry("WAVE_ERG_MAP", c.wave_energy);
  carry("WAVE_ERGVX_MAP", c.wave_energy_x);
  carry("WAVE_ERGVY_MAP", c.wave_energy_y);
  carry("WAVE_CUR_VX_MAP", c.current_x);
  carry("WAVE_CUR_VY_MAP", c.current_y);
  carry("WAVE_HEIGHT_MAP", c.wave_height);
  carry("WAVE_ORBITAL_MAP", c.wave_orbital);
  carry("SFLOW_DISCHARGE_MAP", c.sheet_discharge);
  carry("SFLOW_DEPTH_MAP", c.sheet_depth);
  carry("TURBIDITY_MAP", c.turbidity);
  carry("FAULT_THROW", c.fault_throw);
  carry("FLEX_DEFLECTION", c.flexure);
  carry("THERMAL_SUBS", c.thermal);
  carry("SALT_THICKNESS", c.salt_thickness);
  carry("SALT_ROOF", c.salt_roof);

  const double misfit = startMisfit(made);
  if (!(misfit <= kStartTolerance)) {
    error = "the layers and the rock do not add up to the last surface: the "
            "difference is " + numberText(misfit) + " m (at most " +
            numberText(kStartTolerance) + ")";
    return false;
  }
  start = std::move(made);
  return true;
}

double startMisfit(const RunStart& start) {
  double most = 0;
  const Grid& first = start.surfaces.front();
  const Grid& last = start.surfaces.back();
  for (long n = 0; n < static_cast<long>(first.n_elem); ++n) {
    const double off = first[n] - start.strata.rockLost(n) +
                       start.strata.deposits(n) - last[n];
    if (!(std::fabs(off) <= most)) most = std::fabs(off);
  }
  return most;
}

bool writeStart(const ResultHead& head, const RunStart& start,
                const std::vector<StartMap>& maps, ResultFile& out) {
  out.put("TITLE", head.title);
  out.put("SED_DIAMETERS", head.diameters);
  out.put("CELLSIDE", head.cellside);
  out.put("XORIGIN", head.xorigin);
  out.put("YORIGIN", head.yorigin);
  out.put("ROTATION", head.rotation);
  const int before = start.layersBefore();
  if (before > 0) out.put("STEPS_BEFORE", static_cast<double>(before));

  const auto known = [&](const std::string& name) {
    for (const StartLayer& layer : start.layers)
      for (const StartMap& map : layer.maps)
        if (map.name == name) return true;
    return false;
  };
  for (int j = 0; j <= before; ++j) {
    out.startStep();
    const StartLayer* layer = start.layers.empty() ? nullptr : &start.layers[j];
    out.put("TIME", layer ? layer->time : start.time);
    out.put("SEALEVEL", layer ? layer->sealevel : start.sealevel);
    out.put(layerSurfaceName(j, layer ? layer->time : start.time),
            start.surfaces[j]);
    if (layer) {
      for (std::size_t k = 0; k < layer->fractions.size(); ++k)
        out.put(fractionName(static_cast<int>(k)), layer->fractions[k]);
      for (const StartMap& map : layer->maps) out.put(map.name, map.values);
    }
    else {
      out.put("SED", start.strata);
    }
    if (j == 0)
      for (const StartMap& map : maps)
        if (!known(map.name)) out.put(map.name, map.values);
  }
  return out.endStep();
}

} // namespace stdsa

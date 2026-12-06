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
    Initial state of a run (see initial_state.h)
\*---------------------------------------------------------------------------*/

#include "initial_state.h"
#include "../core/detmath.h"
#include "../io/grid_data.h"
#include "../io/grid_reader.h"
#include "../io/grid_writer.h"
#include "../io/surface_import.h"
#include "../io/surface_names.h"

#include <cctype>
#include <cmath>
#include <filesystem>
#include <map>

namespace stdsa {

namespace {

/// One initial layer: a step of a result, or the bathymetry of a new run
struct InitialLayer {
  float time = 0;
  float sealevel = 0;
  Grid surface;
  std::vector<Grid> sed; // SED1, SED2, ... (empty: not given)
  std::map<std::string, Grid> maps; // TECTONICS, FAULT_THROW, ...
};

/// A result to continue from
struct ContinuedResult {
  std::string title;
  Vec diameters;
  std::map<std::string, float> geometry; // CELLSIDE, XORIGIN, ...
  std::vector<InitialLayer> layers;
  Volume shift, dx, dy; // HORIZON_SHIFT, HORIZON_DX, HORIZON_DY
};

/// Maps of a result step that are carried on
const char* const kCarriedMaps[] = {"TECTONICS", "FAULT_THROW",
  "FLEX_DEFLECTION", "THERMAL_SUBS", "WAVE_ERG_MAP", "WAVE_ERGVX_MAP",
  "WAVE_ERGVY_MAP", "WAVE_CUR_VX_MAP", "WAVE_CUR_VY_MAP",
  "SFLOW_DISCHARGE_MAP", "SFLOW_DEPTH_MAP", "TURBIDITY_MAP",
  "SALT_THICKNESS", "SALT_ROOF"};

/// Index (from 1) of a sediment keyword SED<n>, 0 if key is none
int sedIndex(const std::string& key) {
  if (key.size() < 4 || key.compare(0, 3, "SED") != 0)
    return 0;
  for (size_t i = 3; i < key.size(); i++)
    if (!std::isdigit((unsigned char)key[i]))
      return 0;
  return std::atoi(key.c_str() + 3);
}

bool readContinuedResult(const std::string& path, ContinuedResult& r,
    std::string& err) {
  if (!std::filesystem::exists(path)) {
    err = "continue_from file '" + path + "' not found";
    return false;
  }
  bool ok;
  GridReader reader(std::filesystem::path(path), ok);
  if (!ok) {
    err = "cannot read continue_from file '" + path + "'";
    return false;
  }
  std::string key;
  GridData mod;
  std::vector<std::string> svals;
  while (reader.readNextKeyVal(key, mod, svals)) {
    float val = 0;
    if (key == "TIME") {
      r.layers.emplace_back();
      if (!convert(mod, r.layers.back().time)) {
        err = "bad TIME in '" + path + "'";
        return false;
      }
      continue;
    }
    if (key == "HORIZON_SHIFT" || key == "HORIZON_DX" ||
        key == "HORIZON_DY") {
      Volume& v = key == "HORIZON_SHIFT" ? r.shift :
        key == "HORIZON_DX" ? r.dx : r.dy;
      if (!convert(mod, v))
        v.reset();
      continue;
    }
    if (r.layers.empty()) { // Header
      if (key == "TITLE") {
        for (const auto& s : svals)
          r.title += (r.title.empty() ? "" : " ") + s;
      }
      else if (key == "SED_DIAMETERS")
        convert(mod, r.diameters);
      else if ((key == "CELLSIDE" || key == "XORIGIN" || key == "YORIGIN" ||
          key == "ROTATION") && convert(mod, val))
        r.geometry[key] = val;
      continue;
    }
    InitialLayer& layer = r.layers.back();
    Grid grid;
    if (key == "SEALEVEL") {
      if (convert(mod, val))
        layer.sealevel = val;
    }
    else if (key == kSurfaceKeyword) {
      if (convert(mod, grid))
        layer.surface = grid;
    }
    else if (int is = sedIndex(key)) {
      if (convert(mod, grid)) {
        if ((int)layer.sed.size() < is)
          layer.sed.resize(is);
        layer.sed[is - 1] = grid;
      }
    }
    else {
      for (const char* name : kCarriedMaps)
        if (key == name && convert(mod, grid))
          layer.maps[key] = grid;
    }
  }
  if (r.layers.empty()) {
    err = "'" + path + "' is not a STDSA result (no TIME)";
    return false;
  }
  for (const InitialLayer& layer : r.layers)
    if (layer.surface.empty()) {
      err = "'" + path + "': no surface at TIME = " +
        std::to_string(layer.time);
      return false;
    }
  return true;
}

/// Write the header of the result
bool writeResultHeader(const ModelInput& in, std::ostream& log) {
  if (!in.outfile.empty()) {
    log << "Result file: '" << in.outfile << "'" << std::endl;
    std::filesystem::path dir = std::filesystem::path(in.outfile).
      parent_path();
    if (!dir.empty() && !std::filesystem::is_directory(dir)) {
      std::error_code ec;
      std::filesystem::create_directories(dir, ec);
      if (ec) {
        log << "ERROR: cannot create the folder of the result: " << dir <<
          std::endl;
        return false;
      }
    }
    clearFile(in.outfile);
  }
  write(in.outfile, "TITLE", in.title);
  write(in.outfile, "SED_DIAMETERS", in.sed_diameters);
  write(in.outfile, "CELLSIDE", in.cellside);
  write(in.outfile, "XORIGIN", in.xorigin);
  write(in.outfile, "YORIGIN", in.yorigin);
  write(in.outfile, "ROTATION", in.rotation);
  return true;
}

/// Write one initial layer: the basement (ilayer 0) with the composition of
/// the columns, later layers with the composition sed
bool writeLayer(const ModelInput& in, int ilayer, float time, float sealevel,
    const ColumnGrid& columns, const Volume& sed,
    const std::map<std::string, Grid>& maps,
    const std::map<std::string, Grid>& kept) {
  const std::string& out = in.outfile;
  std::string empty;
  write(out, empty, empty);
  write(out, "TIME", time);
  write(out, "SEALEVEL", sealevel);
  write(out, layerSurfaceName(ilayer == 0 ? 0 : 1, time), in.top);
  if (ilayer == 0) {
    if (!write(out, "SED", columns))
      return false;
  }
  else
    for (int is = 0; is < SedColumn::numSediments(); is++)
      if (!write(out, "SED" + std::to_string(is + 1), sed.slice(is)))
        return false;

  auto find = [](const std::map<std::string, Grid>& m, const char* key) {
    static const Grid none;
    auto it = m.find(key);
    return it == m.end() ? none : it->second;
  };
  const Grid& tect = find(maps, "TECTONICS");
  if (!tect.empty()) {
    write(out, "TECTONICS", tect);
    // FAULT_THROW, FLEX_DEFLECTION, THERMAL_SUBS: as carried on, or zero
    // when this run has the process, so that every layer has them
    Grid zero(size(tect), arma::fill::zeros);
    const char* keys[3] = {"FAULT_THROW", "FLEX_DEFLECTION", "THERMAL_SUBS"};
    bool on[3] = {arma::any(in.fault.factor != 0.0F), flexureOn(in.flexure),
      thermalOn(in.thermal)};
    for (int i = 0; i < 3; i++) {
      const Grid& g = find(kept, keys[i]);
      bool same = g.n_rows == tect.n_rows && g.n_cols == tect.n_cols;
      if (same || on[i])
        write(out, keys[i], same ? g : zero);
    }
  }
  for (const char* key : {"WAVE_ERG_MAP", "WAVE_ERGVX_MAP", "WAVE_ERGVY_MAP",
      "WAVE_CUR_VX_MAP", "WAVE_CUR_VY_MAP", "SFLOW_DISCHARGE_MAP",
      "SFLOW_DEPTH_MAP", "TURBIDITY_MAP", "SALT_THICKNESS", "SALT_ROOF"}) {
    const Grid& g = find(maps, key);
    if (!g.empty())
      write(out, key, g);
  }
  return true;
}

/// Check that the maps of the settings have the size of the surface
bool checkMapSizes(const ModelInput& in, std::ostream& log) {
  auto bad = [&](const std::string& what, arma::uword nx, arma::uword ny) {
    log << "ERROR: " << what << " has " << nx << " x " << ny <<
      " nodes, the surface " << in.top.n_rows << " x " << in.top.n_cols <<
      std::endl;
    return false;
  };
  if (!in.tectonics.empty() && size(in.tectonics) != size(in.top))
    return bad("initial_tectonics", in.tectonics.n_rows,
      in.tectonics.n_cols);
  if (!in.organic.productivity_map.empty() &&
      size(in.organic.productivity_map) != size(in.top))
    return bad("organic productivity_map", in.organic.productivity_map.n_rows,
      in.organic.productivity_map.n_cols);
  const std::pair<const char*, const Volume*> maps[] = {
    {"growth map", &in.growth.map}, {"dispersion map", &in.disp.map},
    {"sheet_flow map", &in.sflow.map}, {"tectonics map", &in.tect.map}};
  for (const auto& m : maps)
    if (m.second->n_elem > 0 && (m.second->n_rows != in.top.n_rows ||
        m.second->n_cols != in.top.n_cols))
      return bad(m.first, m.second->n_rows, m.second->n_cols);
  return true;
}

} // namespace

bool buildInitialState(ModelInput& in, ColumnGrid& columns,
    std::ostream& log, int& nlayers) {
  SedColumn::resetSediments();
  in.surfaces_written.clear();
  nlayers = 0;

  // The layers to start from
  ContinuedResult prev;
  std::vector<InitialLayer>& layers = prev.layers;
  bool continued = !in.continue_from.empty();
  if (continued) {
    std::string err;
    if (!readContinuedResult(in.continue_from, prev, err)) {
      log << "ERROR: " << err << std::endl;
      return false;
    }
    log << "Continuing from '" << in.continue_from << "': " <<
      layers.size() << " steps" << std::endl;
    if (in.title.empty())
      in.title = prev.title;
    in.sed_diameters = prev.diameters;
    float* geom[4] = {&in.cellside, &in.xorigin, &in.yorigin, &in.rotation};
    const char* keys[4] = {"CELLSIDE", "XORIGIN", "YORIGIN", "ROTATION"};
    for (int i = 0; i < 4; i++)
      if (prev.geometry.count(keys[i]))
        *geom[i] = prev.geometry[keys[i]];
    // The sea level of the run, if given, holds from the last step on
    if (in.sealevel_given)
      layers.back().sealevel = in.sealevel;
  }
  else {
    // Bathymetry imported from points or an IRAP grid
    const BathymetryImport& imp = in.bathymetry_import;
    if (!imp.file.empty()) {
      GridGeometry geom;
      geom.xorigin = in.xorigin;
      geom.yorigin = in.yorigin;
      geom.cellside = in.cellside;
      geom.rotation = in.rotation;
      geom.nx = imp.nx;
      geom.ny = imp.ny;
      if (!importSurface(imp.file, imp.z_factor, imp.fit_origin, geom,
          in.top, log))
        return false;
      in.xorigin = (float)geom.xorigin;
      in.yorigin = (float)geom.yorigin;
      log << std::endl;
    }
    if (!in.import_notes.empty()) {
      log << "Imported in world coordinates:" << std::endl;
      for (const std::string& n : in.import_notes)
        log << "  " << n << std::endl;
      log << std::endl;
    }
    if (in.top.empty()) {
      log << "ERROR: the run needs [bathymetry] (or continue_from)" <<
        std::endl;
      return false;
    }
    InitialLayer base;
    base.time = in.time;
    base.sealevel = in.sealevel_given || in.sealevel_curve.empty() ?
      in.sealevel : in.sealevel_curve[0].y;
    base.surface = in.top;
    base.sed = in.base_fractions;
    if (!in.tectonics.empty())
      base.maps["TECTONICS"] = in.tectonics;
    layers.push_back(base);
  }

  // Sediment fractions of the layers, one slice per sediment: one value
  // each (1 x 1) or maps
  Volume sed;
  std::map<std::string, Grid> kept; // Maps kept from step to step
  Grid prevtop;
  for (size_t il = 0; il < layers.size(); il++) {
    InitialLayer& layer = layers[il];
    in.top = layer.surface;

    // Fractions given with this layer
    if (!layer.sed.empty()) {
      arma::uword nx = 1, ny = 1;
      for (const Grid& g : layer.sed)
        if (g.n_elem > 1) {
          nx = g.n_rows;
          ny = g.n_cols;
        }
      if (sed.n_rows != nx || sed.n_cols != ny ||
          sed.n_slices < layer.sed.size())
        sed.resize(nx, ny, std::max<arma::uword>(sed.n_slices,
          layer.sed.size()));
      for (size_t is = 0; is < layer.sed.size(); is++) {
        const Grid& g = layer.sed[is];
        if (g.n_elem == 1)
          sed.slice(is).fill(g(0, 0));
        else if (g.n_rows == nx && g.n_cols == ny)
          sed.slice(is) = g;
        else if (!g.empty()) {
          log << "ERROR: the maps of base_fractions differ in size" <<
            std::endl;
          return false;
        }
      }
    }

    // Surfaces lowered by the compaction since they were written, and the
    // composition taken from where the faults have moved it
    const Volume& shift = prev.shift;
    if (il < shift.n_slices && shift.n_rows == in.top.n_rows &&
        shift.n_cols == in.top.n_cols)
      in.top -= shift.slice(il);
    const Volume& ox = prev.dx;
    const Volume& oy = prev.dy;
    if (il < ox.n_slices && il < oy.n_slices && ox.n_rows == sed.n_rows &&
        ox.n_cols == sed.n_cols && oy.n_rows == sed.n_rows &&
        oy.n_cols == sed.n_cols && in.cellside > 0) {
      Volume old = sed;
      int nr = (int)old.n_rows, nc = (int)old.n_cols;
      for (int iy = 0; iy < nc; iy++)
        for (int ix = 0; ix < nr; ix++) {
          int sx = ix - (int)std::floor(
            (double)ox(ix, iy, il) / in.cellside + 0.5);
          int sy = iy - (int)std::floor(
            (double)oy(ix, iy, il) / in.cellside + 0.5);
          sx = std::min(std::max(sx, 0), nr - 1);
          sy = std::min(std::max(sy, 0), nc - 1);
          for (arma::uword is = 0; is < old.n_slices; is++)
            sed(ix, iy, is) = old(sx, sy, is);
        }
    }

    if (il == 0) {
      // Number of sediments: from the base fractions, else from the
      // diameters, else three
      int numsed = (int)sed.n_slices;
      if (numsed == 0)
        numsed = (int)in.sed_diameters.n_elem;
      if (numsed == 0) {
        log << "WARNING: no base sediment fractions or diameters given; "
          "using 3 sediments in equal parts" << std::endl;
        numsed = 3;
      }
      log << "Sediments: " << numsed << std::endl;
      // Provenance: numsed classes, each as one copy per source
      int ngroup = 1;
      if (in.provenance.on) {
        if (!setupProvenance(in, numsed, log))
          return false;
        ngroup = (int)in.provenance.sources.size();
        SedColumn::setGroupSize(ngroup);
        if (sed.n_slices > 0) { // The basement into its own copy
          Volume all(sed.n_rows, sed.n_cols, (arma::uword)numsed * ngroup,
            arma::fill::zeros);
          for (int is = 0; is < numsed && is < (int)sed.n_slices; is++)
            all.slice(is * ngroup) = sed.slice(is);
          sed = all;
        }
      }
      SedColumn::setNumSediments(numsed * ngroup);

      // Basement
      bool onevalue = sed.n_rows <= 1 && sed.n_cols <= 1;
      if (onevalue) {
        Vec fracs(numsed * ngroup, arma::fill::zeros);
        for (int is = 0; is < numsed; is++)
          fracs(is * ngroup) = sed.n_elem > 0 ? sed(0, 0, is * ngroup) :
            1.0F / numsed;
        columns.createBasement(in.top.n_rows, in.top.n_cols, fracs);
      }
      else {
        if (sed.n_rows != in.top.n_rows || sed.n_cols != in.top.n_cols) {
          log << "ERROR: the maps of base_fractions have " << sed.n_rows <<
            " x " << sed.n_cols << " nodes, the surface " <<
            in.top.n_rows << " x " << in.top.n_cols << std::endl;
          return false;
        }
        columns.createBasement(in.top.n_rows, in.top.n_cols, sed);
      }

      // Diameters (mm): given, or 10^(n/2 - 1) down by factors of 10
      if (in.sed_diameters.n_elem > 0) {
        if ((int)in.sed_diameters.n_elem < numsed) {
          log << "ERROR: " << in.sed_diameters.n_elem <<
            " sediment diameters for " << numsed << " sediments" <<
            std::endl;
          return false;
        }
      }
      else {
        float diam = (float)dm::pow(10.0, (int)(numsed / 2) - 1);
        log << "WARNING: no sediment diameters given; using (mm):";
        in.sed_diameters.set_size(numsed);
        for (int is = 0; is < numsed; is++) {
          log << " " << diam;
          in.sed_diameters(is) = diam;
          diam /= 10.0F;
        }
        log << std::endl;
      }
      if (ngroup > 1) {
        Vec diam(numsed * ngroup);
        for (int is = 0; is < numsed * ngroup; is++)
          diam(is) = in.sed_diameters(is / ngroup);
        SedColumn::setSedTransFromDiam(diam);
      }
      else
        SedColumn::setSedTransFromDiam(in.sed_diameters);
      if (!writeResultHeader(in, log))
        return false;
      if (in.provenance.on && !expandProvenance(in, log))
        return false;
    }
    else {
      if ((int)sed.n_slices < SedColumn::numSediments() ||
          sed.n_rows != in.top.n_rows || sed.n_cols != in.top.n_cols) {
        log << "ERROR: step " << il << " of '" << in.continue_from <<
          "' lacks sediment fractions" << std::endl;
        return false;
      }
      columns.addLayerFromTops(prevtop, in.top, sed);
    }

    if (il + 1 < layers.size() && layers[il + 1].time < layer.time)
      log << "WARNING: the time goes back from " << layer.time << " to " <<
        layers[il + 1].time << std::endl;

    for (const auto& m : layer.maps)
      if (m.first == "FAULT_THROW" || m.first == "FLEX_DEFLECTION" ||
          m.first == "THERMAL_SUBS")
        kept[m.first] = m.second;
    prevtop = in.top;
    in.surfaces_written.push_back(in.top);
    if (!writeLayer(in, (int)il, layer.time, layer.sealevel, columns, sed,
        layer.maps, kept))
      return false;
  }
  nlayers = (int)layers.size();

  // State at the end of the last layer
  const InitialLayer& last = layers.back();
  in.time = last.time;
  in.sealevel = last.sealevel;
  auto lastMap = [&](const char* key) {
    auto it = last.maps.find(key);
    return it == last.maps.end() ? Grid() : it->second;
  };
  in.tectonics = lastMap("TECTONICS");
  CarriedMaps& c = in.carried;
  c.wave_energy = lastMap("WAVE_ERG_MAP");
  c.wave_energy_x = lastMap("WAVE_ERGVX_MAP");
  c.wave_energy_y = lastMap("WAVE_ERGVY_MAP");
  c.current_x = lastMap("WAVE_CUR_VX_MAP");
  c.current_y = lastMap("WAVE_CUR_VY_MAP");
  c.sheet_discharge = lastMap("SFLOW_DISCHARGE_MAP");
  c.sheet_depth = lastMap("SFLOW_DEPTH_MAP");
  c.turbidity = lastMap("TURBIDITY_MAP");
  c.salt_thickness = lastMap("SALT_THICKNESS");
  c.salt_roof = lastMap("SALT_ROOF");
  c.fault_throw = kept["FAULT_THROW"];
  c.flexure = kept["FLEX_DEFLECTION"];
  c.thermal = kept["THERMAL_SUBS"];
  log << "Initial layers, the basement included: " << nlayers << std::endl;
  return checkMapSizes(in, log);
}

} // namespace stdsa

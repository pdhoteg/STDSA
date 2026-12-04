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
    Input parameters: keyword registration, reading the initial state
\*---------------------------------------------------------------------------*/

#include "model_input.h"
#include "../io/surface_import.h"
#include "../io/surface_names.h"
#include "../io/grid_writer.h"
#include "../core/detmath.h"

#include <cassert>
#include <filesystem>
#include <iostream>
#include <limits>

using namespace std;

namespace stdsa {

//////////////////////////// Vars //////////////////////////
ModelInput::ModelInput() {
  cellside = 100.0F;
  xorigin = 0.0F;
  yorigin = 0.0F;
  rotation = 0.0F;
  bathymetry_z_factor = 1.0F;
  grid_nx = 0.0F;
  grid_ny = 0.0F;
  time = 0;
  timeprev = 0;
  sealevel = 0;

  step_duration = 1.0F;
  step_count = 1.0F;

  wave.sed_factor = 0;
  wave_cur_sed_factor = 0;
  sflow_sed_factor = 0;
}

bool
ModelInput::checkMapSizes() {
  int nxt = top.n_rows;
  int nyt = top.n_cols; // Dimensions of the surface

  int nx, ny, nz, ns; // Dimensions of other properties and number of seds
  if (!tectonics.empty()) {
    if (size(tectonics) != size(top)) {
      std::cerr << "ERROR: Incompatible dimensions of TECTONICS: " <<
        size(tectonics) << std::endl;
      std::cerr << "       BATHYMETRY dimensions are: " << size(top) << std::endl;
      return false;
    }
  }

  if (!sed.empty()) {
    nx = sed.n_rows;
    ny = sed.n_cols;
    ns = sed.n_slices;
    for (int is = 0; is < sed.n_slices; is++) {
      if ((nx > 1 && nx != nxt) || (ny > 1 && ny != nyt)) {
        std::cerr << "ERROR: Incompatible dimensions of SED" <<
          is + 1 << ": " << nx << ", " << ny << std::endl;
        std::cerr << "       BATHYMETRY dimensions are: " <<
          nxt << ", " << nyt << std::endl;
        return false;
      }
    }
  }

  if (!growth.map.empty()) {
    for (int im = 0; im < growth.map.n_slices; im++) {
      if (size(growth.map.slice(im)) != size(top)) {
        std::cerr << "ERROR: Incompatible dimensions of GROWTH_MAP " <<
          im + 1 << ": " << size(growth.map.slice(im)) << std::endl;
        std::cerr << "       BATHYMETRY dimensions are: " << size(top) << std::endl;
        return false;
      }
    }
  }

  if (!disp.map.empty()) {
    for (int im = 0; im < disp.map.n_slices; im++) {
      if (size(disp.map.slice(im)) != size(top)) {
        std::cerr << "ERROR: Incompatible dimensions of DISP_MAP " <<
          im + 1 << ": " << size(disp.map.slice(im)) << std::endl;
        std::cerr << "       BATHYMETRY dimensions are: " << size(top) << std::endl;
        return false;
      }
    }
  }

  // Not used yet:
  //    ...

  if (!tect.map.empty()) {
    for (int im = 0; im < tect.map.n_slices; im++) {
      if (size(tect.map.slice(im)) != size(top)) {
        std::cerr << "ERROR: Incompatible dimensions of TECT_MAP " <<
          im + 1 << ": " << size(tect.map.slice(im)) << std::endl;
        std::cerr << "       BATHYMETRY dimensions are: " << size(top) << std::endl;
        return false;
      }
    }
  }

  return true;
}

///////////////////////// Read Input /////////////////////////
/// Register all input variables
bool registerKeywords(GridInput& gridinput, ModelInput &v) {
  bool ok = true;

  // a. Basic variables read and written to output by readInput(...)
  ok = ok && gridinput.registerVariable("TITLE",            ReReadAction::Ignore, v.title);
  ok = ok && gridinput.registerVariable("OUTFILE",          ReReadAction::Error, v.outfile);
  ok = ok && gridinput.registerVariable("POSTPROCESS",      ReReadAction::Error, v.postprocess);
  ok = ok && gridinput.registerVariable("EXPORT",           ReReadAction::Error, v.exports);
  ok = ok && gridinput.registerVariable("EXPORT_EVERY",     ReReadAction::Error, v.export_every);
  ok = ok && gridinput.registerVariable("CELLSIDE",         ReReadAction::Error, v.cellside);
  ok = ok && gridinput.registerVariable("XORIGIN",          ReReadAction::Error, v.xorigin);
  ok = ok && gridinput.registerVariable("YORIGIN",          ReReadAction::Error, v.yorigin);
  ok = ok && gridinput.registerVariable("ROTATION",         ReReadAction::Error, v.rotation);
  ok = ok && gridinput.registerVariable("SED_DIAMETERS",    ReReadAction::Error, v.sed_diameters);
  ok = ok && gridinput.registerVariable("SED_BASE_FRACS",   ReReadAction::Error, v.sed_base_fracs);
  ok = ok && gridinput.registerVariable("BATHYMETRY_FILE",  ReReadAction::Error, v.bathymetry_file);
  ok = ok && gridinput.registerVariable("BATHYMETRY_Z_FACTOR", ReReadAction::Error, v.bathymetry_z_factor);
  ok = ok && gridinput.registerVariable("NX",               ReReadAction::Error, v.grid_nx);
  ok = ok && gridinput.registerVariable("NY",               ReReadAction::Error, v.grid_ny);

  // b. Variables read and written to output by readInput(...) returning last only
  ok = ok && gridinput.registerVariable("TIME",             ReReadAction::OverHalt, v.time);
  ok = ok && gridinput.registerVariable("TIMEPREV",         ReReadAction::Error, v.timeprev);
  ok = ok && gridinput.registerVariable("SEALEVEL",         ReReadAction::OverHalt, v.sealevel);
  // BATHYMETRY and SURFACE_<time> are both read as SURFACE
  ok = ok && gridinput.registerVariable(kSurfaceKeyword,    ReReadAction::Overwrite, v.top);
  ok = ok && gridinput.registerVariable("TECTONICS",        ReReadAction::OverHalt, v.tectonics);

  // c. Variabes read by readInput(,,,) and written and returned in processed form
  // Sediment fractions
  ok = ok && gridinput.registerVariable("SED#",             ReReadAction::AppHalt, v.sed);

  // d. Variables for processing

  // Time control:
  ok = ok && gridinput.registerVariable("STEP_DURATION",    ReReadAction::Ignore, v.step_duration);
  ok = ok && gridinput.registerVariable("STEP_COUNT",       ReReadAction::Ignore, v.step_count);

  // Sea-level curve
  ok = ok && gridinput.registerVariable("TIME_SEALEVEL_CURVE", ReReadAction::Ignore, v.time_sealevel_curve);

  // Growth (carbonates and aggradation):
  ok = ok && gridinput.registerVariable("GROWTH_FACTOR",        ReReadAction::AppHalt, v.growth.factor);
  ok = ok && gridinput.registerVariable("GROWTH_SED_ID",        ReReadAction::OverLast, v.growth.sed_id);
  ok = ok && gridinput.registerVariable("LEVEL_GROWTH_CURVE",   ReReadAction::OverLast, v.growth.level_curve);
  ok = ok && gridinput.registerVariable("GROWTH_MAP",           ReReadAction::OverLast, v.growth.map);
  ok = ok && gridinput.registerVariable("TIME_GROWTH_CURVE",    ReReadAction::OverLast, v.growth.time_curve);
  ok = ok && gridinput.registerVariable("ERG_GROWTH_CURVE",     ReReadAction::OverLast, v.growth.erg_curve);
  ok = ok && gridinput.registerVariable("CLARITY_GROWTH_CURVE", ReReadAction::OverLast, v.growth.clarity_curve);

  // Dispersion:
  ok = ok && gridinput.registerVariable("DISP_FACTOR",      ReReadAction::AppHalt, v.disp.factor);
  ok = ok && gridinput.registerVariable("LEVEL_DISP_CURVE", ReReadAction::OverLast, v.disp.level_curve);
  ok = ok && gridinput.registerVariable("TIME_DISP_CURVE",  ReReadAction::OverLast, v.disp.time_curve);
  ok = ok && gridinput.registerVariable("DISP_MAP",         ReReadAction::OverLast, v.disp.map);

  // Sheet flow (read; process not implemented yet): one group per
  // SFLOW_FACTOR, SFLOW_SED_FACTOR once for all groups
  ok = ok && gridinput.registerVariable("SFLOW_FACTOR",     ReReadAction::AppHalt, v.sflow_factor);
  ok = ok && gridinput.registerVariable("SFLOW_SED_FACTOR", ReReadAction::Error, v.sflow_sed_factor);
  ok = ok && gridinput.registerVariable("TIME_SFLOW_CURVE", ReReadAction::OverLast, v.time_sflow_curve);
  ok = ok && gridinput.registerVariable("SFLOW_SOURCE_MAP", ReReadAction::OverLast, v.sflow_source_map);

  // Tides (read; process not implemented yet): one group per TIDE_FACTOR
  ok = ok && gridinput.registerVariable("TIDE_FACTOR",      ReReadAction::AppHalt, v.tide_factor);
  ok = ok && gridinput.registerVariable("TIME_TIDE_CURVE",  ReReadAction::OverLast, v.time_tide_curve);

  // Flow channels: ((OverHalt, AppHalt, AppHalt, AppHalt))
  ok = ok && gridinput.registerVariable("CHANNEL_FACTOR",         ReReadAction::AppHalt, v.channel.factor);
  ok = ok && gridinput.registerVariable("CHANNEL_REWORK_FACTOR",  ReReadAction::OverLast, v.channel.rework_factor);
  ok = ok && gridinput.registerVariable("CHANNEL_EVENT_PERIOD",   ReReadAction::OverLast, v.channel.event_period);
  ok = ok && gridinput.registerVariable("CHANNEL_EVENT_DURATION", ReReadAction::OverLast, v.channel.event_duration);
  ok = ok && gridinput.registerVariable("CHANNEL_SOURCES",        ReReadAction::OverLast, v.channel.sources);
  ok = ok && gridinput.registerVariable("TIME_CHANNEL_CURVE",     ReReadAction::OverLast, v.channel.time_curve);

  // Waves
  ok = ok && gridinput.registerVariable("WAVE_FACTOR",            ReReadAction::AppHalt, v.wave.factor);
  ok = ok && gridinput.registerVariable("WAVE_SED_FACTOR",        ReReadAction::Append,  v.wave.sed_factor);
  ok = ok && gridinput.registerVariable("WAVE_SOURCES",           ReReadAction::Append,  v.wave.sources);
  ok = ok && gridinput.registerVariable("TIME_WAVE_CURVE",        ReReadAction::Append,  v.wave.time_curve);

  // Variables generated by wave that might exist in input
  ok = ok && gridinput.registerVariable("WAVE_ERG_MAP",           ReReadAction::Overwrite,  v.wave_erg_map_read);
  ok = ok && gridinput.registerVariable("WAVE_ERGVX_MAP",         ReReadAction::Overwrite,  v.wave_ergvx_map_read);
  ok = ok && gridinput.registerVariable("WAVE_ERGVY_MAP",         ReReadAction::Overwrite,  v.wave_ergvy_map_read);

  // Variables to be modified by sflow(...)
  
  // Wave-induced currents
  ok = ok && gridinput.registerVariable("WAVE_CUR_FACTOR",        ReReadAction::Error, v.wave_cur_factor);
  ok = ok && gridinput.registerVariable("WAVE_CUR_SED_FACTOR",    ReReadAction::Error, v.wave_cur_sed_factor);

  // Decay (future extension)

  // Vertical tectonics
  ok = ok && gridinput.registerVariable("TECT_FACTOR",            ReReadAction::AppHalt,  v.tect.factor);
  ok = ok && gridinput.registerVariable("TECT_MAP",               ReReadAction::OverLast, v.tect.map);
  ok = ok && gridinput.registerVariable("TIME_TECT_CURVE",        ReReadAction::OverLast, v.tect.time_curve);

  // Compaction (future extension)

  // Faults (structure.h)
  ok = ok && gridinput.registerVariable("FAULT_FACTOR",           ReReadAction::AppHalt,  v.fault.factor);
  ok = ok && gridinput.registerVariable("FAULT_TRACE",            ReReadAction::OverLast, v.fault.trace);
  ok = ok && gridinput.registerVariable("FAULT_TYPE",             ReReadAction::OverLast, v.fault.type);
  ok = ok && gridinput.registerVariable("FAULT_RAKE",             ReReadAction::OverLast, v.fault.rake);
  ok = ok && gridinput.registerVariable("FAULT_DIP",              ReReadAction::OverLast, v.fault.dip);
  ok = ok && gridinput.registerVariable("FAULT_HW_SIDE",          ReReadAction::OverLast, v.fault.hw_side);
  ok = ok && gridinput.registerVariable("FAULT_STRIKE",           ReReadAction::OverLast, v.fault.strike);
  ok = ok && gridinput.registerVariable("FAULT_HW_DECAY",         ReReadAction::OverLast, v.fault.hw_decay);
  ok = ok && gridinput.registerVariable("FAULT_FW_DECAY",         ReReadAction::OverLast, v.fault.fw_decay);
  ok = ok && gridinput.registerVariable("FAULT_FW_RATIO",         ReReadAction::OverLast, v.fault.fw_ratio);
  ok = ok && gridinput.registerVariable("FAULT_TAPER",            ReReadAction::OverLast, v.fault.taper);
  ok = ok && gridinput.registerVariable("TIME_FAULT_CURVE",       ReReadAction::OverLast, v.fault.time_curve);
  // Written by STDSA; read back without use when a stage continues
  ok = ok && gridinput.registerVariable("FAULT_THROW",            ReReadAction::Overwrite, v.fault_throw_read);

  return ok;
}

/// Function to be called back when halting read
/// Will be called after mod has been read and assigned or appended to variable
bool onKeywordRecurrence(GridInput& gridinput, int ipos_halting, GridData &mod, bool &layerdone) {

  string varname = gridinput.registeredVariableNameAt(ipos_halting);
  int numoccurr = gridinput.numOccurrAt(ipos_halting);

  layerdone = false;

  // Reset highest dimension
  // WAVES
  if (varname == "WAVE_FACTOR") {
    size_t highdimfact = gridinput.highDimAt("WAVE_FACTOR");
    gridinput.resizeHighDimAt("WAVE_FACTOR",            highdimfact + 1);
    gridinput.resizeHighDimAt("WAVE_SOURCES",           highdimfact + 1);
    gridinput.resizeHighDimAt("TIME_WAVE_CURVE",        highdimfact + 1);
  }
  // FUTURE EXTENSION
    // Reset numoccurr and redimension other parameters
    // Continue reading
  // DISPERSION
  else if (varname == "DISP_FACTOR") {
    size_t highdimfact = gridinput.highDimAt("DISP_FACTOR");
    gridinput.resizeHighDimAt("DISP_FACTOR",            highdimfact + 1);
    gridinput.resizeHighDimAt("LEVEL_DISP_CURVE",       highdimfact + 1);
    gridinput.resizeHighDimAt("TIME_DISP_CURVE",        highdimfact + 1);
    gridinput.resizeHighDimAt("DISP_MAP",               highdimfact + 1);
  }
  // SFLOW and TIDE (read only, processes not implemented yet)
  else if (varname == "SFLOW_FACTOR") {
    size_t highdimfact = gridinput.highDimAt("SFLOW_FACTOR");
    gridinput.resizeHighDimAt("SFLOW_FACTOR",           highdimfact + 1);
    gridinput.resizeHighDimAt("TIME_SFLOW_CURVE",       highdimfact + 1);
    gridinput.resizeHighDimAt("SFLOW_SOURCE_MAP",       highdimfact + 1);
  }
  else if (varname == "TIDE_FACTOR") {
    size_t highdimfact = gridinput.highDimAt("TIDE_FACTOR");
    gridinput.resizeHighDimAt("TIDE_FACTOR",            highdimfact + 1);
    gridinput.resizeHighDimAt("TIME_TIDE_CURVE",        highdimfact + 1);
  }
  // CHANNEL
  else if (varname == "CHANNEL_FACTOR") {
    size_t highdimfact = gridinput.highDimAt("CHANNEL_FACTOR");
    gridinput.resizeHighDimAt("CHANNEL_FACTOR",         highdimfact + 1);
    gridinput.resizeHighDimAt("CHANNEL_SOURCES",        highdimfact + 1);
    gridinput.resizeHighDimAt("TIME_CHANNEL_CURVE",     highdimfact + 1);
    gridinput.resizeHighDimAt("CHANNEL_REWORK_FACTOR",  highdimfact + 1);
    gridinput.resizeHighDimAt("CHANNEL_EVENT_PERIOD",   highdimfact + 1);
    gridinput.resizeHighDimAt("CHANNEL_EVENT_DURATION", highdimfact + 1);
  }
  // GROWTH
  else if (varname == "GROWTH_FACTOR") {
    size_t highdimfact = gridinput.highDimAt("GROWTH_FACTOR");
    gridinput.resizeHighDimAt("GROWTH_FACTOR",        highdimfact + 1);
    gridinput.resizeHighDimAt("GROWTH_SED_ID",        highdimfact + 1);
    gridinput.resizeHighDimAt("LEVEL_GROWTH_CURVE",   highdimfact + 1);
    gridinput.resizeHighDimAt("GROWTH_MAP",           highdimfact + 1);
    gridinput.resizeHighDimAt("TIME_GROWTH_CURVE",    highdimfact + 1);
    gridinput.resizeHighDimAt("ERG_GROWTH_CURVE",     highdimfact + 1);
    gridinput.resizeHighDimAt("CLARITY_GROWTH_CURVE", highdimfact + 1);
  }
  // TECTONICS
  else if (varname == "TECT_FACTOR") {
    size_t highdimfact = gridinput.highDimAt("TECT_FACTOR");
    gridinput.resizeHighDimAt("TECT_FACTOR",          highdimfact + 1);
    gridinput.resizeHighDimAt("TIME_TECT_CURVE",      highdimfact + 1);
    gridinput.resizeHighDimAt("TECT_MAP",             highdimfact + 1);
  }
  // FAULTS
  else if (varname == "FAULT_FACTOR") {
    size_t highdimfact = gridinput.highDimAt("FAULT_FACTOR");
    gridinput.resizeHighDimAt("FAULT_FACTOR",         highdimfact + 1);
    gridinput.resizeHighDimAt("FAULT_TRACE",          highdimfact + 1);
    gridinput.resizeHighDimAt("FAULT_TYPE",           highdimfact + 1);
    gridinput.resizeHighDimAt("FAULT_RAKE",           highdimfact + 1);
    gridinput.resizeHighDimAt("FAULT_DIP",            highdimfact + 1);
    gridinput.resizeHighDimAt("FAULT_HW_SIDE",        highdimfact + 1);
    gridinput.resizeHighDimAt("FAULT_STRIKE",         highdimfact + 1);
    gridinput.resizeHighDimAt("FAULT_HW_DECAY",       highdimfact + 1);
    gridinput.resizeHighDimAt("FAULT_FW_DECAY",       highdimfact + 1);
    gridinput.resizeHighDimAt("FAULT_FW_RATIO",       highdimfact + 1);
    gridinput.resizeHighDimAt("FAULT_TAPER",          highdimfact + 1);
    gridinput.resizeHighDimAt("TIME_FAULT_CURVE",     highdimfact + 1);
  }
  // SED# save the time
  else if (varname == "SED#") {
    // Copy TIME to TIMEPREV
    bool ok = gridinput.copyVariable("TIME", "TIMEPREV");
    if (!ok) {
      cerr << "WARNING: Unable to copy previous time" << endl;
    }
  }
  // TIME
  else if (varname == "TIME") {
    if (numoccurr > 1)
      layerdone = true;
  }

  return true;
}

/// Read all input and write initial state
bool readInitialState(GridInput& gridinput, // input (keyword registry)
  ModelInput &v, // variables
  ColumnGrid& seq, // full composition
  std::ostream& ostr, // message stream
  int &numlayers) { // number of layers read incl. basement (result)

  SedColumn::resetSediments();

  v.outfile.clear();
  v.exports.clear();
  v.export_every = 1.0F;
  v.cellside = 100.0F;
  v.xorigin = 0.0F;
  v.yorigin= 0.0F;
  v.rotation = 0.0F;
  v.bathymetry_file.clear();
  v.bathymetry_z_factor = 1.0F;
  v.grid_nx = 0.0F;
  v.grid_ny = 0.0F;
  v.time = 0;
  v.sealevel = 0;
  v.top.clear();
  v.tectonics.clear();

  bool ok = true;

  // Auxiliary variables
  Grid prevtop; // Previous top

  bool stop_on_recur = true; // Halt read when second occurrence found
  bool more = true; // More data left to read;
  int numsed = 0; // Number of sediment types used
  numlayers = 0; // Number of layers in initial state, incl. base

  size_t ipos_halting = (size_t)(-1); // Position of variable that caused halt
  do { // Loop for each read step
    ostr << "Reading layer " << numlayers << endl;
    ok = gridinput.read(ipos_halting, more, onKeywordRecurrence);
      if (!ok)
      more = false;

    // Reading ended
    if (!more)
      ostr << "Done reading" << endl << endl;

    // Check what has been read for this step (all layers)
    numsed = v.sed.n_slices; // Number of SEDn entries in this step
    int nx = v.sed.n_rows;
    int ny = v.sed.n_cols;
    int numsedmap = (nx > 1 || ny > 1) ? numsed : 0; // Number of SEDn entries as full map

    if (numlayers == 0) { // First layer only

      // Assign base fractions
      Vec fracs; // Constant sediment fractions;
      // Base fractions from sed_base_fracs
      if (numsed == 0) {
        if (!v.sed_base_fracs.empty()) {
          numsed = (int)v.sed_base_fracs.n_rows;
          fracs = v.sed_base_fracs;
        }
      }
      // Base fractions from number of sediment diameters, equal proportions
      if (numsed == 0) {
        if (!v.sed_diameters.empty()) {
          numsed = (int)v.sed_diameters.n_rows;
          fracs.set_size(numsed);
          fracs.fill(1.0F / numsed);
        }
      }
      // Base fractions from 3 default sediments
      if (numsed == 0) {
        ostr << "WARNING: Basement sediment fractions not found\n" <<
          "    Assuming 3 sediment types of equal proportions" << endl;
        numsed = 3;
        fracs.set_size(numsed);
        fracs.fill(1.0F / numsed);
      }

      // Base fractions from single SEDn numbers
      if (numsedmap == 0 && (nx == 1 && ny == 1)) {
        fracs.set_size(numsed);
        for (int is = 0; is < numsed; is++) {
          fracs(is) = v.sed(0, 0, is);
        }
      }

      // Assign number of sediments for whole run
      ostr << "Number of sediment types used = " <<
        numsed << endl;
      SedColumn::setNumSediments(numsed);
      v.sed.set_size(nx, ny, numsed);

      // Bathymetry from a file of points or an IRAP grid
      if (!v.bathymetry_file.empty()) {
        if (!v.top.empty()) {
          ostr << "ERROR: Both BATHYMETRY_FILE and a BATHYMETRY grid given"
            << endl;
          return false;
        }
        GridInput::relPath(v.bathymetry_file, gridinput.parentString());
        GridGeometry geom;
        geom.xorigin = v.xorigin;
        geom.yorigin = v.yorigin;
        geom.cellside = v.cellside;
        geom.rotation = v.rotation;
        geom.nx = (int)v.grid_nx;
        geom.ny = (int)v.grid_ny;
        bool fitorigin = gridinput.numOccurrAt("XORIGIN") == 0 &&
          gridinput.numOccurrAt("YORIGIN") == 0;
        if (!importSurface(v.bathymetry_file, v.bathymetry_z_factor,
          fitorigin, geom, v.top, ostr))
          return false;
        v.xorigin = (float)geom.xorigin;
        v.yorigin = (float)geom.yorigin;
        ostr << endl;
      }

      // Create the basement
      if (v.top.empty()) {
        ostr << "ERROR: BATHYMETRY (or BATHYMETRY_FILE) absent or misplaced"
          " in input" << endl;
        return false;
      }
      if (numsedmap == 0) { // Base fractions not in a map
        assert(!fracs.empty());
        // Clear columns and create new base with constant fractions
        seq.createBasement(v.top.n_rows, v.top.n_cols, fracs);
        ok = true;
      }
      else { // Base fractions in a map
        // Clear columns and create new base with map of fractions
        seq.createBasement(v.top.n_rows, v.top.n_cols, v.sed);
        ok = true;
      }

      // Process sediment diameters and convert to transportabilities
      if (v.sed_diameters.size() > 0) {
        if (v.sed_diameters.size() < numsed) {
          ostr << "ERROR: Number of sediment diameters (" <<
            v.sed_diameters.size() <<
            ") is less than number of initial sediments (" <<
            numsed << ")" << endl;
          return false;
        }
      }
      else {
        float diam = (float)dm::pow(10.0, (int)(numsed / 2) - 1); // Largest diameter
        ostr << "WARNING: Sediment diameters not found, using (in mm): ";
        v.sed_diameters.set_size(numsed);
        for (int is = 0; is < numsed; is++) {
          ostr << " " << diam;
          v.sed_diameters(is) = diam;
          diam /= 10.0F;
        }
        ostr << endl;
      }
      SedColumn::setSedTransFromDiam(v.sed_diameters);

      writeOutputHeader(gridinput, v, ostr); // Write initial state

      if (gridinput.numOccurrAt("TIME") <= 1)
        v.timeprev = v.time; // Ensure we write the current time

    } //if (numlayers == 0) { // First step only

    else { // Subsequent steps only
      if (numsedmap < numsed) {
        ostr << "ERROR: Insufficient sediment fraction information"
          " at layer " << numlayers << endl;
        ostr << "       Possibly multiple occurrences of a state variable"
          << endl;
        return false;
      }
      // Create additional layer
      seq.addLayerFromTops(prevtop, v.top, v.sed);
    } // else { // Subsequent steps only

    // All steps:
    // Remember last top
    prevtop = v.top;

    // If SEALEVEL not in input but TIME_SEALEVEL_CURVE in input
    // then use first entry of TIME_SEALEVEL_CURVE for SEALEVEL (should interpolate with TIME)
    if (gridinput.numOccurrAt("SEALEVEL") == 0 &&
      gridinput.numOccurrAt("TIME_SEALEVEL_CURVE") > 0) {
      v.sealevel = v.time_sealevel_curve[0].y;
    }

    if (v.time < v.timeprev) {
      ostr << endl << "WARNING: Reversed time step in input file: " <<
        v.timeprev << " to " << v.time << endl;
    }

    // Write
    bool usecolumns = numlayers == 0;
    // Write layer variables
    ok = writeInputLayer(gridinput, v, prevtop, seq, usecolumns, ostr);

    /////////////// END WRITING TO OUTPUT FILE ///////////////

    // Clear current data if there is more to read
    if (more) {
      ok = gridinput.clearDataAt("SEALEVEL");
      ok = gridinput.clearDataAt(kSurfaceKeyword);
      ok = gridinput.clearDataAt("TECTONICS");

      ok = gridinput.clearDataAt("WAVE_ERG_MAP");
      ok = gridinput.clearDataAt("WAVE_ERGVX_MAP");
      ok = gridinput.clearDataAt("WAVE_ERGVY_MAP");
    }

    numlayers++;
  
  } while (more); // Loop for each step

  // Check group variables
  size_t highdimfact, highdimid;

  /*
  // WAVES
  highdimfact = gridinput.highDimAt("WAVE_FACTOR");
  gridinput.resizeHighDimAt("WAVE_SOURCES", highdimfact);
  gridinput.resizeHighDimAt("TIME_WAVE_CURVE", highdimfact);

  // DISPERSION
  highdimfact = gridinput.highDimAt("DISP_FACTOR");
  gridinput.resizeHighDimAt("TIME_DISP_CURVE", highdimfact);
  gridinput.resizeHighDimAt("LEVEL_DISP_CURVE", highdimfact);
  gridinput.resizeHighDimAt("DISP_MAP", highdimfact);

  // SFLOW
  highdimfact = gridinput.highDimAt("SFLOW_FACTOR");
  gridinput.resizeHighDimAt("TIME_SFLOW_CURVE", highdimfact);
  gridinput.resizeHighDimAt("SFLOW_SOURCE_MAP", highdimfact);

  // TIDE
  highdimfact = gridinput.highDimAt("TIDE_FACTOR");
  gridinput.resizeHighDimAt("TIME_TIDE_CURVE", highdimfact);

  // CHANNEL
  highdimfact = gridinput.highDimAt("CHANNEL_FACTOR");
  gridinput.resizeHighDimAt("CHANNEL_REWORK_FACTOR", highdimfact);
  gridinput.resizeHighDimAt("CHANNEL_EVENT_PERIOD", highdimfact);
  gridinput.resizeHighDimAt("CHANNEL_EVENT_DURATION", highdimfact);
  gridinput.resizeHighDimAt("CHANNEL_SOURCES", highdimfact);
  gridinput.resizeHighDimAt("TIME_CHANNEL_CURVE", highdimfact);
  */

  // GROWTH
  highdimfact = gridinput.highDimAt("GROWTH_FACTOR");
  highdimid = gridinput.highDimAt("GROWTH_SED_ID");
  if (highdimid != highdimfact) {
    ostr << "ERROR: Number of GROWTH_FACTOR (" << highdimfact <<
    ") does not equal number of GROWTH_SED_ID (" << highdimid << ")" << endl;
    return false;
  }
  /*
  gridinput.resizeHighDimAt("LEVEL_GROWTH_CURVE", highdimfact);
  gridinput.resizeHighDimAt("GROWTH_MAP", highdimfact);
  gridinput.resizeHighDimAt("TIME_GROWTH_CURVE", highdimfact);
  gridinput.resizeHighDimAt("ERG_GROWTH_CURVE", highdimfact);
  gridinput.resizeHighDimAt("CLARITY_GROWTH_CURVE", highdimfact);

  // TECTONICS
  highdimfact = gridinput.highDimAt("TECT_FACTOR");
  gridinput.resizeHighDimAt("TECT_MAP", highdimfact);
  gridinput.resizeHighDimAt("TIME_TECT_CURVE", highdimfact);
  */

  // Messages
  ostr << "Number of initial layers including base = " <<
    numlayers << endl;

  return true;
}

/// Write initial state
bool writeOutputHeader(GridInput& gridinput,
  ModelInput& v,
  std::ostream& ostr) {

  ///////////////// CHECK AND WRITE TO OUTPUT FILE ////////////////
  // Check outfile and create its directory if necessary
  if (!v.outfile.empty()) {
    GridInput::relPath(v.outfile, gridinput.parentString());
    ostr << "OUTPUT file: '" << v.outfile << "'" <<
      endl;
    filesystem::path pout(v.outfile);
    if (!pout.parent_path().string().empty() && !filesystem::is_directory(pout.parent_path())) {
      try {
        filesystem::path parent = pout.parent_path();
        filesystem::create_directories(parent);
      }
      catch (...) {
        cerr << "ERROR: Unable to create output directory: " << pout.parent_path() << endl;
        exit(-1);
      }
    }
    clearFile(v.outfile);
  }
  // Write output file header
  bool ok = write(v.outfile, "TITLE", v.title);
  ok = write(v.outfile, "SED_DIAMETERS", v.sed_diameters);
  ok = write(v.outfile, "CELLSIDE", v.cellside);
  ok = write(v.outfile, "XORIGIN", v.xorigin);
  ok = write(v.outfile, "YORIGIN", v.yorigin);
  ok = write(v.outfile, "ROTATION", v.rotation);

  return true;
} //if (numlayers == 1) { // First step only

bool writeInputLayer(GridInput& gridinput,
  ModelInput& v,
  const Grid& prevtop, // Previous top
  const ColumnGrid& seq,
  bool usecolumns, // Whether to use sequence olumn (true if numlayers == 0)
  std::ostream& ostr) {

  // Write
  std::string empty("");
  bool ok = write(v.outfile, empty, empty);
  ok = write(v.outfile, "TIME", v.timeprev);
  ok = write(v.outfile, "SEALEVEL", v.sealevel);
  // First layer: BATHYMETRY, later layers: SURFACE_<time>
  ok = write(v.outfile, layerSurfaceName(usecolumns ? 0 : 1, v.timeprev),
    prevtop);
  if (usecolumns) { // True if numlayers == 0
    ok = write(v.outfile, "SED", seq);
    if (!ok)
      return false;
  }
  else {
    for (int is = 0; is < (int)SedColumn::numSediments(); is++) {
      // Write composition of the last significant layer for this sediment
      ok = write(v.outfile, "SED" + to_string(is + 1), v.sed.slice(is));
      if (!ok)
        return false;
    }
  }

  if (!v.tectonics.empty()) {
    ok = write(v.outfile, "TECTONICS", v.tectonics);
    // FAULT_THROW: copied from a previous stage with faults, or zero when
    // this stage has faults, so that every layer has it
    bool samedims = v.fault_throw_read.n_rows == v.tectonics.n_rows &&
      v.fault_throw_read.n_cols == v.tectonics.n_cols;
    if (samedims || arma::any(v.fault.factor != 0.0F)) {
      if (samedims)
        ok = write(v.outfile, "FAULT_THROW", v.fault_throw_read);
      else
        ok = write(v.outfile, "FAULT_THROW",
          Grid(v.tectonics.n_rows, v.tectonics.n_cols, arma::fill::zeros));
    }
  }

  if (!v.wave_erg_map_read.empty())
    ok = write(v.outfile, "WAVE_ERG_MAP", v.wave_erg_map_read);
  if (!v.wave_ergvx_map_read.empty())
    ok = write(v.outfile, "WAVE_ERGVX_MAP", v.wave_ergvx_map_read);
  if (!v.wave_ergvy_map_read.empty())
    ok = write(v.outfile, "WAVE_ERGVY_MAP", v.wave_ergvy_map_read);

  /////////////// END WRITING TO OUTPUT FILE ///////////////

  return true;
}

} // namespace stdsa

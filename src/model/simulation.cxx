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
    One STDSA run: read the input, run the time steps,
    write the output
\*---------------------------------------------------------------------------*/

#include "simulation.h"
#include "../core/grid_ops.h"
#include "../io/surface_names.h"
#include "../io/grid_writer.h"
#include "../io/result_export.h"
#include "../processes/channels.h"
#include "../processes/dispersion.h"
#include "../processes/growth.h"
#include "../processes/tectonics.h"
#include "../processes/waves.h"

#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <filesystem>
#include <iostream>
#include <limits>

using namespace std;

namespace stdsa {

namespace {

/// Number of non-zero factors (process groups that run)
int countActive(const Vec& factor) {
  return (int)count_if(factor.begin(), factor.end(),
    [](float f) { return f != 0; });
}

} // namespace

Simulation::Simulation(const string& infile)
  : infile_(infile), input_(infile) {}

bool Simulation::run() {
  if (!readInput())
    return false;
  if (!reportInput())
    return false;
  selectProcesses();
  checkChannelSources();

  cerr << endl << "Running..." << endl;
  for (int icycle = 0; icycle < numcycles_; icycle++) {
    if (!step(icycle))
      break;
  }
  cerr << endl;

  exportResult();
  postprocess();
  return true;
}

////////////////////////////////////////////////////////////////////////////////
// SET UP

bool Simulation::readInput() {
  ok_ = registerKeywords(input_, in_);
  if (!ok_) {
    cerr << "ERROR registering variables" << infile_ << endl;
    return false;
  }
  timelast_ = -numeric_limits<float>::max();

  // Read input (also writes the initial state)
  ok_ = readInitialState(input_, in_, columns_, cerr, numlayers_);
  if (!ok_)
    return false;

  // Check horizontal dimensions
  ok_ = in_.checkMapSizes();
  if (!ok_)
    return false;

  timelast_ = in_.time;

  // Adjust top if there were tectonics
  if (!in_.tectonics.empty())
    in_.top += in_.tectonics;
  return true;
}

bool Simulation::reportInput() {
  const ModelInput& v = in_;
  int ny = (int)v.top.n_cols;
  int nx = (int)v.top.n_rows;
  cerr << "Number of nodes: E_W = " << nx <<
    ", S-N = " << ny << ", total nodes = " <<
    ny * nx << endl;
  cerr << "Cell side: = " << v.cellside << " m" << endl;
  cerr << "Total grid size: = " << (nx - 1) * v.cellside <<
    " m (W-E) x " << (ny - 1) * v.cellside << " m (S-N)" << endl;

  // Sea level
  cerr << "Sea-level curve entries = " << v.time_sealevel_curve.size()
    << endl;

  // Waves
  cerr << "WAVE groups: " << v.wave.factor.n_rows << endl;
  if (!v.wave.factor.empty())
    cerr << "    Sed. factor (for all groups) = " << v.wave.sed_factor
    << endl;
  for (int i = 0; i < (int)v.wave.factor.n_rows; i++) {
    cerr << "  Group " << i + 1 << endl;
    cerr << "    Factor = " << v.wave.factor(i) <<
      ", number of sources = " << v.wave.sources[i].n_cols << endl;
  }

  // Dispersion
  cerr << "DISPERSION groups: " << v.disp.factor.n_rows << endl;
  for (int i = 0; i < (int)v.disp.factor.n_rows; i++) {
    cerr << "  Group " << i + 1 << endl;
    cerr << "    Factor = " << v.disp.factor(i) <<
      ", Level disp. curve entries = " << v.disp.level_curve[i].size() <<
      endl;
  }

  // Growth
  cerr << "GROWTH groups: " << v.growth.factor.n_rows << endl;
  for (int i = 0; i < (int)v.growth.factor.n_rows; i++) {
    cerr << "  Group " << i + 1 << endl;
    int growthid = (int)(v.growth.sed_id(i) + 0.5F);
    if (growthid < 1) {
      cerr << "  ERROR: Sediment id for group " << i + 1 << " (" <<
        v.growth.sed_id(i) << ") is missing or less than 1" << endl;
      exit(-1);
    }
    if (v.growth.sed_id(i) > v.sed_diameters.size()) {
      cerr << "  ERROR: Sediment id for group " << i + 1 << " (" <<
        v.growth.sed_id(i) << ")" << endl <<
        "         is larger than the number of sediment diameters (" <<
        v.sed_diameters.n_rows << ")" << endl;
      exit(-1);
    }
    cerr << "    Factor = " << v.growth.factor(i) <<
      ", Sed ID = " << v.growth.sed_id(i) << endl <<
      "    Time   growth curve entries = " << v.growth.time_curve[i].size()
      << endl <<
      "    Level  growth curve entries = " << v.growth.level_curve[i].size()
      << endl <<
      "    Energy growth curve entries = " << v.growth.erg_curve[i].size()
      << endl;
  }

  // Channels
  cerr << "CHANNELS groups: " << v.channel.factor.n_rows << endl;
  for (int i = 0; i < (int)v.channel.factor.n_rows; i++) {
    cerr << "  Group " << i + 1 << endl;
    cerr << "    Factor = " << v.channel.factor(i) <<
      ", rework factor = " << v.channel.rework_factor(i) <<
      ", event period [ka] = " << v.channel.event_period(i) <<
      ", event duration [s] = " << v.channel.event_duration(i) <<
      ", number of sources = " << v.channel.sources[i].n_cols << endl;
    // Check number of parameters and sediments in each source
    for (int j = 0; j < (int)v.channel.sources[i].n_rows; j++) {
      if (v.channel.sources[i].n_rows < 4) {
        cerr << "  ERROR: Number of channel input parameters in group "
          << i + 1 << ", source " << j << " (" <<
          v.channel.sources[i].n_cols << ")" << endl <<
          "          incorrect: line must contain: X, Y, flow, sed1,"
          "... sedn" << endl;
        exit(-1);
      }
      if (v.channel.sources[i].n_rows - 3 != v.sed_diameters.n_rows) {
        cerr << "  ERROR: Number of channel input sediments in group "
          << i + 1 << ", source " << j << " (" <<
          v.channel.sources[i].n_rows - 3 << ")" << endl <<
          "         does not equal number of "
          "sediment diameters (" <<
          v.sed_diameters.n_rows << ")" << endl;
        exit(-1);
      }
    }
  }

  // Tectonics
  cerr << "TECTONICS groups: " << v.tect.factor.n_rows << endl;
  if (v.tect.factor.n_rows > 0 && v.tectonics.empty() && numlayers_ > 1) {
    cerr << "ERROR: Attempting to run tectonics on previous stage "
      "with no tectonics" << endl <<
      "       Re run previous stage with TECT_FACTOR = 0" << endl <<
      "       or add tectonics to previous stage" << endl;
    exit(-1);
  }
  for (int i = 0; i < (int)v.tect.factor.n_rows; i++) {
    cerr << "  Group " << i + 1 << endl;
    cerr << "    Factor = " << v.tect.factor(i) << endl;
    if (!v.tect.time_curve.empty())
      cerr << "    Time tect curve entries = " << v.tect.time_curve[i].size()
      << endl;
    if (!v.tect.map.empty())
      cerr << "    Time tect map entries = " << v.tect.map.n_slices << endl;
  }

  // Faults
  if (!faults_.build(v.fault, v.cellside, (int)v.top.n_rows,
    (int)v.top.n_cols, cerr))
    return false;
  cerr << "FAULT groups: " << faults_.size() << endl;
  faults_.print(cerr);
  do_faults_ = faults_.active();
  if (do_faults_ && v.tectonics.empty() && numlayers_ > 1) {
    cerr << "ERROR: Attempting to run faults on previous stage "
      "with no tectonics" << endl <<
      "       Re run previous stage with TECT_FACTOR = 0" << endl <<
      "       or add tectonics to previous stage" << endl;
    exit(-1);
  }
  return true;
}

void Simulation::selectProcesses() {
  const ModelInput& v = in_;
  numcycles_ = (int)(v.step_count + 0.5F);

  cerr << "Initial time = " << v.time << " ka" << endl;
  cerr << "Number of steps to process = " << numcycles_ << endl;
  cerr << "Step duration = " << v.step_duration << " ka" << endl;
  cerr << "Total time to simulate = " << numcycles_ * v.step_duration <<
    " ka" << endl;
  cerr << "Ending time = " << numcycles_ * v.step_duration + v.time <<
    " ka" << endl;

  n_dispersion_ = countActive(v.disp.factor);
  n_growth_ = countActive(v.growth.factor);
  n_channels_ = countActive(v.channel.factor);
  do_channel_rework_ = n_channels_ > 0 &&
    v.channel.rework_factor.n_cols > 0 &&
    !isAllZero(v.channel.rework_factor);
  n_waves_ = (int)v.wave.factor.size(); // Also groups with a zero factor
  do_cur_waves_ = n_waves_ > 0 && v.wave_cur_factor.n_cols > 0 &&
    !isAllZero(v.wave_cur_factor);
  n_tectonics_ = countActive(v.tect.factor);

  cerr << "Will run the following modules:" << endl;
  if (n_waves_ > 0) {
    cerr << "  WAVES" << endl;
    if (do_cur_waves_)
      cerr << "    WAVE CURRENTS (not implemented yet: ignored)" << endl;
  }
  if (n_dispersion_ > 0)
    cerr << "  DISPERSION" << endl;
  if (n_channels_ > 0) {
    cerr << "  CHANNELS" << endl;
    if (do_channel_rework_)
      cerr << "    CHANNEL REWORK" << endl;
  }
  if (n_growth_ > 0)
    cerr << "  GROWTH" << endl;
  if (n_tectonics_ > 0)
    cerr << "  TECTONICS" << endl;
  if (do_faults_)
    cerr << "  FAULTS" << endl;
  // Read, but not implemented yet
  if (countActive(v.sflow_factor) > 0)
    cerr << "WARNING: SHEET FLOW (SFLOW_*) is not implemented yet: ignored" <<
      endl;
  if (countActive(v.tide_factor) > 0)
    cerr << "WARNING: TIDES (TIDE_*) are not implemented yet: ignored" << endl;

  mult_.assign(v.channel.factor.size(), 1);
  event_time_.assign(v.channel.factor.size(), 0);
}

void Simulation::checkChannelSources() const {
  const ModelInput& v = in_;
  int ny = (int)v.top.n_cols;
  int nx = (int)v.top.n_rows;
  for (int igroup = 0; igroup < (int)v.channel.factor.n_rows; igroup++) {
    if ((v.channel.event_period[igroup] <= 0) !=
      (v.channel.event_duration[igroup] <= 0)) {
      cerr << "ERROR: CHANNELS group " << igroup + 1 <<
        ":\n  CHANNEL_EVENT_PERIOD and CHANNEL_EVENT DURATION\n"
        "  must both be given and greater than 0 (for unsteady flow),\n"
        "  or both absent or 0 (for steady flow)" <<
        endl;
      exit(-1);
    }
    for (int isrc = 0; isrc < (int)v.channel.sources[igroup].n_cols; isrc++) {
      float xpos = v.channel.sources[igroup](0, isrc);
      float ypos = v.channel.sources[igroup](1, isrc);
      if (xpos < 0 || ypos < 0 ||
        xpos / v.cellside >= nx - 1 ||
        ypos / v.cellside >= ny - 1) {
        cerr << "ERROR: CHANNELS group " << igroup + 1 <<
          ":\n  Source " << isrc + 1 << ": " << xpos << ", " << ypos <<
          "\n  is out of bounds\n" << endl;
        exit(-1);
      }
    }
  }
}

////////////////////////////////////////////////////////////////////////////////
// TIME STEP

bool Simulation::step(int icycle) {
  ModelInput& v = in_;
  cerr << "  cycle = " << icycle + 1 << " of " << numcycles_ <<
    ", time = " << v.time << " to " << v.time + v.step_duration << " ka"
    << "\r";

  float timebeg = v.time;
  float timeend = v.time + v.step_duration;
  float sealev_start = interpolateValue(v.time_sealevel_curve, timebeg);
  float sealev_end = interpolateValue(v.time_sealevel_curve, timeend);

  // New top layer of the sediment columns for all processes
  columns_.addEmptyLayer();

  if (n_channels_ > 0)
    refillReworkedChannels(timebeg, timeend, sealev_start, sealev_end);
  if (n_waves_ > 0 && !runWaves(icycle))
    return false;
  if (n_dispersion_ > 0)
    runDispersion();
  if (n_channels_ > 0 &&
    !runChannels(icycle, timebeg, timeend, sealev_start, sealev_end))
    return false;
  if (n_growth_ > 0 && !runGrowth(icycle))
    return false;
  if ((n_tectonics_ > 0 || !v.tect.factor.empty() || do_faults_) &&
    !runTectonics(icycle))
    return false;
  return writeStep(sealev_end);
}

void Simulation::refillReworkedChannels(float timebeg, float timeend,
  float sealev_start, float sealev_end) {
  const ModelInput& v = in_;
  if (channels_.started()) {
    stdsa::refillChannels(in_.top, columns_, v.cellside, timebeg, timeend,
      sealev_start, sealev_end, v.channel, mult_, channels_);
  }
  else // First time
    channels_.start(v.channel.factor.size());
}

bool Simulation::runWaves(int icycle) {
  ModelInput& v = in_;
  int nx = v.top.n_rows;
  int ny = v.top.n_cols;
  // Allocate the maps (written as initial state) or reset them to 0
  if (wave_erg_map_.empty()) {
    wave_erg_map_.zeros(nx, ny);
    if (v.wave_erg_map_read.empty()) // No map from a previous stage
      ok_ = write(v.outfile, "WAVE_ERG_MAP", wave_erg_map_);
  }
  else {
    wave_erg_map_.fill(0.0F);
  }
  if (wave_ergvx_map_.empty() || wave_ergvy_map_.empty()) {
    wave_ergvx_map_.zeros(nx, ny);
    wave_ergvy_map_.zeros(nx, ny);
    if (v.wave_ergvx_map_read.empty())
      ok_ = write(v.outfile, "WAVE_ERGVX_MAP", wave_ergvx_map_);
    if (v.wave_ergvy_map_read.empty())
      ok_ = write(v.outfile, "WAVE_ERGVY_MAP", wave_ergvy_map_);
  }
  else {
    wave_ergvx_map_.fill(0.0F);
    wave_ergvy_map_.fill(0.0F);
  }
  ok_ = simulateWaves(v.top, columns_, v.cellside,
    v.time, v.time + v.step_duration, v.time_sealevel_curve,
    v.wave, wave_erg_map_, wave_ergvx_map_, wave_ergvy_map_);
  if (!ok_) {
    cerr << endl << "WAVE failed in cycle " << icycle + 1 << endl;
    return false;
  }
  // Move sediments due to waves
  Grid wave_disp_map = wave_erg_map_ * 0.01F;
  ok_ = disperseByWaves(v.top, columns_, v.cellside,
    v.time, v.time + v.step_duration, v.wave.sed_factor, wave_disp_map);
  if (!ok_) {
    cerr << endl << "WAVE DISPERSION failed in cycle " << icycle + 1
      << endl;
    return false;
  }
  return true;
}

void Simulation::runDispersion() {
  ModelInput& v = in_;
  // A failure here does not stop the run
  ok_ = disperseSediment(v.top, columns_, v.cellside,
    v.time, v.time + v.step_duration, v.time_sealevel_curve,
    v.disp);
}

bool Simulation::runChannels(int icycle, float timebeg, float timeend,
  float sealev_start, float sealev_end) {
  ModelInput& v = in_;
  // Number of events in this step of the unsteady groups
  for (int igroup = 0; igroup < (int)v.channel.factor.size(); igroup++) {
    if (v.channel.event_period[igroup] <= 0 ||
      v.channel.event_duration[igroup] <= 0)
      continue;
    int num0 = (int)(event_time_[igroup] / v.channel.event_period[igroup]);
    event_time_[igroup] += v.step_duration;
    int num1 = (int)(event_time_[igroup] / v.channel.event_period[igroup]);
    mult_[igroup] = num1 - num0;
  }
  ok_ = simulateChannels(v.top, columns_, v.cellside,
    v.time, v.time + v.step_duration, v.time_sealevel_curve,
    v.channel, mult_, channels_);
  if (!ok_) {
    cerr << endl << "CHANNELS failed in cycle " << icycle + 1 << endl;
    return false;
  }
  // Rework channels (load held until the next step)
  reworkChannels(v.top, columns_, v.cellside, timebeg, timeend,
    sealev_start, sealev_end, v.channel, mult_, channels_);
  return true;
}

bool Simulation::runGrowth(int icycle) {
  ModelInput& v = in_;
  ok_ = growSediment(v.top, columns_,
    v.time, v.time + v.step_duration, v.time_sealevel_curve,
    v.growth, wave_erg_map_, clarity_map_);
  if (!ok_) {
    cerr << endl << "GROWTH failed in cycle " << icycle + 1 << endl;
    return false;
  }
  return true;
}

bool Simulation::runTectonics(int icycle) {
  ModelInput& v = in_;
  if (v.tectonics.empty()) {
    v.tectonics.zeros(v.top.n_rows, v.top.n_cols);
    ok_ = write(v.outfile, "TECTONICS", v.tectonics); // Initial tectonics
    if (do_faults_) // Initial fault throw (zero): every layer has it
      ok_ = write(v.outfile, "FAULT_THROW", v.tectonics);
  }
  // Remove the old tectonics from top; the new one is added after writing
  v.top -= v.tectonics;
  ok_ = updateTectonics(v.tectonics, v.time, v.time + v.step_duration,
    v.tect);
  if (!ok_) {
    cerr << endl << "TECTONICS failed in cycle " << icycle + 1 << endl;
    return false;
  }
  if (do_faults_) { // Faults are added to tectonics
    ok_ = faults_.addDisplacement(v.tectonics, v.time,
      v.time + v.step_duration, fault_throw_);
    if (!ok_) {
      cerr << endl << "FAULTS failed in cycle " << icycle + 1 << endl;
      return false;
    }
  }
  return true;
}

bool Simulation::writeStep(float sealev_end) {
  ModelInput& v = in_;
  string blank("");
  ok_ = write(v.outfile, blank, blank); // Blank line: new layer
  if (!ok_) {
    cerr << endl << "ERROR: Unable to write output file: "
      << v.outfile << endl <<
      "       Either the output directory does not exist\n"
      "       or it has insufficient writing permissions" << endl;
    return false;
  }

  v.time += v.step_duration; // End time of this step
  if (v.time <= timelast_) {
    cerr << endl << "WARNING: Reversed time step: " << timelast_ <<
      " to " << v.time << endl;
  }
  ok_ = write(v.outfile, "TIME", v.time);
  timelast_ = v.time;
  ok_ = write(v.outfile, "SEALEVEL", sealev_end);
  ok_ = write(v.outfile, surfaceName(v.time), v.top);
  // Add the new tectonics to top (same condition as its removal)
  if (n_tectonics_ > 0 || !v.tect.factor.empty() || do_faults_)
    v.top += v.tectonics;
  ok_ = write(v.outfile, "SED", columns_);

  if (!wave_erg_map_.empty())
    ok_ = write(v.outfile, "WAVE_ERG_MAP", wave_erg_map_);
  if (!wave_ergvx_map_.empty())
    ok_ = write(v.outfile, "WAVE_ERGVX_MAP", wave_ergvx_map_);
  if (!wave_ergvy_map_.empty())
    ok_ = write(v.outfile, "WAVE_ERGVY_MAP", wave_ergvy_map_);
  if (!v.tectonics.empty())
    ok_ = write(v.outfile, "TECTONICS", v.tectonics);
  if (do_faults_)
    ok_ = write(v.outfile, "FAULT_THROW", fault_throw_);
  return true;
}

////////////////////////////////////////////////////////////////////////////////
// EXPORT

void Simulation::exportResult() {
  if (in_.exports.empty())
    return;
  if (in_.outfile.empty()) {
    cerr << "WARNING: EXPORT needs an output file (the result was written "
      "to the screen); nothing exported" << endl;
    return;
  }
  int every = std::max(1, (int)std::lround(in_.export_every));
  ResultSteps res;
  string err;
  if (!readResultSteps(in_.outfile, res, err)) {
    cerr << "WARNING: export failed: " << err << endl;
    return;
  }
  for (string path : in_.exports) {
    GridInput::relPath(path, input_.parentString());
    if (stdsa::exportResult(res, path, every, err))
      cerr << "Exported '" << path << "'" << endl;
    else
      cerr << "WARNING: export failed: " << err << endl;
  }
}

////////////////////////////////////////////////////////////////////////////////
// POSTPROCESSING

void Simulation::postprocess() {
  if (in_.postprocess.empty())
    return;
  filesystem::path curpath = filesystem::current_path();
  const string& parentstring = input_.parentString();
  if (!parentstring.empty())
    filesystem::current_path(filesystem::path(parentstring));
  cerr << endl << endl <<
    "Postprocessing command '" << in_.postprocess << "'" << endl;
  cerr << "  will be run in directory '" <<
    filesystem::current_path().string() << "'" << endl;
  int iret = system(in_.postprocess.c_str());
  if (iret == 0)
    cerr << "Postprocessing command completed" << endl;
  else
    cerr << "Postprocessing command failed with code " << iret << endl;
  if (!parentstring.empty())
    filesystem::current_path(curpath); // Back to the previous folder
}

} // namespace stdsa

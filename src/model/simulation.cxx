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
    One run
\*---------------------------------------------------------------------------*/

#include "simulation.h"
#include "initial_state.h"
#include "transport.h"
#include "../core/grid_ops.h"
#include "../io/result_export.h"
#include "../io/run_file.h"
#include "../io/surface_names.h"

#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <filesystem>
#include <iomanip>
#include <iostream>
#include <limits>

using namespace std;

namespace stdsa {

Simulation::Simulation(const string& runfile) : runfile_(runfile) {}

bool Simulation::run() {
  if (!readInput() || !setup())
    return false;

  cerr << endl << "Running..." << endl;
  for (int istep = 0; istep < nsteps_; istep++) {
    if (!step(istep)) {
      ok_ = false;
      break;
    }
  }
  horizons_.write(out_);
  cerr << endl;
  reportBudget();

  exportResult();
  postprocess();
  return true;
}

////////////////////////////////////////////////////////////////////////////////
// SET UP

bool Simulation::readInput() {
  string err;
  if (!readRunFile(runfile_, in_, err)) {
    cerr << "ERROR: " << err << endl;
    return false;
  }
  cerr << "Relative paths are taken from '" << (in_.run_dir.empty() ?
    filesystem::current_path().string() : in_.run_dir) << "'" << endl;

  // Initial state (also written to the result)
  if (!buildInitialState(in_, state_.columns, cerr, nlayers_))
    return false;
  state_.time = in_.time;
  state_.top = std::move(in_.top);
  state_.tectonics = std::move(in_.tectonics);
  if (!state_.tectonics.empty()) // The surface includes the tectonics
    state_.top += state_.tectonics;
  time_last_ = state_.time;
  out_ = ResultFile(in_.outfile);
  return true;
}

bool Simulation::setup() {
  const ModelInput& v = in_;
  int nx = (int)state_.top.n_rows;
  int ny = (int)state_.top.n_cols;
  nsteps_ = (int)(v.step_count + 0.5F);

  cerr << "Grid: " << nx << " x " << ny << " nodes (west-east x "
    "south-north), cell side " << v.cellside << " m, " <<
    (nx - 1) * v.cellside << " m x " << (ny - 1) * v.cellside << " m" <<
    endl;
  cerr << "Time: " << nsteps_ << " step(s) of " << v.step_duration <<
    " ka from " << v.time << " ka to " << nsteps_ * v.step_duration + v.time
    << " ka" << endl;
  cerr << "Sea level: " << v.sealevel_curve.size() << " curve point(s)" <<
    endl;

  if (!makeTransport(v, nx, ny, transport_, cerr))
    return false;

  compaction_ = compactionOn(v.compaction);
  if (compaction_) {
    int nsed = SedColumn::numSediments();
    const Vec& phi = v.compaction.porosity;
    const Vec& c = v.compaction.decay;
    if ((int)phi.n_elem != nsed || (int)c.n_elem != nsed) {
      cerr << "ERROR: [compaction] needs one porosity and one decay length "
        "per sediment (" << nsed << ")" << endl;
      return false;
    }
    for (int is = 0; is < nsed; is++)
      if (phi(is) < 0 || phi(is) >= 1 || c(is) <= 0) {
        cerr << "ERROR: [compaction] of sediment " << is + 1 << ": porosity "
          "must be 0 or more and below 1, decay length above 0" << endl;
        return false;
      }
  }

  if (!structure_.setup(v, state_, nlayers_ > 1, cerr))
    return false;
  horizons_.start(v.surfaces_written, compaction_, structure_.lateral(),
    structure_.foldLayers(), state_.top);

  // Settings of the processes, in the order they run
  for (size_t i = 0; i < transport_.size(); i++)
    transport_[i]->describe(cerr);
  if (compaction_) {
    cerr << "Compaction: porosity";
    for (float x : v.compaction.porosity)
      cerr << " " << x;
    cerr << ", decay length (m)";
    for (float x : v.compaction.decay)
      cerr << " " << x;
    cerr << endl;
  }
  if (std::any_of(v.tide.factor.begin(), v.tide.factor.end(),
      [](float f) { return f != 0; }))
    cerr << "WARNING: [[tide]] is not implemented yet: ignored" << endl;

  // Budget rows, in the order the processes run
  vector<string> names;
  for (const auto& p : transport_) {
    size_t n = budget_.size();
    transport_row_.push_back(budgetRow(p->name()));
    if (budget_.size() > n)
      names.push_back(p->name());
  }
  if (compaction_) {
    compaction_row_ = budgetRow("compaction");
    names.push_back("compaction");
  }
  for (const string& part : structure_.parts())
    names.push_back(part);
  structure_row_ = budgetRow("tectonics, faults");
  lateral_row_ = budgetRow("lateral motion");
  cerr << "Processes:";
  for (size_t i = 0; i < names.size(); i++)
    cerr << (i == 0 ? " " : ", ") << names[i];
  cerr << (names.empty() ? " none" : "") << endl;
  return true;
}

////////////////////////////////////////////////////////////////////////////////
// TIME STEP

bool Simulation::step(int istep) {
  ModelState& s = state_;
  cerr << "  step " << istep + 1 << " of " << nsteps_ << ", time " <<
    s.time << " to " << s.time + in_.step_duration << " ka" << "\r";

  StepTime t(istep, s.time, in_.step_duration, s.time + in_.step_duration);
  float sealevel_end = interpolateValue(in_.sealevel_curve, t.end);

  // New top layer of the sediment columns for all processes
  s.columns.addEmptyLayer();
  top_before_ = s.top;
  horizons_.beginStep(s.top);
  structure_.beginStep();
  if (in_.map_erosion) {
    step_change_.zeros(size(s.top));
    if (exhumation_.empty()) { // First step: written as initial state
      exhumation_.zeros(size(s.top));
      out_.put("EROSION", exhumation_);
      out_.put("EXHUMATION", exhumation_);
    }
  }
  bool tect = structure_.on();
  if (!structure_.split()) {
    if (!transport(t))
      return false;
  }
  else {
    // Sub-steps: the structure before (or after) the transport of each
    int n = structure_.substeps();
    for (int k = 0; k < n; k++) {
      float tb = t.begin + t.duration * (float)k / (float)n;
      float te = k == n - 1 ? t.begin + t.duration :
        t.begin + t.duration * (float)(k + 1) / (float)n;
      StepTime sub(istep, tb, te - tb, te);
      if (structure_.first() && tect && !moveStructure(sub))
        return false;
      if (!transport(sub))
        return false;
      if (!structure_.first() && tect && !moveStructure(sub))
        return false;
    }
  }
  if (compaction_) {
    horizons_.compact(s.top, s.columns, in_.compaction, s.tectonics);
    if (!afterProcess(compaction_row_, istep))
      return false;
  }
  if (!structure_.split() && tect) {
    // The tectonics is cumulative: its budget is the change of the uplift
    Grid before = s.tectonics;
    if (!structure_.run(t, s, out_, cerr,
        [this](const vector<int>& src, const Grid& told) {
          moveColumns(src, told); }, horizons_))
      return false;
    Grid dz = before.empty() ? s.tectonics : Grid(s.tectonics - before);
    if (!afterProcess(structure_row_, istep, &dz))
      return false;
  }
  return writeStep(sealevel_end);
}

bool Simulation::transport(const StepTime& t) {
  Grid before;
  if (in_.map_erosion)
    before = state_.top;
  for (auto& p : transport_)
    p->prepare(t, state_);
  for (size_t i = 0; i < transport_.size(); i++) {
    if (!transport_[i]->run(t, state_, out_, cerr))
      return false;
    if (!afterProcess(transport_row_[i], t.step))
      return false;
  }
  if (in_.map_erosion)
    step_change_ += state_.top - before;
  return true;
}

bool Simulation::moveStructure(const StepTime& t) {
  // The tectonics is cumulative: its budget is the change of the uplift
  ModelState& s = state_;
  Grid before = s.tectonics;
  if (!structure_.run(t, s, out_, cerr, // Removes the old tectonics
      [this](const vector<int>& src, const Grid& told) {
        moveColumns(src, told); }, horizons_))
    return false;
  s.top += s.tectonics;
  Grid dz = before.empty() ? s.tectonics : Grid(s.tectonics - before);
  horizons_.raise(dz);
  return afterProcess(structure_row_, t.step, &dz);
}

size_t Simulation::budgetRow(const string& name) {
  for (size_t i = 0; i < budget_.size(); i++)
    if (budget_[i].name == name)
      return i;
  budget_.push_back(Budget{name});
  return budget_.size() - 1;
}

bool Simulation::afterProcess(size_t irow, int istep, const Grid* dz) {
  const Grid& top = state_.top;
  Budget& b = budget_[irow];
  int iy = 0, ix = 0;
  if (hasInf(top, iy, ix) || (dz != nullptr && hasInf(*dz, iy, ix))) {
    cerr << endl << "ERROR: " << b.name << " made the surface NaN or "
      "infinite in step " << istep + 1 << " at node (ix, iy) = (" << ix <<
      ", " << iy << ")" << endl;
    return false;
  }
  double cellarea = (double)in_.cellside * in_.cellside;
  for (size_t i = 0; i < top.n_elem; i++) {
    double d = dz != nullptr ? (double)(*dz)[i] :
      (double)top[i] - top_before_[i];
    if (d > 0)
      b.raised += d * cellarea;
    else
      b.lowered -= d * cellarea;
  }
  b.used = true;
  top_before_ = top;
  horizons_.afterProcess(top);
  return true;
}

void Simulation::moveColumns(const vector<int>& src, const Grid& told) {
  ModelState& s = state_;
  Budget& b = budget_[lateral_row_];
  b.used = true;
  if (src.empty())
    return;
  s.columns.gather(src);
  // A moved column keeps its elevation: in the frame without the old
  // tectonics, it changes by the difference of that tectonics
  double cs = in_.cellside;
  double area = cs * cs;
  Grid oldtop = s.top;
  moveWithColumns(s.top, src, told, true);
  for (size_t i = 0; i < s.top.n_elem; i++) {
    double d = (double)s.top[i] - oldtop[i];
    if (d > 0)
      b.raised += d * area;
    else
      b.lowered -= d * area;
  }
  horizons_.move(src, told, cs, (int)s.top.n_rows);
  if (!step_change_.empty())
    moveWithColumns(step_change_, src, told, false);
  if (!exhumation_.empty())
    moveWithColumns(exhumation_, src, told, false);
}

bool Simulation::writeStep(float sealevel_end) {
  ModelState& s = state_;
  if (!out_.newLayer()) {
    cerr << endl << "ERROR: cannot write the result file '" << out_.path() <<
      "': does its folder exist, and may it be written?" << endl;
    return false;
  }

  s.time += in_.step_duration; // End of this step
  if (s.time <= time_last_)
    cerr << endl << "WARNING: time goes back: " << time_last_ << " to " <<
      s.time << " ka" << endl;
  out_.put("TIME", s.time);
  time_last_ = s.time;
  out_.put("SEALEVEL", sealevel_end);

  // Surfaces are written without the tectonics (removed from the surface
  // before the last tectonics update, or else here)
  bool tect = structure_.on();
  bool split = structure_.split() && tect;
  Grid written;
  if (split)
    written = s.top - s.tectonics;
  const Grid& surface = split ? written : s.top;
  out_.put(surfaceName(s.time), surface);
  horizons_.add(surface);
  // Add the new tectonics (same condition as its removal)
  if (!structure_.split() && tect)
    s.top += s.tectonics;
  out_.put("SED", s.columns);

  const pair<const char*, const Grid*> maps[] = {
    {"WAVE_ERG_MAP", &s.wave_energy}, {"WAVE_ERGVX_MAP", &s.wave_energy_x},
    {"WAVE_ERGVY_MAP", &s.wave_energy_y}, {"WAVE_CUR_VX_MAP", &s.current_x},
    {"WAVE_CUR_VY_MAP", &s.current_y}, {"TURBIDITY_MAP", &s.turbidity},
    {"SFLOW_DISCHARGE_MAP", &s.sheet_discharge},
    {"SFLOW_DEPTH_MAP", &s.sheet_depth}, {"TECTONICS", &s.tectonics}};
  for (const auto& m : maps)
    if (!m.second->empty())
      out_.put(m.first, *m.second);
  structure_.writeMaps(out_);
  if (in_.map_erosion) {
    Grid eroded = arma::clamp(-step_change_, 0.0F,
      std::numeric_limits<float>::max());
    exhumation_ += eroded;
    out_.put("EROSION", eroded);
    out_.put("EXHUMATION", exhumation_);
  }
  return true;
}

////////////////////////////////////////////////////////////////////////////////
// AFTER THE TIME STEPS

void Simulation::reportBudget() const {
  bool any = std::any_of(budget_.begin(), budget_.end(),
    [](const Budget& b) { return b.used; });
  if (!any)
    return;
  ios state(nullptr);
  state.copyfmt(cerr);
  cerr << "Surface budget of the run (km3; volume by which each process "
    "raised and lowered the surface):" << endl;
  cerr << "  " << left << setw(20) << "process" << right << setw(12) <<
    "raised" << setw(12) << "lowered" << setw(12) << "net" << endl;
  cerr << fixed << setprecision(4);
  for (const Budget& b : budget_) {
    if (!b.used)
      continue;
    double up = b.raised * 1e-9, down = b.lowered * 1e-9;
    cerr << "  " << left << setw(20) << b.name << right << setw(12) << up <<
      setw(12) << down << setw(12) << up - down << endl;
  }
  for (size_t i = 0; i < transport_.size(); i++)
    if (budget_[transport_row_[i]].used)
      transport_[i]->reportTotals(cerr);
  cerr.copyfmt(state);
}

void Simulation::exportResult() const {
  if (in_.exports.empty())
    return;
  if (in_.outfile.empty()) {
    cerr << "WARNING: [export] needs a result file (the result went to the "
      "standard output); nothing exported" << endl;
    return;
  }
  int every = std::max(1, (int)std::lround(in_.export_every));
  ResultSteps res;
  string err;
  if (!readResultSteps(in_.outfile, res, err)) {
    cerr << "WARNING: export failed: " << err << endl;
    return;
  }
  for (const string& path : in_.exports) {
    if (stdsa::exportResult(res, path, every, err))
      cerr << "Exported '" << path << "'" << endl;
    else
      cerr << "WARNING: export failed: " << err << endl;
  }
}

void Simulation::postprocess() const {
  if (in_.postprocess.empty())
    return;
  filesystem::path cwd = filesystem::current_path();
  if (!in_.run_dir.empty())
    filesystem::current_path(filesystem::path(in_.run_dir));
  cerr << endl << endl << "Postprocessing command '" << in_.postprocess <<
    "' in folder '" << filesystem::current_path().string() << "'" << endl;
  int code = system(in_.postprocess.c_str());
  if (code == 0)
    cerr << "Postprocessing command completed" << endl;
  else
    cerr << "Postprocessing command failed with code " << code << endl;
  if (!in_.run_dir.empty())
    filesystem::current_path(cwd); // Back to the folder before
}

} // namespace stdsa

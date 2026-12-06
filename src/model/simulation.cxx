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

namespace {

/// Number of layers of each column (the basement included)
Grid layerCounts(const ColumnGrid& columns) {
  Grid n(columns.numCols(), columns.numRows());
  for (int iy = 0; iy < columns.numRows(); iy++)
    for (int ix = 0; ix < columns.numCols(); ix++)
      n(ix, iy) = (float)columns(ix, iy).nLayers();
  return n;
}

} // namespace

Simulation::Simulation(const string& runfile) : runfile_(runfile) {}

bool Simulation::run() {
  if (!readInput() || !setup())
    return false;
  int first = 0;
  if (!restart_.empty() && !restartRun(first))
    return false;
  if (!in_.budget_file.empty() && !openBudgetFile(first))
    return false;
  if (!sequence_.openFile(first, cerr))
    return false;

  cerr << endl << "Running..." << endl;
  for (int istep = first; istep < nsteps_; istep++) {
    stability_.setStep(istep);
    if (!step(istep)) {
      ok_ = false;
      break;
    }
    if (stability_.mustStop()) {
      cerr << endl << "ERROR: " << stability_.stopMessage() << endl;
      ok_ = false;
      break;
    }
    if (checkpointDue(istep + 1) && !writeCheckpointFile(istep + 1)) {
      ok_ = false;
      break;
    }
  }
  horizons_.write(out_);
  if (in_.backstrip.on && ok_) {
    Volume thick, subs;
    backstripColumns(state_.columns, bs_layers_, in_.compaction,
      in_.backstrip, bs_water_, bs_sea_, thick, subs);
    out_.put("BACKSTRIP_THICKNESS", thick);
    out_.put("BACKSTRIP_SUBSIDENCE", subs);
  }
  if (cementationOn(in_.cementation) && ok_) {
    Volume frac;
    cementedFractions(state_.columns, bs_layers_, in_.cementation, frac);
    out_.put("CEMENT_FRACTION", frac);
  }
  cerr << endl;
  reportBudget();
  stability_.report(cerr);
  if (in_.provenance.on)
    reportProvenance();
  if (in_.facies.on() && ok_)
    facies_.finish(state_.columns, state_.top, bs_layers_, in_.cellside,
      out_, cerr);
  if (!measures_.empty())
    writeMeasureFile();
  if (in_.synthetic.on && ok_)
    writeSyntheticFiles();

  exportResult();
  postprocess();
  return true;
}

void Simulation::reportProvenance() const {
  vector<double> v = sourceVolumes(state_.columns);
  double area = (double)in_.cellside * in_.cellside, all = 0;
  for (double x : v)
    all += x;
  cerr << endl << "Provenance of the deposit (km3, part):" << endl;
  const vector<string>& src = in_.provenance.sources;
  for (size_t t = 0; t < src.size() && t < v.size(); t++)
    cerr << "  " << left << setw(24) << src[t] << right << " " << fixed <<
      setprecision(4) << v[t] * area * 1e-9 << "  " << setprecision(3) <<
      (all > 0 ? v[t] / all : 0.0) << defaultfloat << setprecision(6) <<
      endl;
}

void Simulation::writeMeasureFile() const {
  filesystem::path dir = filesystem::path(in_.outfile).parent_path();
  string path = (dir / "measures.csv").string();
  float sea = interpolateValue(in_.sealevel_curve, time_last_);
  vector<double> v = computeMeasures(measures_, state_.columns, state_.top,
    in_.cellside, sea);
  if (!writeMeasures(path, measures_, v)) {
    cerr << "ERROR: cannot write '" << path << "'" << endl;
    return;
  }
  cerr << endl << "Measures (" << path << "):" << endl;
  for (size_t i = 0; i < measures_.size(); i++)
    cerr << "  " << left << setw(24) << measures_[i].name << " " <<
      measureText(v[i]) << right << endl;
}

void Simulation::writeSyntheticFiles() const {
  const SyntheticInput& sy = in_.synthetic;
  if (sy.seismic.empty() && sy.wells.empty())
    return;
  if (in_.outfile.empty()) {
    cerr << "WARNING: [synthetic] needs a result file (its folder holds the "
      "SEG-Y and LAS files); nothing written" << endl;
    return;
  }
  SyntheticRun r;
  r.columns = &state_.columns;
  r.top = &state_.top;
  r.sealevel = interpolateValue(in_.sealevel_curve, time_last_);
  r.cellside = in_.cellside;
  r.xorigin = in_.xorigin;
  r.yorigin = in_.yorigin;
  r.rotation = in_.rotation;
  r.layers = &bs_layers_;
  r.times = layer_times_;
  r.folder = filesystem::path(in_.outfile).parent_path().string();
  if (in_.provenance.on)
    r.sources = in_.provenance.sources;
  if (in_.facies.on())
    r.facies = &facies_;
  writeSynthetics(sy, r, cerr);
}

////////////////////////////////////////////////////////////////////////////////
// SET UP

bool Simulation::readInput() {
  string err;
  if (!readRunFile(runfile_, in_, err, settings_)) {
    cerr << "ERROR: " << err << endl;
    return false;
  }
  for (const string& setting : settings_)
    cerr << "Setting: " << setting << endl;
  outfile_ = in_.outfile;
  if (!restart_.empty() || in_.checkpoint.on()) {
    if (outfile_.empty()) {
      cerr << "ERROR: checkpoints and restarts need a result file" << endl;
      return false;
    }
    if (!runFingerprint(runfile_, settings_, fingerprint_, err)) {
      cerr << "ERROR: " << err << endl;
      return false;
    }
  }
  if (!restart_.empty()) { // The set-up is written apart, then compared
    filesystem::path o(outfile_);
    in_.outfile = (o.parent_path() / (o.stem().string() + ".restart" +
      o.extension().string())).string();
  }
  if (!measure_file_.empty() &&
      !readMeasureFile(measure_file_, measures_, err)) {
    cerr << "ERROR: " << err << endl;
    return false;
  }
  cerr << "Relative paths are taken from '" << (in_.run_dir.empty() ?
    filesystem::current_path().string() : in_.run_dir) << "'" << endl;

  // Initial state (also written to the result)
  if (!buildInitialState(in_, state_.columns, cerr, nlayers_))
    return false;
  if (in_.provenance.on) {
    if (!expandMeasures(in_.provenance, measures_, err)) {
      cerr << "ERROR: " << err << endl;
      return false;
    }
  }
  else
    for (const Measure& m : measures_)
      if (!m.sources.empty()) {
        cerr << "ERROR: measure '" << m.name << "': sources need a "
          "[provenance] table in the run file" << endl;
        return false;
      }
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
  stability_ = Stability(v.stability);
  state_.stability = &stability_;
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

  if (v.backstrip.on) {
    int nsed = SedColumn::numSediments();
    BackstripInput& b = in_.backstrip;
    if (!compaction_) {
      cerr << "ERROR: [backstrip] needs [compaction] (the porosity law of "
        "the deposits)" << endl;
      return false;
    }
    if (b.grain_density.empty())
      b.grain_density = Vec(nsed, arma::fill::value(2650.0F));
    else if (b.grain_density.n_elem == 1 && nsed > 1)
      b.grain_density = Vec(nsed, arma::fill::value(b.grain_density(0)));
    if ((int)b.grain_density.n_elem != nsed) {
      cerr << "ERROR: [backstrip] grain_density needs one value, or one "
        "per sediment (" << nsed << ")" << endl;
      return false;
    }
    if (!(b.water_density > 0) || !(b.mantle_density > b.water_density) ||
        any_of(b.grain_density.begin(), b.grain_density.end(),
          [&](float g) { return !(g > b.water_density); })) {
      cerr << "ERROR: [backstrip] densities: water above 0, grains and "
        "mantle above water" << endl;
      return false;
    }
    float sea0 = interpolateValue(v.sealevel_curve, v.time);
    bs_sea_.assign(1, sea0);
    bs_water_.assign(1, Grid(sea0 - state_.top));
  }
  if (v.synthetic.on && !setupSynthetic(in_.synthetic,
      compaction_ ? v.compaction.porosity : Vec(),
      compaction_ ? v.compaction.decay : Vec(), cerr))
    return false;
  if (v.facies.on() && !facies_.setup(v.facies, state_.columns, cerr))
    return false;
  layer_counts_ = v.backstrip.on || cementationOn(v.cementation) ||
    v.synthetic.on || v.facies.on();
  if (layer_counts_) {
    bs_layers_.assign(1, layerCounts(state_.columns));
    layer_times_.assign(1, state_.time);
  }

  bedrock_ = bedrockUnitsOn(v.bedrock);
  if (bedrock_ && !bedrock_units_.setup(v.bedrock, state_.columns, cerr))
    return false;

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
  if (bedrock_) {
    const BedrockUnitInput& b = v.bedrock;
    cerr << "Bedrock units: " << b.size() << endl;
    for (size_t u = 0; u < b.size(); u++) {
      cerr << "  unit " << u + 1 << ": base ";
      if (u < b.base_map.size() && !b.base_map[u].empty())
        cerr << "map (" << b.base_map[u].min() << " to " <<
          b.base_map[u].max() << " m)";
      else
        cerr << b.base[u] << " m";
      cerr << ", erodibility x " << b.erodibility(u);
      if (u < b.fractions.size() && !b.fractions[u].empty()) {
        cerr << ", fractions";
        for (float f : b.fractions[u])
          cerr << " " << f;
      }
      cerr << endl;
    }
    if (!streamPowerOn(v.stream))
      cerr << "WARNING: bedrock units without [stream_power]: only their "
        "fractions are used" << endl;
  }
  if (v.facies.on())
    facies_.describe(cerr);
  sequence_.setup(v.sequence, v.cellside);
  sequence_.describe(cerr);
  stability_.describe(cerr);
  if (v.synthetic.on) {
    const SyntheticInput& sy = in_.synthetic;
    cerr << "Synthetics after the run: Ricker " << sy.frequency << " Hz, "
      << sy.sample_interval << " ms; matrix velocity";
    for (float x : sy.matrix_velocity)
      cerr << " " << x;
    cerr << " m/s, porosity";
    for (float x : sy.porosity)
      cerr << " " << x;
    if (!sy.decay.empty()) {
      cerr << ", decay length (m)";
      for (float x : sy.decay)
        cerr << " " << x;
    }
    cerr << "; " << sy.seismic.size() << " section(s), " <<
      sy.wells.size() << " well(s)" << endl;
  }
  if (v.backstrip.on) {
    cerr << "Backstripping after the run: grain density";
    for (float x : in_.backstrip.grain_density)
      cerr << " " << x;
    cerr << ", mantle " << v.backstrip.mantle_density << ", water " <<
      v.backstrip.water_density << " kg/m3" << endl;
  }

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
  if (!in_.budget_file.empty()) {
    for (Budget& b : budget_)
      b.change = b.step = vector<double>(SedColumn::numClasses(), 0.0);
    inventory_start_ = inventory_ = classInventory();
  }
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

  if (sequence_.on())
    sequence_.beginStep(s.top, s.tectonics, s.columns,
      interpolateValue(in_.sealevel_curve, t.begin), t.begin);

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
  writeBudgetStep(istep);
  return writeStep(istep, sealevel_end);
}

bool Simulation::transport(const StepTime& t) {
  if (bedrock_) // The units at the top of the rock
    bedrock_units_.update(state_.top, state_.tectonics, state_.columns,
      state_.bedrock_unit, state_.rock_erodibility);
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
  if (!in_.budget_file.empty()) {
    vector<double> inv = classInventory();
    for (size_t k = 0; k < inv.size(); k++) {
      double d = inv[k] - inventory_[k];
      b.change[k] += d;
      b.step[k] += d;
    }
    b.in_step = true;
    inventory_ = inv;
  }
  return true;
}

vector<double> Simulation::classInventory() const {
  const ColumnGrid& cols = state_.columns;
  int nsed = SedColumn::numSediments(), g = SedColumn::groupSize();
  vector<double> type(nsed, 0.0);
  for (int iy = 0; iy < cols.numRows(); iy++)
    for (int ix = 0; ix < cols.numCols(); ix++) {
      const SedColumn& c = cols(ix, iy);
      for (size_t l = 1; l < c.nLayers(); l++) { // Above the basement
        const float* p = c[(int)l];
        for (int is = 0; is < nsed; is++)
          type[is] += p[is];
      }
    }
  double area = (double)in_.cellside * in_.cellside;
  vector<double> cls(SedColumn::numClasses(), 0.0);
  for (int is = 0; is < nsed; is++)
    cls[is / g] += type[is] * area;
  return cls;
}

bool Simulation::openBudgetFile(int first) {
  const string& path = in_.budget_file;
  // A restart keeps the rows of the steps up to the checkpoint
  vector<string> keep;
  if (first > 0) {
    ifstream f(path);
    string line;
    bool head = true;
    while (getline(f, line)) {
      if (head) {
        head = false;
        continue;
      }
      if (atoi(line.c_str()) <= first)
        keep.push_back(line);
    }
  }
  filesystem::path p(path);
  error_code ec;
  if (p.has_parent_path())
    filesystem::create_directories(p.parent_path(), ec);
  budget_csv_.open(path, ios::binary | ios::trunc);
  if (!budget_csv_) {
    cerr << "ERROR: [budget] cannot write '" << path << "'" << endl;
    return false;
  }
  budget_csv_ << "step,time_ka,process";
  for (int k = 0; k < SedColumn::numClasses(); k++)
    budget_csv_ << ",SED" << k + 1;
  budget_csv_ << ",all\n";
  for (const string& l : keep)
    budget_csv_ << l << "\n";
  return true;
}

void Simulation::writeBudgetStep(int istep) {
  if (in_.budget_file.empty())
    return;
  char buf[48];
  for (Budget& b : budget_) {
    if (!b.in_step)
      continue;
    double all = 0;
    budget_csv_ << istep + 1 << "," << state_.time + in_.step_duration <<
      ",\"" << b.name << "\""; // Quoted: names may hold commas
    for (double d : b.step) {
      std::snprintf(buf, sizeof buf, ",%.3f", d);
      budget_csv_ << buf;
      all += d;
    }
    std::snprintf(buf, sizeof buf, ",%.3f\n", all);
    budget_csv_ << buf;
    std::fill(b.step.begin(), b.step.end(), 0.0);
    b.in_step = false;
  }
  budget_csv_.flush();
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
  for (Grid& w : bs_water_) // Water depths move with the columns
    moveWithColumns(w, src, told, false);
  for (Grid& c : bs_layers_)
    moveWithColumns(c, src, told, false);
  if (in_.facies.on())
    facies_.gather(src);
}

bool Simulation::writeStep(int istep, float sealevel_end) {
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
  if (in_.backstrip.on) { // The surface now includes the tectonics
    bs_sea_.push_back(sealevel_end);
    bs_water_.emplace_back(sealevel_end - s.top);
  }
  if (layer_counts_) {
    bs_layers_.push_back(layerCounts(s.columns));
    layer_times_.push_back(s.time);
  }
  out_.put("SED", s.columns);
  if (in_.provenance.on) {
    const vector<string>& src = in_.provenance.sources;
    for (size_t t = 0; t < src.size(); t++) {
      Grid frac;
      sourceFraction(s.columns, (int)t, frac);
      out_.put(sourceKeyword(src[t]), frac);
    }
  }
  if (in_.facies.on()) {
    Grid map;
    facies_.afterStep(s.columns, s.top, sealevel_end, map);
    out_.put("FACIES", map);
  }
  if (sequence_.on()) { // The surface includes the tectonics
    Grid acc, ats, tract;
    sequence_.endStep(istep, s.time, s.top, s.tectonics, s.columns,
      sealevel_end, acc, ats, tract);
    out_.put("ACCOMMODATION", acc);
    out_.put("A_TO_S", ats);
    out_.put("SYSTEMS_TRACT", tract);
  }

  const pair<const char*, const Grid*> maps[] = {
    {"WAVE_ERG_MAP", &s.wave_energy}, {"WAVE_ERGVX_MAP", &s.wave_energy_x},
    {"WAVE_ERGVY_MAP", &s.wave_energy_y}, {"WAVE_CUR_VX_MAP", &s.current_x},
    {"WAVE_CUR_VY_MAP", &s.current_y}, {"TURBIDITY_MAP", &s.turbidity},
    {"SFLOW_DISCHARGE_MAP", &s.sheet_discharge},
    {"SFLOW_DEPTH_MAP", &s.sheet_depth},
    {"TIDE_VELOCITY_MAP", &s.tide_velocity},
    {"PELAGIC_MAP", &s.pelagic},
    {"SLOPE_FAILURE_MAP", &s.slope_failure},
    {"EXPOSURE_MAP", &s.exposure}, {"KARST_MAP", &s.karst},
    {"CEMENT_MAP", &s.cement},
    {"TOC_MAP", &s.toc}, {"OXYGEN_MAP", &s.oxygen},
    {"BEDROCK_UNIT_MAP", &s.bedrock_unit},
    {"TECTONICS", &s.tectonics}};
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
// CHECKPOINTS AND RESTARTS

void Simulation::saveState(StateWriter& w) const {
  const ModelState& s = state_;
  w.tag("time");
  w.put(s.time);
  w.put(time_last_);
  w.tag("transportabilities");
  w.put(SedColumn::transportabilities());
  w.tag("columns");
  w.put(s.columns);
  w.tag("maps");
  for (const Grid* g : {&s.top, &s.tectonics, &s.wave_energy,
      &s.wave_energy_x, &s.wave_energy_y, &s.current_x, &s.current_y,
      &s.turbidity, &s.sheet_discharge, &s.sheet_depth, &s.slope_failure,
      &s.tide_velocity, &s.pelagic, &s.exposure, &s.karst, &s.cement, &s.toc,
      &s.oxygen, &s.bedrock_unit, &s.rock_erodibility, &top_before_,
      &step_change_, &exhumation_})
    w.put(*g);
  w.tag("layer counts");
  w.put(bs_water_);
  w.put(bs_sea_);
  w.put(bs_layers_);
  w.put(layer_times_);
  w.tag("budget");
  w.put((uint64_t)budget_.size());
  for (const Budget& b : budget_) {
    w.put(b.name);
    w.put(b.raised);
    w.put(b.lowered);
    w.put(b.used);
    if (!in_.budget_file.empty())
      w.put(b.change);
  }
  if (!in_.budget_file.empty())
    w.put(inventory_start_);
  w.tag("structure");
  structure_.save(w);
  w.tag("horizons");
  horizons_.save(w);
  w.tag("facies");
  facies_.save(w);
  if (sequence_.on())
    sequence_.save(w);
  stability_.save(w);
  for (const auto& p : transport_) {
    w.tag(p->name());
    p->save(w);
  }
  w.tag("end");
}

void Simulation::loadState(StateReader& r) {
  ModelState& s = state_;
  r.tag("time");
  r.get(s.time);
  r.get(time_last_);
  r.tag("transportabilities");
  {
    vector<float> trans;
    r.get(trans);
    if (r.ok() && trans.size() != SedColumn::transportabilities().size())
      r.fail("the checkpoint has another number of sediments");
    else if (r.ok())
      SedColumn::setTransportabilities(trans);
  }
  r.tag("columns");
  r.get(s.columns);
  r.tag("maps");
  for (Grid* g : {&s.top, &s.tectonics, &s.wave_energy, &s.wave_energy_x,
      &s.wave_energy_y, &s.current_x, &s.current_y, &s.turbidity,
      &s.sheet_discharge, &s.sheet_depth, &s.slope_failure, &s.tide_velocity,
      &s.pelagic, &s.exposure, &s.karst, &s.cement, &s.toc, &s.oxygen,
      &s.bedrock_unit, &s.rock_erodibility, &top_before_, &step_change_,
      &exhumation_})
    r.get(*g);
  r.tag("layer counts");
  r.get(bs_water_);
  r.get(bs_sea_);
  r.get(bs_layers_);
  r.get(layer_times_);
  r.tag("budget");
  uint64_t n = 0;
  r.get(n);
  if (r.ok() && n != budget_.size())
    r.fail("the checkpoint has " + to_string(n) + " budget rows, the run " +
      to_string(budget_.size()));
  for (Budget& b : budget_) {
    string name;
    r.get(name);
    if (r.ok() && name != b.name)
      r.fail("the checkpoint has budget row '" + name + "' where the run "
        "has '" + b.name + "'");
    r.get(b.raised);
    r.get(b.lowered);
    r.get(b.used);
    if (!in_.budget_file.empty())
      r.get(b.change);
  }
  if (!in_.budget_file.empty()) {
    r.get(inventory_start_);
    inventory_ = classInventory();
  }
  r.tag("structure");
  structure_.load(r);
  r.tag("horizons");
  horizons_.load(r);
  r.tag("facies");
  facies_.load(r);
  if (sequence_.on())
    sequence_.load(r);
  stability_.load(r);
  for (auto& p : transport_) {
    r.tag(p->name());
    p->load(r);
  }
  r.tag("end");
}

bool Simulation::restartRun(int& first) {
  string tmp = in_.outfile; // The set-up of this run, written apart
  in_.outfile = outfile_;
  out_ = ResultFile(outfile_);
  auto fail = [&](const string& msg) {
    error_code ec;
    filesystem::remove(tmp, ec);
    cerr << "ERROR: restart from '" << restart_ << "': " << msg << endl;
    return false;
  };
  CheckpointHeader h;
  string data, err;
  if (!readCheckpoint(restart_, h, data, err))
    return fail(err);
  if (h.fingerprint != fingerprint_)
    return fail("the run file (or a --set value) is not the one that wrote "
      "the checkpoint; only [time] step_count, [checkpoint] and output may "
      "change");
  if (h.step > nsteps_)
    return fail("the checkpoint is after step " + to_string(h.step) +
      "; the run has " + to_string(nsteps_) + " steps");
  // The result must start with the set-up of this run and hold what the
  // checkpoint saw
  error_code ec;
  uint64_t nset = filesystem::file_size(tmp, ec);
  uint64_t a = 0, b = 0;
  if (ec || !hashFile(tmp, nset, a))
    return fail("cannot read the set-up written to '" + tmp + "'");
  uint64_t nres = filesystem::file_size(outfile_, ec);
  if (ec)
    return fail("the result file '" + outfile_ + "' is not there");
  if (nres < h.result_size || !hashFile(outfile_, h.result_size, b) ||
      b != h.result_hash)
    return fail("the result file '" + outfile_ + "' is not the one written "
      "up to the checkpoint");
  if (!hashFile(outfile_, nset, b) || a != b)
    return fail("the result file '" + outfile_ + "' does not start with "
      "the initial state of this run (has a file the run reads changed?)");
  StateReader r(std::move(data));
  loadState(r);
  if (r.ok() && !r.atEnd())
    r.fail("the checkpoint holds more than the run reads");
  if (!r.ok())
    return fail(r.error());
  filesystem::remove(tmp, ec);
  filesystem::resize_file(outfile_, h.result_size, ec);
  if (ec) {
    cerr << "ERROR: cannot cut '" << outfile_ << "' back to the checkpoint: "
      << ec.message() << endl;
    return false;
  }
  first = h.step;
  cerr << "Restart from '" << restart_ << "': after step " << h.step <<
    " (" << h.time << " ka); the result file is cut back to it" << endl;
  return true;
}

bool Simulation::checkpointDue(int done) const {
  const CheckpointInput& c = in_.checkpoint;
  if (!c.on())
    return false;
  if (c.every > 0 && done % c.every == 0)
    return true;
  float half = 0.5F * in_.step_duration;
  for (float t : c.times)
    if (t > state_.time - half && t <= state_.time + half)
      return true;
  return false;
}

bool Simulation::writeCheckpointFile(int done) {
  CheckpointHeader h;
  h.fingerprint = fingerprint_;
  h.step = done;
  h.time = state_.time;
  error_code ec;
  h.result_size = filesystem::file_size(outfile_, ec);
  if (ec || !hashFile(outfile_, h.result_size, h.result_hash)) {
    cerr << endl << "ERROR: cannot read the result file '" << outfile_ <<
      "' for the checkpoint" << endl;
    return false;
  }
  StateWriter w;
  saveState(w);
  filesystem::path o(outfile_);
  string path = (o.parent_path() / (o.stem().string() + "_" +
    to_string(done) + ".ckpt")).string();
  string err;
  if (!stdsa::writeCheckpoint(path, h, w, err)) {
    cerr << endl << "ERROR: " << err << endl;
    return false;
  }
  cerr << endl << "  checkpoint after step " << done << " (" << state_.time <<
    " ka): '" << path << "' (" << setprecision(3) <<
    (double)w.data().size() / 1048576.0 << " MB)" << setprecision(6) << endl;
  if (!in_.checkpoint.keep_all && !last_checkpoint_.empty() &&
      last_checkpoint_ != path)
    filesystem::remove(last_checkpoint_, ec);
  last_checkpoint_ = path;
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
  reportClassBudget();
  sequence_.report(cerr);
}

void Simulation::reportClassBudget() const {
  if (in_.budget_file.empty())
    return;
  ios state(nullptr);
  state.copyfmt(cerr);
  int nc = SedColumn::numClasses();
  cerr << "Grain-class budget of the run (km3; change by each process of the "
    "volume of each class in the layers above the basement (sediment taken "
    "from the basement counts as supply); per step in '" << in_.budget_file << "'):" << endl;
  cerr << "  " << left << setw(20) << "process" << right;
  for (int k = 0; k < nc; k++)
    cerr << setw(11) << "SED" + to_string(k + 1);
  cerr << setw(11) << "all" << endl;
  cerr << fixed << setprecision(4);
  vector<double> sum(nc, 0.0);
  auto row = [&](const string& name, const vector<double>& v) {
    double all = 0;
    cerr << "  " << left << setw(20) << name << right;
    auto km3 = [](double x) { // No -0.0000
      return std::fabs(x) < 5e-14 ? 0.0 : x * 1e-9;
    };
    for (int k = 0; k < nc; k++) {
      cerr << setw(11) << km3(v[k]);
      all += v[k];
    }
    cerr << setw(11) << km3(all) << endl;
  };
  for (const Budget& b : budget_) {
    if (!b.used)
      continue;
    row(b.name, b.change);
    for (int k = 0; k < nc; k++)
      sum[k] += b.change[k];
  }
  row("sum", sum);
  vector<double> end = classInventory(), grid(nc);
  for (int k = 0; k < nc; k++)
    grid[k] = end[k] - inventory_start_[k];
  row("grid end - start", grid);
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
  // Porosity law of the layers for the reservoir export: that of
  // [synthetic], else that of [compaction]
  ExportOptions opt;
  if (in_.synthetic.on) {
    opt.porosity = in_.synthetic.porosity;
    opt.decay = in_.synthetic.decay;
  } else if (compaction_) {
    opt.porosity = in_.compaction.porosity;
    opt.decay = in_.compaction.decay;
  }
  // With provenance the values are per copy (class-major): one per class
  int ngroup = (int)in_.provenance.sources.size();
  if (ngroup > 1)
    for (Vec* v : {&opt.porosity, &opt.decay})
      if ((int)v->n_elem == in_.provenance.nclass * ngroup) {
        Vec c(in_.provenance.nclass);
        for (int k = 0; k < in_.provenance.nclass; k++)
          c(k) = (*v)(k * ngroup);
        *v = c;
      }
  for (const string& path : in_.exports) {
    if (stdsa::exportResult(res, path, every, err, opt))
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

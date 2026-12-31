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

#include "model/simulation.h"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <filesystem>
#include <iostream>
#include <sstream>

#include "core/number_text.h"
#include "io/result_export.h"
#include "io/run_file.h"
#include "io/surface_import.h"
#include "io/surface_names.h"
#include "model/budget_file.h"
#include "model/crust_motion.h"
#include "model/facies.h"
#include "model/links/all_links.h"
#include "model/measures.h"
#include "model/run_loop.h"
#include "model/run_start.h"
#include "model/step_plan.h"
#include "processes/flow_mobility.h"

namespace stdsa {

namespace {

namespace fs = std::filesystem;

/// First words of the state in a checkpoint. They change when its contents
/// change, so that a file of another version is refused
const char* const kStateVersion = "run state 7.1";

/// Order of the maps of the processes in a block of the result
const char* const kMapOrder[] = {
    "WAVE_ERG_MAP", "WAVE_ERGVX_MAP", "WAVE_ERGVY_MAP", "WAVE_HEIGHT_MAP",
    "WAVE_ORBITAL_MAP", "WAVE_CUR_VX_MAP", "WAVE_CUR_VY_MAP",
    "SFLOW_DISCHARGE_MAP", "SFLOW_DEPTH_MAP", "TURBIDITY_MAP", "PELAGIC_MAP",
    "SLOPE_FAILURE_MAP", "EXPOSURE_MAP", "KARST_MAP", "CEMENT_MAP",
    "EVENT_SPEED_MAP", "EVENT_THICKNESS_MAP", "TIDE_VELOCITY_MAP", "TOC_MAP",
    "OXYGEN_MAP"};

/// Fractions, one value per grain class or type; one value stands for all
void fillUp(Vec& values, int number, double none) {
  if (values.is_empty()) values = Vec(1, arma::fill::value(none));
  if (values.n_elem == 1 && number > 1)
    values = Vec(number, arma::fill::value(values[0]));
}

/// The last sentence of a message without the end of the line
std::string trimmed(std::string text) {
  while (!text.empty() && (text.back() == '\n' || text.back() == ' '))
    text.pop_back();
  return text;
}

/// Path with another ending
std::string without(const std::string& path) {
  return fs::path(path).replace_extension().string();
}

/// A height for the log, to the millimetre
std::string metres(double height) {
  return numberText(std::round(height * 1000) / 1000);
}

std::string volumeText(double cubic_metres) {
  char text[40];
  std::snprintf(text, sizeof text, "%.6g", cubic_metres * 1e-9);
  return text;
}

} // namespace

/// A run while it goes on
class Simulation::Course {
public:
  Course(const Simulation& run, std::ostream& log) : run_(run), log_(log) {}

  /// Everything up to the first step
  bool start();
  /// All steps and what follows the last one
  bool go();

private:
  bool fail(const std::string& text) {
    log_ << "ERROR: " << text << std::endl;
    return false;
  }

  // Set-up
  bool readInput();
  bool readSurface();
  bool makeStart();
  bool setUpParts();
  void checkMeasures(std::vector<std::string>& faults) const;
  void lookForWarnings();
  void makeState();
  std::vector<StartMap> startMaps() const;
  bool openResult();
  void describe() const;

  // Steps
  double seaAt(double time) const { return settings_.sea.value(time); }
  bool step(int step);
  void writeStep(int step);
  void columnsMoved(const std::vector<int>& source, const Grid& told);

  // Checkpoints
  bool isCheckpoint(int step) const;
  std::string checkpointPath(int steps) const;
  bool saveCheckpoint(int steps);
  bool goOnFromCheckpoint();
  void saveState(StateWriter& writer) const;
  void loadState(StateReader& reader);

  // After the last step
  bool finish();
  bool writeMeasured();
  bool writeSynthetic();
  bool exportAll();
  void reportBudget();

  const Simulation& run_;
  std::ostream& log_;

  ModelInput in_;
  std::vector<Measure> measures_;
  ResultHead head_;
  ExportOptions export_options_;
  int classes_ = 0, sources_ = 1, nx_ = 0, ny_ = 0, steps_ = 0;
  std::vector<std::string> remarks_, warnings_;

  RunStart start_;
  StepPlan plan_;
  LinkSettings settings_;
  ModelState state_;
  int first_layer_ = 0;        // layers of the start

  Stability stability_;
  Structure structure_;
  bool structure_on_ = false;
  Horizons horizons_;
  BedrockUnits bedrock_;
  Facies facies_;
  Sequence sequence_;
  VolumeBalance balance_;
  ResultFile out_;
  BudgetFile budget_;
  std::unique_ptr<CrustMotion> crust_;
  std::unique_ptr<RunLoop> loop_;
  std::vector<ProcessMap> maps_;         // in the order of the result

  Grid exhumation_;                      // with [maps] erosion
  std::vector<Grid> water_;              // depth at the start and the end of
  std::vector<double> levels_;           // each step, for [backstrip]
  Grid facies_map_, accommodation_, a_to_s_, tract_;

  int first_step_ = 0;
  std::string last_checkpoint_;
};

// Set-up --------------------------------------------------------------------

bool Simulation::Course::readInput() {
  std::string error;
  if (!readRunFile(run_.run_file_, in_, error, run_.settings_))
    return fail(error);
  for (const std::string& setting : run_.settings_)
    log_ << "Setting: " << setting << std::endl;
  if (!run_.measure_file_.empty() &&
      !readMeasureFile(run_.measure_file_, measures_, error))
    return fail(error);
  return true;
}

/// The start surface from a file of points, if it is given as one
bool Simulation::Course::readSurface() {
  const BathymetryImport& import = in_.bathymetry_import;
  if (import.file.empty() || !in_.top.is_empty()) return true;
  GridGeometry geometry;
  geometry.xorigin = in_.xorigin;
  geometry.yorigin = in_.yorigin;
  geometry.cellside = in_.cellside;
  geometry.rotation = in_.rotation;
  geometry.nx = import.nx;
  geometry.ny = import.ny;
  std::ostringstream messages;
  const bool good = importSurface(import.file, import.z_factor,
                                  import.fit_origin, geometry, in_.top,
                                  messages);
  if (!trimmed(messages.str()).empty())
    log_ << trimmed(messages.str()) << std::endl;
  if (!good) return fail(import.file + ": the surface cannot be imported");
  in_.xorigin = geometry.xorigin;
  in_.yorigin = geometry.yorigin;
  return true;
}

/// Whether the measures fit the run. They still count the grain classes
void Simulation::Course::checkMeasures(
    std::vector<std::string>& faults) const {
  for (const Measure& measure : measures_) {
    const std::string name = "measure '" + measure.name + "': ";
    for (const int k : measure.sediments)
      if (k < 1 || k > classes_)
        faults.push_back(name + "there is no sediment " + std::to_string(k) +
                         " (1 to " + std::to_string(classes_) + ")");
    if (!measure.sources.empty() && !in_.provenance.on)
      faults.push_back(name + "sources need a [provenance] table");
  }
}

bool Simulation::Course::makeStart() {
  std::string error;
  std::vector<std::string> faults;
  ResultSteps earlier;
  const bool goes_on = !in_.continue_from.empty();
  if (goes_on) {
    if (!readResultSteps(in_.continue_from, earlier, error))
      return fail(error);
    if (!checkResultSteps(earlier, error))
      return fail(in_.continue_from + ": " + error);
    in_.cellside = earlier.cellside;
    in_.xorigin = earlier.xorigin;
    in_.yorigin = earlier.yorigin;
    in_.rotation = earlier.rotation;
    in_.sed_diameters = earlier.diameters;
    if (in_.title.empty()) in_.title = earlier.title;
  }
  else if (in_.top.is_empty()) {
    return fail("there is no start surface: give [bathymetry]");
  }
  checkStartInput(in_, faults, remarks_);
  classes_ = static_cast<int>(in_.sed_diameters.n_elem);
  nx_ = goes_on ? earlier.nx : static_cast<int>(in_.top.n_rows);
  ny_ = goes_on ? earlier.ny : static_cast<int>(in_.top.n_cols);
  for (const std::string& text : checkSettings(in_, classes_, nx_, ny_))
    faults.push_back(text);
  if (in_.checkpoint.on() && in_.outfile.empty())
    faults.push_back("[checkpoint] needs an output file");
  if (!in_.exports.empty() && in_.outfile.empty())
    faults.push_back("export needs an output file");
  if (!run_.restart_.empty() && in_.outfile.empty())
    faults.push_back("--restart needs an output file");

  checkMeasures(faults);

  // Time
  if (goes_on) in_.time = earlier.time.back();
  const double count = std::round(in_.step_count);
  if (!(count >= 1 && count <= 1e6))
    faults.push_back("[time] step_count must be from 1 to 1000000");
  else if (!StepPlan::make(in_.time, in_.step_duration,
                           static_cast<int>(count),
                           static_cast<int>(in_.rounds), plan_, error))
    faults.push_back(error);
  steps_ = plan_.steps();

  if (!faults.empty()) {
    for (const std::string& text : faults) fail(text);
    return false;
  }

  // The names of the sources are needed before the columns are made
  if (in_.provenance.on) {
    std::ostringstream messages;
    const bool good = setupProvenance(in_, classes_, messages);
    log_ << messages.str();
    if (!good) return fail("[provenance] cannot be used");
    sources_ = static_cast<int>(in_.provenance.sources.size());
  }
  GrainSources sources;
  sources.count = sources_;
  const bool good =
      goes_on ? startFromResult(earlier, in_.active_layer, sources, start_,
                                error)
              : startFromSurface(in_, sources, start_, error);
  if (!good) return fail(goes_on ? in_.continue_from + ": " + error : error);
  first_layer_ = start_.layersBefore();
  if (goes_on) {
    in_.top = start_.surfaces.back();
    in_.tectonics = start_.tectonics;
    in_.carried = start_.carried;
  }
  in_.surfaces_written = start_.surfaces;

  // Sea level: a curve that is always there
  if (in_.sea_level_curve.empty()) {
    if (!in_.sealevel_given) in_.sealevel = start_.sealevel;
    in_.sealevel_curve = {Point(in_.time, in_.sealevel)};
    if (!PiecewiseCurve::make(in_.sealevel_curve, in_.sea_level_curve, error))
      return fail("[time] sealevel: " + error);
  }
  else if (in_.sealevel_given &&
           in_.sea_level_curve.value(in_.time) != in_.sealevel) {
    remarks_.push_back(
        "the sea begins at " +
        numberText(in_.sea_level_curve.value(in_.time)) +
        " m as in sealevel_curve, not at sealevel = " +
        numberText(in_.sealevel));
  }
  if (goes_on) {
    // The earlier blocks keep their level
  }
  else {
    start_.sealevel = in_.sea_level_curve.value(in_.time);
    for (StartLayer& layer : start_.layers) layer.sealevel = start_.sealevel;
  }
  return true;
}

void Simulation::Course::makeState() {
  state_.time = start_.time;
  state_.strata = start_.strata;
  state_.top = start_.top;
  state_.tectonics = start_.tectonics;
  state_.stability = &stability_;
  const CarriedMaps& c = in_.carried;
  state_.wave_energy = c.wave_energy;
  state_.wave_energy_x = c.wave_energy_x;
  state_.wave_energy_y = c.wave_energy_y;
  state_.current_x = c.current_x;
  state_.current_y = c.current_y;
  state_.wave_height = c.wave_height;
  state_.wave_orbital = c.wave_orbital;
  state_.sheet_discharge = c.sheet_discharge;
  state_.sheet_depth = c.sheet_depth;
  state_.turbidity = c.turbidity;
}

/// Settings for each type, and the parts of the model
bool Simulation::Course::setUpParts() {
  head_.title = in_.title;
  head_.diameters = in_.sed_diameters;
  head_.cellside = in_.cellside;
  head_.xorigin = in_.xorigin;
  head_.yorigin = in_.yorigin;
  head_.rotation = in_.rotation;

  std::ostringstream messages;
  std::vector<std::string> faults;
  std::string error;
  if (in_.synthetic.on &&
      !(setupSynthetic(in_.synthetic, classes_, in_.compaction.porosity,
                       in_.compaction.decay, messages) &&
        checkSections(in_.synthetic, in_.cellside, nx_, ny_, messages)))
    faults.push_back("[synthetic] cannot be used");
  export_options_.porosity = in_.synthetic.on ? in_.synthetic.porosity
                                              : in_.compaction.porosity;
  export_options_.decay = in_.synthetic.on ? in_.synthetic.decay
                                           : in_.compaction.decay;
  if (compactionOn(in_.compaction))
    fillUp(in_.compaction.grain_density, classes_, 2650);
  if (in_.backstrip.on) fillUp(in_.backstrip.grain_density, classes_, 2650);
  if (in_.provenance.on && !expandProvenance(in_, messages))
    faults.push_back("[provenance] cannot be used");
  // Only with sources: without them it would leave the first class alone
  if (in_.provenance.on &&
      !expandMeasures(in_.provenance, measures_, error))
    faults.push_back(error);
  in_.mobility = flowMobility(in_.sed_diameters);

  settings_.in = &in_;
  settings_.sea = in_.sea_level_curve;
  settings_.start = in_.time;
  settings_.nx = nx_;
  settings_.ny = ny_;
  settings_.grains = grainProperties(in_, classes_, sources_);
  stability_ = Stability(in_.stability);
  makeState();

  const bool goes_on = !in_.continue_from.empty();
  if (!structure_.setup(in_, state_, goes_on, messages))
    faults.push_back("the structure cannot be set up");
  structure_on_ = structure_.on() || !structure_.names().empty();
  if (structure_on_ && state_.tectonics.is_empty())
    state_.tectonics.zeros(nx_, ny_);
  if (bedrockUnitsOn(in_.bedrock) &&
      !bedrock_.setup(in_.bedrock, state_.strata, messages))
    faults.push_back("[[bedrock_unit]] cannot be used");
  if (in_.facies.on() && !facies_.setup(in_.facies, state_.strata, messages))
    faults.push_back("[[facies]] cannot be used");
  if (!trimmed(messages.str()).empty())
    log_ << trimmed(messages.str()) << std::endl;
  if (!faults.empty()) {
    for (const std::string& text : faults) fail(text);
    return false;
  }

  horizons_.start(in_.surfaces_written, compactionOn(in_.compaction),
                  structure_.lateral(), structure_.foldLayers(), state_.top,
                  state_.strata);
  structure_.weigh(state_, horizons_);
  sequence_.setup(in_.sequence, in_.cellside);

  LoopParts parts;
  if (structure_on_) {
    crust_ = std::make_unique<CrustMotion>(structure_, horizons_, out_,
                                           in_.cellside);
    parts.crust = crust_.get();
  }
  parts.horizons = &horizons_;
  if (bedrockUnitsOn(in_.bedrock)) {
    parts.bedrock = &bedrock_;
    state_.rock_units = &bedrock_;
  }
  parts.compaction = &in_.compaction;
  parts.balance = &balance_;
  parts.cell_area = in_.cellside * in_.cellside;
  parts.moved = [this](const std::vector<int>& source, const Grid& told) {
    columnsMoved(source, told);
  };
  std::vector<std::string> notes;
  loop_ = std::make_unique<RunLoop>(plan_, makeLinks(settings_, notes),
                                    parts);
  remarks_.insert(remarks_.end(), notes.begin(), notes.end());
  balance_.start(parts.cell_area, in_.stability.stop, state_);
  lookForWarnings();

  std::vector<ProcessMap> made;
  for (const auto& link : loop_->links())
    for (const ProcessMap& map : link->maps()) made.push_back(map);
  for (const char* name : kMapOrder)
    for (const ProcessMap& map : made)
      if (map.name == name) maps_.push_back(map);
  // A map that the list does not know comes last
  for (const ProcessMap& map : made)
    if (std::none_of(maps_.begin(), maps_.end(), [&](const ProcessMap& m) {
          return m.name == map.name;
        }))
      maps_.push_back(map);

  if (in_.map_erosion) exhumation_.zeros(nx_, ny_);
  if (in_.backstrip.on) {
    levels_.push_back(seaAt(plan_.start()));
    water_.push_back(levels_.back() - state_.top);
  }
  return true;
}

/// Settings that do not do what they seem to
void Simulation::Course::lookForWarnings() {
  if (in_.outfile.empty() && in_.synthetic.on)
    warnings_.push_back("[synthetic] needs a result file (output): no "
                        "synthetic seismic and no wells are written");
  if (in_.outfile.empty() && !measures_.empty())
    warnings_.push_back("the measures need a result file (output) to be "
                        "written beside it: they are only in this log");
  if (bedrockUnitsOn(in_.bedrock)) {
    bool cuts = false, currents = false;
    for (const auto& link : loop_->links()) {
      cuts = cuts || link->place() == place::stream_power ||
             link->place() == place::rivers;
      currents = currents || link->place() == place::turbidity_currents;
    }
    if (!cuts)
      warnings_.push_back(
          std::string("without [stream_power] and [[channel]] the "
                      "erodibility of [[bedrock_unit]] is not used") +
          (currents ? ", except that turbidity currents do not cut into "
                      "rock where it is 0; of the units only the fractions "
                      "count"
                    : "; of the units only the fractions count"));
  }
}

/// Maps of the first block of the result
std::vector<StartMap> Simulation::Course::startMaps() const {
  std::vector<StartMap> maps;
  const auto even = [&](double value) {
    return Grid(nx_, ny_, arma::fill::value(value));
  };
  for (const ProcessMap& map : maps_)
    maps.push_back({map.name, even(map.before)});
  if (bedrockUnitsOn(in_.bedrock))
    maps.push_back({"BEDROCK_UNIT_MAP", even(0)});
  if (in_.provenance.on)
    for (int t = 0; t < sources_; ++t) {
      Grid part;
      sourceFraction(state_.strata, t, part);
      maps.push_back({sourceKeyword(in_.provenance.sources[t]), part});
    }
  if (in_.facies.on()) maps.push_back({"FACIES", even(0)});
  if (sequence_.on())
    for (const char* name : {"ACCOMMODATION", "A_TO_S", "SYSTEMS_TRACT"})
      maps.push_back({name, even(0)});
  if (!state_.tectonics.is_empty())
    maps.push_back({"TECTONICS", state_.tectonics});
  if (structure_.faults()) {
    maps.push_back({"FAULT_THROW", even(0)});
    if (in_.stack_thrusts) maps.push_back({"FAULT_BURIED", even(0)});
  }
  if (flexureOn(in_.flexure)) maps.push_back({"FLEX_DEFLECTION", even(0)});
  if (thermalOn(in_.thermal)) maps.push_back({"THERMAL_SUBS", even(0)});
  if (saltOn(in_.salt)) {
    const SaltInput& salt = in_.salt;
    maps.push_back({"SALT_THICKNESS", salt.thickness_map.is_empty()
                                          ? even(salt.thickness)
                                          : salt.thickness_map});
    maps.push_back({"SALT_ROOF", salt.roof_map.is_empty() ? even(salt.roof)
                                                          : salt.roof_map});
  }
  if (in_.map_erosion) {
    maps.push_back({"EROSION", even(0)});
    maps.push_back({"EXHUMATION", even(0)});
  }
  return maps;
}

void Simulation::Course::describe() const {
  log_ << "Title: " << in_.title << std::endl;
  log_ << "Grid: " << nx_ << " x " << ny_ << " nodes, " <<
    numberText(in_.cellside) << " m" << std::endl;
  log_ << "Time: " << steps_ << " step(s) of " <<
    numberText(plan_.stepLength()) << " ka from " <<
    numberText(plan_.start()) << " to " << numberText(plan_.limit(steps_)) <<
    " ka, " << plan_.rounds() << " round(s) in each" << std::endl;
  if (!in_.start_layers.empty())
    log_ << "Loose layers under the start surface: " << first_layer_ <<
      std::endl;
  else if (first_layer_ > 0)
    log_ << "Goes on from " << in_.continue_from << ": " << first_layer_ <<
      " step(s)" << std::endl;
  for (const std::string& note : in_.import_notes)
    log_ << note << std::endl;
  log_ << "Sediments (mm):";
  for (const double d : head_.diameters) log_ << " " << numberText(d);
  log_ << std::endl;
  std::string text;
  for (const auto& link : loop_->links()) link->describe(text);
  log_ << text;
  if (compactionOn(in_.compaction)) log_ << "Compaction by burial" << std::endl;
  if (in_.facies.on()) facies_.describe(log_);
  if (sequence_.on()) sequence_.describe(log_);
  stability_.describe(log_);
  for (const std::string& warning : warnings_)
    log_ << "WARNING: " << warning << std::endl;
  for (const std::string& remark : remarks_)
    log_ << "NOTE: " << trimmed(remark) << std::endl;
}

bool Simulation::Course::openResult() {
  if (!run_.restart_.empty()) return goOnFromCheckpoint();
  std::error_code code;
  const fs::path folder = fs::path(in_.outfile).parent_path();
  if (!folder.empty()) fs::create_directories(folder, code);
  if (!out_.create(in_.outfile, in_.output_size))
    return fail(out_.error());
  std::string error;
  if (!in_.budget_file.empty() &&
      !budget_.create(in_.budget_file, classes_, sources_, error))
    return fail(error);
  std::ostringstream messages;
  if (sequence_.on() && !sequence_.openFile(0, messages))
    return fail(trimmed(messages.str()));
  if (!writeStart(head_, start_, startMaps(), out_))
    return fail(out_.error());
  return true;
}

bool Simulation::Course::start() {
  if (!readInput() || !readSurface() || !makeStart() || !setUpParts())
    return false;
  // Every block of a result has the maps of the one before it
  if (!in_.start_layers.empty())
    for (StartLayer& layer : start_.layers) layer.maps = startMaps();
  describe();
  return openResult();
}

// Steps ---------------------------------------------------------------------

/// For what neither the loop nor the crust knows
void Simulation::Course::columnsMoved(const std::vector<int>& source,
                                      const Grid& told) {
  if (in_.facies.on()) facies_.gather(source);
  if (!exhumation_.is_empty())
    moveWithColumns(exhumation_, source, told, false);
  for (Grid& water : water_) moveWithColumns(water, source, told, false);
}

bool Simulation::Course::step(int step) {
  const double end = plan_.limit(step + 1);
  if (sequence_.on())
    sequence_.beginStep(state_.top, state_.tectonics,
                        seaAt(plan_.limit(step)), plan_.limit(step));
  std::string messages, error;
  const bool good = loop_->step(step, state_, messages, error);
  log_ << messages;
  if (!good) return fail(error);
  if (in_.facies.on())
    facies_.afterStep(state_.strata, state_.top, seaAt(end), facies_map_);
  if (sequence_.on())
    sequence_.endStep(step, end, state_.top, state_.tectonics, state_.strata,
                      seaAt(end), accommodation_, a_to_s_, tract_);
  if (in_.backstrip.on) {
    levels_.push_back(seaAt(end));
    water_.push_back(seaAt(end) - state_.top);
  }
  writeStep(step);
  if (budget_.isOpen() && !budget_.write(step, end, balance_.stepRows()))
    return fail(in_.budget_file + ": cannot write");
  if (!out_.ok()) return fail(out_.error());
  if (!sequence_.written())
    return fail(in_.sequence.file + ": cannot write");
  return true;
}

void Simulation::Course::writeStep(int step) {
  const double end = plan_.limit(step + 1);
  out_.startStep();
  out_.put("TIME", end);
  out_.put("SEALEVEL", seaAt(end));
  Grid surface = state_.top;
  if (!state_.tectonics.is_empty()) surface -= state_.tectonics;
  out_.put(surfaceName(end), surface);
  out_.put("SED", state_.strata);
  for (const ProcessMap& map : maps_) out_.put(map.name, state_.*map.grid);
  if (bedrockUnitsOn(in_.bedrock))
    out_.put("BEDROCK_UNIT_MAP", state_.bedrock_unit);
  if (in_.provenance.on)
    for (int t = 0; t < sources_; ++t) {
      Grid part;
      sourceFraction(state_.strata, t, part);
      out_.put(sourceKeyword(in_.provenance.sources[t]), part);
    }
  if (in_.facies.on()) out_.put("FACIES", facies_map_);
  if (sequence_.on()) {
    out_.put("ACCOMMODATION", accommodation_);
    out_.put("A_TO_S", a_to_s_);
    out_.put("SYSTEMS_TRACT", tract_);
  }
  if (!state_.tectonics.is_empty()) {
    out_.put("TECTONICS", state_.tectonics);
    structure_.writeMaps(out_);
  }
  if (in_.map_erosion) {
    const Grid& net = loop_->netChange();
    Grid erosion(nx_, ny_);
    for (arma::uword n = 0; n < net.n_elem; ++n)
      erosion[n] = net[n] < 0 ? -net[n] : 0.0;
    exhumation_ += erosion;
    out_.put("EROSION", erosion);
    out_.put("EXHUMATION", exhumation_);
  }
  // Written last, with the surfaces of the steps to come in mind
  horizons_.add(surface);
  out_.endStep();
}

bool Simulation::Course::go() {
  for (int j = first_step_; j < steps_; ++j) {
    if (!step(j)) return false;
    log_ << "Step " << j + 1 << " of " << steps_ << ": " <<
      numberText(plan_.limit(j + 1)) << " ka, sea level " <<
      metres(seaAt(plan_.limit(j + 1))) << " m" << std::endl;
    if (stability_.mustStop()) return fail(stability_.stopMessage());
    if (balance_.mustStop()) return fail(balance_.stopMessage());
    if (isCheckpoint(j + 1) && !saveCheckpoint(j + 1)) return false;
  }
  return finish();
}

// Checkpoints ---------------------------------------------------------------

bool Simulation::Course::isCheckpoint(int steps) const {
  const CheckpointInput& c = in_.checkpoint;
  if (c.every > 0 && steps % c.every == 0) return true;
  for (const double time : c.times)
    if (std::fabs(plan_.limit(steps) - time) <= plan_.stepLength() / 2)
      return true;
  return false;
}

std::string Simulation::Course::checkpointPath(int steps) const {
  return without(in_.outfile) + "_" + std::to_string(steps) + ".ckpt";
}

void Simulation::Course::saveState(StateWriter& w) const {
  w.tag(kStateVersion);
  w.put(static_cast<std::int32_t>(state_.strata.layers()));
  w.put(state_.strata);
  w.put(state_.top);
  w.put(state_.tectonics);
  w.put(state_.fold_growth);
  w.put(state_.other_motion);
  w.put(state_.bedrock_unit);
  w.put(state_.rock_erodibility);
  w.tag("maps");
  for (const ProcessMap& map : maps_) w.put(state_.*map.grid);
  w.put(exhumation_);
  w.put(levels_);
  w.put(water_);
  loop_->save(w);
  w.tag("structure");
  structure_.save(w);
  w.tag("horizons");
  horizons_.save(w);
  w.tag("facies");
  if (in_.facies.on()) facies_.save(w);
  w.tag("sequence");
  if (sequence_.on()) sequence_.save(w);
  w.tag("stability");
  stability_.save(w);
  balance_.save(w);
  budget_.save(w);
}

void Simulation::Course::loadState(StateReader& r) {
  r.tag(kStateVersion);
  if (!r.ok()) {
    r = StateReader("");
    r.fail("it was written by another version of the program");
    return;
  }
  std::int32_t layers = 0;
  r.get(layers);
  r.get(state_.strata);
  if (r.ok() && state_.strata.layers() != layers)
    r.fail("the number of layers is wrong");
  r.get(state_.top);
  r.get(state_.tectonics);
  r.get(state_.fold_growth);
  r.get(state_.other_motion);
  r.get(state_.bedrock_unit);
  r.get(state_.rock_erodibility);
  r.tag("maps");
  for (const ProcessMap& map : maps_) r.get(state_.*map.grid);
  r.get(exhumation_);
  r.get(levels_);
  r.get(water_);
  loop_->load(r);
  r.tag("structure");
  structure_.load(r);
  r.tag("horizons");
  horizons_.load(r);
  r.tag("facies");
  if (in_.facies.on()) facies_.load(r);
  r.tag("sequence");
  if (sequence_.on()) sequence_.load(r);
  r.tag("stability");
  stability_.load(r);
  balance_.load(r);
  if (r.ok()) balance_.read(state_);
  budget_.load(r);
  if (r.ok() && !r.atEnd()) r.fail("it holds more than the state of a run");
}

bool Simulation::Course::saveCheckpoint(int steps) {
  CheckpointHeader header;
  std::string error;
  if (!runFingerprint(run_.run_file_, run_.settings_, header.fingerprint,
                      error))
    return fail(error);
  header.step = steps;
  header.time = plan_.limit(steps);
  header.result_size = out_.size();
  if (!hashFile(in_.outfile, header.result_size, header.result_hash))
    return fail(in_.outfile + ": cannot be read for the checkpoint");
  StateWriter state;
  saveState(state);
  const std::string path = checkpointPath(steps);
  if (!writeCheckpoint(path, header, state, error)) return fail(error);
  log_ << "Checkpoint: " << path << std::endl;
  if (!in_.checkpoint.keep_all && !last_checkpoint_.empty() &&
      last_checkpoint_ != path) {
    std::error_code code;
    fs::remove(last_checkpoint_, code);
  }
  last_checkpoint_ = path;
  return true;
}

bool Simulation::Course::goOnFromCheckpoint() {
  const std::string& path = run_.restart_;
  CheckpointHeader header;
  std::string data, error;
  if (!readCheckpoint(path, header, data, error)) return fail(error);
  std::uint64_t fingerprint = 0;
  if (!runFingerprint(run_.run_file_, run_.settings_, fingerprint, error))
    return fail(error);
  if (fingerprint != header.fingerprint)
    return fail(path + ": the checkpoint belongs to another run file or to "
                "other settings");
  if (header.step < 1 || header.step > steps_)
    return fail(path + ": the checkpoint is after step " +
                std::to_string(header.step) + "; the run has only " +
                std::to_string(steps_) + " step(s)");
  if (header.time != plan_.limit(header.step))
    return fail(path + ": the time of the checkpoint is not that of step " +
                std::to_string(header.step));
  std::uint64_t hash = 0;
  if (!hashFile(in_.outfile, header.result_size, hash) ||
      hash != header.result_hash)
    return fail(in_.outfile + ": the result does not begin with what was "
                "written up to the checkpoint");

  // The start of the run, written anew, must be the head of the result
  const std::string trial =
      without(in_.outfile) + "_restart" +
      fs::path(in_.outfile).extension().string();
  std::uint64_t size = 0, made = 0, found = 0;
  {
    ResultFile again;
    const bool good = again.create(trial, in_.output_size) &&
                      writeStart(head_, start_, startMaps(), again);
    size = again.size();
    error = again.error();
    again.close();
    const bool same = good && size <= header.result_size &&
                      hashFile(trial, size, made) &&
                      hashFile(in_.outfile, size, found) && made == found;
    std::error_code code;
    fs::remove(trial, code);
    if (!good) return fail(error);
    if (!same)
      return fail(in_.outfile + ": the run would start from another state "
                  "than this result; a map or a curve has changed");
  }

  StateReader state(std::move(data));
  loadState(state);
  if (!state.ok()) return fail(path + ": " + state.error());
  if (static_cast<int>(state_.top.n_rows) != nx_ ||
      static_cast<int>(state_.top.n_cols) != ny_)
    return fail(path + ": the grid of the checkpoint has another size");
  if (!in_.budget_file.empty() && !budget_.matches(in_.budget_file, error))
    return fail(error);

  // From here on files are changed
  std::error_code code;
  fs::resize_file(in_.outfile, header.result_size, code);
  if (code) return fail(in_.outfile + ": " + code.message());
  if (!out_.append(in_.outfile, in_.output_size)) return fail(out_.error());
  if (!in_.budget_file.empty() &&
      !budget_.goOn(in_.budget_file, classes_, sources_, error))
    return fail(error);
  std::ostringstream messages;
  if (sequence_.on() && !sequence_.openFile(header.step, messages))
    return fail(trimmed(messages.str()));
  first_step_ = header.step;
  log_ << "Goes on after step " << first_step_ << " from " << path <<
    std::endl;
  return true;
}

// After the last step -------------------------------------------------------

bool Simulation::Course::finish() {
  if (horizons_.on()) horizons_.write(out_);
  if (in_.backstrip.on) {
    Volume thickness, subsidence;
    backstripColumns(state_.strata, horizons_.reached(), first_layer_,
                     in_.compaction, in_.backstrip, water_, levels_,
                     thickness, subsidence);
    out_.put("BACKSTRIP_THICKNESS", thickness);
    out_.put("BACKSTRIP_SUBSIDENCE", subsidence);
  }
  if (cementationOn(in_.cementation)) {
    Volume fractions;
    cementedFractions(state_.strata, first_layer_, in_.cementation,
                      fractions);
    out_.put("CEMENT_FRACTION", fractions);
  }

  log_ << std::endl << "End of the steps" << std::endl;
  if (in_.facies.on())
    facies_.finish(state_.strata, state_.top, first_layer_, in_.cellside,
                   out_, log_);
  out_.endStep();
  if (!out_.ok()) return fail(out_.error());
  out_.close();
  if (!out_.ok()) return fail(out_.error());

  std::string text;
  for (const auto& link : loop_->links()) link->report(text);
  log_ << text << balance_.report();
  if (!in_.budget_file.empty()) reportBudget();
  if (in_.provenance.on) {
    const std::vector<double> volumes = sourceVolumes(state_.strata);
    double all = 0;
    for (const double v : volumes) all += v;
    log_ << "Deposit from each source (km3, part):" << std::endl;
    for (int t = 0; t < sources_; ++t)
      log_ << "  " << in_.provenance.sources[t] << " " <<
        volumeText(volumes[t] * settings_.cellArea()) << " " <<
        numberText(all > 0 ? std::round(volumes[t] / all * 1e4) / 1e4 : 0) <<
        std::endl;
  }
  if (sequence_.on()) sequence_.report(log_);
  stability_.report(log_);

  const bool measured = writeMeasured();
  const bool synthetic = writeSynthetic();
  bool good = exportAll() && measured && synthetic;
  if (!in_.postprocess.empty()) {
    log_ << "Command: " << in_.postprocess << std::endl;
    if (std::system(in_.postprocess.c_str()) != 0) {
      fail("the command after the run failed");
      good = false;
    }
  }
  return good;
}

void Simulation::Course::reportBudget() {
  const std::vector<double> end = classSums(balance_.volumes(), sources_);
  const std::vector<double> begin =
      classSums(balance_.volumesAtStart(), sources_);
  log_ << "Budget of the grain classes (km3; process, each class, all):" <<
    std::endl;
  std::vector<double> sum(classes_, 0.0);
  const auto line = [&](const std::string& name,
                        const std::vector<double>& values) {
    log_ << "  " << name;
    double all = 0;
    for (const double v : values) {
      log_ << " " << volumeText(v);
      all += v;
    }
    log_ << " " << volumeText(all) << std::endl;
  };
  for (const VolumeBalance::StepRow& row : balance_.runRows()) {
    const std::vector<double> change = classSums(row.change, sources_);
    for (int k = 0; k < classes_; ++k) sum[k] += change[k];
    line("\"" + row.process + "\"", change);
  }
  line("sum", sum);
  std::vector<double> grid(classes_);
  for (int k = 0; k < classes_; ++k) grid[k] = end[k] - begin[k];
  line("change of the grid", grid);
}

bool Simulation::Course::writeMeasured() {
  if (measures_.empty()) return true;
  const std::vector<double> values =
      computeMeasures(measures_, state_.strata, state_.top, in_.cellside,
                      seaAt(plan_.limit(steps_)));
  std::string path;
  bool good = true;
  if (!in_.outfile.empty()) {
    path = (fs::path(in_.outfile).parent_path() / "measures.csv").string();
    good = writeMeasures(path, measures_, values);
  }
  log_ << "Measures:" << (path.empty() ? "" : " ") << path << std::endl;
  for (std::size_t i = 0; i < values.size(); ++i)
    log_ << "  " << measures_[i].name << " " << measureText(values[i]) <<
      std::endl;
  return good || fail(path + ": cannot write");
}

bool Simulation::Course::writeSynthetic() {
  if (!in_.synthetic.on || in_.outfile.empty()) return true;
  SyntheticRun run;
  run.strata = &state_.strata;
  run.top = &state_.top;
  run.sealevel = seaAt(plan_.limit(steps_));
  run.cellside = in_.cellside;
  run.xorigin = in_.xorigin;
  run.yorigin = in_.yorigin;
  run.rotation = in_.rotation;
  run.first_layer = first_layer_;
  for (int j = 0; j <= steps_; ++j) run.times.push_back(plan_.limit(j));
  run.folder = fs::path(in_.outfile).parent_path().string();
  if (in_.provenance.on) run.sources = in_.provenance.sources;
  if (in_.facies.on()) run.facies = &facies_;
  if (!writeSynthetics(in_.synthetic, run, log_))
    return fail("the synthetic seismic or wells cannot be written");
  return true;
}

bool Simulation::Course::exportAll() {
  if (in_.exports.empty()) return true;
  ResultSteps result;
  std::string error;
  if (!readResultSteps(in_.outfile, result, error)) return fail(error);
  bool good = true;
  for (const std::string& path : in_.exports) {
    if (exportResult(result, path, static_cast<int>(in_.export_every), error,
                     export_options_))
      log_ << "Export: " << path << std::endl;
    else
      good = fail(error);
  }
  return good;
}

// The public face -----------------------------------------------------------

Simulation::Simulation(const std::string& run_file) : run_file_(run_file) {}
Simulation::~Simulation() = default;

void Simulation::setSettings(const std::vector<std::string>& settings) {
  settings_ = settings;
}
void Simulation::setMeasureFile(const std::string& path) {
  measure_file_ = path;
}
void Simulation::setRestart(const std::string& path) { restart_ = path; }

bool Simulation::run() {
  ok_ = false;
  course_ = std::make_unique<Course>(*this, std::cerr);
  if (!course_->start()) return false;
  ok_ = course_->go();
  return true;
}

} // namespace stdsa

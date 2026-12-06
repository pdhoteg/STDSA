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
    One run: read the run file, build the initial state, run the time
    steps and write the result

    Each time step:
      1. adds a new layer on top of every sediment column
      2. runs the transport processes (transport.h) in their order
      3. compacts the columns ([compaction])
      4. moves the surface by the structure (structure.h): tectonics,
         faults, thermal subsidence, flexure
      5. writes the step: TIME, SEALEVEL, SURFACE_<time>, SED (PROV_<NAME>,
         FACIES), the maps of the processes, TECTONICS, FAULT_THROW, FLEX_DEFLECTION,
         THERMAL_SUBS (and with [maps] erosion = true, EROSION and
         EXHUMATION)
    With [structure] order = "start" or sub-steps, the structure moves the
    surface before (or after) the transport of each sub-step instead.

    With [checkpoint], the state is written to a checkpoint file at the
    end of the steps chosen; a restart from one goes on from the next step
    (checkpoint.h).

    After the last step: backstripping, cement fractions, the facies
    bodies (facies.h), the measures, the synthetic seismic and wells
    ([synthetic], synthetic.h), export.

    After every process the surface is checked (NaN or infinite values stop
    the run) and its change added to the surface budget of that process.
\*---------------------------------------------------------------------------*/

#pragma once

#include <fstream>
#include <memory>
#include <string>
#include <vector>

#include "facies.h"
#include "horizons.h"
#include "measures.h"
#include "model_input.h"
#include "process.h"
#include "sequence.h"
#include "structure.h"

namespace stdsa {

class Simulation {
public:
  /// Prepare a run of the run file runfile (nothing is read yet)
  explicit Simulation(const std::string& runfile);
  /// Changes of the run file as read ("key=value", see applySetting)
  void setSettings(const std::vector<std::string>& settings) {
    settings_ = settings;
  }
  /// File with [[measure]] tables: their values at the end of the run are
  /// written to measures.csv in the folder of the result
  void setMeasureFile(const std::string& path) { measure_file_ = path; }
  /// Checkpoint (checkpoint.h) to restart the run from: the run goes on
  /// from the step after it
  void setRestart(const std::string& path) { restart_ = path; }

  /// Read the run file, run all time steps, then the exports and the
  /// postprocessing command. Returns false when the run file could not be
  /// read or is inconsistent; ok() tells whether the run completed
  /// normally.
  bool run();

  /// Whether the last run completed normally
  bool ok() const { return ok_ && out_.ok(); }

private:
  // Set up
  bool readInput();
  bool setup();

  // Time step
  bool step(int istep);
  /// Transport processes of one (sub-)step
  bool transport(const StepTime& t);
  /// Structure of one (sub-)step, moving the surface at once
  bool moveStructure(const StepTime& t);
  /// Lateral motion of the faults: move the columns and the surface
  void moveColumns(const std::vector<int>& src, const Grid& told);
  bool writeStep(int istep, float sealevel_end);

  // After the time steps
  void reportBudget() const;
  void exportResult() const; // [export] files (ParaView, NetCDF)
  void postprocess() const;

  // Checkpoints and restarts (checkpoint.h)
  bool restartRun(int& first);
  bool checkpointDue(int done) const;
  bool writeCheckpointFile(int done);
  void saveState(StateWriter& w) const;
  void loadState(StateReader& r);
  std::string restart_; // Checkpoint the run restarts from
  std::string outfile_; // Result file (a restart writes its set-up apart)
  uint64_t fingerprint_ = 0; // runFingerprint of the run file
  std::string last_checkpoint_; // Checkpoint written last by this run

  void writeMeasureFile() const;
  void writeSyntheticFiles() const;
  void reportProvenance() const; // Volume of each source in the deposit
  std::string runfile_;
  std::vector<std::string> settings_;
  std::string measure_file_;
  std::vector<Measure> measures_;
  ModelInput in_; // Settings of the run
  int nlayers_ = 0; // Initial layers (more than one: continued run)
  int nsteps_ = 0;

  ModelState state_;
  ResultFile out_;
  float time_last_ = 0; // Time of the last step written
  bool ok_ = true;

  std::vector<std::unique_ptr<Process>> transport_;
  bool compaction_ = false;
  // [backstrip]: water depth, sea level and layers of the columns at the
  // start and at the end of each step
  std::vector<Grid> bs_water_;
  std::vector<float> bs_sea_;
  std::vector<Grid> bs_layers_; // Number of layers of each column (also
                                // kept for [cementation])
  bool layer_counts_ = false; // Whether bs_layers_ is kept
  std::vector<float> layer_times_; // Time of each bs_layers_ entry (ka)
  Structure structure_;
  bool bedrock_ = false;
  BedrockUnits bedrock_units_;
  Horizons horizons_;
  Sequence sequence_; // [sequence]: shoreline trajectory, systems tracts
  Facies facies_; // [[facies]]: class of every layer
  Stability stability_; // [stability]: record of the explicit schemes

  // Surface budget: change of the surface made by each process, summed
  // over the run (m3)
  struct Budget {
    std::string name;
    double raised = 0; // Sum of the surface rises
    double lowered = 0; // Sum of the surface falls (positive)
    bool used = false;
    // [budget]: change of the volume of each grain class in the grid (m3),
    // summed over the run and over the step under way
    std::vector<double> change, step;
    bool in_step = false;
  };
  std::vector<Budget> budget_;
  std::vector<size_t> transport_row_; // Budget row of each transport process
  size_t compaction_row_ = 0;
  size_t structure_row_ = 0;
  size_t lateral_row_ = 0;
  Grid top_before_; // Surface before the current process

  // [maps] erosion = true
  Grid step_change_; // Change of the surface by the transport in the step
  Grid exhumation_; // Thickness eroded since the start of the run (m)
  size_t budgetRow(const std::string& name);
  // [budget]: volume of each grain class in the grid (every layer and the
  // basement, m3) after the last process, at the start of the run, and
  // the file of the rows of every step
  std::vector<double> inventory_, inventory_start_;
  std::ofstream budget_csv_;
  std::vector<double> classInventory() const;
  bool openBudgetFile(int first);
  void writeBudgetStep(int istep);
  void reportClassBudget() const;
  /// Add the change of the surface since top_before_ (or dz, if given) to
  /// budget row irow, check the surface for NaN/Inf, then set top_before_
  /// to the surface. Return false (with a message) on NaN/Inf
  bool afterProcess(size_t irow, int istep, const Grid* dz = nullptr);
};

} // namespace stdsa

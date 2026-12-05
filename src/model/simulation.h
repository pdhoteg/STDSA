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
      5. writes the step: TIME, SEALEVEL, SURFACE_<time>, SED, the maps of
         the processes, TECTONICS, FAULT_THROW, FLEX_DEFLECTION,
         THERMAL_SUBS (and with [maps] erosion = true, EROSION and
         EXHUMATION)
    With [structure] order = "start" or sub-steps, the structure moves the
    surface before (or after) the transport of each sub-step instead.

    After every process the surface is checked (NaN or infinite values stop
    the run) and its change added to the surface budget of that process.
\*---------------------------------------------------------------------------*/

#pragma once

#include <memory>
#include <string>
#include <vector>

#include "horizons.h"
#include "model_input.h"
#include "process.h"
#include "structure.h"

namespace stdsa {

class Simulation {
public:
  /// Prepare a run of the run file runfile (nothing is read yet)
  explicit Simulation(const std::string& runfile);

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
  bool writeStep(float sealevel_end);

  // After the time steps
  void reportBudget() const;
  void exportResult() const; // [export] files (ParaView, NetCDF)
  void postprocess() const;

  std::string runfile_;
  ModelInput in_; // Settings of the run
  int nlayers_ = 0; // Initial layers (more than one: continued run)
  int nsteps_ = 0;

  ModelState state_;
  ResultFile out_;
  float time_last_ = 0; // Time of the last step written
  bool ok_ = true;

  std::vector<std::unique_ptr<Process>> transport_;
  bool compaction_ = false;
  Structure structure_;
  Horizons horizons_;

  // Surface budget: change of the surface made by each process, summed
  // over the run (m3)
  struct Budget {
    std::string name;
    double raised = 0; // Sum of the surface rises
    double lowered = 0; // Sum of the surface falls (positive)
    bool used = false;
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
  /// Add the change of the surface since top_before_ (or dz, if given) to
  /// budget row irow, check the surface for NaN/Inf, then set top_before_
  /// to the surface. Return false (with a message) on NaN/Inf
  bool afterProcess(size_t irow, int istep, const Grid* dz = nullptr);
};

} // namespace stdsa

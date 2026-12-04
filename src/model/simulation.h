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

    Each time step runs the processes in this order:
      1. a new layer on top of every sediment column
      2. channels: refill the channels reworked in the previous step
      3. waves: wave energy, then dispersion of sediment by waves
      4. dispersion: slope-driven dispersion of sediment
      5. channels: flow, erosion and deposition, then rework
      6. growth: in-situ sediment growth
      7. tectonics and faults
      8. output: TIME, SEALEVEL, SURFACE_<time>, SED, wave maps, TECTONICS, FAULT_THROW
\*---------------------------------------------------------------------------*/

#pragma once

#include <string>
#include <vector>

#include "model_input.h"
#include "../core/column_grid.h"
#include "../io/grid_input.h"
#include "../processes/channels.h"
#include "../processes/faults.h"

namespace stdsa {

class Simulation {
public:
  /// Prepare a run of the input file infile (nothing is read yet)
  explicit Simulation(const std::string& infile);

  /// Read the input, run all time steps and the postprocessing command.
  /// Returns false when the input could not be read or is inconsistent
  /// (the program then stops); ok() tells whether the run completed
  /// normally.
  bool run();

  /// Whether the last run completed normally
  bool ok() const { return ok_; }

private:
  // Set up
  bool readInput();
  bool reportInput(); // Also checks it; false (or exit) on errors
  void selectProcesses();
  void checkChannelSources() const;

  // One time step; false stops the run
  bool step(int icycle);
  void refillReworkedChannels(float timebeg, float timeend, float sealev_start,
    float sealev_end);
  bool runWaves(int icycle);
  void runDispersion();
  bool runChannels(int icycle, float timebeg, float timeend,
    float sealev_start, float sealev_end);
  bool runGrowth(int icycle);
  bool runTectonics(int icycle);
  bool writeStep(float sealev_end);

  // After the time steps
  void exportResult(); // EXPORT files (ParaView, NetCDF)
  void postprocess();

  // Input
  std::string infile_; // Input file path
  GridInput input_; // Input file with its keyword registry
  ModelInput in_; // Input values
  int numlayers_ = 0; // Layers read (more than one: a chained stage)

  // State
  ColumnGrid columns_; // Sediment columns
  float timelast_ = 0; // Time of the last output (warns on time reversal)
  bool ok_ = true;

  // Processes to run
  int numcycles_ = 0;
  int n_waves_ = 0;
  int n_dispersion_ = 0;
  int n_channels_ = 0;
  int n_growth_ = 0;
  int n_tectonics_ = 0;
  bool do_cur_waves_ = false; // Reported only, not implemented
  bool do_channel_rework_ = false;
  bool do_faults_ = false;

  // Waves
  Grid wave_erg_map_; // Wave energy
  Grid wave_ergvx_map_; // Wave energy vector
  Grid wave_ergvy_map_;
  Grid clarity_map_; // Not used yet

  // Channels
  std::vector<int> mult_; // Events per step (multiplicity) of each group
  std::vector<float> event_time_; // Time since the first event
  ChannelState channels_; // Paths, load held, path shifts

  // Faults
  FaultSet faults_;
  Grid fault_throw_; // Vertical displacement of the faults in one step
};

} // namespace stdsa

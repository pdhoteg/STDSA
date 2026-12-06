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
    What the processes of a run share: the state of the model, the time
    span of a step, the result file and the interface of a process

    A process changes the state of the model over one time step (or one
    sub-step): it moves sediment, adds it or removes it, and may keep maps
    of its own (wave energy, flow) that are written with every step.
\*---------------------------------------------------------------------------*/

#pragma once

#include <ostream>
#include <string>
#include <utility>

#include "../core/column_grid.h"
#include "../io/grid_writer.h"
#include "checkpoint.h"
#include "stability.h"

namespace stdsa {

/// State of a run that the processes change
struct ModelState {
  float time = 0; // Start of the step under way (ka)
  ColumnGrid columns; // Sediment columns
  Grid top; // Surface (m)
  Grid tectonics; // Vertical movement since the start (m); empty: none yet

  // Maps of the last step, written with it (empty: not made)
  Grid wave_energy; // WAVE_ERG_MAP
  Grid wave_energy_x; // WAVE_ERGVX_MAP: wave energy vector
  Grid wave_energy_y; // WAVE_ERGVY_MAP
  Grid current_x; // WAVE_CUR_VX_MAP: wave-induced current (m/s)
  Grid current_y; // WAVE_CUR_VY_MAP
  Grid turbidity; // TURBIDITY_MAP (m/ka)
  Grid sheet_discharge; // SFLOW_DISCHARGE_MAP (m3/s)
  Grid sheet_depth; // SFLOW_DEPTH_MAP (m)
  Grid slope_failure; // SLOPE_FAILURE_MAP: deposit (> 0) or scar (< 0) of
                      // slope failure in the step (m)
  Grid tide_velocity; // TIDE_VELOCITY_MAP: peak tidal current (m/s)
  Grid pelagic; // PELAGIC_MAP: pelagic rain laid down in the step (m)
  Grid exposure; // EXPOSURE_MAP: time above the sea in the step (ka)
  Grid karst; // KARST_MAP: thickness dissolved in the step (m)
  Grid cement; // CEMENT_MAP: thickness cemented in the step (m)
  Grid toc; // TOC_MAP: organic carbon of the step's deposit (wt %)
  Grid oxygen; // OXYGEN_MAP: oxygen of the bottom water (0 to 1)
  Grid bedrock_unit; // BEDROCK_UNIT_MAP: unit at the top of the rock
  Grid rock_erodibility; // Stream-power erodibility factor of the bare
                         // rock (bedrock units; not written)

  Stability* stability = nullptr; // Record of the explicit schemes (none:
                                  // not recorded)
};

/// Time span of a step, or of a sub-step
struct StepTime {
  int step = 0; // Number of the step (0: the first)
  float begin = 0; // ka
  float duration = 0; // ka
  float end = 0; // begin + duration
  float limit = 0; // End of the span as the step was divided (equal to
                   // end but for rounding)

  StepTime(int istep, float b, float d, float l)
    : step(istep), begin(b), duration(d), end(b + d), limit(l) {}
};

/// Mean sea level over a time span (0 without a sea-level curve)
float meanSeaLevel(const Curve& sealevel, float begin, float end);

/// The result file of a run. A failed write is remembered (ok()).
class ResultFile {
public:
  explicit ResultFile(std::string path = "") : path_(std::move(path)) {}

  /// Append "key = value"; false if it could not be written
  template <class T>
  bool put(const std::string& key, const T& value) {
    bool done = write(path_, key, value);
    ok_ = ok_ && done;
    return done;
  }

  /// Blank line: start of a new layer
  bool newLayer() { return put("", std::string()); }

  const std::string& path() const { return path_; }
  bool ok() const { return ok_; }

private:
  std::string path_; // Empty: standard output
  bool ok_ = true;
};

/// One process of the time steps
class Process {
public:
  explicit Process(std::string name) : name_(std::move(name)) {}
  virtual ~Process() = default;

  /// Name in messages and in the surface budget
  const std::string& name() const { return name_; }

  /// Settings, written to log when the run starts
  virtual void describe(std::ostream& log) const = 0;

  /// Before any process runs in a (sub-)step
  virtual void prepare(const StepTime& t, ModelState& s) {}

  /// Run over a (sub-)step. Maps written for the first time go to out. On
  /// failure write a message to log and return false: the run stops.
  virtual bool run(const StepTime& t, ModelState& s, ResultFile& out,
    std::ostream& log) = 0;

  /// Totals of the run, written after the surface budget
  virtual void reportTotals(std::ostream& log) const {}

  /// State kept from step to step, for a checkpoint (checkpoint.h); load
  /// reads what save wrote
  virtual void save(StateWriter& w) const {}
  virtual void load(StateReader& r) {}

private:
  std::string name_;
};

} // namespace stdsa

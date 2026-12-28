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
    A run from its run file to its last file: set-up, steps, checkpoints,
    results and reports

    This is the only part of the model that writes to the screen (to the
    error stream, as the standard output can take the result).
\*---------------------------------------------------------------------------*/

#pragma once

#include <memory>
#include <string>
#include <vector>

namespace stdsa {

class Simulation {
public:
  explicit Simulation(const std::string& run_file);
  ~Simulation();
  Simulation(const Simulation&) = delete;
  Simulation& operator=(const Simulation&) = delete;

  /// Changes of the run file, each "key=value"
  void setSettings(const std::vector<std::string>& settings);
  /// File of [[measure]] tables, computed at the end of the run
  void setMeasureFile(const std::string& path);
  /// Checkpoint to go on from
  void setRestart(const std::string& path);

  /// Runs. False if the run could not start; nothing was changed then
  bool run();

  /// Whether the run came to its end without a fault
  bool ok() const { return ok_; }

private:
  class Course;

  std::string run_file_, measure_file_, restart_;
  std::vector<std::string> settings_;
  std::unique_ptr<Course> course_;
  bool ok_ = false;
};

} // namespace stdsa

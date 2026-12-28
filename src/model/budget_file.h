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
    The file of [budget]: the change of each grain class by each process in
    each step, as CSV
\*---------------------------------------------------------------------------*/

#pragma once

#include <cstdint>
#include <fstream>
#include <string>
#include <vector>

#include "model/checkpoint.h"
#include "model/volume_balance.h"

namespace stdsa {

/// Changes per type, summed over the sources of each grain class
std::vector<double> classSums(const std::vector<double>& types, int sources);

class BudgetFile {
public:
  /// Starts a new file with its heading
  bool create(const std::string& path, int classes, int sources,
              std::string& error);

  /// Whether the file still begins with the rows that a checkpoint knows
  bool matches(const std::string& path, std::string& error) const;
  /// Goes on after these rows; the rest of the file is cut off
  bool goOn(const std::string& path, int classes, int sources,
            std::string& error);

  bool isOpen() const { return file_.is_open(); }

  /// Rows of a step that ended at `time` (ka); `step` from 0
  bool write(int step, double time,
             const std::vector<VolumeBalance::StepRow>& rows);

  void save(StateWriter& writer) const;
  void load(StateReader& reader);

private:
  bool put(const std::string& text);

  std::ofstream file_;
  int classes_ = 0, sources_ = 1;
  std::uint64_t size_ = 0;     // bytes written, and their hash
  std::uint64_t hash_ = hashBytes(nullptr, 0);
};

} // namespace stdsa

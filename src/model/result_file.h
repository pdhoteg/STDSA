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
    The result file of a run

    The file stays open during the run. Every step is handed to the system
    when it is complete (endStep), so a run that is stopped leaves complete
    steps. The first failure is kept: ok() is false from then on.
\*---------------------------------------------------------------------------*/

#pragma once

#include <cstdint>
#include <string>

#include "core/strata.h"
#include "core/types.h"
#include "io/grid_file.h"
#include "model/result_file.h"

namespace stdsa {

class ResultFile {
public:
  /// Start a new file. An empty path stands for the standard output (text)
  bool create(const std::string& path, ValueSize size);
  /// Go on at the end of a file that exists
  bool append(const std::string& path, ValueSize size);
  /// Close the file; the rest is written first
  void close();

  bool put(const std::string& name, double value);
  bool put(const std::string& name, const std::string& text);
  bool put(const std::string& name, const Vec& list);
  bool put(const std::string& name, const Grid& grid);
  bool put(const std::string& name, const Volume& stack);
  /// Sediment fractions of the top layers: a grid <name>1, <name>2, ... for
  /// each grain class
  bool put(const std::string& name, const Strata& strata);

  /// Start of a new time step
  bool startStep() { return writer_.startStep(); }
  /// The step is complete: hand it to the system
  bool endStep() { return writer_.flush(); }

  std::uint64_t size() const { return writer_.size(); } // After endStep()
  const std::string& path() const { return path_; }
  bool ok() const { return writer_.ok(); }
  const std::string& error() const { return writer_.error(); }

private:
  std::string path_;
  GridFileWriter writer_;
};

/// Fractions of all types in the newest layer of a node, or of the bed
/// surface where that layer is too thin to say anything about the bed
void newestFractions(const Strata& strata, long node, double* out);

} // namespace stdsa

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
    The motion of the crust in the time loop: calls `Structure`, moves the
    surface with the crust, and the columns where faults carry them sideways

    If a fault would carry a column by more than one cell in the span, the
    span is divided into equal parts in which no column goes further than
    one cell. After each part the columns, the surface and all maps that
    belong to a column move together.
\*---------------------------------------------------------------------------*/

#pragma once

#include <string>

#include "model/horizons.h"
#include "model/result_file.h"
#include "model/run_loop.h"
#include "model/structure.h"

namespace stdsa {

class CrustMotion : public Crust {
public:
  /// The objects must outlive this one. `state.tectonics` must have the size
  /// of the grid when the first motion begins
  CrustMotion(Structure& structure, Horizons& horizons, ResultFile& out,
              double cellside);

  const std::string& name() const override { return name_; }
  void beginStep() override { structure_.beginStep(); }
  bool move(const Pass& span, ModelState& state, const ColumnsMoved& moved,
            Volumes& volumes, std::string& log, std::string& error) override;

private:
  Structure& structure_;
  Horizons& horizons_;
  ResultFile& out_;
  double cellside_;
  std::string name_;
  bool other_ = false;       // something else than [[tectonics]] moves
};

} // namespace stdsa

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
    Initial state of a run

    A new run starts from its bathymetry (a map, a plane or imported
    points) on a basement of the base sediment fractions. A run that
    continues from a result starts from all the layers of that result:
    each step of the result becomes a layer of the sediment columns, its
    surfaces lowered by the compaction that followed them (HORIZON_SHIFT)
    and its composition taken from where the faults have moved it since
    (HORIZON_DX, HORIZON_DY). The maps of the last step (tectonics, fault
    throw, flexure, wave and flow maps) are carried on.

    The initial state is written as the start of the result: the header
    (TITLE, SED_DIAMETERS, grid geometry) and one block per initial layer.
\*---------------------------------------------------------------------------*/

#pragma once

#include <ostream>

#include "model_input.h"
#include "../core/column_grid.h"

namespace stdsa {

/// Build the sediment columns of the initial state from the settings of a
/// run and write them to its result. On return in.top, in.tectonics,
/// in.time and in.sealevel hold the last initial layer; nlayers is the
/// number of initial layers, the basement included. Messages go to log.
bool buildInitialState(ModelInput& in, ColumnGrid& columns,
  std::ostream& log, int& nlayers);

} // namespace stdsa

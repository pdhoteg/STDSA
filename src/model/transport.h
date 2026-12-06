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
    Transport processes: the processes that move, add or remove sediment in
    every (sub-)step, in the order they run:

      1. channel refill: the channels reworked in the step before are
         filled with the load they held
      2. waves: wave energy, then dispersion of sediment by the waves
      3. wave currents: longshore transport in the surf zone
      4. dispersion: slope-driven dispersion of sediment
      5. channels: flow, erosion and deposition, then rework
      6. sheet flow: overland flow and its plumes
      7. tides: tidal currents, erosion and settling
      8. hillslope: soil creep and slope wash on the land
      9. stream power: river incision and its deposits
     10. growth: in-situ growth (carbonates, organic matter)
     11. pelagic: pelagic and hemipelagic rain
     12. slope failure: slumps, debris flows and turbidity currents
     13. karst: dissolution of exposed soluble sediment
     14. cementation: early marine and meteoric cementation
     15. organic: organic carbon of the deposit (adds no thickness)

    A process is part of a run when its table is given with a non-zero
    factor (waves: any [[wave]] group).
\*---------------------------------------------------------------------------*/

#pragma once

#include <memory>
#include <ostream>
#include <vector>

#include "model_input.h"
#include "process.h"

namespace stdsa {

/// Check the settings of the transport processes and make those the run
/// uses, in the order they run. On error write a message to log and
/// return false.
bool makeTransport(const ModelInput& in, int nx, int ny,
  std::vector<std::unique_ptr<Process>>& list, std::ostream& log);

} // namespace stdsa

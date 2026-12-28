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
    Sediment that settles through the water where organisms grow

    Sediment that did not grow in place and settles under water makes the
    water turbid and buries the organisms. While it settles it spreads. With
    a mixing K and a settling time t the steady balance of the rate R at
    which it settles is
      R - l^2 * Laplace(R) = q,   l = sqrt(K t),
    on the nodes under water, with q the rate at which the sediment is laid
    down there. Nothing crosses the shore or the edges of the grid, so R and q
    have the same sum.
\*---------------------------------------------------------------------------*/

#pragma once

#include <string>
#include <vector>

#include "core/strata.h"
#include "core/types.h"

namespace stdsa {

/// Sediment at the start of a step, to find later what was laid down
struct SedimentRecord {
  Grid not_grown;          // thickness that no growth group made, m
  Grid rock_lost;          // thickness of rock lost so far, m
};

/// Records the strata as they are. `grown_types` are the types that growth
/// groups make. Copies of these from other sources count as grown too.
SedimentRecord recordSediment(const Strata& strata,
                              const std::vector<int>& grown_types);

/// Rate at which sediment that did not grow was laid down since the record,
/// m/ka: the gain of the strata less the rock lost, divided by `duration`.
/// It is 0 where the sediment became less, and at and above the sea.
bool suspendedSource(const SedimentRecord& start, const Strata& strata,
                     const std::vector<int>& grown_types, const Grid& top,
                     double sea, double duration, Grid& source,
                     std::string& error);

/// Spreads the source over the distance l, both l and `cellside` in metres.
/// Nodes with `wet` = 0 are land: they take no part and their result is 0.
/// On an error the text says why, and `settling` is unchanged.
bool spreadSuspended(const Grid& source, const ByteGrid& wet, double distance,
                     double cellside, Grid& settling, std::string& error);

} // namespace stdsa

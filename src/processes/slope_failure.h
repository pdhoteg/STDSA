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
    Slope failure ([slope_failure]): slumps and debris flows where the
    ground is steeper than it can stand, and the turbidity currents that
    carry their fines on.

    A node fails where the slope to its steepest lower neighbour (four
    neighbours) is above its critical slope, the mean of tan(critical_angle)
    of the sediments weighted by the composition of its top layer (sand
    stands steeper than mud). It loses the ground above the critical slope
    to that neighbour: the deposits only, unless bedrock = true (then the
    basement too, with its fractions). The failed mass runs out down the
    steepest path while the ground is steeper than runout_angle and comes
    to rest where it is gentler: each node it stops on is filled until its
    slope to its lowest neighbour reaches runout_angle, the rest goes on
    (a debris lobe with a surface at runout_angle). With fine_diameter > 0
    the grains finer than it run on as a turbidity current, the same way,
    down to turbidite_angle (a thin, wide sheet beyond the lobe).

    Removing the ground steepens the slope above the scar, so failure
    retreats upslope: the nodes are visited from the highest down and the
    passes repeat until nothing fails (or a pass limit). Nothing crosses
    the grid edges. With submarine_only only nodes under the sea fail.
    The order of the nodes and of the neighbours is fixed (ties by index),
    so the result is the same on every platform.
\*---------------------------------------------------------------------------*/

#pragma once

#include "../core/strata.h"
#include "../core/types.h"

namespace stdsa {

class Stability; // ../model/stability.h

struct SlopeFailureInput {
  Vec critical_angle; // critical_angle: degrees, one per sediment; empty: off
  double runout_angle = 2; // runout_angle: debris flows stop below (degrees)
  double fine_diameter = 0; // fine_diameter: finer grains run on (mm); 0: no
  double turbidite_angle = 0.5; // turbidite_angle: the fines stop below
  bool bedrock = false; // bedrock: the basement may fail too
  bool submarine_only = false; // submarine_only: only nodes under the sea
};

inline bool slopeFailureOn(const SlopeFailureInput& in) {
  return !in.critical_angle.empty();
}

/// Totals of slope failure (m3, count)
struct SlopeFailureTotals {
  double failed = 0; // Volume that failed
  double turbidite = 0; // Part of it carried on by turbidity currents
  double events = 0; // Failures (a node failing once in a pass)
  int unsettled = 0; // Calls that ended at the pass limit
};

/// Let the oversteepened ground fail and run out, at sea level sealevel.
/// change (same size as top) gets the thickness each node gained (> 0,
/// deposit) or lost (< 0, scar). diameters: grain diameters (mm).
void failSlopes(Grid& top, Strata& strata, double cellside,
  double sealevel, const Vec& diameters, const SlopeFailureInput& in,
  Grid& change, SlopeFailureTotals& totals, Stability* st = nullptr);

} // namespace stdsa

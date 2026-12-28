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
    Sediment moved by the waves over one step when the longshore current is
    on (not used by the simulator yet): sub-steps in
    which the wave field and the current are computed from the bed at the
    start of the sub-step, the current carries the grains (Bailard's
    longshore law), node by node from upstream to downstream
    with an implicit balance at each node, and the waves spread them down
    the slope (`diffuse`, core/bed_diffusion.h) over the same sub-step.

    The length of the sub-steps is set by comparing each with two halves.
\*---------------------------------------------------------------------------*/

#pragma once

#include <string>
#include <vector>

#include "core/strata.h"
#include "core/types.h"
#include "processes/wave_field.h"

namespace stdsa {

struct RoutingSettings {
  WaveFieldSettings waves;        // cell side and sea level of the step
  double mixing = 0.5;            // M of nu = M h (D_b / rho)^(1/3)
  double height_tolerance = 0.1;  // m, `wave_height_tolerance`: of the
                                  // sub-steps and of `diffuse`
  // One value per grain class
  std::vector<double> diameter;         // m
  std::vector<double> class_roughness;  // m; <= 0: 2.5 d
  std::vector<double> settling;         // m/s, as settlingSpeed gives
  std::vector<double> porosity;         // in [0, 1)
  // For tests: when not empty, these sub-steps (ka, summing to the step)
  // are taken one by one, without the comparison with two halves
  std::vector<double> lengths;
  bool current = true;  // false: the down-slope part alone (for tests)
};

/// What routeByWaves did. Volumes in m³, pores included.
struct RoutingReport {
  int substeps = 0;    // accepted sub-steps, each made of two halves
  int rejected = 0;    // sub-steps done again shorter
  bool limit_reached = false;      // the 256th sub-step took the rest of
                                   // the step above the tolerance
  double largest_difference = 0;   // largest accepted mean difference, m
  std::vector<double> lengths;     // ka, the parts whose results were kept
  std::vector<double> type_out, type_in;  // over the grid edges, per type
  double out = 0, in = 0;
  double spilled = 0;      // moved to the next node with room (rule 4)
  double above_sea = 0;    // found no room below the sea; stays where it
                           // was (0 unless the whole connected sea is full
                           // and reaches no grid edge; else it leaves over
                           // the edge and is part of `out`)
  int largest_sweeps = 0;  // most sweeps that a cycle of the current needed
  int unconverged = 0;     // cycles whose sweeps stopped at their limit
  double unbalanced = 0;   // could not be taken where a cycle had given
                           // too much; 0 unless a volume does not close
  long diffusion_increments = 0;
};

/// Moves the deposits by the waves and their current from time `begin` to
/// `end` (ka). `top` is the height of the bed surface and is changed.
/// Returns false and sets `error` if it cannot finish.
bool routeByWaves(Grid& top, Strata& strata, double begin, double end,
                  const std::vector<WaveCondition>& conditions,
                  const RoutingSettings& settings, RoutingReport& report,
                  std::string& error);

}  // namespace stdsa

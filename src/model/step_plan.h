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
    Division of the time of a run

    A run is a row of layer steps of equal length. A layer step has one or
    more rounds. A round is a forward pass of all processes, the motion of
    the crust, and a backward pass with the processes in the opposite order.
    The motion covers the time of both passes. In this way the first-order
    error of the splitting cancels (Strang, G., 1968, SIAM Journal on
    Numerical Analysis 5, 506-517).

    Every time is computed as a product from the start of the run, and never
    by adding up steps, so it does not drift.
\*---------------------------------------------------------------------------*/

#pragma once

#include <string>
#include <vector>

#include "model/model_state.h"

namespace stdsa {

/// One entry in the course of a layer step
struct Stage {
  enum class Kind {
    pass,      // all processes, forward or backward
    crust,     // the motion of the crust over the round
    closing    // what describes the finished layer, over the layer step
  };
  Kind kind = Kind::pass;
  int round = 0;           // from 0
  Pass span;
};

class StepPlan {
public:
  /// False with a message, and `plan` left as it was, if a value is not valid
  static bool make(double start, double step_length, int steps, int rounds,
                   StepPlan& plan, std::string& error);

  double start() const { return start_; }
  double stepLength() const { return length_; }
  int steps() const { return steps_; }
  int rounds() const { return rounds_; }

  /// Time at which layer step `step` begins, ka. For step = steps() it is
  /// the end of the run
  double limit(int step) const { return passLimit(step, 0); }

  /// Limit i of the passes of a layer step, from 0 to 2 * rounds()
  double passLimit(int step, int i) const;

  /// The stages of a layer step in their order
  std::vector<Stage> stages(int step) const;

private:
  double start_ = 0;
  double length_ = 1;
  int steps_ = 1;
  int rounds_ = 1;
};

} // namespace stdsa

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

\*---------------------------------------------------------------------------*/

#include "model/step_plan.h"

#include <cmath>

namespace stdsa {

bool StepPlan::make(double start, double step_length, int steps, int rounds,
                    StepPlan& plan, std::string& error) {
  if (!std::isfinite(start)) {
    error = "the start of the run is not a finite time";
    return false;
  }
  if (!std::isfinite(step_length) || !(step_length > 0)) {
    error = "[time] step_duration must be above 0";
    return false;
  }
  if (steps < 1) {
    error = "[time] step_count must be 1 or more";
    return false;
  }
  if (rounds < 1 || rounds > 1000) {
    error = "[time] rounds must be a whole number from 1 to 1000";
    return false;
  }
  StepPlan made;
  made.start_ = start;
  made.length_ = step_length;
  made.steps_ = steps;
  made.rounds_ = rounds;
  // Passes that are too short for the size of the times have no length
  const double end = made.limit(steps);
  if (!(made.passLimit(steps - 1, 2 * rounds - 1) < end)) {
    error = "[time] step_duration is too short for times of this size";
    return false;
  }
  plan = made;
  return true;
}

double StepPlan::passLimit(int step, int i) const {
  // The last limit of a step is the first one of the next: i / (2 n) is then
  // exactly 1, and the sum of two whole numbers is exact
  const double part = static_cast<double>(i) / (2.0 * rounds_);
  return start_ + (step + part) * length_;
}

std::vector<Stage> StepPlan::stages(int step) const {
  std::vector<Stage> stages;
  stages.reserve(3 * static_cast<std::size_t>(rounds_) + 1);
  const auto add = [&](Stage::Kind kind, int round, int from, int to) {
    Stage stage;
    stage.kind = kind;
    stage.round = round;
    stage.span.step = step;
    stage.span.begin = passLimit(step, from);
    stage.span.end = passLimit(step, to);
    stages.push_back(stage);
  };
  for (int round = 0; round < rounds_; ++round) {
    const int first = 2 * round;
    add(Stage::Kind::pass, round, first, first + 1);
    add(Stage::Kind::crust, round, first, first + 2);
    add(Stage::Kind::pass, round, first + 1, first + 2);
    stages.back().span.backward = true;
  }
  stages.back().span.last = step == steps_ - 1;
  add(Stage::Kind::closing, rounds_ - 1, 0, 2 * rounds_);
  return stages;
}

} // namespace stdsa

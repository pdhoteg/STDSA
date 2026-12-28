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

#include <cmath>
#include <limits>

#include "model/step_plan.h"
#include "tests/unit/check.h"

using namespace stdsa;

int main() {
  // The limits of the steps and passes
  StepPlan plan;
  std::string error;
  const double start = -10, length = 0.1;
  const int steps = 50, rounds = 3;
  CHECK(StepPlan::make(start, length, steps, rounds, plan, error));
  double before = plan.limit(0);
  CHECK(before == start);
  double worst = 0;
  bool exact = true, touch = true, order = true;
  long passes = 0;
  for (int j = 0; j < steps; ++j) {
    exact = exact && plan.limit(j) == start + j * length &&
            plan.passLimit(j, 2 * rounds) == plan.limit(j + 1);
    double sum = 0, mean = plan.limit(j);
    int crust = 0;
    for (const Stage& stage : plan.stages(j)) {
      order = order && stage.span.step == j;
      if (stage.kind == Stage::Kind::pass) {
        touch = touch && stage.span.begin == before;
        before = stage.span.end;
        sum += stage.span.end - stage.span.begin;
        order = order && stage.span.last == (++passes == 2L * rounds * steps);
      }
      else if (stage.kind == Stage::Kind::crust) {
        // Between the passes of its round, over both of them
        order = order && stage.round == crust && !stage.span.backward &&
                stage.span.begin == plan.passLimit(j, 2 * crust) &&
                stage.span.end == plan.passLimit(j, 2 * crust + 2) &&
                before == plan.passLimit(j, 2 * crust + 1);
        ++crust;
      }
      else {
        order = order && stage.span.begin == mean &&
                stage.span.end == plan.limit(j + 1) && before ==
                plan.limit(j + 1);
      }
    }
    order = order && crust == rounds;
    worst = std::max(worst, std::fabs(sum - length));
  }
  CHECK_THAT(exact, "each step begins at start + j * length");
  CHECK_THAT(touch, "each pass begins where the one before ended");
  CHECK_THAT(order, "the stages follow each other as planned");
  CHECK(before == start + steps * length);
  test::atMost("passes of a step against its length, ka", worst, 1e-12);

  // Values that are refused, and leave the plan as it was
  const double none = std::numeric_limits<double>::quiet_NaN();
  const double endless = std::numeric_limits<double>::infinity();
  const struct { double start, length; int steps, rounds; } wrong[] = {
      {0, 0, 1, 1}, {0, -1, 1, 1}, {0, none, 1, 1}, {none, 1, 1, 1},
      {0, endless, 1, 1}, {0, 1, 0, 1}, {0, 1, 1, 0}, {0, 1, 1, 1001},
      {1e18, 1e-3, 5, 1}};      // the steps would be lost in the rounding
  for (const auto& w : wrong) {
    error.clear();
    CHECK(!StepPlan::make(w.start, w.length, w.steps, w.rounds, plan, error));
    CHECK(!error.empty());
    CHECK(plan.steps() == steps);
  }
  CHECK(StepPlan::make(0, 1, 1, 1000, plan, error));
  return test::result();
}

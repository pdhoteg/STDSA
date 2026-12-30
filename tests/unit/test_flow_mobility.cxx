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
    Tests of the mobility of the grain sizes in the flow over the land
\*---------------------------------------------------------------------------*/

#include <string>

#include "processes/flow_mobility.h"
#include "diffusion_test_support.h"

using namespace stdsa;
using test::Checks;

int main() {
  Checks check;
  const Vec some = {0.25, 2.0, 0.5, 0.125, 0.1, 0.0999, 0.002};
  const Vec m = flowMobility(some);
  // 0.25 / d by hand; 0.25 / 0.1 = 2.5 from 0.1 mm down
  const Vec expected = {1.0, 0.125, 0.5, 2.0, 2.5, 2.5, 2.5};
  check(m.n_elem == expected.n_elem, "one value for each class");
  for (arma::uword k = 0; k < expected.n_elem; ++k) {
    check(m[k] == expected[k],
          "class " + std::to_string(k) + ": " + std::to_string(m[k]));
  }

  // Half the diameter, twice the mobility, as long as d / 2 > 0.1 mm
  for (double d : {0.21, 0.3, 0.77, 5.0}) {
    const Vec pair = flowMobility({d, d / 2.0});
    check(pair[1] == 2.0 * pair[0], "half of " + std::to_string(d) + " mm");
  }

  // A class more changes no other class
  Vec more(some.n_elem + 1);
  more.head(some.n_elem) = some;
  more[some.n_elem] = 0.0625;
  const Vec with = flowMobility(more);
  for (arma::uword k = 0; k < some.n_elem; ++k) {
    check(with[k] == m[k], "a class more changes class " + std::to_string(k));
  }

  // The order of the classes is kept
  const Vec reversed = flowMobility(arma::reverse(some));
  for (arma::uword k = 0; k < some.n_elem; ++k) {
    check(reversed[some.n_elem - 1 - k] == m[k], "order of the classes");
  }

  // Coarser grains never move more easily, and less easily above 0.1 mm
  Vec rising(1000);
  for (arma::uword k = 0; k < rising.n_elem; ++k) rising[k] = 0.01 * (k + 1);
  const Vec falling = flowMobility(rising);
  for (arma::uword k = 1; k < rising.n_elem; ++k) {
    const bool above = rising[k] > kLeastDiameter;
    check(above ? falling[k] < falling[k - 1] : falling[k] == falling[k - 1],
          "monotonic at " + std::to_string(rising[k]) + " mm");
  }

  check(flowMobility(Vec()).n_elem == 0, "no classes");
  return check.result();
}

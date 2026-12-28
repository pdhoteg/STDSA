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
    The same bytes with 1, 4 and 18 threads
\*---------------------------------------------------------------------------*/

#include "sequence.h"

int main() {
  const stdsa::Strata one = test::runSequence(1);
  const test::State state(one);
  const std::vector<double> totals = one.totals();
  for (int threads : {4, 18}) {
    const stdsa::Strata many = test::runSequence(threads);
    test::check("same bytes with " + std::to_string(threads) + " threads",
                test::State(many) == state && many.totals() == totals);
  }
  return test::finish();
}

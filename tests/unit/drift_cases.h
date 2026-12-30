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
    Run the case that is named on the command line, or all of them
\*---------------------------------------------------------------------------*/

#pragma once

#include <cstring>

#include "check.h"

namespace test {

struct Case {
  const char* name;
  void (*run)();
};

template <int N>
int runCases(const Case (&cases)[N], int argc, char** argv) {
  bool found = false;
  for (const Case& one : cases) {
    if (argc > 1 && std::strcmp(argv[1], one.name) != 0) continue;
    found = true;
    std::printf("-- %s\n", one.name);
    one.run();
  }
  CHECK_THAT(found, "the case exists");
  return result();
}

}  // namespace test

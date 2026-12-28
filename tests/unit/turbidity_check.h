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
    Small frame for test programs

    A program holds named cases. Its argument is the name of the case to run;
    without one it runs all. Every check prints what was measured and what is
    required, and the exit code is 1 if one of them failed.
\*---------------------------------------------------------------------------*/

#pragma once

#include <cmath>
#include <cstdio>
#include <functional>
#include <string>
#include <utility>
#include <vector>

namespace check {

inline int& failures() {
  static int count = 0;
  return count;
}

inline void line(bool good, const std::string& name, double value,
                 const char* sign, double limit) {
  std::printf("%s  %-52s %.6g  (%s %.6g)\n", good ? "ok  " : "FAIL",
              name.c_str(), value, sign, limit);
  if (!good) ++failures();
}

inline void below(const std::string& name, double value, double limit) {
  line(value <= limit, name, value, "<=", limit);
}

inline void above(const std::string& name, double value, double limit) {
  line(value >= limit, name, value, ">=", limit);
}

/// Within `part` of the expected value
inline void near(const std::string& name, double value, double expected,
                 double part) {
  line(std::fabs(value - expected) <= part * std::fabs(expected), name, value,
       "~", expected);
}

inline void that(const std::string& name, bool good) {
  std::printf("%s  %s\n", good ? "ok  " : "FAIL", name.c_str());
  if (!good) ++failures();
}

inline void tell(const std::string& name, double value) {
  std::printf("      %-52s %.6g\n", name.c_str(), value);
}

using Cases = std::vector<std::pair<std::string, std::function<void()>>>;

inline int run(const Cases& cases, int count, char** arguments) {
  bool found = false;
  for (const auto& entry : cases) {
    if (count > 1 && entry.first != arguments[1]) continue;
    found = true;
    std::printf("%s\n", entry.first.c_str());
    entry.second();
  }
  if (!found) std::printf("there is no such case\n");
  return found && failures() == 0 ? 0 : 1;
}

} // namespace check

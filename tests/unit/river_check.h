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
    Small helpers of the test programs

    A test program runs the case named by its first argument, or all cases
    without one. Each check prints what is required and what was measured.
\*---------------------------------------------------------------------------*/

#pragma once

#include <cmath>
#include <cstdio>
#include <cstring>
#include <functional>
#include <string>
#include <utility>
#include <vector>

namespace check {

class Report {
public:
  /// `ok` decides; the numbers are printed
  void that(bool ok, const std::string& what, double measured,
            const std::string& required) {
    std::printf("%s  %-52s measured %.10g, required %s\n",
                ok ? "ok  " : "FAIL", what.c_str(), measured,
                required.c_str());
    if (!ok) ++failures_;
  }
  void atMost(const std::string& what, double measured, double limit) {
    that(measured <= limit, what, measured, "<= " + number(limit));
  }
  void within(const std::string& what, double measured, double low,
              double high) {
    that(measured >= low && measured <= high, what, measured,
         number(low) + " to " + number(high));
  }
  void near(const std::string& what, double measured, double value,
            double part) {
    that(std::fabs(measured - value) <= part * std::fabs(value), what,
         measured, number(value) + " +- " + number(100.0 * part) + " %");
  }
  void isTrue(const std::string& what, bool ok) {
    std::printf("%s  %s\n", ok ? "ok  " : "FAIL", what.c_str());
    if (!ok) ++failures_;
  }
  int failures() const { return failures_; }

  static std::string number(double v) {
    char text[40];
    std::snprintf(text, sizeof text, "%.6g", v);
    return text;
  }

private:
  int failures_ = 0;
};

using Case = std::pair<const char*, std::function<void(Report&)>>;

inline int run(int argc, char** argv, const std::vector<Case>& cases) {
  Report report;
  bool found = false;
  for (const Case& test : cases) {
    if (argc > 1 && std::strcmp(argv[1], test.first) != 0) continue;
    found = true;
    std::printf("-- %s\n", test.first);
    test.second(report);
  }
  if (!found) {
    std::printf("no case with this name\n");
    return 2;
  }
  return report.failures() ? 1 : 0;
}

/// Random numbers that are the same with every library
class Random {
public:
  explicit Random(unsigned long long seed) : state_(seed + 1) {}
  /// 0 to 1 (splitmix64, public domain constants)
  double next() {
    unsigned long long z = (state_ += 0x9e3779b97f4a7c15ULL);
    z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL;
    z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL;
    return static_cast<double>((z ^ (z >> 31)) >> 11) / 9007199254740992.0;
  }
  double between(double low, double high) {
    return low + (high - low) * next();
  }

private:
  unsigned long long state_;
};

} // namespace check

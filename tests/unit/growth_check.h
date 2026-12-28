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
    Checks shared by the tests of growth and vertical motion

    A test program holds several cases and runs the one named on its command
    line. Every check prints the measured value and its limit.
\*---------------------------------------------------------------------------*/

#pragma once

#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <functional>
#include <string>
#include <utility>
#include <vector>

#include "core/piecewise_curve.h"
#include "core/types.h"

#ifdef _OPENMP
#include <omp.h>
#endif

namespace check {

inline int& failures() {
  static int count = 0;
  return count;
}

inline void isTrue(const std::string& what, bool ok) {
  std::printf("%s  %s\n", ok ? "ok    " : "FAILED", what.c_str());
  if (!ok) ++failures();
}

/// value <= limit
inline void atMost(const std::string& what, double value, double limit) {
  const bool ok = value <= limit;
  std::printf("%s  %s: %.6g (at most %g)\n", ok ? "ok    " : "FAILED",
              what.c_str(), value, limit);
  if (!ok) ++failures();
}

/// |value - wanted| <= limit
inline void near(const std::string& what, double value, double wanted,
                 double limit) {
  const bool ok = std::abs(value - wanted) <= limit;
  std::printf("%s  %s: %.10g, wanted %.10g, off by %.3g (at most %g)\n",
              ok ? "ok    " : "FAILED", what.c_str(), value, wanted,
              std::abs(value - wanted), limit);
  if (!ok) ++failures();
}

inline void between(const std::string& what, double value, double low,
                    double high) {
  const bool ok = value >= low && value <= high;
  std::printf("%s  %s: %.6g (from %g to %g)\n", ok ? "ok    " : "FAILED",
              what.c_str(), value, low, high);
  if (!ok) ++failures();
}

inline void contains(const std::string& what, const std::string& text,
                     const std::string& part) {
  isTrue(what + " -> \"" + text + "\"", text.find(part) != std::string::npos);
}

inline stdsa::PiecewiseCurve
curve(const std::vector<std::pair<double, double>>& points) {
  stdsa::PiecewiseCurve made;
  std::string error;
  if (!stdsa::PiecewiseCurve::make(points, made, error)) {
    std::printf("a curve of the test is wrong: %s\n", error.c_str());
    std::exit(2);
  }
  return made;
}

inline void setThreads(int threads) {
#ifdef _OPENMP
  omp_set_num_threads(threads);
#else
  (void)threads;
#endif
}

/// Hash of the bytes of numbers (FNV-1a)
class Hash {
public:
  void add(const double* values, std::size_t count) {
    for (std::size_t i = 0; i < count; ++i) {
      unsigned char bytes[sizeof(double)];
      std::memcpy(bytes, values + i, sizeof bytes);
      for (const unsigned char byte : bytes) {
        value_ = (value_ ^ byte) * 1099511628211ULL;
      }
    }
  }
  void add(const stdsa::Grid& grid) { add(grid.memptr(), grid.n_elem); }
  std::uint64_t value() const { return value_; }

private:
  std::uint64_t value_ = 14695981039346656037ULL;
};

/// Random numbers that are the same everywhere
class Random {
public:
  explicit Random(std::uint64_t seed) : state_(seed) {}
  double from(double low, double high) {
    state_ = state_ * 6364136223846793005ULL + 1442695040888963407ULL;
    const double part = static_cast<double>(state_ >> 11) / 9007199254740992.0;
    return low + part * (high - low);
  }

private:
  std::uint64_t state_;
};

struct Case {
  std::string name;
  std::function<void()> run;
};

inline int runCase(int count, char** arguments,
                   const std::vector<Case>& cases) {
  const std::string wanted = count > 1 ? arguments[1] : "";
  for (const Case& c : cases) {
    if (c.name != wanted) continue;
    c.run();
    std::printf("%d failed\n", failures());
    return failures() == 0 ? 0 : 1;
  }
  std::printf("give one of these cases:");
  for (const Case& c : cases) std::printf(" %s", c.name.c_str());
  std::printf("\n");
  return 2;
}

} // namespace check

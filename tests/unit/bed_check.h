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
    Small tools for the unit tests

    `check` prints one line for each result, with the measured number and
    the largest value allowed. The program ends with an error if one failed.
\*---------------------------------------------------------------------------*/

#pragma once

#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <string>
#include <vector>

#include "core/strata.h"

namespace test {

inline int& failures() {
  static int count = 0;
  return count;
}

/// The value must not be above the limit, and must be a number
inline bool check(const std::string& name, double value, double limit) {
  const bool good = value <= limit;
  if (!good) ++failures();
  std::printf("%s  %s: %.3g (limit %.3g)\n", good ? "ok  " : "FAIL",
              name.c_str(), value, limit);
  return good;
}

inline bool check(const std::string& name, bool good) {
  if (!good) ++failures();
  std::printf("%s  %s\n", good ? "ok  " : "FAIL", name.c_str());
  return good;
}

/// Checks |value - expected| <= limit
inline bool near(const std::string& name, double value, double expected,
                 double limit) {
  return check(name, std::fabs(value - expected), limit);
}

inline int finish() {
  std::printf("%d failed\n", failures());
  return failures() > 0 ? 1 : 0;
}

/// Random numbers that are the same with every compiler. A linear
/// congruential generator modulo 2^64; the multiplier is 1 modulo 4 and the
/// increment odd, so the period is 2^64. Only the high bits are used.
class Random {
public:
  explicit Random(std::uint64_t seed) : state_(seed) {
    for (int i = 0; i < 8; ++i) next();  // seeds that are close move apart
  }
  double unit() {  // 0 <= x < 1
    return static_cast<double>(next() >> 11) / 9007199254740992.0;  // 2^53
  }
  double between(double a, double b) { return a + (b - a) * unit(); }
  /// Evenly spread between two powers of 10
  double decades(double a, double b) {
    double value = std::pow(10.0, std::floor(between(a, b)));
    return value * between(1.0, 10.0);
  }
  int below(int n) { return static_cast<int>(unit() * n); }

private:
  std::uint64_t next() {
    state_ = state_ * 6364136223846793005ULL + 1442695040888963407ULL;
    std::uint64_t mixed = state_;
    mixed ^= mixed >> 32;  // the high half also changes the low half
    return mixed * 6364136223846793005ULL;
  }
  std::uint64_t state_;
};

/// All arrays of a Strata, as `visit` gives them
struct State {
  std::vector<std::vector<double>> arrays;

  explicit State(const stdsa::Strata& strata) {
    strata.visit([&](const void* data, size_t size) {
      std::vector<double> values(size / sizeof(double));
      std::memcpy(values.data(), data, size);
      arrays.push_back(std::move(values));
    });
  }
  // The order of the arrays is part of the interface of `visit`
  std::vector<double>& rock() { return arrays[0]; }
  std::vector<double>& lost() { return arrays[1]; }
  std::vector<double>& active() { return arrays[2]; }
  std::vector<double>& volume(int layer) { return arrays[1 + 2 * layer]; }
  std::vector<double>& share(int layer) { return arrays[2 + 2 * layer]; }

  bool operator==(const State& other) const {
    if (arrays.size() != other.arrays.size()) return false;
    for (size_t i = 0; i < arrays.size(); ++i) {
      if (arrays[i].size() != other.arrays[i].size()) return false;
      if (std::memcmp(arrays[i].data(), other.arrays[i].data(),
                      arrays[i].size() * sizeof(double)) != 0) {
        return false;
      }
    }
    return true;
  }

  bool putInto(stdsa::Strata& strata, std::string& error) const {
    size_t next = 0;
    const int layers = static_cast<int>((arrays.size() - 3) / 2);
    return strata.restore(layers, [&](void* data, size_t size) {
      if (next >= arrays.size() ||
          arrays[next].size() * sizeof(double) != size) {
        return false;
      }
      std::memcpy(data, arrays[next++].data(), size);
      return true;
    }, error);
  }
};

inline stdsa::Strata makeStrata(int nx, int ny, int classes, int sources,
                                double depth) {
  stdsa::Strata strata;
  std::string error;
  if (!stdsa::Strata::make(nx, ny, classes, sources, depth, strata, error)) {
    std::printf("FAIL  make: %s\n", error.c_str());
    ++failures();
  }
  return strata;
}

inline double sum(const std::vector<double>& v) {
  double total = 0.0;
  for (double x : v) total += x;
  return total;
}

/// Volume of each type in one column
inline std::vector<double> column(const stdsa::Strata& s, long node) {
  std::vector<double> total(s.types());
  std::vector<double> layer(s.types());
  for (int l = 1; l <= s.layers(); ++l) {
    s.volumes(node, l, layer.data());
    for (int k = 0; k < s.types(); ++k) total[k] += layer[k];
  }
  return total;
}

} // namespace test

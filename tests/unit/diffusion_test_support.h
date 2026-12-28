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
    Small helpers for the unit tests: checks, set up of layers, and the
    volume budget of each grain type
\*---------------------------------------------------------------------------*/

#pragma once

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <string>
#include <vector>

#include "core/strata.h"
#include "core/types.h"

namespace stdsa {
namespace test {

/// Counts failed checks and prints each one
class Checks {
public:
  bool operator()(bool ok, const std::string& what) {
    if (!ok) {
      ++failed_;
      std::printf("FAILED: %s\n", what.c_str());
    }
    return ok;
  }
  int failed() const { return failed_; }
  int result() const {
    if (failed_ == 0) std::printf("all checks passed\n");
    return failed_ == 0 ? 0 : 1;
  }

private:
  int failed_ = 0;
};

inline std::string num(double v) {
  char text[32];
  std::snprintf(text, sizeof(text), "%.3e", v);
  return text;
}

/// Sum that carries the rounding error of each addition along
class Sum {
public:
  void add(double v) {
    const double next = total_ + v;
    lost_ += std::fabs(total_) >= std::fabs(v) ? (total_ - next) + v
                                               : (v - next) + total_;
    total_ = next;
  }
  double value() const { return total_ + lost_; }

private:
  double total_ = 0.0;
  double lost_ = 0.0;
};

/// Volume of each type in all deposits plus the rock lost so far: the
/// quantity that diffusion must keep. The rock lost is added as the volume
/// it shed, so the sum changes only by what is moved out of the grid.
inline std::vector<double> budget(const Strata& strata) {
  std::vector<double> totals = strata.totals();
  const int types = strata.types();
  std::vector<Sum> rock(types);
  const long nodes = static_cast<long>(strata.nx()) * strata.ny();
  for (long i = 0; i < nodes; ++i) {
    const double lost = strata.rockLost(i);
    const double* b = strata.rock(i);
    for (int t = 0; t < types; ++t) rock[t].add(b[t] * lost);
  }
  std::vector<double> kept(types);
  for (int t = 0; t < types; ++t) kept[t] = totals[t] - rock[t].value();
  return kept;
}

/// Volume of each type in the column of a node
inline std::vector<double> column(const Strata& strata, long node) {
  std::vector<double> sum(strata.types(), 0.0), layer(strata.types());
  for (int l = 1; l <= strata.layers(); ++l) {
    strata.volumes(node, l, layer.data());
    for (int t = 0; t < strata.types(); ++t) sum[t] += layer[t];
  }
  return sum;
}

/// Checks that the budget of each type closes within 1e-12 of the volume
/// moved, taken as half the sum of |change of height| plus the rock lost,
/// and that no volume is negative. Returns the worst closure, relative.
inline double checkVolume(Checks& check, const std::string& name,
                          const std::vector<double>& before,
                          const Strata& strata, const Grid& top0,
                          const Grid& top1, const std::vector<double>& lost0,
                          bool quiet = false) {
  const long nodes = static_cast<long>(strata.nx()) * strata.ny();
  Sum moved;
  for (long i = 0; i < nodes; ++i) {
    moved.add(std::fabs(top1[i] - top0[i]) / 2.0);
    moved.add(strata.rockLost(i) - lost0[i]);
  }
  const std::vector<double> after = budget(strata);
  const double scale = std::max(moved.value(), 1.0e-300);
  double worst = 0.0;
  for (int t = 0; t < strata.types(); ++t) {
    worst = std::max(worst, std::fabs(after[t] - before[t]) / scale);
  }
  check(worst <= 1.0e-12, name + ": volume closes to " + num(worst) +
                              " of the volume moved");
  if (!quiet) {
    std::printf("%s: volume closes to %.2e of %.4e m moved\n", name.c_str(),
                worst, moved.value());
  }
  bool negative = false;
  std::vector<double> v(strata.types());
  for (long i = 0; i < nodes && !negative; ++i) {
    if (!(strata.rockLost(i) >= 0.0)) negative = true;
    for (int l = 1; l <= strata.layers(); ++l) {
      strata.volumes(i, l, v.data());
      for (double x : v) negative = negative || !(x >= 0.0);
    }
  }
  check(!negative, name + ": no volume is negative");
  return worst;
}

inline std::vector<double> rockLost(const Strata& strata) {
  const long nodes = static_cast<long>(strata.nx()) * strata.ny();
  std::vector<double> lost(nodes);
  for (long i = 0; i < nodes; ++i) lost[i] = strata.rockLost(i);
  return lost;
}

/// All bytes of the heights and the layers
inline std::vector<unsigned char> bytes(const Grid& top,
                                        const Strata& strata) {
  std::vector<unsigned char> all;
  const auto add = [&](const void* p, std::size_t n) {
    const unsigned char* c = static_cast<const unsigned char*>(p);
    all.insert(all.end(), c, c + n);
  };
  add(top.memptr(), top.n_elem * sizeof(double));
  strata.visit(add);
  return all;
}

} // namespace test
} // namespace stdsa

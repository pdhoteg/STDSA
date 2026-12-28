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
    River bed with a break in slope, two grain classes

    A slope 4 km long, gradient 0.01
    above and 0.002 below, so the river erodes at the break and deposits
    below it. In each increment the load
    goes from cell to cell downstream. The capacity follows the slope at the
    start of the increment.

    Usage: test_slope time | cells
\*---------------------------------------------------------------------------*/

#include <algorithm>
#include <limits>

#include "bed_check.h"

using stdsa::Strata;

namespace {

struct Slope {
  std::vector<double> height;   // of each cell, m
  std::vector<double> coarse;   // fraction of the coarse class
  double balance = 0.0;         // volume error, part of the deposits
};

Slope run(int cells, int increments) {
  const double length = 4000.0;       // m
  const double steep = 0.01;
  const double gentle = 0.002;
  // Discharge of grains is `strength` * slope for a mobility of 1. The total
  // spreads the break over sqrt(strength), 200 m or two cells of 40.
  const double strength = 4.0e4;      // m2 in the whole time
  const double mobility[2] = {0.5, 1.5};  // coarse and fine
  const double dx = length / cells;
  const double part = strength / increments;
  Strata s = test::makeStrata(cells, 1, 2, 1, 0.1);
  s.beginLayer();
  Slope result;
  result.height.resize(cells);
  result.coarse.resize(cells);
  const double deposit[2] = {5.0, 5.0};
  for (int i = 0; i < cells; ++i) {
    const double x = (i + 0.5) * dx;
    const double toBreak = length / 2.0 - x;
    result.height[i] = toBreak * (toBreak > 0.0 ? steep : gentle);
    s.layDown(i, deposit);
  }
  const double infinite = std::numeric_limits<double>::infinity();
  double in[2] = {0.0, 0.0};
  double out[2] = {0.0, 0.0};
  std::vector<double> capacity(cells);
  for (int n = 0; n < increments; ++n) {
    for (int i = 0; i < cells; ++i) {
      const double slope =
        i + 1 < cells ? (result.height[i] - result.height[i + 1]) / dx
                      : gentle;
      capacity[i] = std::max(0.0, part * slope / dx);
    }
    // The load that enters is that of the steep bed with equal parts
    double load[2];
    for (int k = 0; k < 2; ++k) {
      load[k] = part * steep / dx * mobility[k] / 2.0;
      in[k] += load[k];
    }
    for (int i = 0; i < cells; ++i) {
      result.height[i] +=
        s.exchange(i, load, capacity[i], mobility,
                   {infinite, infinite, false}).dz;
    }
    for (int k = 0; k < 2; ++k) out[k] += load[k];
  }
  const std::vector<double> total = s.totals();
  for (int i = 0; i < cells; ++i) {
    double f[2];
    s.surface(i, f);
    result.coarse[i] = f[0];
  }
  for (int k = 0; k < 2; ++k) {
    const double wanted = 5.0 * cells + in[k] - out[k];
    result.balance = std::max(result.balance,
                              std::fabs(total[k] - wanted) / wanted);
  }
  return result;
}

double largest(const std::vector<double>& a, const std::vector<double>& b) {
  double worst = 0.0;
  for (size_t i = 0; i < a.size(); ++i) {
    worst = std::max(worst, std::fabs(a[i] - b[i]));
  }
  return worst;
}

double mean(const std::vector<double>& a, const std::vector<double>& b) {
  double total = 0.0;
  for (size_t i = 0; i < a.size(); ++i) total += std::fabs(a[i] - b[i]);
  return total / static_cast<double>(a.size());
}

/// Mean of each pair of cells
std::vector<double> pairs(const std::vector<double>& fine) {
  std::vector<double> coarse(fine.size() / 2);
  for (size_t i = 0; i < coarse.size(); ++i) {
    coarse[i] = (fine[2 * i] + fine[2 * i + 1]) / 2.0;
  }
  return coarse;
}

void time() {
  // Errors of the table in section 5.5, and twice these as limits
  const int increments[3] = {100, 200, 400};
  const double height[3] = {0.99e-3, 0.46e-3, 0.20e-3};  // m
  const double coarse[3] = {0.0034, 0.0016, 0.0007};
  const Slope fine = run(40, 1600);
  std::printf("      height changes by up to %.3g m\n",
              largest(fine.height, run(40, 1).height));
  for (int i = 0; i < 3; ++i) {
    const Slope rough = run(40, increments[i]);
    const std::string name = std::to_string(increments[i]) + " increments: ";
    test::check(name + "largest error of the height, m",
                largest(rough.height, fine.height), 2.0 * height[i]);
    test::check(name + "largest error of F",
                largest(rough.coarse, fine.coarse), 2.0 * coarse[i]);
    test::check(name + "volume of each class", rough.balance, 1.0e-12);
  }
}

void cells() {
  const double height[3] = {9.5e-3, 3.3e-3, 2.8e-3};   // m, section 5.5
  const double coarse[3] = {0.0094, 0.0062, 0.0038};   // mean difference
  Slope before = run(20, 1600);
  for (int i = 0; i < 3; ++i) {
    const int count = 40 << i;
    const Slope next = run(count, 1600);
    const std::string name = std::to_string(count / 2) + " and " +
                             std::to_string(count) + " cells: ";
    test::check(name + "largest difference of the height, m",
                largest(before.height, pairs(next.height)), 2.0 * height[i]);
    test::check(name + "mean difference of F",
                mean(before.coarse, pairs(next.coarse)), 2.0 * coarse[i]);
    std::printf("      largest difference of F: %.3g\n",
                largest(before.coarse, pairs(next.coarse)));
    before = next;
  }
}

} // namespace

int main(int argc, char** argv) {
  if (argc < 2) return 2;
  if (std::string(argv[1]) == "time") time(); else cells();
  return test::finish();
}

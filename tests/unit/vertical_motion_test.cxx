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
    Tests of the vertical motion of the crust
\*---------------------------------------------------------------------------*/

#include <algorithm>

#include "growth_check.h"
#include "processes/vertical_motion.h"

using namespace stdsa;

namespace {

/// Curve with seven points and a jump at 20 ka, and its integral from 0 to
/// 60 ka by hand
PiecewiseCurve sevenPoints() {
  return check::curve({{0, 1}, {10, 3}, {20, -1}, {20, 2}, {35, 0.5},
                       {50, 0}, {55, 4}});
}
constexpr double kIntegral = 20 + 10 + 18.75 + 3.75 + 10 + 20;

void exact() {
  Grid map(3, 2);
  map(0, 0) = 1;
  map(1, 0) = -2;
  map(2, 0) = 0;
  map(0, 1) = 0.37;
  map(1, 1) = -0.011;
  map(2, 1) = 12.5;
  Movement tilt;
  tilt.rate = -0.3;
  tilt.map = map;
  tilt.time = sevenPoints();
  Movement rise;            // without map and curve
  rise.rate = 0.05;
  VerticalMotion motion;
  std::string error;
  check::isTrue("motion is made",
                VerticalMotion::make(3, 2, {tilt, rise}, motion, error));
  Grid even(3, 2, arma::fill::zeros);
  even(1, 1) = 0.7;
  check::isTrue("even rate is taken", motion.setEvenRate(even, error));

  const auto wanted = [&](arma::uword i) {
    return -0.3 * map[i] * kIntegral + 60 * (0.05 + even[i]);
  };
  const Grid whole = motion.moved(0, 60);
  double worst = 0, node_difference = 0;
  for (arma::uword i = 0; i < map.n_elem; ++i) {
    worst = std::max(worst, std::abs(whole[i] / wanted(i) - 1));
    node_difference = std::max(node_difference, std::abs(
      whole[i] - motion.moved(static_cast<long>(i), 0, 60)));
  }
  check::atMost("one step against the integral, relative", worst, 1e-12);
  check::atMost("one node against the grid, m", node_difference, 1e-12);

  // Equal steps, and steps with random ends
  check::Random random(7);
  worst = 0;
  for (const int steps : {2, 7, 60, 1000, 100000}) {
    for (const bool equal : {true, false}) {
      std::vector<double> times{0, 60};
      for (int i = 1; i < steps; ++i) {
        times.push_back(equal ? 60.0 * i / steps : random.from(0, 60));
      }
      sortUnique(times);
      // The sum of very many steps loses digits by itself, so what each
      // addition loses is kept and added at the end
      Grid sum(3, 2, arma::fill::zeros), lost(3, 2, arma::fill::zeros);
      for (std::size_t i = 0; i + 1 < times.size(); ++i) {
        const Grid moved = motion.moved(times[i], times[i + 1]);
        for (arma::uword n = 0; n < sum.n_elem; ++n) {
          const double next = sum[n] + moved[n];
          const double part = next - sum[n];
          lost[n] += (sum[n] - (next - part)) + (moved[n] - part);
          sum[n] = next;
        }
        if (steps <= 1000) lost.zeros();     // a run of usual length
      }
      sum += lost;
      for (arma::uword i = 0; i < map.n_elem; ++i) {
        worst = std::max(worst, std::abs(sum[i] / wanted(i) - 1));
      }
    }
  }
  check::atMost("2 to 100000 steps, relative", worst, 1e-12);

  const std::vector<double> bends = motion.bends(5, 50);
  check::isTrue("times at which the rate changes its slope",
                bends == std::vector<double>({10, 20, 35}));
}

void refusals() {
  VerticalMotion motion;
  std::string error;
  Movement m;
  m.rate = std::nan("");
  check::isTrue("rate that is not finite is refused",
                !VerticalMotion::make(2, 2, {m}, motion, error));
  check::contains("message", error, "factor");
  m.rate = 1;
  m.map = Grid(3, 2, arma::fill::ones);
  check::isTrue("map of another size is refused",
                !VerticalMotion::make(2, 2, {m}, motion, error));
  check::contains("message", error, "3 x 2");
  m.map = Grid(2, 2, arma::fill::ones);
  m.map(0, 1) = std::nan("");
  check::isTrue("map that is not finite is refused",
                !VerticalMotion::make(2, 2, {m}, motion, error));
  check::contains("message", error, "not finite");
}

} // namespace

int main(int count, char** arguments) {
  return check::runCase(count, arguments,
                        {{"exact", exact}, {"refusals", refusals}});
}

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
    Tests of the diffusivity of slope dispersion and of its settings

    Usage: test_slope_dispersion <values | settings>. The expected values
    are worked out by hand from the law.
\*---------------------------------------------------------------------------*/

#include <cmath>
#include <cstdio>
#include <string>
#include <vector>

#include "processes/slope_dispersion.h"
#include "diffusion_test_support.h"

using namespace stdsa;
using test::Checks;

namespace {

bool near(double a, double b) {
  return std::fabs(a - b) <= 1.0e-12 * std::max(1.0, std::fabs(b));
}

int testValues() {
  Checks check;
  // Three nodes in a row, two classes
  Grid top(3, 1);
  top(0, 0) = -100.0;  // below the first point of the curve
  top(1, 0) = 5.0;     // between points
  top(2, 0) = 80.0;    // beyond the last point
  std::vector<SlopeDispersionGroup> groups(2);
  groups[0].diffusivity = {100.0, 300.0};
  groups[0].level_curve = {{-50.0, 0.5}, {0.0, 1.0}, {20.0, 3.0}};
  groups[0].time_curve = {{0.0, 1.0}, {10.0, 2.0}};
  groups[1].diffusivity = {40.0};  // one value for both classes
  groups[1].map.set_size(3, 1);
  groups[1].map(0, 0) = 0.0;
  groups[1].map(1, 0) = 1.0;
  groups[1].map(2, 0) = 2.5;
  const Curve sea = {{0.0, 0.0}, {10.0, -10.0}};
  std::string error;
  check(checkSlopeDispersion(groups, 2, 3, 1, error),
        "valid groups refused: " + error);

  // Time 5: sea level -5, time factor 1.5. Heights above sea: -95, 10, 85.
  // Level factors: 0.5 (constant beyond the first point), 1 + 2 * 10/20 = 2,
  // 3 (constant beyond the last point).
  double d[6];
  slopeDiffusivity(groups, sea, 5.0, top, 2, d);
  const double expected[6] = {
    100.0 * 0.5 * 1.5 + 0.0,  300.0 * 0.5 * 1.5 + 0.0,
    100.0 * 2.0 * 1.5 + 40.0, 300.0 * 2.0 * 1.5 + 40.0,
    100.0 * 3.0 * 1.5 + 100.0, 300.0 * 3.0 * 1.5 + 100.0};
  for (int i = 0; i < 6; ++i) {
    check(near(d[i], expected[i]),
          "value " + std::to_string(i) + ": " + std::to_string(d[i]) +
            " instead of " + std::to_string(expected[i]));
  }

  // No groups: no dispersion. No curves and maps: the diffusivity itself.
  slopeDiffusivity({}, sea, 5.0, top, 2, d);
  for (int i = 0; i < 6; ++i) check(d[i] == 0.0, "no groups gives 0");
  std::vector<SlopeDispersionGroup> plain(1);
  plain[0].diffusivity = {7.0, 9.0};
  slopeDiffusivity(plain, {}, 3.0, top, 2, d);
  for (int i = 0; i < 3; ++i) {
    check(d[2 * i] == 7.0 && d[2 * i + 1] == 9.0, "missing curves are 1");
  }
  // A step in a curve: two points at the same x, the later one counts
  std::vector<SlopeDispersionGroup> step(1);
  step[0].diffusivity = {1.0};
  step[0].level_curve = {{0.0, 1.0}, {10.0, 1.0}, {10.0, 4.0}, {20.0, 4.0}};
  Grid at(3, 1);
  at(0, 0) = 5.0;
  at(1, 0) = 10.0;
  at(2, 0) = 15.0;
  slopeDiffusivity(step, {}, 0.0, at, 1, d);
  check(d[0] == 1.0 && d[1] == 4.0 && d[2] == 4.0, "step in a curve");
  return check.result();
}

/// Expects the groups to be refused with a message that contains `part`
void refused(Checks& check, const std::vector<SlopeDispersionGroup>& groups,
             int classes, const std::string& part) {
  std::string error;
  const bool ok = checkSlopeDispersion(groups, classes, 3, 2, error);
  std::printf("refused: %s\n", error.c_str());
  check(!ok, "not refused: " + part);
  check(error.find(part) != std::string::npos,
        "message \"" + error + "\" does not contain \"" + part + "\"");
}

int testSettings() {
  Checks check;
  SlopeDispersionGroup good;
  good.diffusivity = {2000.0, 5000.0, 20000.0};
  good.level_curve = {{-200, 0.1}, {-10, 1}, {0, 1}, {20, 0.5}};
  good.time_curve = {{0, 1}, {100, 0.5}};
  good.map = Grid(3, 2, arma::fill::ones);
  std::string error;
  check(checkSlopeDispersion({good}, 3, 3, 2, error), "good group refused");
  SlopeDispersionGroup one = good;
  one.diffusivity = {10.0};
  check(checkSlopeDispersion({good, one}, 3, 3, 2, error),
        "one value for all classes refused");

  // Wrong lengths
  SlopeDispersionGroup g = good;
  g.diffusivity = {1.0, 2.0};
  refused(check, {good, g}, 3, "dispersion group 2: `diffusivity` has 2");
  g.diffusivity = {};
  refused(check, {g}, 3, "dispersion group 1: `diffusivity` has 0");
  g = good;
  g.map = Grid(2, 3, arma::fill::ones);
  refused(check, {g}, 3, "dispersion group 1: `map` has 2 x 3");
  // Negative values
  g = good;
  g.diffusivity[1] = -1.0;
  refused(check, {g}, 3, "dispersion group 1: `diffusivity` must be at "
                         "least 0");
  g = good;
  g.diffusivity[0] = NAN;
  refused(check, {g}, 3, "`diffusivity` must be at least 0");
  g = good;
  g.level_curve[2].y = -0.5;
  refused(check, {g}, 3, "dispersion group 1: `level_curve` must have "
                         "values of at least 0");
  g = good;
  g.time_curve[0].y = -1.0;
  refused(check, {g}, 3, "dispersion group 1: `time_curve` must have "
                         "values of at least 0");
  g = good;
  g.map(1, 1) = -2.0;
  refused(check, {g}, 3, "dispersion group 1: `map` must have values of "
                         "at least 0");
  g = good;
  g.level_curve[1].x = -300.0;
  refused(check, {g}, 3, "`level_curve` must have rising, finite heights");

  // The old key
  const std::string factor = slopeFactorRefused(1);
  std::printf("refused: %s\n", factor.c_str());
  check(factor ==
          "dispersion group 1: `factor` is no longer used; give "
          "`diffusivity` in m\u00b2/ka for each grain class "
          "(FILE_FORMATS.md, section 4)",
        "message for `factor`: " + factor);
  return check.result();
}

} // namespace

int main(int argc, char** argv) {
  const std::string name = argc > 1 ? argv[1] : "";
  if (name == "values") return testValues();
  if (name == "settings") return testSettings();
  std::printf("usage: test_slope_dispersion <values | settings>\n");
  return 2;
}

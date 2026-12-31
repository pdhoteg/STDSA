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

\*---------------------------------------------------------------------------*/

#include <cmath>
#include <limits>

#include "model/run_start.h"
#include "tests/unit/check.h"

using namespace stdsa;

namespace {

/// Settings of a start from a surface with three grain classes
ModelInput input() {
  ModelInput in;
  in.top = Grid(4, 3, arma::fill::value(-5.0));
  in.top(2, 1) = 7;
  in.time = 3;
  in.sealevel = 1;
  in.sed_diameters = Vec{1, 0.2, 0.02};
  return in;
}

Grid number(double value) { return Grid(1, 1, arma::fill::value(value)); }

std::vector<std::string> faultsOf(ModelInput in) {
  std::vector<std::string> faults, remarks;
  checkStartInput(in, faults, remarks);
  return faults;
}
bool says(const std::vector<std::string>& texts, const std::string& word) {
  for (const std::string& text : texts)
    if (text.find(word) != std::string::npos) return true;
  return false;
}

/// Rock fractions under a surface
std::vector<double> rockOf(ModelInput in, long node) {
  std::vector<std::string> faults, remarks;
  checkStartInput(in, faults, remarks);
  for (const std::string& fault : faults) CHECK_THAT(false, fault);
  RunStart start;
  std::string error;
  CHECK_THAT(startFromSurface(in, GrainSources(), start, error), error);
  CHECK(start.time == 3 && start.sealevel == 1);
  CHECK(start.top(2, 1) == 7 && start.top(0, 0) == -5);
  CHECK(start.strata.layers() == 0 && start.layersBefore() == 0);
  const double* rock = start.strata.rock(node);
  return std::vector<double>(rock, rock + start.strata.types());
}

bool close(const std::vector<double>& a, const std::vector<double>& b) {
  if (a.size() != b.size()) return false;
  double sum = 0;
  for (std::size_t k = 0; k < a.size(); ++k) {
    if (std::fabs(a[k] - b[k]) > 1e-15) return false;
    sum += a[k];
  }
  return std::fabs(sum - 1) < 1e-15;
}

void fromSurface() {
  // No fractions: equal parts. Numbers; sums that are not 1; maps
  ModelInput in = input();
  CHECK(close(rockOf(in, 0), {1 / 3.0, 1 / 3.0, 1 / 3.0}));
  in.base_fractions = {number(0.2), number(0.3), number(0.5)};
  CHECK(close(rockOf(in, 5), {0.2, 0.3, 0.5}));
  in.base_fractions = {number(2), number(1), number(1)};
  CHECK(close(rockOf(in, 5), {0.5, 0.25, 0.25}));
  Grid map(4, 3, arma::fill::value(1.0));
  map(1, 2) = 6;
  in.base_fractions = {map, number(1), number(2)};
  CHECK(close(rockOf(in, 0), {0.25, 0.25, 0.5}));
  CHECK(close(rockOf(in, 1 + 2 * 4), {6 / 9.0, 1 / 9.0, 2 / 9.0}));

  // Two sources of each class: the rock belongs to one of them
  std::vector<std::string> faults, remarks;
  checkStartInput(in, faults, remarks);
  GrainSources sources;
  sources.count = 2;
  sources.basement = 1;
  RunStart start;
  std::string error;
  CHECK(startFromSurface(in, sources, start, error));
  const double* rock = start.strata.rock(0);
  CHECK(close({rock, rock + 6}, {0, 0.25, 0, 0.25, 0, 0.5}));

  // A grain diameter is there for each class
  in = input();
  in.sed_diameters.reset();
  checkStartInput(in, faults, remarks);
  CHECK(in.sed_diameters.n_elem == 1);

  // Wrong sizes and values, all told
  in = input();
  in.base_fractions = {number(0.2), Grid(3, 3, arma::fill::ones), number(1)};
  CHECK(!faultsOf(in).empty());
  in.base_fractions = {number(0.2), number(0.8)};
  CHECK(!faultsOf(in).empty());
  in.base_fractions = {number(-0.2), number(0.8), number(0.4)};
  CHECK(!faultsOf(in).empty());
  Grid holed(4, 3, arma::fill::ones);
  holed(3, 1) = 0;                       // nothing at this node
  in.base_fractions = {holed, number(0), number(0)};
  CHECK(!startFromSurface(in, GrainSources(), start, error));
  CHECK(error.find("(3, 1)") != std::string::npos);
  map(1, 1) = std::numeric_limits<double>::quiet_NaN();
  in.base_fractions = {map, number(1), number(2)};
  CHECK(!faultsOf(in).empty());
  in = input();
  in.sed_diameters = Vec{1, 0, 0.02};
  in.top(0, 2) = std::numeric_limits<double>::infinity();
  in.cellside = 0;
  const std::vector<std::string> several = faultsOf(in);
  for (const std::string& text : several) std::printf("%s\n", text.c_str());
  CHECK(several.size() >= 3);
  CHECK(says(several, "cellside") && says(several, "diameter"));
}

/// Loose layers under the surface of the settings
void looseLayers() {
  ModelInput in = input();
  in.base_fractions = {number(1), number(0), number(0)};
  Grid thin(4, 3, arma::fill::value(2.0));
  thin(1, 1) = 0;                        // the upper layer is missing here
  thin(3, 0) = 0.04;                     // and thinner than the active layer
  StartLayerInput upper, lower;
  upper.thickness = thin;
  upper.fractions = {number(0), number(1), number(3)};
  lower.thickness = number(5);
  lower.fractions = {number(0.5), number(0.5), number(0)};
  in.start_layers = {upper, lower};
  CHECK(faultsOf(in).empty());
  RunStart start;
  std::string error;
  CHECK_THAT(startFromSurface(in, GrainSources(), start, error), error);
  CHECK(start.layersBefore() == 2 && start.strata.layers() == 2);
  CHECK(start.top(2, 1) == 7 && start.top(0, 0) == -5);
  CHECK(start.surfaces.size() == 3);
  CHECK(start.surfaces[0](2, 1) == 0 && start.surfaces[1](2, 1) == 5);
  test::atMost("loose layers and rock against the surface, m",
               startMisfit(start), 1e-14);
  double part[3];
  const long usual = 0, missing = 1 + 4, thinner = 3;
  start.strata.volumes(usual, 2, part);
  CHECK(part[0] == 0 && std::fabs(part[1] - 0.5) < 1e-15 &&
        std::fabs(part[2] - 1.5) < 1e-15);
  start.strata.volumes(usual, 1, part);
  CHECK(std::fabs(part[0] - 2.5) < 1e-15 && part[2] == 0);
  CHECK(start.strata.thickness(missing, 2) == 0);
  CHECK(std::fabs(start.strata.thickness(missing, 1) - 5) < 1e-15);
  // The bed shows the upper layer; the lower one where that is missing; a
  // mixture of both where it is thinner than the active layer
  start.strata.surface(usual, part);
  CHECK(close({part[0], part[1], part[2]}, {0, 0.25, 0.75}));
  start.strata.surface(missing, part);
  CHECK(close({part[0], part[1], part[2]}, {0.5, 0.5, 0}));
  CHECK(start.layers[2].fractions[0](1, 1) == part[0]);
  start.strata.surface(thinner, part);
  CHECK(std::fabs(part[0] - 0.3) < 1e-12 && std::fabs(part[2] - 0.3) < 1e-12);

  // The motion of the crust lifts the layers with the surface
  in.tectonics = Grid(4, 3, arma::fill::value(10.0));
  CHECK_THAT(startFromSurface(in, GrainSources(), start, error), error);
  CHECK(start.top(0, 0) == 5 && start.surfaces[2](0, 0) == -5);

  // Two sources of each class: the layers belong to that of the rock
  GrainSources sources;
  sources.count = 2;
  sources.basement = 1;
  CHECK_THAT(startFromSurface(in, sources, start, error), error);
  double types[6];
  start.strata.volumes(usual, 2, types);
  CHECK(types[2] == 0 && std::fabs(types[3] - 0.5) < 1e-15 &&
        types[4] == 0 && std::fabs(types[5] - 1.5) < 1e-15);

  // Wrong settings
  const auto wrong = [&](const std::string& word, ModelInput bad) {
    CHECK_THAT(says(faultsOf(bad), word), "refused: " + word);
  };
  ModelInput bad = in;
  bad.start_layers[1].thickness = number(-1);
  wrong("[[start_layer]] 2: thickness must be 0 or more", bad);
  bad = in;
  bad.start_layers[0].thickness = Grid(2, 2, arma::fill::ones);
  wrong("[[start_layer]] 1: thickness is a map of 2 x 2", bad);
  bad = in;
  bad.start_layers[0].fractions.pop_back();
  wrong("[[start_layer]] 1: 2 fractions for 3 sediments", bad);
  bad = in;
  bad.start_layers[0].fractions = {number(0), number(0), number(0)};
  CHECK(!startFromSurface(bad, GrainSources(), start, error));
  CHECK_THAT(error.find("no sediment") != std::string::npos, error);
}

/// An earlier result with one node per case
ResultSteps earlier() {
  ResultSteps r;
  r.diameters = Vec{1, 0.1};
  r.nx = 3;
  r.ny = 1;
  r.time = {0, 1, 2, 3};
  r.sealevel = {0, 1, 2, 3};
  const double heights[4][3] = {
      {0, 0, 0}, {2, 1, -1}, {5, 0.5, 0.5}, {4, 1.5, -3}};
  for (int j = 0; j < 4; ++j) {
    Grid z(3, 1);
    for (int i = 0; i < 3; ++i) z[i] = heights[j][i];
    r.surface.push_back(z);
    Grid part(3, 1, arma::fill::value(0.25 * j));
    r.maps.push_back({{"SED1", part}, {"SED2", 1 - part}});
  }
  r.names = {"SED1", "SED2"};
  return r;
}

void fromResult() {
  RunStart start;
  std::string error;
  const ResultSteps result = earlier();
  CHECK_THAT(startFromResult(result, 0.1, GrainSources(), start, error),
             error);
  CHECK(start.layersBefore() == 3 && start.strata.layers() == 3);
  CHECK(start.time == 3 && start.sealevel == 3);
  test::atMost("last surface against rock and layers, m", startMisfit(start),
               1e-9);
  const double thick[3][4] = {{0, 2, 2, 0}, {0, 0.5, 0, 1}, {3, 0, 0, 0}};
  for (int n = 0; n < 3; ++n) {
    CHECK(std::fabs(start.strata.rockLost(n) - thick[n][0]) < 1e-14);
    for (int j = 1; j <= 3; ++j)
      CHECK(std::fabs(start.strata.thickness(n, j) - thick[n][j]) < 1e-14);
  }
  double part[2];
  start.strata.volumes(1, 3, part);
  CHECK(std::fabs(part[0] - 0.75) < 1e-14 && std::fabs(part[1] - 0.25) <
        1e-14);

  // Compaction since the surfaces were written lowers them
  ResultSteps lowered = result;
  for (int j = 0; j < 4; ++j)
    lowered.shift.push_back(Grid(3, 1, arma::fill::value(j == 1 ? 0.5 : 0)));
  CHECK_THAT(startFromResult(lowered, 0.1, GrainSources(), start, error),
             error);
  CHECK(std::fabs(start.strata.thickness(0, 1) - 1.5) < 1e-14);
  CHECK(std::fabs(start.strata.thickness(0, 2) - 2.5) < 1e-14);

  // The composition comes from where the faults have brought it from
  ResultSteps carried = result;
  carried.maps[2]["SED1"](0) = 1;
  carried.maps[2]["SED2"](0) = 0;
  for (int j = 0; j < 4; ++j) {
    carried.dx.push_back(Grid(3, 1, arma::fill::value(j == 2 ? 80. : 0.)));
    carried.dy.push_back(Grid(3, 1, arma::fill::zeros));
  }
  CHECK_THAT(startFromResult(carried, 0.1, GrainSources(), start, error),
             error);
  CHECK(start.layers[2].fractions[0](1) == 1);
  CHECK(start.layers[2].fractions[0](2) == 0.5);

  // Results that are not whole
  const auto refused = [&](const std::string& what, ResultSteps wrong) {
    std::string text;
    const bool good = checkResultSteps(wrong, text) &&
                      startFromResult(wrong, 0.1, GrainSources(), start,
                                      text);
    CHECK_THAT(!good && !text.empty(), "refused: " + what);
    std::printf("%s: %s\n", what.c_str(), text.c_str());
  };
  ResultSteps wrong = result;
  wrong.time[2] = 0.5;
  refused("time that goes back", wrong);
  wrong = result;
  wrong.maps[2].erase("SED2");
  refused("no composition", wrong);
  wrong = result;
  wrong.diameters = Vec{1};
  refused("one diameter for two classes", wrong);
  wrong = result;
  wrong.surface[1] = Grid(2, 1, arma::fill::zeros);
  refused("another size", wrong);
  wrong = result;
  wrong.surface[1](1) = std::numeric_limits<double>::quiet_NaN();
  refused("not a number", wrong);
}

} // namespace

int main() {
  fromSurface();
  looseLayers();
  fromResult();
  return test::result();
}

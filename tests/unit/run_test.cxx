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

#include "tests/unit/small_run.h"

using namespace stdsa;

namespace {

/// The blocks of the result: names and their order, the maps of the start,
/// the surface without the motion of the crust
void contents(const test::Folder& folder) {
  const test::RunOutput run = test::runText(
      folder, "all", "output_bits = 64\n" +
                         test::everythingAt(folder, "all", 6, 2));
  CHECK_THAT(run.ok, run.log);
  const ResultSteps result = test::resultOf(folder.file("all.gridb"));
  CHECK(result.time.size() == 7);
  CHECK(result.time.front() == -4 && result.time.back() == -4 + 6 * 0.5);
  const std::vector<std::string> order = {
      "SED1", "SED2", "SED3", "SED4", "SED5", "WAVE_ERG_MAP",
      "WAVE_ERGVX_MAP", "WAVE_ERGVY_MAP", "WAVE_HEIGHT_MAP",
      "WAVE_ORBITAL_MAP", "WAVE_CUR_VX_MAP", "WAVE_CUR_VY_MAP",
      "SFLOW_DISCHARGE_MAP", "SFLOW_DEPTH_MAP", "TURBIDITY_MAP",
      "PELAGIC_MAP", "SLOPE_FAILURE_MAP", "EXPOSURE_MAP", "KARST_MAP",
      "CEMENT_MAP", "EVENT_SPEED_MAP", "EVENT_THICKNESS_MAP",
      "TIDE_VELOCITY_MAP", "TOC_MAP", "OXYGEN_MAP", "BEDROCK_UNIT_MAP",
      "FACIES", "ACCOMMODATION", "A_TO_S", "SYSTEMS_TRACT", "TECTONICS",
      "FAULT_THROW", "FLEX_DEFLECTION", "THERMAL_SUBS", "EROSION",
      "EXHUMATION"};
  CHECK(result.names.size() >= order.size());
  for (std::size_t i = 0; i < order.size() && i < result.names.size(); ++i)
    CHECK_THAT(result.names[i] == order[i],
               "map " + std::to_string(i) + " is " + result.names[i] +
                   ", not " + order[i]);
  for (const std::string& name : order) {
    for (std::size_t k = 0; k < result.maps.size(); ++k)
      CHECK_THAT(result.maps[k].count(name) == 1,
                 name + " in step " + std::to_string(k));
    if (name.compare(0, 3, "SED") == 0 || !result.maps[0].count(name))
      continue;
    const Grid& first = result.maps[0].at(name);
    const double wanted = name == "OXYGEN_MAP" ? 1 : 0;
    CHECK_THAT(first.min() == wanted && first.max() == wanted,
               name + " in the start of the run");
  }
  // Fractions of each step add up to 1, exhumation adds up erosion
  Grid eroded(30, 12, arma::fill::zeros);
  double worst = 0, exhumed = 0;
  for (std::size_t k = 0; k < result.maps.size(); ++k) {
    Grid sum(30, 12, arma::fill::zeros);
    for (int s = 1; s <= 5; ++s)
      sum += result.maps[k].at("SED" + std::to_string(s));
    worst = std::max(worst, test::greatestDifference(
                                sum, Grid(30, 12, arma::fill::ones)));
    CHECK(result.maps[k].at("EROSION").min() >= 0);
    // With lateral motion the map goes with the columns, so the sum over
    // the grid is only near
    eroded += result.maps[k].at("EROSION");
    exhumed = arma::accu(result.maps[k].at("EXHUMATION"));
  }
  test::atMost("sum of the fractions against 1", worst, 1e-12);
  CHECK(exhumed > 0.5 * arma::accu(eroded) &&
        exhumed < 1.5 * arma::accu(eroded));
}

/// The motion of the crust stands in TECTONICS, not in the surface
void crustAndSea(const test::Folder& folder) {
  const test::RunOutput run = test::runText(
      folder, "crust",
      "output_bits = 64\n[grid]\ncellside = 100\nnx = 6\nny = 4\n"
      "[bathymetry]\nplane = {z0 = -10, slope_x = 0, slope_y = 0}\n"
      "[time]\nstep_duration = 0.5\nstep_count = 8\nrounds = 3\n"
      "sealevel_curve = [[0, 0], [1, 2], [2, 0]]\n"
      "[[tectonics]]\nfactor = -0.5\nmap = " + test::evenMap(6, 4, "1") +
          "\n");
  CHECK_THAT(run.ok, run.log);
  const ResultSteps r = test::resultOf(folder.file("crust.gridb"));
  double motion = 0;
  for (std::size_t k = 0; k < r.time.size(); ++k) {
    motion = std::max(motion, std::fabs(r.maps[k].at("TECTONICS")(3, 2) +
                                        0.5 * r.time[k]));
    CHECK(std::fabs(r.surface[k](3, 2) + 10) < 1e-12);
  }
  test::atMost("motion of the crust, m", motion, 1e-12);
  CHECK(r.sealevel[1] == 1 && r.sealevel[2] == 2 && r.sealevel[8] == 0);
}

/// Sources of the grains change nothing in the run
void provenance(const test::Folder& folder) {
  std::string text = test::filledIn(folder, "with", test::theOthers(5, 1));
  const test::RunOutput with = test::runText(folder, "with",
                                             "output_bits = 64\n" + text);
  CHECK_THAT(with.ok, with.log);
  const std::size_t from = text.find("[provenance]");
  text.erase(from, text.find("[[dispersion]]") - from);
  const test::RunOutput without = test::runText(folder, "without",
                                                "output_bits = 64\n" + text);
  CHECK_THAT(without.ok, without.log);
  const ResultSteps a = test::resultOf(folder.file("with.gridb"));
  const ResultSteps b = test::resultOf(folder.file("without.gridb"));
  double surface = 0, parts = 0;
  for (std::size_t k = 0; k < a.time.size(); ++k) {
    surface = std::max(surface,
                       test::greatestDifference(a.surface[k], b.surface[k]));
    Grid sum(30, 12, arma::fill::zeros);
    for (const char* name : {"PROV_BEDROCK", "PROV_NORTH", "PROV_SOUTH",
                             "PROV_REEF"})
      sum += a.maps[k].at(name);
    parts = std::max(parts, test::greatestDifference(
                                sum, Grid(30, 12, arma::fill::ones)));
  }
  test::atMost("surface with and without sources, m", surface, 1e-6);
  test::atMost("sum of the sources against 1", parts, 1e-12);
  CHECK(with.says("Deposit from each source"));
}

const char* const kSmall =
    "[grid]\ncellside = 100\nnx = 12\nny = 6\n"
    "[bathymetry]\nplane = {z0 = 5, slope_x = -0.02, slope_y = 0}\n"
    "[sediments]\ndiameters = [0.5, 0.02]\n"
    "[time]\nstep_duration = 1\nstep_count = 3\nsealevel = 0\n"
    "[[dispersion]]\ndiffusivity = 50\n";

/// Exports, measures and the command come after a whole run, and only then
void afterTheRun(const test::Folder& folder) {
  const std::string touched = folder.file("done");
  const std::string after = "export = [\"" + folder.file("x.csv") +
                            "\"]\npostprocess = \"touch '" + touched +
                            "'\"\n";
  const test::RunOutput run =
      test::runText(folder, "small", after + kSmall);
  CHECK_THAT(run.ok, run.log);
  CHECK(std::filesystem::exists(touched));
  CHECK(std::filesystem::exists(folder.file("x.csv")));

  // A command that fails is an error, and the result is whole
  const test::RunOutput bad = test::runText(
      folder, "bad", std::string("postprocess = \"exit 3\"\n") + kSmall);
  CHECK(bad.started && !bad.ok);
  CHECK(test::resultOf(folder.file("bad.gridb")).time.size() == 4);

  // Many increments that round do not stop a sound run of waves
  const test::RunOutput waves = test::runText(
      folder, "waves",
      "[grid]\ncellside = 100\nnx = 40\nny = 16\n"
      "[bathymetry]\nplane = {z0 = 4, slope_x = -0.01, slope_y = 0}\n"
      "[sediments]\ndiameters = [0.5, 0.2, 0.02]\n"
      "[time]\nstep_duration = 1\nstep_count = 6\nrounds = 2\n"
      "sealevel = 0\n[[wave]]\nsources = [[90, 1.5, 7, 0.3], [60, 1, "
      "6, 0.2]]\n[stability]\non_limit = \"stop\"\n");
  CHECK_THAT(waves.ok, waves.log);
  CHECK(!waves.says("WARNING: volume balance"));
}

/// More rounds bring two processes that share the ground closer together
void rounds(const test::Folder& folder) {
  std::vector<Grid> end;
  for (const int n : {1, 2, 4, 16}) {
    const test::RunOutput run = test::runText(
        folder, "rounds",
        "output_bits = 64\n[grid]\ncellside = 100\nnx = 30\nny = 4\n"
        "[bathymetry]\nplane = {z0 = -2, slope_x = -0.01, slope_y = 0}\n"
        "[time]\nstep_duration = 4\nstep_count = 1\nsealevel = 0\nrounds = " +
            std::to_string(n) +
            "\n[[dispersion]]\ndiffusivity = 300\n"
            "[stability]\nheight_tolerance = 1e-6\n"
            "[[growth]]\nfactor = 0.4\nsed_id = 1\n"
            "level_curve = [[-14, 0], [-8, 1], [-4, 0.2], [0, 1]]\n");
    CHECK_THAT(run.ok, run.log);
    end.push_back(test::resultOf(folder.file("rounds.gridb")).surface.back());
  }
  double before = 0;
  for (int i = 0; i < 3; ++i) {
    const double off = test::greatestDifference(end[i], end[3]);
    std::printf("%d round(s): %.3g m from 16 rounds\n", 1 << i, off);
    if (i > 0) CHECK(off < before / 2);
    before = off;
  }
}

} // namespace

int main() {
  test::Folder folder;
  contents(folder);
  crustAndSea(folder);
  provenance(folder);
  afterTheRun(folder);
  rounds(folder);
  return test::result();
}

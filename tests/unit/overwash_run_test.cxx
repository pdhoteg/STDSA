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
    Overwash in whole runs: settings, log, map, volumes and restart
\*---------------------------------------------------------------------------*/
#include "tests/unit/small_run.h"

namespace {

/// A bar 150 m wide before a lagoon 3 m deep, on cells of 50 m, and a sea
/// that rises by 3 mm a year. A third of the deposits is mud
std::string barrier(const test::Folder& folder, const std::string& table,
                    int steps = 10, double cellside = 50,
                    double duration = 0.02) {
  const int nx = static_cast<int>(4000 / cellside);
  const int ny = static_cast<int>(1500 / cellside);
  const std::string bed = folder.file("bar.grid");
  std::ostringstream text;
  text << "NX = " << nx << "\nNY = " << ny << "\nCELLSIDE = " << cellside
       << "\nBATHYMETRY =\n";
  for (int iy = 0; iy < ny; ++iy)
    for (int ix = 0; ix < nx; ++ix) {
      const double seaward = ix * cellside - 1610;
      double height = 0;
      if (seaward > 0)
        height = std::max(-0.1 * std::pow(seaward, 2.0 / 3.0), -15.0);
      else if (seaward < -1150)
        height = 5;
      else if (seaward < -150)
        height = -3;
      text << height << (ix + 1 < nx ? " " : "\n");
    }
  test::writeBytes(bed, text.str());
  std::ostringstream run;
  run << "output_bits = 64\n[bathymetry]\nfile = \"" << bed << "\"\n"
      << "[grid]\ncellside = " << cellside << "\n"
      << "[sediments]\ndiameters = [0.25, 0.02]\n"
         "base_fractions = [0.67, 0.33]\n"
         "[time]\nstart = 0\nstep_duration = " << duration
      << "\nstep_count = " << steps
      << "\nsealevel_curve = [[0, 0], [1, 3]]\n"
         "[[wave]]\nsources = [[70, 1.5, 9, 0.05], [110, 1.5, 9, 0.05]]\n"
      << table;
  return run.str();
}

const std::string kDrift = "[longshore_drift]\n";

double sumOf(const stdsa::Grid& map) { return arma::accu(map); }

/// The map, the log and the volumes, with and without the table
void washes(const test::Folder& folder) {
  const test::RunOutput run =
      test::runText(folder, "with", barrier(folder, kDrift + "[overwash]\n"));
  CHECK_THAT(run.ok, run.log);
  CHECK(run.says("Overwash: bars narrower than 200 m, built up to 2 m above "
                 "the sea, at most 5 m3 per m of coast and year"));
  CHECK(!run.says("WARNING"));
  const test::BalanceLine line = test::balanceOf(run, "waves");
  std::printf("volume error of the waves %.3g m3, part %.3g\n",
              line.difference, line.relative);
  CHECK(line.found && line.checked && std::fabs(line.relative) < 1e-9);
  const std::string text = run.log.substr(run.log.rfind("Overwash:"));
  std::printf("%s", text.substr(0, text.find('\n') + 1).c_str());

  const stdsa::ResultSteps result = test::resultOf(folder.file("with.gridb"));
  double washed = 0;
  for (const auto& maps : result.maps)
    if (maps.count("OVERWASH_MAP")) washed += sumOf(maps.at("OVERWASH_MAP"));
  washed *= 50 * 50;
  const double told = std::stod(text.substr(text.find(' ')));
  std::printf("the maps hold %.1f m3, the log says %.0f m3\n", washed, told);
  CHECK(washed > 0);
  CHECK(std::fabs(washed - told) < 1);

  // Without the table nothing of it is seen, and the bar gets no sand
  const test::RunOutput off =
      test::runText(folder, "without", barrier(folder, kDrift));
  CHECK_THAT(off.ok, off.log);
  CHECK(!off.says("Overwash"));
  const stdsa::ResultSteps bare =
      test::resultOf(folder.file("without.gridb"));
  CHECK(bare.maps.back().count("OVERWASH_MAP") == 0);
}

/// A run in one go, and the same from a checkpoint in the middle
void restarts(const test::Folder& folder) {
  const std::string text = barrier(folder, kDrift + "[overwash]\n") +
                           "[checkpoint]\nevery = 1\nkeep = \"all\"\n";
  const test::RunOutput whole = test::runText(folder, "whole", text);
  CHECK_THAT(whole.ok, whole.log);
  const std::string wanted = test::readBytes(folder.file("whole.gridb"));
  const test::RunOutput again = test::runFile(
      folder.file("whole.toml"), {}, folder.file("whole_4.ckpt"));
  CHECK_THAT(again.ok, again.log);
  CHECK_THAT(test::readBytes(folder.file("whole.gridb")) == wanted,
             "the result after a restart");
  CHECK_THAT(again.endTables() == whole.endTables(),
             "the log after a restart");
}

/// Settings that are read, that are refused, and that give a warning
void settings(const test::Folder& folder) {
  const test::RunOutput own = test::runText(
      folder, "own",
      barrier(folder, kDrift + "[overwash]\nwidth = 250\ncrest_height = 1.5\n"
                               "rate = 3\n", 1));
  CHECK_THAT(own.ok, own.log);
  CHECK(own.says("bars narrower than 250 m, built up to 1.5 m above the sea, "
                 "at most 3 m3"));

  const auto refused = [&](const std::string& table, const std::string& word) {
    const test::RunOutput run =
        test::runText(folder, "refused", barrier(folder, table, 1));
    CHECK_THAT(!run.started && !run.ok && run.says("ERROR: ") &&
                   run.says(word), table + "\n" + run.log);
    const std::size_t at = run.log.find("ERROR");
    if (at != std::string::npos)
      std::printf("%s\n", run.log.substr(at, run.log.find('\n', at) - at)
                              .substr(0, 150).c_str());
  };
  refused("[overwash]\n", "[longshore_drift]");
  refused(kDrift + "[overwash]\nwidth = 0\n", "[overwash] width");
  refused(kDrift + "[overwash]\nrate = 0\n", "[overwash] rate");
  refused(kDrift + "[overwash]\ncrest_height = -1\n",
          "[overwash] crest_height");
  refused(kDrift + "[overwash]\nwidth = 40\n", "cells no wider");
  refused(kDrift + "[overwash]\nheight = 2\n", "height");

  const test::RunOutput wide = test::runText(
      folder, "wide",
      barrier(folder, kDrift + "[overwash]\nwidth = 90\n", 1));
  CHECK_THAT(wide.ok && wide.says("cells wider than half"), wide.log);
  const test::RunOutput slow = test::runText(
      folder, "slow", barrier(folder, kDrift + "[overwash]\n", 3, 50, 0.1));
  CHECK_THAT(slow.ok && slow.says("a sea that rises by up to 0.3 m in a "
                                  "step"), slow.log);
}

} // namespace

int main(int argc, char** argv) {
  const std::string part = argc > 1 ? argv[1] : "";
  const test::Folder folder;
  if (part == "washes") washes(folder);
  else if (part == "restarts") restarts(folder);
  else if (part == "settings") settings(folder);
  else CHECK_THAT(false, "no such case: " + part);
  return test::result();
}

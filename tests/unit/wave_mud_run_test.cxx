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
    Mud under waves in whole runs: settings, log, volumes, start layers and
    restart
\*---------------------------------------------------------------------------*/
#include "tests/unit/small_run.h"

namespace {

const int kSteps = 6;
const double kRain = 0.1;  // of mud, m in a step

/// A shelf of sand that dips to the east from land to 58 m of water, under a
/// rain of mud
std::string shelf(const std::string& table, int steps = kSteps) {
  return "output_bits = 64\n[grid]\ncellside = 200\nnx = 50\nny = 12\n"
         "[bathymetry]\nplane = {z0 = 3, slope_x = -0.0063, slope_y = 0}\n"
         "[sediments]\ndiameters = [0.25, 0.01]\nbase_fractions = [1, 0]\n"
         "[time]\nstart = 0\nstep_duration = 0.1\nstep_count = " +
         std::to_string(steps) +
         "\nsealevel_curve = [[0, 0], [10, 0]]\n"
         "[pelagic]\nrate = 1\ncomposition = [0, 1]\nfull_depth = 1\n"
         "[[wave]]\nsources = [[70, 1.5, 7, 0.2], [110, 1, 6, 0.4]]\n" +
         table;
}

/// Greatest rise of the bed (m) where the water is from `a` to `b` m deep
double rise(const stdsa::ResultSteps& r, double a, double b) {
  double most = 0;
  const stdsa::Grid& last = r.surface.back();
  for (arma::uword n = 0; n < last.n_elem; ++n)
    if (-last[n] > a && -last[n] < b)
      most = std::max(most, last[n] - r.surface.front()[n]);
  return most;
}

/// Where mud lies, the log and the volumes, with and without the table
void moves(const test::Folder& folder) {
  const test::RunOutput run =
      test::runText(folder, "with", shelf("[wave_mud]\n"));
  CHECK_THAT(run.ok, run.log);
  CHECK(run.says("Mud under waves: rests where waves of the mean height press"));
  CHECK(run.says("less than 0.08 Pa; firm mud holds up to 1 Pa"));
  const test::BalanceLine line = test::balanceOf(run, "waves");
  std::printf("volume error of the waves %.3g m3, part %.3g\n",
              line.difference, line.relative);
  CHECK(line.found && line.checked && std::fabs(line.relative) < 1e-9);
  const std::string text = run.log.substr(run.log.rfind("Mud under waves:"));
  std::printf("%s", text.substr(0, text.find('\n') + 1).c_str());

  // The rain falls after the waves, so the mud of at most the last step is
  // left in shallow water
  const stdsa::ResultSteps with = test::resultOf(folder.file("with.gridb"));
  const double shallow = rise(with, 8, 18), deep = rise(with, 30, 50);
  const test::RunOutput off = test::runText(folder, "without", shelf(""));
  CHECK_THAT(off.ok, off.log);
  CHECK(!off.says("Mud under waves"));
  const stdsa::ResultSteps bare =
      test::resultOf(folder.file("without.gridb"));
  std::printf("rise in 8 to 18 m of water %.3f m (without %.3f), in 30 to "
              "50 m %.3f m (without %.3f)\n", shallow, rise(bare, 8, 18),
              deep, rise(bare, 30, 50));
  CHECK(shallow < 1.01 * kRain);
  CHECK(rise(bare, 8, 18) > 0.9 * kSteps * kRain);
  CHECK(deep > 1.05 * rise(bare, 30, 50));
}

/// A run in one go, and the same from a checkpoint in the middle
void restarts(const test::Folder& folder) {
  const std::string text =
      shelf("[wave_mud]\n[checkpoint]\nevery = 1\nkeep = \"all\"\n");
  const test::RunOutput whole = test::runText(folder, "whole", text);
  CHECK_THAT(whole.ok, whole.log);
  const std::string wanted = test::readBytes(folder.file("whole.gridb"));
  const test::RunOutput again = test::runFile(
      folder.file("whole.toml"), {}, folder.file("whole_3.ckpt"));
  CHECK_THAT(again.ok, again.log);
  CHECK_THAT(test::readBytes(folder.file("whole.gridb")) == wanted,
             "the result after a restart");
  CHECK_THAT(again.endTables() == whole.endTables(),
             "the log after a restart");
}

/// Firm mud from before the first step stays, however few steps there are
void startLayers(const test::Folder& folder) {
  const std::string layers =
      "[wave_mud]\n[[start_layer]]\nthickness = 2\nfractions = [0, 1]\n";
  for (const int steps : {1, 3}) {
    std::string text = shelf(layers, steps);
    const std::string rate = "rate = 1\n";
    text.replace(text.find(rate), rate.size(), "rate = 0.000001\n");
    const test::RunOutput run = test::runText(folder, "firm", text);
    CHECK_THAT(run.ok, run.log);
    const stdsa::ResultSteps r = test::resultOf(folder.file("firm.gridb"));
    const stdsa::Grid change = r.surface.back() - r.surface[r.surface.size() - 1 - steps];
    // Mud cut nearer to the shore may settle on it
    double cut = 0, shallow = 0;
    for (arma::uword n = 0; n < change.n_elem; ++n) {
      const double z = r.surface.back()[n];
      if (z < -12) cut = std::max(cut, -change[n]);
      if (z < 0 && z > -5) shallow = std::max(shallow, -change[n]);
    }
    std::printf("%d steps: firm mud is cut by %.2g m in more than 12 m of "
                "water, by %.2g m in less than 5 m\n", steps, cut, shallow);
    CHECK(cut < 1e-4);
    CHECK(shallow > 0.5);
  }
}

/// Settings that are read and that are refused
void settings(const test::Folder& folder) {
  const test::RunOutput own = test::runText(
      folder, "own",
      shelf("[wave_mud]\nheight = 0.8\nperiod = 5\ncritical_stress = 0.1\n"
            "mud_strength = 2\n", 1));
  CHECK_THAT(own.ok, own.log);
  CHECK(own.says("rests where mean waves of 0.8 m and 5 s press on the bed "
                 "with less than 0.1 Pa; firm mud holds up to 2 Pa"));

  const auto refused = [&](const std::string& text, const std::string& word) {
    const test::RunOutput run = test::runText(folder, "refused", text);
    CHECK_THAT(!run.started && !run.ok && run.says("ERROR: ") &&
                   run.says(word), word + "\n" + run.log);
  };
  refused(shelf("[wave_mud]\nheight = 1\n", 1), "height and period together");
  refused(shelf("[wave_mud]\nheight = 0\nperiod = 5\n", 1), "above 0");
  refused(shelf("[wave_mud]\ncritical_stress = 0\n", 1), "critical_stress");
  refused(shelf("[wave_mud]\nmud_strength = -1\n", 1), "mud_strength");
  refused(shelf("[wave_mud]\nstrength = 1\n", 1), "strength");
  std::string text = shelf("[wave_mud]\n", 1);
  const std::string sizes = "diameters = [0.25, 0.01]";
  text.replace(text.find(sizes), sizes.size(), "diameters = [0.25, 0.1]");
  refused(text, "finer than 0.0625 mm");
  text = shelf("[wave_mud]\n", 1);
  text.replace(text.find("[[wave]]\n"), 9,
               "[[wave]]\nmove_sediment = false\n");
  refused(text, "moves sediment");
}

} // namespace

int main(int argc, char** argv) {
  const std::string part = argc > 1 ? argv[1] : "";
  const test::Folder folder;
  if (part == "moves") moves(folder);
  else if (part == "restarts") restarts(folder);
  else if (part == "start_layers") startLayers(folder);
  else if (part == "settings") settings(folder);
  else CHECK_THAT(false, "no such case: " + part);
  return test::result();
}

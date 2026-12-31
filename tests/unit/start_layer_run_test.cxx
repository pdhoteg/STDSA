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
    Loose layers under the start surface and a given sand balance of the
    coast in whole runs: what is written, what the waves cut, restart, and
    the parts of the program that look at the layers
\*---------------------------------------------------------------------------*/

#include "tests/unit/small_run.h"

namespace {

const std::string kLayers =
    "[[start_layer]]\nthickness = 4\nfractions = [0.2, 0.8]\n"
    "[[start_layer]]\nthickness = 6\nfractions = [0.9, 0.1]\n";

/// A beach of 1 in 50 in waves, over rock of equal parts, for 200 years
std::string beach(const std::string& tables, int steps = 4) {
  std::ostringstream run;
  run << "output_bits = 64\n[bathymetry]\n"
         "plane = { z0 = 10, slope_x = -0.02, slope_y = 0 }\n"
         "[grid]\nnx = 40\nny = 12\ncellside = 50\n"
         "[sediments]\ndiameters = [0.25, 0.02]\n"
         "base_fractions = [0.5, 0.5]\n"
         "[time]\nstart = 2\nstep_duration = 0.05\nstep_count = " << steps
      << "\nsealevel_curve = [[2, 0.5], [3, 5.5]]\n"
         "[[wave]]\nsources = [[70, 1.5, 9, 0.05], [110, 1.5, 9, 0.05]]\n"
         "[longshore_drift]\n" << tables;
  return run.str();
}

/// Greatest difference of the surfaces of the steps, the last ones first
double surfacesApart(const stdsa::ResultSteps& a, const stdsa::ResultSteps& b,
                     std::size_t steps) {
  double most = 0;
  for (std::size_t j = 1; j <= steps; ++j)
    most = std::max(most, test::greatestDifference(
        a.surface[a.surface.size() - j], b.surface[b.surface.size() - j]));
  return most;
}

/// The blocks of the layers in the result, and what the run makes of them
void written(const test::Folder& folder) {
  const test::RunOutput run = test::runText(folder, "loose", beach(kLayers));
  CHECK_THAT(run.ok, run.log);
  CHECK(run.says("Loose layers under the start surface: 2"));
  CHECK_THAT(!run.says("WARNING"), run.log);
  CHECK(!run.says("Goes on from"));
  const stdsa::ResultSteps r = test::resultOf(folder.file("loose.gridb"));
  CHECK(r.surface.size() == 7);
  if (r.surface.size() != 7) return;
  for (int j = 0; j < 3; ++j)
    CHECK(std::fabs(r.time[j] - (1.9 + 0.05 * j)) < 1e-12 &&
          r.sealevel[j] == 0.5);
  CHECK(std::fabs(r.surface[0](0, 0)) < 1e-12);
  CHECK(std::fabs(r.surface[1](0, 0) - 6) < 1e-12);
  CHECK(std::fabs(r.surface[2](0, 0) - 10) < 1e-12);
  CHECK(std::fabs(r.maps[1].at("SED1")(3, 3) - 0.9) < 1e-12);
  CHECK(std::fabs(r.maps[2].at("SED1")(3, 3) - 0.2) < 1e-12);
  const test::BalanceLine line = test::balanceOf(run, "waves");
  std::printf("volume error of the waves, part %.3g\n", line.relative);
  CHECK(line.found && line.checked && std::fabs(line.relative) < 1e-9);

  // Layers without thickness change no surface of a step
  const test::RunOutput rock = test::runText(folder, "rock", beach(""));
  const test::RunOutput none = test::runText(
      folder, "none",
      beach("[[start_layer]]\nthickness = 0\nfractions = [1, 0]\n"));
  CHECK_THAT(rock.ok && none.ok, none.log);
  const stdsa::ResultSteps a = test::resultOf(folder.file("rock.gridb"));
  const stdsa::ResultSteps b = test::resultOf(folder.file("none.gridb"));
  CHECK(surfacesApart(a, b, 5) == 0);

  // A coast that loses its sand retreats into loose ground and not into rock
  std::printf("greatest difference between loose ground and rock %.3f m\n",
              surfacesApart(a, r, 1));
  CHECK(surfacesApart(a, r, 1) > 0.05);
}

/// A run in one go, and the same from a checkpoint
void restarts(const test::Folder& folder) {
  const test::RunOutput whole = test::runText(
      folder, "whole",
      beach(kLayers + "[checkpoint]\nevery = 1\nkeep = \"all\"\n"));
  CHECK_THAT(whole.ok, whole.log);
  const std::string wanted = test::readBytes(folder.file("whole.gridb"));
  const test::RunOutput again = test::runFile(
      folder.file("whole.toml"), {}, folder.file("whole_2.ckpt"));
  CHECK_THAT(again.ok, again.log);
  CHECK_THAT(test::readBytes(folder.file("whole.gridb")) == wanted,
             "the result after a restart");
  CHECK_THAT(again.endTables() == whole.endTables(),
             "the log after a restart");
}

/// The parts that look at the layers: provenance, compaction, backstripping,
/// export, and a run that goes on from the result
void parts(const test::Folder& folder) {
  const test::RunOutput tagged = test::runText(
      folder, "tagged",
      beach(kLayers + "[provenance]\nbasement = \"ground\"\n"
                      "[pelagic]\nrate = 1\ncomposition = [0, 1]\n"));
  CHECK_THAT(tagged.ok && tagged.says("ground"), tagged.log);

  const test::RunOutput pressed = test::runText(
      folder, "pressed",
      beach(kLayers + "[compaction]\nporosity = [0.49, 0.63]\n"
                      "decay_length = [3700, 1960]\n[backstrip]\n"));
  CHECK_THAT(pressed.ok, pressed.log);
  const stdsa::ResultSteps p = test::resultOf(folder.file("pressed.gridb"));
  CHECK(p.surface.size() == 7);

  // On a rising crust, with the maps of the erosion
  const std::string rising =
      "[maps]\nerosion = true\n"
      "[[tectonics]]\nfactor = 0.5\nmap = " +
      test::evenMap(40, 12, "1") + "\n";
  const test::RunOutput up =
      test::runText(folder, "up", beach(kLayers + rising));
  CHECK_THAT(up.ok && !up.says("WARNING"), up.log);
  const stdsa::ResultSteps u = test::resultOf(folder.file("up.gridb"));
  CHECK(u.surface.size() == 7);

  const std::string csv = folder.file("layers.csv");
  const std::string nc = folder.file("layers.nc");
  const std::string text = beach(kLayers);
  const test::RunOutput out = test::runText(
      folder, "out", "export = [\"" + csv + "\", \"" + nc + "\"]\n" + text);
  CHECK_THAT(out.ok && !test::readBytes(csv).empty() &&
                 !test::readBytes(nc).empty(), out.log);

  // On from the result: the earlier layers are those of the start and of
  // the steps
  const std::string more =
      "output_bits = 64\ncontinue_from = \"" + folder.file("out.gridb") +
      "\"\n[time]\nstep_duration = 0.05\nstep_count = 1\n";
  const test::RunOutput on = test::runText(folder, "on", more);
  CHECK_THAT(on.ok && on.says(": 6 step(s)"), on.log);
  const test::RunOutput both =
      test::runText(folder, "both", more + kLayers);
  CHECK_THAT(!both.started && both.says("cannot be used with continue_from"),
             both.log);
}

/// A coast that loses or gains a given volume, in one go and from a
/// checkpoint
void balance(const test::Folder& folder) {
  const std::string keep = "[checkpoint]\nevery = 1\nkeep = \"all\"\n";
  const auto told = [](const test::RunOutput& run, const std::string& word) {
    // "Sand balance of the coast: G m3 gained, L m3 lost, ..."
    const std::string text = run.endTables();
    const std::size_t end = text.find(" m3 " + word);
    if (end == std::string::npos) return -1.0;
    const std::size_t begin = text.rfind(' ', end - 1);
    return std::stod(text.substr(begin, end - begin));
  };
  for (const double given : {-0.5, 0.0, 0.5}) {
    const std::string key = "sand_balance = " + std::to_string(given) + "\n";
    const test::RunOutput whole = test::runText(
        folder, "coast", beach(key + kLayers + keep));
    CHECK_THAT(whole.ok, whole.log);
    const test::BalanceLine line = test::balanceOf(whole, "waves");
    CHECK(line.found && line.checked && std::fabs(line.relative) < 1e-9);
    // 12 rows of 50 m, 200 years
    const double lost = told(whole, "lost"), gained = told(whole, "gained");
    std::printf("balance %g: %g m3 gained, %g m3 lost\n", given, gained, lost);
    CHECK(std::fabs(lost - std::max(-given, 0.0) * 600 * 200) <= 1800);
    CHECK(std::fabs(gained - std::max(given, 0.0) * 600 * 200) <= 1800);
    CHECK(told(whole, "not possible") == 0);

    const std::string wanted = test::readBytes(folder.file("coast.gridb"));
    const test::RunOutput again = test::runFile(
        folder.file("coast.toml"), {}, folder.file("coast_2.ckpt"));
    CHECK_THAT(again.ok, again.log);
    CHECK(test::readBytes(folder.file("coast.gridb")) == wanted);
    CHECK_THAT(again.endTables() == whole.endTables(),
               "the log after a restart");
  }
  const test::RunOutput none = test::runText(folder, "none", beach(kLayers));
  CHECK_THAT(none.ok && !none.says("Sand balance"), none.log);
}

/// Settings that are refused
void settings(const test::Folder& folder) {
  const auto refused = [&](const std::string& table, const std::string& word) {
    const test::RunOutput run =
        test::runText(folder, "refused", beach(table, 1));
    CHECK_THAT(!run.started && !run.ok && run.says("ERROR: ") &&
                   run.says(word), table + "\n" + run.log);
  };
  refused("[[start_layer]]\nfractions = [1, 0]\n", "thickness");
  refused("[[start_layer]]\nthickness = 3\n", "needs fractions");
  refused("[[start_layer]]\nthickness = -3\nfractions = [1, 0]\n",
          "thickness must be 0 or more");
  refused("[[start_layer]]\nthickness = 3\nfractions = [1]\n",
          "1 fractions for 2 sediments");
  refused("[[start_layer]]\nthickness = 3\nfractions = [0, 0]\n",
          "no sediment");
  refused("[[start_layer]]\nthickness = 3\nfractions = [1, 0]\ndepth = 1\n",
          "depth");
}

} // namespace

int main(int argc, char** argv) {
  const std::string part = argc > 1 ? argv[1] : "";
  const test::Folder folder;
  if (part == "written") written(folder);
  else if (part == "restarts") restarts(folder);
  else if (part == "parts") parts(folder);
  else if (part == "balance") balance(folder);
  else if (part == "settings") settings(folder);
  else CHECK_THAT(false, "no such case: " + part);
  return test::result();
}

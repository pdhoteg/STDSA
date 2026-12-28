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

#include "model/run_start.h"
#include "tests/unit/small_run.h"

using namespace stdsa;

namespace {

const char* const kGrid =
    "[grid]\ncellside = 100\nnx = 30\nny = 12\n"
    "[bathymetry]\nplane = {z0 = 10, slope_x = -0.02, slope_y = 0.001}\n";

std::string timeOf(int steps, bool first) {
  return std::string("[time]\nstep_duration = 1\nstep_count = ") +
         std::to_string(steps) + "\n" + (first ? "start = 0\n" : "");
}

struct Difference { double surface = 0, layers = 0, fractions = 0; };

/// 20 steps in one go against 10 and another 10 from their result
Difference twoHalves(const test::Folder& folder, const std::string& grains,
                     const std::string& processes) {
  const std::string bits = "output_bits = 64\n";
  const std::string head = bits + kGrid + grains;
  auto a = test::runText(folder, "whole", head + timeOf(20, true) + processes);
  auto b = test::runText(folder, "first", head + timeOf(10, true) + processes);
  auto c = test::runText(folder, "second",
                         bits + "continue_from = \"" +
                             folder.file("first.gridb") + "\"\n" +
                             timeOf(10, false) + processes);
  CHECK_THAT(a.ok, a.log);
  CHECK_THAT(b.ok, b.log);
  CHECK_THAT(c.ok, c.log);
  CHECK(!c.says("WARNING"));
  const ResultSteps whole = test::resultOf(folder.file("whole.gridb"));
  const ResultSteps second = test::resultOf(folder.file("second.gridb"));
  CHECK(whole.time.size() == 21 && second.time.size() == 21);
  Difference d;
  if (second.time.size() != whole.time.size()) return d;
  for (std::size_t k = 0; k < whole.time.size(); ++k) {
    CHECK(whole.time[k] == second.time[k]);
    CHECK(whole.sealevel[k] == second.sealevel[k]);
    d.surface = std::max(d.surface, test::greatestDifference(
                                        whole.surface[k], second.surface[k]));
    for (const auto& map : whole.maps[k])
      if (map.first.compare(0, 3, "SED") == 0)
        d.fractions = std::max(
            d.fractions, test::greatestDifference(
                             map.second, second.maps[k].at(map.first)));
  }
  // The columns of both
  RunStart one, two;
  std::string error;
  CHECK(startFromResult(whole, 0.1, GrainSources(), one, error));
  CHECK(startFromResult(second, 0.1, GrainSources(), two, error));
  for (int j = 1; j <= 20; ++j)
    for (long n = 0; n < 30 * 12; ++n)
      d.layers = std::max(d.layers, std::fabs(one.strata.thickness(n, j) -
                                              two.strata.thickness(n, j)));
  return d;
}

const char* const kSand = "[sediments]\ndiameters = [0.2]\n";
const char* const kThree =
    "[sediments]\ndiameters = [0.5, 0.2, 0.02]\n"
    "base_fractions = [0.2, 0.3, 0.5]\n";

void halves(const test::Folder& folder) {
  const struct { const char *name, *grains, *processes; } exact[] = {
      {"dispersion, growth and pelagic rain, one grain class", kSand,
       "sealevel_curve = [[0, 0], [8, 3], [20, -4]]\n"
       "[[dispersion]]\ndiffusivity = 60\n"
       "[[growth]]\nfactor = 0.5\nsed_id = 1\n"
       "level_curve = [[-30, 0], [0, 1]]\n"
       "[pelagic]\nrate = 0.1\ncomposition = [1]\n"},
      {"dispersion, growth and tectonics, one grain class", kSand,
       "sealevel = 0\n[[dispersion]]\ndiffusivity = 60\n"
       "[[growth]]\nfactor = 0.5\nsed_id = 1\n"
       "level_curve = [[-30, 0], [0, 1]]\n"
       "[[tectonics]]\nfactor = -0.3\nmap = @\n"},
      {"growth and pelagic rain, three grain classes", kThree,
       "sealevel = 0\n[[growth]]\nfactor = 1\nsed_id = 1\n"
       "level_curve = [[-30, 0], [0, 1]]\n"
       "[pelagic]\nrate = 0.3\ncomposition = [0, 1, 1]\n"}};
  for (const auto& c : exact) {
    std::string processes = c.processes;
    const std::size_t at = processes.find('@');
    if (at != std::string::npos)
      processes.replace(at, 1, test::evenMap(30, 12, "1"));
    const Difference d = twoHalves(folder, c.grains, processes);
    test::atMost(std::string(c.name) + ": surfaces, m", d.surface, 1e-9);
    test::atMost("  layers, m", d.layers, 1e-9);
    std::printf("  fractions of a layer: %.3g\n", d.fractions);
  }
  // The result does not hold the composition of the active layer apart from
  // that of the newest layer, nor grains on ground that has been worn down.
  // So the mixtures of a run that sorts grains are close, but not the same
  const Difference sorted = twoHalves(
      folder, kThree,
      "sealevel = 0\n[[dispersion]]\ndiffusivity = [20, 40, 80]\n");
  std::printf("dispersion that sorts three classes: surfaces %.3g m, "
              "fractions %.3g\n", sorted.surface, sorted.fractions);
  CHECK(sorted.surface < 0.05);
  // The solver of the waves begins with the increment that was due at the end
  // of the pass before. A new run has to find it, so the heights differ by
  // much less than the error that is allowed
  const Difference waves = twoHalves(
      folder, kSand, "sealevel = 0\n[[wave]]\nsources = [[90, 1, 6, 0.3]]\n"
                     "[stability]\nwave_height_tolerance = 0.1\n");
  test::atMost("waves, one grain class: surfaces, m", waves.surface, 0.01);
}

/// A result with erosion, compaction and lateral motion
void afterFaults(const test::Folder& folder) {
  const std::string structure =
      "[[dispersion]]\ndiffusivity = [100, 200, 400]\n"
      "[[growth]]\nfactor = 2\nsed_id = 1\nlevel_curve = [[-30, 0], [0, 1]]\n"
      "[compaction]\nporosity = [0.4, 0.5, 0.7]\n"
      "decay_length = [500, 400, 100]\n"
      "[[fault]]\nfactor = 120\ntype = \"reverse\"\ndip = 20\nhw_side = 1\n"
      "lateral = true\ntrace = [[1500, 1300], [1500, -200]]\n"
      "[karst]\nrate = 0.3\nsoluble = [1]\n";
  const std::string sea = "sealevel_curve = [[0, 0], [5, 6], [20, -10]]\n";
  const std::string head = std::string("output_bits = 64\n") + kGrid + kThree;
  const auto a = test::runText(folder, "faulted",
                               head + timeOf(12, true) + sea + structure);
  CHECK_THAT(a.ok, a.log);
  const ResultSteps result = test::resultOf(folder.file("faulted.gridb"));
  bool compacted = false, carried = false, eroded = false;
  for (const Grid& g : result.shift) compacted |= !g.is_empty() && g.max() > 0;
  for (const Grid& g : result.dx) carried |= !g.is_empty() && g.max() > 0;
  for (std::size_t k = 1; k < result.surface.size(); ++k)
    eroded |= Grid(result.surface[k] - result.surface[k - 1]).min() < -0.01;
  CHECK(compacted && carried && eroded);
  RunStart start;
  std::string error;
  CHECK_THAT(startFromResult(result, 0.1, GrainSources(), start, error),
             error);
  test::atMost("after erosion, compaction and lateral motion, m",
               startMisfit(start), 1e-9);
  Grid last = result.surface.back() + result.maps.back().at("TECTONICS");
  test::atMost("  surface against the last one written, m",
               test::greatestDifference(start.top, last), 1e-9);
  // It runs on, and again from there
  const auto b = test::runText(
      folder, "further",
      "output_bits = 64\ncontinue_from = \"" + folder.file("faulted.gridb") +
          "\"\n" + timeOf(3, false) + sea + structure);
  CHECK_THAT(b.ok, b.log);
  const ResultSteps further = test::resultOf(folder.file("further.gridb"));
  CHECK(further.time.size() == 16);
  CHECK_THAT(startFromResult(further, 0.1, GrainSources(), start, error),
             error);
  test::atMost("  after three more steps, m", startMisfit(start), 1e-9);
}

} // namespace

int main() {
  test::Folder folder;
  halves(folder);
  afterFaults(folder);
  return test::result();
}

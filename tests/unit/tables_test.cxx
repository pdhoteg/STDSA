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
#include <map>

#include "io/grid_file.h"
#include "tests/unit/small_run.h"

using namespace stdsa;

namespace {

/// A run in which sediment is laid down, moved, compacted and cemented
const std::string kRun =
    "output_bits = 64\n[grid]\ncellside = 100\nnx = 30\nny = 8\n"
    "[bathymetry]\nplane = {z0 = 6, slope_x = -0.015, slope_y = 0.002}\n"
    "[sediments]\ndiameters = [2, 0.25, 0.02, 0.5]\n"
    "base_fractions = [0.2, 0.3, 0.5, 0]\n"
    "[time]\nstep_duration = 2\nstep_count = 5\n"
    "sealevel_curve = [[0, 0], [6, 8], [10, 2]]\n"
    "[[dispersion]]\ndiffusivity = [20, 40, 80, 20]\n"
    "[pelagic]\nrate = 0.3\ncomposition = [0.1, 0.3, 0.6, 0]\n"
    "[[growth]]\nfactor = 0.6\nsed_id = 1\n"
    "level_curve = [[-25, 0], [-15, 1], [-4, 0.3], [0, 0]]\n"
    "[compaction]\nporosity = [0.4, 0.45, 0.6, 0.3]\n"
    "decay_length = [3000, 2500, 1500, 3000]\n"
    "[cementation]\nfrom = [1]\nto = [4]\nmarine_rate = 0.05\n";

/// Tables that only look at the run
const std::vector<std::pair<std::string, std::string>> kLookers = {
    {"facies", "[[facies]]\nname = \"sand\"\nsediments = [1, 2, 4]\n"
               "fraction = [0.45, 1]\nnet = true\n"
               "[[facies]]\nname = \"rest\"\n"},
    {"sequence", "[sequence]\nfile = \"@SEQUENCE@\"\n"},
    {"budget", "[budget]\nfile = \"@BUDGET@\"\n"},
    {"backstrip", "[backstrip]\n"},
    {"synthetic", "[synthetic]\nmatrix_velocity = [5500, 5500, 4000, 6000]\n"
                  "[[well]]\nname = \"@WELL@\"\nx = 1500\ny = 300\n"},
    {"maps", "[maps]\nerosion = true\n"},
    {"checkpoint", "[checkpoint]\nevery = 2\n"},
    {"stability", "[stability]\non_limit = \"warn\"\n"}};

ResultSteps runWith(const test::Folder& folder, const std::string& name,
                    std::string tables) {
  tables = test::filledIn(folder, name, tables);
  const std::size_t at = tables.find("@WELL@");
  if (at != std::string::npos) tables.replace(at, 6, name);
  const test::RunOutput run = test::runText(folder, name, kRun + tables);
  CHECK_THAT(run.ok, name + ": " + run.log);
  return test::resultOf(folder.file(name + ".gridb"));
}

/// Greatest difference of the surfaces and of the maps that both have
double difference(const ResultSteps& a, const ResultSteps& b, int& maps) {
  double most = a.time.size() == b.time.size() ? 0 : HUGE_VAL;
  maps = 0;
  for (std::size_t j = 0; j < std::min(a.time.size(), b.time.size()); ++j) {
    most = std::max(most, test::greatestDifference(a.surface[j],
                                                   b.surface[j]));
    for (const auto& map : a.maps[j]) {
      const auto other = b.maps[j].find(map.first);
      if (other == b.maps[j].end()) continue;
      ++maps;
      most = std::max(most, test::greatestDifference(map.second,
                                                     other->second));
    }
  }
  return most;
}

/// A block that is written once after the last step, one grid for each step
Volume endBlock(const std::string& path, const std::string& name) {
  GridFileReader reader;
  GridRecord record;
  Volume block;
  std::string error;
  CHECK_THAT(reader.open(path, error), error);
  while (reader.next(record, error) == GridFileReader::Next::record)
    if (record.name() == name) CHECK_THAT(record.stack(block, error), error);
  CHECK_THAT(block.n_slices == 5, name + " in " + path);
  return block;
}

/// The numbers of a well log by the names of its columns
std::map<std::string, std::vector<double>> wellLog(const std::string& path) {
  std::map<std::string, std::vector<double>> columns;
  std::vector<std::string> names;
  std::istringstream lines(test::readBytes(path));
  std::string line, part;
  while (std::getline(lines, line)) {
    if (line.empty() || line[0] == '#') continue;
    if (line[0] == '~') {
      part = line.substr(0, 2);
      continue;
    }
    std::istringstream words(line);
    if (part == "~C") {
      std::string name;
      std::getline(words, name, '.');
      name.erase(0, name.find_first_not_of(' '));
      name.erase(name.find_last_not_of(' ') + 1);
      names.push_back(name);
    }
    else if (part == "~A") {
      double value;
      for (std::size_t i = 0; i < names.size() && words >> value; ++i)
        columns[names[i]].push_back(value);
    }
  }
  return columns;
}

} // namespace

int main() {
  test::Folder folder;
  int maps = 0;
  const ResultSteps bare = runWith(folder, "bare", "");
  std::string all;
  for (const auto& looker : kLookers) {
    all += looker.second;
    const ResultSteps with = runWith(folder, looker.first, looker.second);
    test::atMost("[" + looker.first + "] against the run without it",
                 difference(bare, with, maps), 0);
    CHECK(maps > 0);
  }

  // What looks on sees the same with and without sources of the grains. The
  // dispersion sorts twice as many types there, which changes the fractions
  // a little more than rounding does
  const ResultSteps plain = runWith(folder, "plain", all);
  const ResultSteps sources = runWith(
      folder, "sources",
      all + "[provenance]\npelagic = \"rain\"\ngrowth = \"reef\"\n");
  test::atMost("all tables together against the bare run",
               difference(bare, plain, maps), 0);
  test::atMost("all tables, with and without [provenance]",
               difference(plain, sources, maps), 1e-5);
  std::printf("  %d maps\n", maps);
  double surface = 0;
  for (std::size_t j = 0; j < plain.time.size(); ++j)
    surface = std::max(surface, test::greatestDifference(
                                    plain.surface[j], sources.surface[j]));
  test::atMost("  the surfaces alone, m", surface, 1e-9);
  for (const char* name : {"FACIES", "ACCOMMODATION", "NET_TO_GROSS"})
    CHECK_THAT(plain.maps.back().count(name) == 1 &&
                   sources.maps.back().count(name) == 1, name);
  for (const char* name : {"NET_BODY", "BACKSTRIP_THICKNESS",
                           "BACKSTRIP_SUBSIDENCE", "CEMENT_FRACTION"}) {
    const Volume one = endBlock(folder.file("plain.gridb"), name);
    const Volume two = endBlock(folder.file("sources.gridb"), name);
    CHECK_THAT(arma::abs(one).max() > 0, std::string(name) + " is not empty");
    if (one.n_elem == two.n_elem)
      test::atMost(std::string(name) + " with and without [provenance]",
                   arma::abs(one - two).max(), 1e-5);
  }
  const auto a = wellLog(folder.file("plain.las"));
  const auto b = wellLog(folder.file("sources.las"));
  CHECK(a.size() > 8 && b.size() == a.size() + 3);
  double most = 0;
  std::size_t rows = 0;
  for (const auto& column : a) {
    CHECK_THAT(b.count(column.first) == 1 &&
                   b.at(column.first).size() == column.second.size(),
               column.first + " of the well");
    if (b.count(column.first) == 0) continue;
    rows = std::min(column.second.size(), b.at(column.first).size());
    for (std::size_t i = 0; i < rows; ++i)
      most = std::max(most, std::fabs(column.second[i] -
                                      b.at(column.first)[i]));
  }
  CHECK(rows > 0);
  test::atMost("well log with and without [provenance]", most, 1e-3);
  return test::result();
}

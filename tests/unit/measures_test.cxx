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
#include <cstdlib>
#include <map>

#include "tests/unit/small_run.h"

using namespace stdsa;

namespace {

constexpr double kCell = 100;

/// Rain and a reef on a plane: nothing is worn away. The fractions of a step
/// hold the active layer, which is mixed into the next step. It is thin here,
/// so that every layer stays as it is written
const std::string kRun =
    "output_bits = 64\n[grid]\ncellside = 100\nnx = 30\nny = 8\n"
    "[bathymetry]\nplane = {z0 = -2, slope_x = -0.01, slope_y = 0.002}\n"
    "[sediments]\ndiameters = [2, 0.25, 0.02]\nactive_layer = 0.0001\n"
    "[time]\nstep_duration = 2\nstep_count = 5\n"
    "sealevel_curve = [[0, 0], [10, 12]]\n"
    "[pelagic]\nrate = 0.3\ncomposition = [0.1, 0.3, 0.6]\n"
    "[[growth]]\nfactor = 0.6\nsed_id = 1\n"
    "level_curve = [[-25, 0], [-15, 1], [-4, 0.3], [0, 0]]\n";
const std::string kSources =
    "[provenance]\npelagic = \"rain\"\ngrowth = \"reef\"\n";

struct Wanted {
  std::string name, kind;
  std::vector<int> sediments;         // from 1; none: all
  std::string source;                 // none: all
  double cutoff = 0.5;
  bool west = false;                  // only x from 0 to 900
};

std::string tableOf(const Wanted& w) {
  std::string text = "[[measure]]\nname = \"" + w.name + "\"\nkind = \"" +
                     w.kind + "\"\n";
  if (!w.sediments.empty()) {
    text += "sediments = [";
    for (const int k : w.sediments) text += std::to_string(k) + ",";
    text += "]\n";
  }
  if (!w.source.empty()) text += "sources = \"" + w.source + "\"\n";
  if (w.kind == "net_to_gross")
    text += "cutoff = " + std::to_string(w.cutoff) + "\n";
  if (w.west) text += "x = [0, 900]\n";
  return text;
}

/// The measure, added up from the surfaces and fractions of the result
double fromResult(const ResultSteps& r, const Wanted& w) {
  double all = 0, counted = 0, net = 0;
  int nodes = 0;
  for (int iy = 0; iy < r.ny; ++iy)
    for (int ix = 0; ix < (w.west ? 10 : r.nx); ++ix) {
      ++nodes;
      for (std::size_t j = 1; j < r.time.size(); ++j) {
        const double h = r.surface[j](ix, iy) - r.surface[j - 1](ix, iy);
        if (!(h > 0)) continue;
        const auto part = [&](const std::string& map) {
          return r.maps[j].at(map)(ix, iy);
        };
        double share = 0;
        for (int k = 1; k <= 3; ++k) {
          bool listed = w.sediments.empty();
          for (const int s : w.sediments) listed = listed || s == k;
          if (!listed) continue;
          const double of_class = part("SED" + std::to_string(k));
          // The reef gives the first class only
          const double reef =
              w.source.empty() || k != 1 ? 0 : part("PROV_REEF");
          share += w.source == "reef" ? reef : of_class - reef * (
              w.source == "rain" ? 1 : 0);
        }
        all += h;
        counted += share * h;
        if (share >= w.cutoff) net += h;
      }
    }
  if (w.kind == "thickness") return counted / nodes;
  if (w.kind == "volume") return counted * kCell * kCell * 1e-9;
  return (w.kind == "fraction" ? counted : net) / all;
}

/// Name and value of each measure, from the file and from the log
std::map<std::string, std::string> readFile(const std::string& path) {
  std::map<std::string, std::string> values;
  std::istringstream lines(test::readBytes(path));
  std::string line;
  while (std::getline(lines, line)) {
    const std::size_t at = line.find(',');
    if (at != std::string::npos)
      values[line.substr(0, at)] = line.substr(at + 1);
  }
  return values;
}

void values(const test::Folder& folder, bool sources) {
  std::vector<Wanted> wanted;
  for (const char* kind : {"volume", "thickness", "fraction",
                           "net_to_gross"}) {
    const std::string k = kind;
    wanted.push_back({k + "_all", k, {}, ""});
    wanted.push_back({k + "_1", k, {1}, ""});
    wanted.push_back({k + "_3", k, {3}, "", 0.35});
    wanted.push_back({k + "_23", k, {2, 3}, "", 0.6});
    wanted.push_back({k + "_west", k, {1, 2}, "", 0.6, true});
    if (!sources) continue;
    wanted.push_back({k + "_reef", k, {}, "reef", 0.4});
    wanted.push_back({k + "_rain", k, {}, "rain", 0.4});
    wanted.push_back({k + "_1_rain", k, {1}, "rain", 0.05});
    wanted.push_back({k + "_13_reef", k, {1, 3}, "reef", 0.4});
  }
  std::string tables;
  for (const Wanted& w : wanted) tables += tableOf(w);
  const std::string name = sources ? "sources" : "plain";
  const std::string measures = folder.file(name + "_measures.toml");
  test::writeBytes(measures, tables);
  test::writeBytes(folder.file(name + ".toml"),
                   "output = \"" + folder.file(name + ".gridb") + "\"\n" +
                       kRun + (sources ? kSources : ""));
  const test::RunOutput run =
      test::runFile(folder.file(name + ".toml"), {}, "", measures);
  CHECK_THAT(run.ok, run.log);
  if (!run.ok) return;
  const std::string path = folder.file("measures.csv");
  const auto written = readFile(path);
  const ResultSteps result = test::resultOf(folder.file(name + ".gridb"));
  CHECK_THAT(run.says("Measures: " + path + "\n"), "the path in the log");
  double worst = 0;
  bool some_net = false;
  for (const Wanted& w : wanted) {
    CHECK_THAT(written.count(w.name) == 1, w.name + " in the file");
    if (written.count(w.name) == 0) continue;
    const std::string text = written.at(w.name);
    const double value = std::stod(text), sum = fromResult(result, w);
    worst = std::max(worst, std::fabs(value - sum) /
                                std::max(1e-6, std::fabs(sum)));
    CHECK_THAT(std::fabs(value - sum) <= 1e-5 * std::fabs(sum) + 1e-12,
               w.name + ": " + text + ", from the result " +
                   std::to_string(sum));
    CHECK_THAT(run.says("\n  " + w.name + " " + text + "\n"),
               w.name + " in the log");
    if (w.kind == "net_to_gross" && sum > 0.01 && sum < 0.99)
      some_net = true;
  }
  CHECK_THAT(some_net, "a net-to-gross that is neither 0 nor 1");
  test::atMost(std::to_string(wanted.size()) + " measures, " + name +
                   ": relative difference", worst, 1e-5);
  std::printf("  volume of all %s km3, of class 1 %s km3\n",
              written.at("volume_all").c_str(),
              written.at("volume_1").c_str());
}

/// With the usual active layer: the rain in the columns is what has fallen
void rainThatFell(const test::Folder& folder) {
  std::string text = kRun;
  const std::string thin = "active_layer = 0.0001\n";
  text.erase(text.find(thin), thin.size());
  const std::string measures = folder.file("rain.toml");
  test::writeBytes(measures, tableOf({"rain", "thickness", {}, "rain"}) +
                                 tableOf({"mud", "thickness", {3}, ""}));
  test::writeBytes(folder.file("fell.toml"),
                   "output = \"" + folder.file("fell.gridb") + "\"\n" +
                       text + kSources);
  const test::RunOutput run =
      test::runFile(folder.file("fell.toml"), {}, "", measures);
  CHECK_THAT(run.ok, run.log);
  const ResultSteps r = test::resultOf(folder.file("fell.gridb"));
  double fallen = 0;
  for (std::size_t j = 1; j < r.time.size(); ++j)
    fallen += arma::mean(arma::vectorise(r.maps[j].at("PELAGIC_MAP")));
  const auto values = readFile(folder.file("measures.csv"));
  test::atMost("rain in the columns against the rain that fell",
               std::fabs(std::stod(values.at("rain")) / fallen - 1), 1e-5);
  test::atMost("mud in the columns against the mud that fell",
               std::fabs(std::stod(values.at("mud")) / (0.6 * fallen) - 1),
               1e-5);
}

void refusals(const test::Folder& folder) {
  const struct { Wanted measure; bool sources; std::string text; } wrong[] = {
      {{"t", "volume", {7}, ""}, false,
       "measure 't': there is no sediment 7 (1 to 3)"},
      {{"t", "volume", {1, 4}, ""}, true,
       "measure 't': there is no sediment 4 (1 to 3)"},
      {{"t", "volume", {}, "reef"}, false,
       "measure 't': sources need a [provenance] table"},
      {{"t", "volume", {}, "river"}, true, "river"}};
  const std::string measures = folder.file("wrong_measures.toml");
  for (const auto& w : wrong) {
    test::writeBytes(measures, tableOf(w.measure));
    test::writeBytes(folder.file("wrong.toml"),
                     "output = \"" + folder.file("wrong.gridb") + "\"\n" +
                         kRun + (w.sources ? kSources : ""));
    const test::RunOutput run =
        test::runFile(folder.file("wrong.toml"), {}, "", measures);
    CHECK_THAT(!run.started && run.says("ERROR: ") && run.says(w.text),
               w.text + "\n" + run.log);
    CHECK(!std::filesystem::exists(folder.file("wrong.gridb")));
    const std::size_t at = run.log.find("ERROR");
    if (at != std::string::npos)
      std::printf("%s", run.log.substr(at).c_str());
  }
}

/// Without a result file nothing is written into the current folder
void withoutResult(const test::Folder& folder, const std::string& program) {
  const std::filesystem::path here = folder.file("empty");
  std::filesystem::create_directory(here);
  const std::string measures = folder.file("one.toml");
  test::writeBytes(measures, tableOf({"all", "volume", {}, ""}));
  const std::string synthetic =
      "[synthetic]\nmatrix_velocity = 5000\nporosity = 0.4\n"
      "[[well]]\nname = \"w\"\nx = 500\ny = 300\n"
      "[[seismic]]\nfile = \"line.sgy\"\ny = 300\n";
  test::writeBytes(folder.file("bare.toml"), kRun + synthetic);
  const std::string log = folder.file("bare.log");
  const int code = std::system(
      ("cd '" + here.string() + "' && '" + program + "' --measures '" +
       measures + "' '" + folder.file("bare.toml") + "' > /dev/null 2> '" +
       log + "'").c_str());
  const std::string text = test::readBytes(log);
  CHECK_THAT(code == 0, text);
  CHECK_THAT(std::filesystem::is_empty(here), "files in the current folder");
  CHECK_THAT(text.find("WARNING: [synthetic] needs a result file") !=
                 std::string::npos, text);
  CHECK_THAT(text.find("WARNING: the measures need a result file") !=
                 std::string::npos, text);
  CHECK_THAT(text.find("\n  all ") != std::string::npos,
             "the value in the log");

  // With a result file they are beside it, and there is no warning
  test::writeBytes(folder.file("full.toml"),
                   "output = \"" + folder.file("full/r.gridb") + "\"\n" +
                       kRun + synthetic);
  const test::RunOutput full =
      test::runFile(folder.file("full.toml"), {}, "", measures);
  CHECK_THAT(full.ok && !full.says("WARNING"), full.log);
  for (const char* file : {"full/w.las", "full/line.sgy",
                           "full/measures.csv"})
    CHECK_THAT(std::filesystem::exists(folder.file(file)), file);
}

/// Who reads the erodibility of the rock units
void rockUnits(const test::Folder& folder) {
  const std::string units =
      "[[bedrock_unit]]\nbase = -500\nerodibility = 0.2\n";
  const std::string rivers =
      "[[channel]]\nflood_share = 0.05\nsources = [[0, 300, 20, 0.0001, "
      "0.0001, 0.0001]]\n";
  const std::string stream = "[stream_power]\nerodibility = 0.001\n";
  const std::string currents =
      "[[turbidity_current]]\nevent_period = 1\nevent_duration = 2\n"
      "sources = [[100, 300, 100, 10, 0.001, 0.001, 0.001]]\n";
  const std::string words = "WARNING: without [stream_power] and [[channel]] "
                            "the erodibility of [[bedrock_unit]]";
  const struct { std::string text; bool warns, currents; } cases[] = {
      {units, true, false},           {units + rivers, false, false},
      {units + stream, false, false}, {units + currents, true, true},
      {rivers, false, false},         {"", false, false}};
  for (const auto& c : cases) {
    const test::RunOutput run = test::runText(folder, "units",
                                              kRun + c.text);
    CHECK_THAT(run.ok, run.log);
    CHECK_THAT(run.says(words) == c.warns, c.text + run.log);
    CHECK_THAT(run.says("turbidity currents do not cut into rock") ==
                   c.currents, c.text);
  }
}

} // namespace

int main(int argc, char* argv[]) {
  test::Folder folder;
  values(folder, false);
  values(folder, true);
  rainThatFell(folder);
  refusals(folder);
  CHECK_THAT(argc > 1, "the path of the program is needed");
  if (argc > 1)
    withoutResult(folder, std::filesystem::absolute(argv[1]).string());
  rockUnits(folder);
  return test::result();
}

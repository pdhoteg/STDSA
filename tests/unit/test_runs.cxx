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
    Whole runs of small run files: settings that must hold through the run,
    settings that must be refused, and files that could not be written
\*---------------------------------------------------------------------------*/

#include <cmath>
#include <functional>
#include <map>
#include <sstream>
#include <string>
#include <vector>

#include "check.h"
#include "io/result_export.h"
#include "model/simulation.h"

using namespace stdsa;
using test::near;

namespace {

/// A folder in which the runs take place
struct RunFolder : test::Folder {
  std::filesystem::path before = std::filesystem::current_path();
  RunFolder() {
    std::filesystem::current_path(
      std::filesystem::path(file("x")).parent_path());
  }
  ~RunFolder() { std::filesystem::current_path(before); }
};

struct Outcome {
  bool ran = false, ok = false;
  std::string log;
};

Outcome run(const test::Folder& dir, const std::string& name,
            const std::string& text, const std::string& measures = "") {
  test::writeBytes(dir.file(name), text);
  std::ostringstream log;
  std::streambuf* old = std::cerr.rdbuf(log.rdbuf());
  Outcome o;
  {
    Simulation s(dir.file(name));
    if (!measures.empty()) {
      test::writeBytes(dir.file("measures.toml"), measures);
      s.setMeasureFile(dir.file("measures.toml"));
    }
    o.ran = s.run();
    o.ok = o.ran && s.ok();
  }
  std::cerr.rdbuf(old);
  o.log = log.str();
  return o;
}

bool says(const Outcome& o, const std::string& text) {
  if (o.log.find(text) != std::string::npos) return true;
  std::printf("%s\n", o.log.c_str());
  return false;
}

std::string base(const std::string& output, const std::string& head,
                 const std::string& time, const std::string& nx = "12") {
  return "output = \"" + output + "\"\n" + head +
    "[grid]\ncellside = 500\nxorigin = 1000\nnx = " + nx + "\nny = 12\n"
    "[bathymetry]\nplane = { z0 = -30, slope_x = 0, slope_y = 0 }\n"
    "[sediments]\ndiameters = [1, 0.2, 0.02]\n"
    "base_fractions = [0.2, 0.3, 0.5]\n"
    "[time]\nstart = 0\nstep_duration = 2\nstep_count = 3\n" + time;
}

std::string replaced(std::string text, const std::string& from,
                     const std::string& to) {
  const size_t at = text.find(from);
  CHECK(at != std::string::npos);
  return at == std::string::npos ? text : text.replace(at, from.size(), to);
}

const char* const kReef = "[[growth]]\nfactor = 20\nsed_id = 2\n"
  "level_curve = [[-100, 1], [-3, 1], [0, 0]]\n";

ResultSteps result(const test::Folder& dir, const std::string& name) {
  ResultSteps r;
  std::string error;
  CHECK_THAT(readResultSteps(dir.file(name), r, error), error);
  return r;
}

void seaLevel() {
  RunFolder dir;
  Outcome o = run(dir, "a.toml", base("a.gridb", "", "sealevel = -5\n") +
    kReef);
  CHECK(o.ok);
  ResultSteps a = result(dir, "a.gridb");
  near("one sea level holds", a.sealevel.back(), -5, 1e-6);
  near("the reef grows to it", a.surface.back()(5, 5), -5, 0.02);
  // Continued: that sea level, and settings of the sediments
  o = run(dir, "b.toml", "output = \"b.gridb\"\ncontinue_from = \"a.gridb\"\n"
    "export = \"b.csv\"\n[sediments]\nactive_layer = 2\n"
    "settling_velocity = [0, 0, 0.001]\n"
    "[time]\nstep_duration = 2\nstep_count = 2\n"
    "[[facies]]\nname = \"sand\"\nnet = true\nsediments = [2]\n"
    "fraction = [0.5, 1]\n" + std::string(kReef));
  CHECK(o.ok || says(o, "no message"));
  if (!o.ok) return;
  ResultSteps b = result(dir, "b.gridb");
  near("the sea level is carried on", b.sealevel.back(), -5, 1e-6);
  near("steps in all", (double)b.time.size(), 6, 0);
  const std::string csv = test::readBytes(dir.file("b.csv"));
  CHECK(csv.find("NET_BODY") != std::string::npos);
  o = run(dir, "c.toml", "output = \"c.gridb\"\ncontinue_from = \"a.gridb\"\n"
    "[sediments]\ndiameters = [1, 2, 3]\n"
    "[time]\nstep_duration = 2\nstep_count = 2\n");
  CHECK(!o.ran && says(o, "is taken from the continue_from file"));
}

void tectonicsKept() {
  // Uplift taken over by a run without structure: the surfaces are written
  // without it, as in every other run
  RunFolder dir;
  Outcome o = run(dir, "a.toml", base("a.gridb",
    "initial_tectonics = { values = [" + [] {
      std::string rows;
      for (int j = 0; j < 12; j++) {
        rows += j ? ", [" : "[";
        for (int i = 0; i < 12; i++) rows += i ? ", 20" : "20";
        rows += "]";
      }
      return rows;
    }() + "] }\n", "sealevel = 0\n"));
  CHECK(o.ok || says(o, "no message"));
  if (!o.ok) return;
  ResultSteps a = result(dir, "a.gridb");
  for (const Grid& g : a.surface)
    near("surface without the uplift", g(3, 3), -30, 1e-6);
  near("the uplift", a.maps.back().at("TECTONICS")(3, 3), 20, 1e-6);
}

void weight() {
  // Local isostasy under 100 m of mud that compacts: the grains and the
  // water in the pores weigh on the crust, water fills what sinks
  RunFolder dir;
  std::string text = base("w.gridb", "", "sealevel = 0\n");
  text.replace(text.find("z0 = -30"), 8, "z0 = -900");
  text.replace(text.find("step_count = 3"), 14, "step_count = 40");
  const Outcome o = run(dir, "w.toml", text + "[[growth]]\nfactor = 50\n"
    "sed_id = 3\ntime_curve = [[0, 1], [2, 1], [2, 0], [100, 0]]\n"
    "[compaction]\nporosity = [0.4, 0.5, 0.63]\n"
    "decay_length = [3000, 2500, 1960]\ngrain_density = 2700\n"
    "[flexure]\nelastic_thickness = 0\nmantle_density = 3300\n"
    "water_density = 1030\nsediment_density = 2300\n");
  CHECK(o.ok || says(o, "no message"));
  if (!o.ok) return;
  const ResultSteps r = result(dir, "w.gridb");
  const double grains = 100 - 0.63 * 1960 * (1 - std::exp(-100.0 / 1960));
  near("sinking under mud (m)", r.maps.back().at("FLEX_DEFLECTION")(5, 5),
    grains * (2700 - 1030) / (3300 - 1030), 0.05);
}

void shallowWaves() {
  // Waves along the contours of a steep slope, bent beyond the sector
  RunFolder dir;
  std::string text = base("s.gridb", "", "sealevel = 0\n", "40");
  text.replace(text.find("z0 = -30, slope_x = 0"), 21,
    "z0 = -1990, slope_x = 0.1");
  const Outcome o = run(dir, "s.toml", text +
    "[[wave]]\nsources = [[0, 1, 6]]\n");
  CHECK(o.ok || says(o, "no message"));
  if (!o.ok) return;
  const ResultSteps r = result(dir, "s.gridb");
  CHECK(r.surface.back().is_finite());
  for (const auto& m : r.maps.back())
    CHECK_THAT(m.second.is_finite(), m.first);
}

void refused() {
  RunFolder dir;
  auto refuses = [&](const std::string& text, const std::string& why) {
    const Outcome o = run(dir, "r.toml", text);
    CHECK_THAT(!o.ran && says(o, why), why);
  };
  std::string four = base("r.gridb", "", "sealevel = 0\n");
  four.replace(four.find("[1, 0.2, 0.02]"), 14, "[1, 0.2, 0.02, 2]");
  refuses(four, "3 values for 4 diameters");
  const std::string good = base("r.gridb", "", "sealevel = 0\n");
  refuses(good + "[compaction]\nporosity = [0.4]\ndecay_length = [2000]\n"
    "[[wave]]\nsources = [[270, 1, 6]]\n",
    "porosity needs one value for each of the 3 sediments");
  refuses(good + "[compaction]\nporosity = [0.4, 0.5, 0.6]\n"
    "decay_length = [2000, 2000, 2000]\ngrain_density = [2650, 2700]\n",
    "grain_density needs one value");
  refuses(good + "[synthetic]\nmatrix_velocity = 5000\n"
    "porosity = [0.4, 0.5, 0.6]\ndecay_length = [2000, 2000, 2000]\n"
    "[[seismic]]\nfile = \"s.sgy\"\nx = [600, 900]\n",
    "no node of the grid lies in its x range");
  test::writeBytes(dir.file("loop.toml"), "include = \"loop.toml\"\n");
  refuses(good + "include = \"loop.toml\"\n", "includes itself");
  const Outcome m = run(dir, "m.toml", good, "[[measure]]\nname = \"t\"\n"
    "kind = \"thickness\"\nsediments = [7]\n");
  CHECK(!m.ran && says(m, "there is no sediment 7"));
  // Numbers of nodes as TOML writes them
  CHECK(run(dir, "n.toml", base("n.gridb", "", "sealevel = 0\n", "1.2e1")).ok);
}

void failedFiles() {
  RunFolder dir;
  test::writeBytes(dir.file("file"), "x");
  Outcome o = run(dir, "a.toml", base("a.gridb",
    "export = [\"file/x.nc\", \"a.csv\"]\n", "sealevel = 0\n") + kReef);
  CHECK(o.ran && !o.ok && says(o, "cannot write"));
  CHECK(std::filesystem::exists(dir.file("a.csv")));
  o = run(dir, "p.toml", base("p.gridb", "postprocess = \"exit 3\"\n",
    "sealevel = 0\n"));
  CHECK(o.ran && !o.ok && says(o, "the command after the run failed"));
}

/// Largest difference of the last surfaces of two results
double lastDifference(const ResultSteps& a, const ResultSteps& b) {
  return arma::abs(a.surface.back() - b.surface.back()).max();
}

/// The grains of a grown class cloud no water, whatever their source is
void clearWater() {
  RunFolder dir;
  std::string bed = "NX = 12\nNY = 12\nCELLSIDE = 500\nBATHYMETRY =\n";
  for (int iy = 0; iy < 12; iy++) // A step in the sea floor: grains settle
    bed += "-10 -10 -10 -10 -10 -10 -30 -30 -30 -30 -30 -30\n"; // below it
  test::writeBytes(dir.file("bed.grid"), bed);
  auto text = [&](const std::string& name, const std::string& more) {
    return replaced(base(name, "", "sealevel = 0\n"),
      "plane = { z0 = -30, slope_x = 0, slope_y = 0 }",
      "file = \"bed.grid\"") + "[[dispersion]]\ndiffusivity = 20000\n"
      "[[growth]]\nfactor = 0.5\nsed_id = 2\n"
      "clarity_curve = [[0, 1], [0.001, 0.2], [0.5, 0]]\n" + more;
  };
  CHECK(run(dir, "a.toml", text("a.gridb", "")).ok);
  const Outcome o = run(dir, "b.toml", text("b.gridb",
    "[provenance]\nbasement = \"bedrock\"\ngrowth = [\"reef\"]\n"));
  CHECK(o.ok || says(o, "no message"));
  if (!o.ok) return;
  near("the same with sources", lastDifference(result(dir, "a.gridb"),
    result(dir, "b.gridb")), 0, 1e-5);
}

/// Growth follows the light and the waves, and rests in calm water
void growthSettings() {
  RunFolder dir;
  const std::string sea = base("a.gridb", "", "sealevel = -20\n");
  auto grown = [&](const std::string& name, const std::string& rest) {
    const Outcome o = run(dir, name + ".toml",
      replaced(sea, "a.gridb", name + ".gridb") + rest);
    CHECK(o.ok || says(o, "no message"));
    return o.ok ? result(dir, name + ".gridb").surface.back()(5, 5) + 30 : 0;
  };
  const std::string reef = "[[growth]]\nfactor = 0.01\nsed_id = 2\n";
  const std::string wave = "[[wave]]\nmove_sediment = false\nsources = "
    "[[90, 2, 10, SHARE]]\n";
  // 0.01 m/ka for 6 ka in 10 m of water
  near("light", grown("light", reef + "light = { extinction = 0.1, "
    "surface = 400, saturation = 400 }\n"),
    0.06 * std::tanh(std::exp(-1.0)), 5e-5);
  const std::string motion = "water_motion = { still_water = 0.1, "
    "full_transfer = 0.001 }\n";
  near("waves all the time", grown("all", replaced(wave, "SHARE", "1") +
    reef + motion), 0.06, 1e-5);
  near("waves for a quarter of the time", grown("part",
    replaced(wave, "SHARE", "0.25") + reef + motion),
    0.06 * (0.25 + 0.75 * 0.1), 1e-5);
  Outcome o = run(dir, "r.toml", sea + reef + "water_motion = {}\n");
  CHECK(!o.ran && says(o, "water_motion"));
  o = run(dir, "r.toml", sea + reef + "light = { colour = 1 }\n");
  CHECK(!o.ran && says(o, "colour"));
  o = run(dir, "r.toml", sea + "[[growth]]\nfactor = -1\nsed_id = 2\n");
  CHECK(!o.ran && says(o, "[karst]"));
}

} // namespace

int main(int argc, char** argv) {
  const std::map<std::string, std::function<void()>> cases = {
    {"sea_level", seaLevel}, {"tectonics_kept", tectonicsKept},
    {"weight", weight}, {"shallow_waves", shallowWaves},
    {"refused", refused}, {"failed_files", failedFiles},
    {"clear_water", clearWater}, {"growth_settings", growthSettings}};
  const auto chosen = cases.find(argc > 1 ? argv[1] : "");
  if (chosen == cases.end()) {
    std::printf("give one of the cases\n");
    return 1;
  }
  chosen->second();
  return test::result();
}

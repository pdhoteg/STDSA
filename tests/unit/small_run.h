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
    Whole runs on a small grid for the tests: writes the run file, runs it
    and keeps what it wrote to the screen
\*---------------------------------------------------------------------------*/

#pragma once

#include <iostream>
#include <map>
#include <regex>
#include <sstream>
#include <string>
#include <vector>

#include "io/result_export.h"
#include "model/simulation.h"
#include "tests/unit/check.h"

namespace test {

struct RunOutput {
  bool started = false;
  bool ok = false;
  std::string log;
  double seconds = 0;

  bool says(const std::string& text) const {
    return log.find(text) != std::string::npos;
  }
  /// The log from the end of the last step on
  std::string endTables() const {
    const std::size_t at = log.find("End of the steps");
    return at == std::string::npos ? "" : log.substr(at);
  }
};

/// Runs a run file. What it writes to the error stream goes to the log
inline RunOutput runFile(const std::string& path,
                         const std::vector<std::string>& settings = {},
                         const std::string& restart = "",
                         const std::string& measures = "") {
  std::ostringstream text;
  std::streambuf* const screen = std::cerr.rdbuf(text.rdbuf());
  RunOutput out;
  Timer timer;
  {
    stdsa::Simulation run(path);
    run.setSettings(settings);
    if (!restart.empty()) run.setRestart(restart);
    if (!measures.empty()) run.setMeasureFile(measures);
    out.started = run.run();
    out.ok = out.started && run.ok();
  }
  out.seconds = timer.seconds();
  std::cerr.rdbuf(screen);
  out.log = text.str();
  return out;
}

/// Writes a run file with the result `name`.gridb beside it, and runs it
inline RunOutput runText(const Folder& folder, const std::string& name,
                         const std::string& text,
                         const std::vector<std::string>& settings = {}) {
  const std::string path = folder.file(name + ".toml");
  writeBytes(path, "title = \"test\"\noutput = \"" +
                       folder.file(name + ".gridb") + "\"\n" + text);
  return runFile(path, settings);
}

inline stdsa::ResultSteps resultOf(const std::string& path) {
  stdsa::ResultSteps result;
  std::string error;
  check(stdsa::readResultSteps(path, result, error), path + ": " + error,
        __FILE__, __LINE__);
  return result;
}

/// Greatest difference of two grids; infinite if the sizes differ
inline double greatestDifference(const stdsa::Grid& a, const stdsa::Grid& b) {
  if (a.n_rows != b.n_rows || a.n_cols != b.n_cols) return HUGE_VAL;
  double most = 0;
  for (arma::uword n = 0; n < a.n_elem; ++n)
    most = std::max(most, std::fabs(a[n] - b[n]));
  return most;
}

/// A line of the table of volumes at the end of the log
struct BalanceLine {
  bool found = false, checked = false;
  double brought = 0, made = 0, left = 0, dissolved = 0, changed = 0;
  double difference = 0, relative = 0;
  std::string note;           // the line below it, if there is one
};
inline BalanceLine balanceOf(const RunOutput& run,
                             const std::string& process) {
  BalanceLine line;
  std::istringstream lines(run.endTables());
  std::string text;
  while (std::getline(lines, text)) {
    if (line.found) {
      if (text.compare(0, 4, "    ") == 0) line.note = text.substr(4);
      return line;
    }
    if (text != "  " + process &&
        text.compare(0, process.size() + 3, "  " + process + " ") != 0)
      continue;
    std::string numbers = text.substr(process.size() + 2);
    if (numbers.empty()) std::getline(lines, numbers);   // after a long name
    std::istringstream row(numbers);
    line.found = static_cast<bool>(row >> line.brought >> line.made >>
                                   line.left >> line.dissolved >>
                                   line.changed);
    line.checked =
        static_cast<bool>(row >> line.difference >> line.relative);
  }
  return line;
}

/// A map with one value, as a run file takes it
inline std::string evenMap(int nx, int ny, const std::string& value) {
  std::string row, text;
  for (int i = 0; i < nx; ++i) row += (i ? "," : "") + value;
  for (int j = 0; j < ny; ++j) text += (j ? ",[" : "[") + row + "]";
  return "{values = [" + text + "]}";
}

/// A coast that dips to the east, with every kind of process
inline std::string everything(int steps, int rounds) {
  return "[grid]\ncellside = 200\nnx = 30\nny = 12\n"
         "[bathymetry]\nplane = {z0 = 40, slope_x = -0.03, slope_y = 0}\n"
         "[sediments]\ndiameters = [0.5, 0.2, 0.02, 1, 5]\n"
         "base_fractions = [0.2, 0.3, 0.5, 0, 0]\n"
         "[time]\nstart = -4\nstep_duration = 0.5\nstep_count = " +
         std::to_string(steps) + "\nrounds = " + std::to_string(rounds) +
         "\nsealevel_curve = [[-4, 0], [-2, 4], [1, -3], [10, 2]]\n" + R"(
[[dispersion]]
diffusivity = [20, 40, 80, 20, 5]
[[channel]]
flood_share = 0.05
sources = [[0, 1000, 20, 0.00002, 0.00005, 0.0001, 0, 0]]
[[growth]]
factor = 1
sed_id = 4
level_curve = [[-30, 0], [-5, 1], [0, 1], [0.5, 0]]
orbital_curve = [[0, 0.3], [0.5, 1], [2, 0.5]]
clarity_curve = [[0, 1], [1, 0]]
[[wave]]
sources = [[90, 1, 6, 0.3], [60, 1.5, 7, 0.1]]
[wave_currents]
[[turbidity_current]]
event_period = 1
event_duration = 2
sources = [[2600, 1200, 400, 1500, 0, 5, 6, 0, 0]]
[stream_power]
erodibility = 0.0002
[hillslope]
diffusivity = 5
[[sheet_flow]]
factor = 0.001
map = @MAP1@
sed_factor = 0.5
[tide]
range = 1.5
factor = 0.01
critical_velocity = [0.5, 0.4, 0.2, 0.6, 1]
[pelagic]
rate = 0.02
composition = [0, 0, 1, 0, 0]
[organic]
productivity = 200
[slope_failure]
critical_angle = [30, 20, 10, 30, 40]
[karst]
rate = 0.1
soluble = [4]
[cementation]
from = [4]
to = [5]
marine_rate = 0.05
meteoric_rate = 0.05
[compaction]
porosity = [0.4, 0.45, 0.6, 0.4, 0.2]
decay_length = [2000, 2500, 1500, 1400, 1400]
[backstrip]
[[tectonics]]
factor = -0.2
map = @MAP1@
[[fault]]
factor = 200
type = "reverse"
dip = 5
hw_side = 1
taper = "none"
lateral = true
trace = [[1500, 2600], [1500, -200]]
[flexure]
elastic_thickness = 2000
[thermal]
beta = @MAP1.2@
rift_end = -10
[[bedrock_unit]]
base = -5
erodibility = 2
fractions = [1, 0, 0, 0, 0]
[[facies]]
name = "sand"
sediments = [1, 2]
fraction = [0.5, 1]
net = true
[[facies]]
name = "other"
[sequence]
file = "@SEQUENCE@"
[budget]
file = "@BUDGET@"
[maps]
erosion = true
)";
}

/// The kinds that do not go together with those of everything(): folding of
/// the buried layers, salt, sources of the grains, linked rounds of a thrust
inline std::string theOthers(int steps, int rounds) {
  return "[grid]\ncellside = 200\nnx = 30\nny = 12\n"
         "[bathymetry]\nplane = {z0 = 20, slope_x = -0.02, slope_y = 0}\n"
         "[sediments]\ndiameters = [0.5, 0.2, 0.02]\n"
         "base_fractions = [0.2, 0.3, 0.5]\n"
         "[time]\nstart = 0\nstep_duration = 1\nstep_count = " +
         std::to_string(steps) + "\nrounds = " + std::to_string(rounds) +
         "\nsealevel_curve = [[0, 0], [4, 4], [12, -3]]\n" + R"(
[provenance]
basement = "bedrock"
channel = ["north", "south"]
growth = "reef"
[[dispersion]]
diffusivity = [20, 40, 80]
[[channel]]
flood_share = 0.05
sources = [[0, 700, 20, 0.00002, 0.00005, 0.0001],
           [0, 1700, 15, 0.00002, 0.00005, 0.0001]]
[[growth]]
factor = 1
sed_id = 1
light = {extinction = 0.1, surface = 2000, saturation = 200}
water_motion = {}
[[wave]]
sources = [[90, 1, 6, 0.3]]
move_sediment = false
[hillslope]
diffusivity = 5
critical_slope = 0.6
[[fault]]
factor = 5
type = "reverse"
dip = 30
hw_side = 1
profile = "trishear"
tip_depth = 200
trace = [[2500, 2600], [2500, -200]]
[structure]
fold_layers = true
fold_depth_step = 10
[salt]
thickness = 200
roof = 100
viscosity = 1e17
[[facies]]
name = "sand"
sediments = [1, 2]
fraction = [0.5, 1]
net = true
[sequence]
file = "@SEQUENCE@"
[budget]
file = "@BUDGET@"
[maps]
erosion = true
)";
}

/// Puts maps and the names of files, after `name`, into a run file
inline std::string filledIn(const Folder& folder, const std::string& name,
                            std::string text) {
  const auto fill = [&](const std::string& key, const std::string& value) {
    for (std::size_t at = text.find(key); at != std::string::npos;
         at = text.find(key))
      text.replace(at, key.size(), value);
  };
  fill("@SEQUENCE@", folder.file(name + "_sequence.csv"));
  fill("@BUDGET@", folder.file(name + "_budget.csv"));
  for (const std::string value : {"1", "1.2"})
    fill("@MAP" + value + "@", evenMap(30, 12, value));
  return text;
}

inline std::string everythingAt(const Folder& folder, const std::string& name,
                                int steps, int rounds) {
  return filledIn(folder, name, everything(steps, rounds));
}

} // namespace test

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

#include "model/volume_balance.h"
#include "tests/unit/small_run.h"

namespace {

/// Three grain classes on a plane that dips to the east
std::string plane(double z0, double slope, const std::string& more) {
  char text[200];
  std::snprintf(text, sizeof text,
                "[grid]\ncellside = 100\nnx = 40\nny = 16\n"
                "[bathymetry]\nplane = {z0 = %g, slope_x = %g, "
                "slope_y = 0.0005}\n", z0, slope);
  return text + std::string(
      "[sediments]\ndiameters = [0.5, 0.2, 0.02]\n"
      "base_fractions = [0.2, 0.3, 0.5]\n"
      "[time]\nstep_duration = 1\nstep_count = 6\nrounds = 2\n") + more;
}

/// Runs one process alone and looks up its line in the table of volumes.
/// `limit`: of the volume moved; 0 if the process cannot be checked
test::BalanceLine alone(const test::Folder& folder, const std::string& name,
                        const std::string& text,
                        double limit = stdsa::VolumeBalance::process_limit) {
  const test::RunOutput run = test::runText(folder, "alone", text);
  CHECK_THAT(run.ok, name + ": " + run.log.substr(0, 2000));
  const test::BalanceLine line = test::balanceOf(run, name);
  CHECK_THAT(line.found, name + " is not in the table\n" + run.endTables());
  if (limit > 0) {
    CHECK_THAT(line.checked, name + " is not checked: " + line.note);
    char about[200];
    std::snprintf(about, sizeof about, "%s: %.3g + %.3g - %.3g - %.3g %+.3g "
                  "m3", name.c_str(), line.brought, line.made, line.left,
                  line.dissolved, line.changed);
    test::atMost(about, line.relative, limit);
  }
  else {
    CHECK_THAT(!line.checked, name + " is checked");
    std::printf("%s: not checked\n", name.c_str());
  }
  if (!line.note.empty()) std::printf("  %s\n", line.note.c_str());
  CHECK_THAT(run.says("WARNING: volume balance") ==
                 (line.note.find("above the limit") != std::string::npos ||
                  run.endTables().find("above the limit") !=
                      std::string::npos),
             "a warning in the log for each difference above the limit");
  return line;
}

const char* const kNoSea = "sealevel = -1000\n";

void land(const test::Folder& f) {
  const std::string map = test::evenMap(40, 16, "1");
  auto line = alone(f, "stream power",
                    plane(100, -0.03, std::string(kNoSea) +
                                          "[stream_power]\nerodibility = "
                                          "0.02\n"));
  CHECK(line.left > 0);
  alone(f, "stream power",
        plane(60, -0.03, "sealevel = 0\n[stream_power]\nerodibility = "
                         "2\n"));
  alone(f, "hillslope",
        plane(100, -0.2, std::string(kNoSea) +
                             "[hillslope]\ndiffusivity = 50\n"));
  alone(f, "hillslope",
        plane(100, -0.2, std::string(kNoSea) + "[hillslope]\ndiffusivity = "
                             "50\ncritical_slope = 0.6\n"));
  alone(f, "sheet flow",
        plane(60, -0.03, "sealevel = 0\n[[sheet_flow]]\nfactor = 0.01\n"
                         "sed_factor = 20000\nmap = " + map + "\n"));
  line = alone(f, "channels",
               plane(20, -0.01, "sealevel = 0\n[[channel]]\nflood_share = "
                                "0.05\nsources = [[0, 800, 20, 0.0002, "
                                "0.0003, 0.0005]]\n"));
  CHECK(line.brought > 0);
  line = alone(f, "channels",
               plane(100, -0.01, std::string(kNoSea) +
                                     "[[channel]]\nflood_share = 0.05\n"
                                     "open_edge = \"east\"\nsources = [[0, "
                                     "800, 20, 0.0002, 0.0003, 0.0005]]\n"));
  CHECK(line.left > 0);
}

void coast(const test::Folder& f) {
  alone(f, "tides",
        plane(3, -0.004, "sealevel = 0\n[tide]\nrange = 3\nfactor = 0.05\n"
                         "critical_velocity = [0.3, 0.2, 0.1]\n"));
  const auto line = alone(
      f, "waves", plane(4, -0.01, "sealevel = 0\n[[wave]]\nsources = [[90, "
                                  "1.5, 7, 0.3], [60, 1, 6, 0.2]]\n"));
  CHECK(line.brought == 0 && line.left == 0);
  alone(f, "dispersion",
        plane(20, -0.03, "sealevel = 0\n[[dispersion]]\ndiffusivity = [50, "
                         "100, 200]\nlevel_curve = [[-30, 0.2], [0, 5], "
                         "[5, 1]]\n"));
}

void deep(const test::Folder& f) {
  auto line = alone(
      f, "turbidity currents",
      plane(-100, -0.03, "sealevel = 0\n[[turbidity_current]]\nevent_period "
                         "= 1\nevent_duration = 3\nsources = [[300, 800, "
                         "400, 3000, 0, 20, 30]]\n"));
  CHECK(line.brought > 0);
  line = alone(f, "pelagic",
               plane(-20, -0.03, "sealevel = 0\n[pelagic]\nrate = 0.1\n"
                                 "composition = [0, 1, 3]\nhemipelagic = "
                                 "0.2\ncarbonate = [2]\nlysocline = 60\n"
                                 "ccd = 120\n"));
  CHECK(line.made > 0);
  line = alone(f, "pelagic",
               plane(-20, -0.03, "sealevel = 0\n[pelagic]\nrate = 0.1\n"
                                 "composition = [0, 0, 1]\n"));
  CHECK(line.made > 0);
  // Sediment piles up on a slope until it fails
  line = alone(f, "slope failure",
               plane(-20, -0.1, "sealevel = 0\n[[turbidity_current]]\n"
                                "event_period = 1\nevent_duration = 3\n"
                                "sources = [[300, 800, 400, 3000, 0, 20, "
                                "30]]\n[slope_failure]\ncritical_angle = "
                                "[8, 5, 2]\nbedrock = true\n"));
  line = alone(f, "slope failure",
               plane(-20, -0.1, "sealevel = 0\n[slope_failure]\n"
                                "critical_angle = [8, 5, 2]\nbedrock = "
                                "true\nfine_diameter = 0.05\n"
                                "turbidite_angle = 0.3\n"));
  line = alone(f, "organic",
               plane(-20, -0.03, "sealevel = 0\n[pelagic]\nrate = 0.1\n"
                                 "composition = [0, 0, 1]\n[organic]\n"
                                 "productivity = 200\n"));
}

void growth(const test::Folder& f) {
  const std::string reef =
      "[[growth]]\nfactor = 1\nsed_id = 2\nlevel_curve = [[-30, 0], [-5, 1], "
      "[0, 1]]\n[[growth]]\nfactor = 0.5\nsed_id = 1\nlevel_curve = [[-30, "
      "1], [0, 0]]\n";
  auto line = alone(f, "growth", plane(5, -0.01, "sealevel = 0\n" + reef));
  CHECK(line.made > 0);
  // A falling sea lays the reef bare
  const std::string fall = "sealevel_curve = [[0, 0], [3, 0], [4, -15]]\n";
  line = alone(f, "karst",
               plane(5, -0.01, fall + reef +
                                   "[karst]\nrate = 0.5\nsoluble = [2]\n"));
  CHECK(line.dissolved > 0);
  line = alone(f, "karst",
               plane(5, -0.01, fall + reef + "[karst]\nrate = 0.5\nsoluble = "
                                             "[1, 2]\n"));
  CHECK(line.dissolved > 0);
  alone(f, "cementation",
        plane(5, -0.01, fall + reef + "[cementation]\nfrom = [2]\nto = [3]\n"
                                      "marine_rate = 0.1\nmeteoric_rate = "
                                      "0.2\n"));
  alone(f, "cementation",
        plane(5, -0.01, fall + reef + "[cementation]\nfrom = [1, 2]\nto = "
                                      "[3, 3]\nmarine_rate = 0.1\n"));
  line = alone(f, "compaction",
               plane(5, -0.01, "sealevel = 0\n" + reef +
                                   "[compaction]\nporosity = [0.4, 0.5, "
                                   "0.7]\ndecay_length = [2000, 1500, 500]"
                                   "\n"));
  CHECK(line.changed < 0);
  const std::string fault =
      "[[fault]]\nfactor = 150\ntype = \"reverse\"\ndip = 30\nhw_side = 1\n"
      "trace = [[2000, 1700], [2000, -200]]\n";
  line = alone(f, "faults, with lateral motion",
               plane(5, -0.01, "sealevel = 0\n" + reef + fault +
                                   "lateral = true\n"));
  CHECK(line.left > 0 || line.brought > 0);
  line = alone(f, "faults",
               plane(5, -0.01, "sealevel = 0\n" + reef + fault +
                                   "profile = \"trishear\"\ntip_depth = 200\n"
                                   "[structure]\nfold_layers = true\n"
                                   "fold_depth_step = 10\n"));
  CHECK(line.changed != 0);
}

} // namespace

int main(int argc, char* argv[]) {
  test::Folder folder;
  const std::string part = argc > 1 ? argv[1] : "";
  if (part.empty() || part == "land") land(folder);
  if (part.empty() || part == "coast") coast(folder);
  if (part.empty() || part == "deep") deep(folder);
  if (part.empty() || part == "growth") growth(folder);
  CHECK(test::checks > 0);
  return test::result();
}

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
    Settings: wrong lengths,
    negative values, shares above 1 and the refused keys
\*---------------------------------------------------------------------------*/

#include <cstdio>
#include <string>
#include <vector>

#include "processes/wave_settings.h"
#include "diffusion_test_support.h"

using namespace stdsa;
using namespace stdsa::test;

namespace {

bool has(const std::string& text, const std::string& part) {
  return text.find(part) != std::string::npos;
}

/// Expects the rows to be refused with a message holding `part`
void refused(Checks& check, const std::vector<std::vector<double>>& rows,
             const std::string& part, const std::string& what) {
  std::vector<WaveCondition> c;
  std::string error;
  const bool ok = waveSources("[[wave]] 1", rows, c, error);
  std::printf("%-22s -> %s\n", what.c_str(), error.c_str());
  check(!ok && has(error, "[[wave]] 1") && has(error, part), what);
}

}  // namespace

int main(int argc, char** argv) {
  const std::string name = argc > 1 ? argv[1] : "";
  if (name != "settings") {
    std::printf("unknown case '%s'\n", name.c_str());
    return 2;
  }
  Checks check;
  std::vector<WaveCondition> c;
  std::string error;
  check(waveSources("[[wave]] 1", {{90, 2.0, 10, 0.7}, {135, 3.5, 12}}, c,
                    error) && c.size() == 2 && c[1].share == 1.0 &&
            c[0].share == 0.7,
        "good rows; share 1 if left out");
  refused(check, {{90, 2.0}}, "3 or 4 numbers", "row too short");
  refused(check, {{90, 2.0, 10, 0.5, 1}}, "3 or 4 numbers", "row too long");
  refused(check, {{90, -1.0, 10}}, "height", "negative height");
  refused(check, {{90, 1.0, 0}}, "period", "period 0");
  refused(check, {{90, 1.0, -8}}, "period", "negative period");
  refused(check, {{90, 1.0, 8, 1.5}}, "share", "share above 1");
  refused(check, {{90, 1.0, 8, 0}}, "share", "share 0");
  refused(check, {{90, 1.0, 8, -0.2}}, "share", "negative share");

  std::vector<WaveCondition> all;
  waveSources("[[wave]] 1", {{90, 2.0, 10, 0.7}}, all, error);
  waveSources("[[wave]] 2", {{180, 2.0, 10, 0.5}}, all, error);
  const bool shares = checkShares(all, error);
  std::printf("%-22s -> %s\n", "shares sum to 1.2", error.c_str());
  check(!shares && has(error, "more than 1"), "shares of all groups above 1");
  all.pop_back();
  check(checkShares(all, error), "shares at most 1 pass");

  const struct { std::string group, key, part; } keys[] = {
      {"[[wave]] 1", "factor", "multiply the heights instead"},
      {"[[wave]] 1", "sed_factor", "move_sediment = false"},
      {"[wave_currents]", "factor", "the current follows from the waves"},
      {"[wave_currents]", "sed_factor", "the current follows from the waves"},
      {"[wave_currents]", "max_depth", "the current follows from the waves"},
  };
  for (const auto& k : keys) {
    const std::string m = refusedWaveKey(k.group, k.key);
    std::printf("%-22s -> %s\n", (k.group + " " + k.key).c_str(), m.c_str());
    check(has(m, k.group) && has(m, k.key) && has(m, k.part),
          k.group + " " + k.key + " refused");
  }
  check(refusedWaveKey("[[wave]] 1", "sources").empty(), "sources allowed");
  check(refusedWaveKey("[[wave]] 1", "max_depth").empty(),
        "max_depth is refused only in [wave_currents]");

  check(!checkCurrentSettings(false, 1.0, error) && has(error, "[[wave]]"),
        "[wave_currents] needs [[wave]]");
  std::printf("%-22s -> %s\n", "currents, no waves", error.c_str());
  check(!checkCurrentSettings(true, -1.0, error) && has(error, "mixing"),
        "negative mixing refused");
  check(checkCurrentSettings(true, 0.0, error), "mixing 0 passes");

  check(!checkDriftSettings(false, {2e-4}, 0.0, error) &&
            has(error, "[[wave]]"), "[longshore_drift] needs [[wave]]");
  check(!checkDriftSettings(true, {2e-4}, -1.0, error) &&
            has(error, "active_depth"), "negative depth refused");
  check(!checkDriftSettings(true, {2e-5, 9e-5}, 0.0, error) &&
            has(error, "0.1 mm"), "drift without sand refused");
  check(checkDriftSettings(true, {2e-5, 2e-4}, 10.0, error),
        "drift settings pass");

  check(!checkSedimentWaveSettings({0, 0}, {}, 3, error) &&
            has(error, "roughness") && has(error, "3"),
        "roughness of the wrong length");
  std::printf("%-22s -> %s\n", "roughness length", error.c_str());
  check(!checkSedimentWaveSettings({}, {0, -0.1, 0}, 3, error) &&
            has(error, "settling_velocity"),
        "negative settling velocity");
  std::printf("%-22s -> %s\n", "negative settling", error.c_str());
  check(checkSedimentWaveSettings({0, 0, 0.16}, {0, 0, 0}, 3, error),
        "good sediment settings pass");
  return check.result();
}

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
    Checks of the wave settings
\*---------------------------------------------------------------------------*/

#include "processes/wave_settings.h"

#include "processes/drift_law.h"

#include <cmath>

namespace stdsa {

namespace {

// Shares read from a file in decimal sum to 1 within a few roundings of
// each; this allows for that and nothing a user would write
const double kShareTolerance = 1.0e-9;

// Numbers of a row of `sources`: azimuth, height, period and the optional
// share
const std::size_t kLeastRow = 3;
const std::size_t kLongestRow = 4;

}  // namespace

bool waveSources(const std::string& group,
                 const std::vector<std::vector<double>>& rows,
                 std::vector<WaveCondition>& conditions, std::string& error) {
  if (rows.empty()) {
    error = group + ": `sources` needs at least one row";
    return false;
  }
  for (std::size_t r = 0; r < rows.size(); ++r) {
    const std::vector<double>& row = rows[r];
    const std::string where =
        group + ", row " + std::to_string(r + 1) + " of `sources`";
    if (row.size() < kLeastRow || row.size() > kLongestRow) {
      error = where + ": a row has 3 or 4 numbers: azimuth (deg, from), "
                      "height Hs (m), period (s) and share of the time";
      return false;
    }
    for (double v : row) {
      if (!std::isfinite(v)) {
        error = where + ": a number is not finite";
        return false;
      }
    }
    WaveCondition c;
    c.azimuth = row[0];
    c.height = row[1];
    c.period = row[2];
    c.share = row.size() == kLongestRow ? row[3] : 1.0;
    if (!(c.height >= 0.0)) {
      error = where + ": the height must be at least 0";
      return false;
    }
    if (!(c.period > 0.0)) {
      error = where + ": the period must be above 0";
      return false;
    }
    if (!(c.share > 0.0) || c.share > 1.0) {
      error = where + ": the share of the time must be above 0 and at most 1";
      return false;
    }
    conditions.push_back(c);
  }
  return true;
}

bool checkShares(const std::vector<WaveCondition>& conditions,
                 std::string& error) {
  double total = 0.0;
  for (const WaveCondition& c : conditions) total += c.share;
  if (total > 1.0 + kShareTolerance) {
    error = "[[wave]]: the shares of the time of all rows of all groups "
            "add up to " + std::to_string(total) + ", more than 1";
    return false;
  }
  return true;
}

std::string refusedWaveKey(const std::string& group, const std::string& key) {
  const bool currents = group.find("wave_currents") != std::string::npos;
  std::string replace;
  if (key == "factor") {
    replace = currents ? "the current follows from the waves"
                       : "multiply the heights instead";
  } else if (key == "sed_factor") {
    replace = currents ? "the current follows from the waves"
                       : "waves move sediment by Bailard's law; use "
                         "move_sediment = false to stop it";
  } else if (key == "max_depth" && currents) {
    replace = "the current follows from the waves";
  } else {
    return std::string();
  }
  return group + ": the key `" + key + "` is no longer used: " + replace;
}

bool checkCurrentSettings(bool has_waves, double mixing, std::string& error) {
  if (!has_waves) {
    error = "[wave_currents] needs [[wave]]: the current follows from the "
            "waves";
    return false;
  }
  if (!std::isfinite(mixing) || mixing < 0.0) {
    error = "[wave_currents]: `mixing` must be at least 0";
    return false;
  }
  return true;
}

bool checkDriftSettings(bool has_waves, const std::vector<double>& diameter,
                        double active_depth, std::string& error) {
  if (!has_waves) {
    error = "[longshore_drift] needs a [[wave]] group that moves sediment";
    return false;
  }
  if (!std::isfinite(active_depth) || active_depth < 0.0) {
    error = "[longshore_drift]: `active_depth` must be at least 0";
    return false;
  }
  for (const double d : diameter)
    if (d >= kFinestDrift) return true;
  error = "[longshore_drift] needs a sediment of at least 0.1 mm: finer "
          "grains do not travel along the coast";
  return false;
}

bool checkSedimentWaveSettings(const std::vector<double>& roughness,
                               const std::vector<double>& settling,
                               int classes, std::string& error) {
  const auto check = [&](const std::vector<double>& v,
                         const std::string& key) {
    if (v.empty()) return true;
    if (static_cast<int>(v.size()) != classes) {
      error = "[sediments]: `" + key + "` needs one value for each of the " +
              std::to_string(classes) + " classes";
      return false;
    }
    for (double x : v) {
      if (!std::isfinite(x) || x < 0.0) {
        error = "[sediments]: the values of `" + key +
                "` must be at least 0 (0: from the diameter)";
        return false;
      }
    }
    return true;
  };
  return check(roughness, "roughness") &&
         check(settling, "settling_velocity");
}

}  // namespace stdsa

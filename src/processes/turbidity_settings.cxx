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
    Checks of a [[turbidity_current]] group of the run file
\*---------------------------------------------------------------------------*/

#include "processes/turbidity_settings.h"

#include <algorithm>
#include <cmath>

namespace stdsa {

namespace {

const std::size_t kBeforeSediment = 4;  // x, y, width, water
const double kSecondsPerHour = 3600.0;

// Below this the simple equations of a current give more energy to an
// eroding current than it can have (Hu et al. 2015)
const double kLeastDrag = 0.001;

} // namespace

bool readTurbidityGroup(const TurbidityGroup& group,
                        const TurbidityBasin& basin,
                        std::vector<TurbiditySource>& sources,
                        TurbiditySettings& settings, std::string& error) {
  const auto refuse = [&](const std::string& text) {
    error = "[[turbidity_current]]: " + text;
    return false;
  };
  const auto above = [](double value) {
    return value > 0.0 && std::isfinite(value);
  };
  if (!above(group.event_period)) return refuse("event_period must be above 0");
  if (!above(group.event_duration)) {
    return refuse("event_duration must be above 0");
  }
  if (!(group.drag >= kLeastDrag) || !std::isfinite(group.drag)) {
    return refuse("drag must be at least 0.001");
  }
  if (!above(group.mud_strength)) return refuse("mud_strength must be above 0");
  if (!(group.mud_erosion >= 0.0) || !std::isfinite(group.mud_erosion)) {
    return refuse("mud_erosion must not be negative");
  }
  for (std::size_t i = 0; i < group.time_curve.size(); ++i) {
    const Point& point = group.time_curve[i];
    if (!(point.y >= 0.0) || !std::isfinite(point.y)) {
      return refuse("time_curve must not be negative");
    }
    if (!std::isfinite(point.x) ||
        (i > 0 && !(point.x > group.time_curve[i - 1].x))) {
      return refuse("the times of time_curve must rise");
    }
  }
  if (group.sources.empty()) return refuse("sources is missing or empty");

  const std::size_t classes = basin.diameter.size();
  TurbiditySettings made;
  made.cellside = basin.cellside;
  made.period = group.event_period;
  made.duration = group.event_duration * kSecondsPerHour;
  made.drag = group.drag;
  made.mud_strength = group.mud_strength;
  made.mud_erosion = group.mud_erosion;
  made.full_duration = group.full_duration;
  for (std::size_t k = 0; k < classes; ++k) {
    for (int origin = 0; origin < basin.origins; ++origin) {
      made.diameter.push_back(basin.diameter[k]);
      made.settling.push_back(basin.settling[k]);
      made.porosity.push_back(basin.porosity[k]);
    }
  }

  std::vector<TurbiditySource> list;
  for (std::size_t i = 0; i < group.sources.size(); ++i) {
    const std::vector<double>& row = group.sources[i];
    const std::string name = "source " + std::to_string(i + 1) + ": ";
    if (row.size() != kBeforeSediment + classes) {
      return refuse(name + "it needs x, y, width, water and the sediment of " +
                    std::to_string(classes) + " classes, " +
                    std::to_string(kBeforeSediment + classes) +
                    " numbers, but has " + std::to_string(row.size()));
    }
    for (double value : row) {
      if (!std::isfinite(value)) return refuse(name + "a value is no number");
    }
    TurbiditySource source;
    source.x = row[0];
    source.y = row[1];
    source.width = row[2];
    source.water = row[3];  // the last value before the sediment
    if (source.x < 0.0 || source.x > (basin.nx - 1) * basin.cellside ||
        source.y < 0.0 || source.y > (basin.ny - 1) * basin.cellside) {
      return refuse(name + "it is outside the grid");
    }
    if (!(source.width > 0.0)) {
      return refuse(name + "the width must be above 0");
    }
    if (!(source.water > 0.0)) {
      return refuse(name + "the water must be above 0");
    }
    source.supply.assign(classes * basin.origins, 0.0);
    for (std::size_t k = 0; k < classes; ++k) {
      const double supply = row[kBeforeSediment + k];
      if (supply < 0.0) return refuse(name + "the sediment is negative");
      source.supply[k * basin.origins + basin.origin] = supply;
    }
    if (sourceConcentration(source, made) > kDenseLimit) {
      return refuse(name + "the concentration is above 0.1, but the laws are "
                           "for dilute currents");
    }
    list.push_back(source);
  }
  sources = list;
  settings = made;
  return true;
}

bool checkChannelEvents(bool has_event_period, bool has_event_duration,
                        std::string& error) {
  if (!has_event_period && !has_event_duration) return true;
  error = "turbidity currents have their own group [[turbidity_current]]";
  return false;
}

std::vector<TurbiditySource> scaledSources(
  const std::vector<TurbiditySource>& sources, double factor) {
  if (!(factor > 0.0)) return {};
  std::vector<TurbiditySource> scaled = sources;
  for (TurbiditySource& source : scaled) {
    source.water *= factor;
    for (double& supply : source.supply) supply *= factor;
  }
  return scaled;
}

} // namespace stdsa

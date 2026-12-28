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
    Tests of the checks of a [[turbidity_current]] group
\*---------------------------------------------------------------------------*/

#include "turbidity_check.h"
#include "processes/turbidity_settings.h"

#include <limits>

using namespace stdsa;

namespace {

TurbidityGroup goodGroup() {
  TurbidityGroup group;
  group.sources = {{3500, 5000, 400, 12000, 100, 100}};
  group.event_period = 1;
  group.event_duration = 6;
  return group;
}

TurbidityBasin basin() {
  TurbidityBasin made;
  made.nx = made.ny = 51;
  made.cellside = 200;
  made.diameter = std::vector<double>{0.12e-3, 0.02e-3};
  made.settling = std::vector<double>{0.01109, 3.0e-4};
  made.porosity = std::vector<double>{0.4, 0.4};
  made.origins = 3;
  made.origin = 1;
  return made;
}

void accepted() {
  std::vector<TurbiditySource> sources;
  TurbiditySettings settings;
  std::string error;
  check::that("a good group", readTurbidityGroup(goodGroup(), basin(), sources,
                                                 settings, error));
  check::near("duration (s)", settings.duration, 21600, 0.0);
  check::near("drag", settings.drag, 0.004, 0.0);
  check::near("mud strength (Pa)", settings.mud_strength, 1.0, 0.0);
  check::near("mud erosion (m/s)", settings.mud_erosion, 1.0e-7, 0.0);
  check::that("long events are shortened", !settings.full_duration);
  check::that("types", settings.diameter.size() == 6 &&
                         settings.diameter[2] == 0.12e-3 &&
                         settings.diameter[3] == 0.02e-3);
  check::that("supply of the origin of the group",
              sources[0].supply ==
                std::vector<double>({0, 100, 0, 0, 100, 0}));
  check::near("concentration", sourceConcentration(sources[0], settings),
              0.01, 1.0e-12);
}

void refused() {
  using Change = std::function<void(TurbidityGroup&)>;
  const std::vector<std::pair<std::string, Change>> cases = {
    {"event_period must be above 0",
     [](TurbidityGroup& g) { g.event_period = 0; }},
    {"event_duration must be above 0",
     [](TurbidityGroup& g) { g.event_duration = -1; }},
    {"drag must be at least 0.001", [](TurbidityGroup& g) { g.drag = 9e-4; }},
    {"mud_strength must be above 0",
     [](TurbidityGroup& g) { g.mud_strength = 0; }},
    {"mud_erosion must not be negative",
     [](TurbidityGroup& g) { g.mud_erosion = -1e-9; }},
    {"time_curve must not be negative",
     [](TurbidityGroup& g) { g.time_curve = {{0, 1}, {1, -1}}; }},
    {"the times of time_curve must rise",
     [](TurbidityGroup& g) { g.time_curve = {{1, 1}, {1, 1}}; }},
    {"sources is missing or empty",
     [](TurbidityGroup& g) { g.sources.clear(); }},
    {"6 numbers, but has 5",
     [](TurbidityGroup& g) { g.sources[0].pop_back(); }},
    {"6 numbers, but has 7",
     [](TurbidityGroup& g) { g.sources[0].push_back(1); }},
    {"a value is no number",
     [](TurbidityGroup& g) {
       g.sources[0][0] = std::numeric_limits<double>::quiet_NaN();
     }},
    {"it is outside the grid",
     [](TurbidityGroup& g) { g.sources[0][0] = 10001; }},
    {"it is outside the grid",
     [](TurbidityGroup& g) { g.sources[0][1] = -1; }},
    {"the width must be above 0",
     [](TurbidityGroup& g) { g.sources[0][2] = 0; }},
    {"the water must be above 0",
     [](TurbidityGroup& g) { g.sources[0][3] = 0; }},
    {"the sediment is negative",
     [](TurbidityGroup& g) { g.sources[0][5] = -1; }},
    {"the concentration is above 0.1",
     [](TurbidityGroup& g) { g.sources[0][3] = 1000; }},
  };
  for (const auto& entry : cases) {
    TurbidityGroup group = goodGroup();
    entry.second(group);
    std::vector<TurbiditySource> sources;
    TurbiditySettings settings;
    std::string error;
    const bool good =
      readTurbidityGroup(group, basin(), sources, settings, error);
    check::that(error, !good && sources.empty() &&
                         error.find(entry.first) != std::string::npos);
  }

  const std::string message =
    "turbidity currents have their own group [[turbidity_current]]";
  std::string error;
  check::that("a channel without events",
              checkChannelEvents(false, false, error) && error.empty());
  check::that("a channel with a period",
              !checkChannelEvents(true, false, error) && error == message);
  check::that("a channel with a duration",
              !checkChannelEvents(false, true, error) && error == message);
}

/// The input of `runTurbidity` is checked as well
void refusedByRun() {
  const auto attempt = [](const std::string& part, auto change) {
    Strata strata;
    std::string error;
    Strata::make(20, 20, 1, 1, 0.1, strata, error);
    strata.beginLayer();
    Grid top(20, 20), speed, thickness;
    top.fill(-500.0);
    std::vector<TurbiditySource> sources = {{500, 500, 100, 1000, {10}}};
    TurbiditySettings settings;
    settings.cellside = 100;
    settings.period = 1;
    settings.duration = 60;
    settings.diameter = std::vector<double>{0.12e-3};
    settings.settling = std::vector<double>{0.01109};
    settings.porosity = std::vector<double>{0.4};
    change(settings, sources);
    TurbidityReport report;
    const bool good = runTurbidity(top, strata, 0, 1, 0, 0, sources, settings,
                                   speed, thickness, report, error);
    check::that(part.empty() ? "good input" : error,
                part.empty() ? good : !good && error.find(part) !=
                                                 std::string::npos);
  };
  using S = TurbiditySettings;
  using L = std::vector<TurbiditySource>;
  attempt("", [](S&, L&) {});
  attempt("event_period", [](S& s, L&) { s.period = 0; });
  attempt("event_duration", [](S& s, L&) { s.duration = 0; });
  attempt("drag", [](S& s, L&) { s.drag = 0; });
  attempt("one value for each type", [](S& s, L&) { s.porosity.clear(); });
  attempt("out of range", [](S& s, L&) { s.settling[0] = 0; });
  attempt("outside the grid", [](S&, L& l) { l[0].x = 1901; });
  attempt("supply is negative", [](S&, L& l) { l[0].supply[0] = -1; });
  attempt("above 0.1", [](S&, L& l) { l[0].supply[0] = 200; });
}

void timeCurve() {
  const Curve curve = {{0, 1}, {10, 3}, {20, 0}};
  check::near("no curve", curveMean({}, 0, 1), 1.0, 0.0);
  check::near("before the first point", curveMean(curve, -5, -1), 1.0,
              1.0e-15);
  check::near("over a bend", curveMean(curve, 5, 15), 2.375, 1.0e-12);
  check::near("over all and beyond", curveMean(curve, -10, 30), 45.0 / 40.0,
              1.0e-12);
  const std::vector<TurbiditySource> sources = {{1, 2, 3, 100, {10, 5}}};
  const auto scaled = scaledSources(sources, 0.5);
  check::that("water and sediment together",
              scaled[0].water == 50 && scaled[0].supply[1] == 2.5);
  check::that("no source at 0", scaledSources(sources, 0.0).empty());
}

} // namespace

int main(int count, char** arguments) {
  return check::run({{"accepted", accepted},
                     {"refused", refused},
                     {"refused_by_run", refusedByRun},
                     {"time_curve", timeCurve}},
                    count, arguments);
}

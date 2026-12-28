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
    Tests of the laws and settings of growth in place
\*---------------------------------------------------------------------------*/

#include <algorithm>
#include <limits>

#include "growth_check.h"
#include "processes/growth_laws.h"

using namespace stdsa;

namespace {

double curveError(const LightSettings& s, const PiecewiseCurve& curve) {
  double worst = 0;
  const double deepest = -curve.points().front() * 1.2 + 1;
  const int samples = 2000000;
  for (int i = 1; i <= samples; ++i) {
    const double d = deepest * i / samples;
    worst = std::max(worst, std::abs(curve.value(-d) - lightFactor(d, s)));
  }
  return worst;
}

void light() {
  PiecewiseCurve curve;
  std::string error;
  check::isTrue("curve is made", lightCurve(LightSettings(), curve, error));
  const double depths[] = {0.5, 5, 20, 30, 50, 80};
  const double wanted[] = {0.50000, 1.00000, 0.96534, 0.71978, 0.18114,
                           0.01661};
  for (int i = 0; i < 6; ++i) {
    check::near("light at " + std::to_string(depths[i]) + " m",
                curve.value(-depths[i]), wanted[i], 1e-4);
  }
  check::isTrue("no growth at the sea", curve.value(0) == 0);
  check::isTrue("no growth above it", curve.value(3) == 0);
  check::isTrue("no growth in the dark", curve.value(-1000) == 0);
  check::atMost("points of the curve", curve.points().size(), 130);
  const auto has = [&](double x) {
    return std::find(curve.points().begin(), curve.points().end(), x) !=
           curve.points().end();
  };
  check::isTrue("points at the sea and at the tidal depth", has(0) && has(-1));

  const LightSettings settings[] = {
    {},
    {0.04, 2250, 50, 1},
    {0.16, 2000, 450, 1},
    {0.08, 2000, 200, 0},
    {0.08, 2000, 200, 30},
    {5, 1e6, 1, 0.1},
    {0.08, 1, 1e8, 1}};
  for (const LightSettings& s : settings) {
    if (!lightCurve(s, curve, error)) {
      check::isTrue("curve is made: " + error, false);
      continue;
    }
    check::atMost("distance from the law, extinction " +
                  std::to_string(s.extinction) + ", tidal depth " +
                  std::to_string(s.tidal_depth) + ", " +
                  std::to_string(curve.points().size()) + " points",
                  curveError(s, curve), 1e-4);
  }
}

void transfer() {
  const double orbital[] = {0.05, 0.1, 0.2, 0.4, 1};
  const double friction[] = {0.3000, 0.3000, 0.2429, 0.1368, 0.0715};
  const double speed[] = {7.81, 13.60, 21.76, 30.11, 48.34};
  for (int i = 0; i < 5; ++i) {
    const std::string at = " at " + std::to_string(orbital[i]) + " m/s";
    // The wanted factors have four digits
    check::near("friction" + at, waveFriction(orbital[i], 10, 0.16),
                friction[i], 1e-3 * friction[i]);
    check::near("transfer" + at, transferSpeed(orbital[i], 10, 0.16),
                speed[i], 1e-3 * speed[i]);
  }
  const WaterMotionSettings s;
  check::near("factor in still water", waterMotionFactor(0, 10, s), 0.05, 0);
  check::near("factor in strong waves", waterMotionFactor(2, 10, s), 1, 0);
  check::near("factor at 0.1 m/s", waterMotionFactor(0.1, 10, s),
              0.05 + 0.95 * transferSpeed(0.1, 10, 0.16) / 25, 1e-15);
}

/// Runs the check of a group that has to be refused
void refuse(const std::string& what, const GrowthSettings& s, bool waves,
            const std::string& part) {
  GrowthFactors factors;
  std::vector<std::string> notes;
  std::string error;
  if (completeGrowth(s, waves, factors, notes, error)) {
    check::isTrue(what + " is refused", false);
  } else {
    check::contains(what, error, part);
  }
}

void settings() {
  GrowthSettings good;
  good.factor = 1;

  GrowthSettings s = good;
  s.light = LightSettings();
  s.level_curve = check::curve({{-10, 1}, {0, 0}});
  refuse("light with level_curve", s, true, "give one of them");
  s = good;
  s.water_motion = WaterMotionSettings();
  refuse("water_motion without waves", s, false, "needs waves");

  const double nan = std::numeric_limits<double>::quiet_NaN();
  const double inf = std::numeric_limits<double>::infinity();
  const auto refuseLight = [&](const char* key, double LightSettings::*member,
                               double value) {
    GrowthSettings bad = good;
    bad.light = LightSettings();
    (*bad.light).*member = value;
    refuse(key, bad, true, std::string(key) + " = ");
  };
  for (const double value : {0.0, -1.0, nan, inf}) {
    refuseLight("light.extinction", &LightSettings::extinction, value);
    refuseLight("light.surface", &LightSettings::surface, value);
    refuseLight("light.saturation", &LightSettings::saturation, value);
  }
  for (const double value : {-1.0, nan, inf}) {
    refuseLight("light.tidal_depth", &LightSettings::tidal_depth, value);
  }
  const auto refuseMotion = [&](const char* key,
                                double WaterMotionSettings::*member,
                                double value) {
    GrowthSettings bad = good;
    bad.water_motion = WaterMotionSettings();
    (*bad.water_motion).*member = value;
    refuse(key, bad, true, std::string(key) + " = ");
  };
  for (const double value : {0.0, -1.0, nan, inf}) {
    refuseMotion("water_motion.full_transfer",
                 &WaterMotionSettings::full_transfer, value);
    refuseMotion("water_motion.roughness", &WaterMotionSettings::roughness,
                 value);
  }
  for (const double value : {-0.1, 1.1, nan, inf}) {
    refuseMotion("water_motion.still_water",
                 &WaterMotionSettings::still_water, value);
  }
  for (const double value : {-1.0, nan, inf}) {
    s = good;
    s.clarity_distance = value;
    refuse("clarity_distance", s, true, "clarity_distance = ");
  }

  const std::string dissolve = "use [karst] to dissolve";
  for (const double value : {-1.0, nan, inf}) {
    s = good;
    s.factor = value;
    refuse("factor", s, true, dissolve);
    s = good;
    s.map = Grid(2, 2, arma::fill::ones);
    s.map(1, 1) = value;
    refuse("map", s, true, dissolve);
  }
  const auto refuseCurve = [&](const char* key,
                               PiecewiseCurve GrowthSettings::*member) {
    GrowthSettings bad = good;
    bad.*member = check::curve({{0, 1}, {1, -0.5}, {2, 1}});
    refuse(key, bad, true, dissolve);
    bad.*member = check::curve({{0, 1}, {1, -0.5}, {1, 1}});  // before a jump
    refuse(key, bad, true, dissolve);
  };
  refuseCurve("level_curve", &GrowthSettings::level_curve);
  refuseCurve("time_curve", &GrowthSettings::time_curve);
  refuseCurve("clarity_curve", &GrowthSettings::clarity_curve);
  refuseCurve("energy_curve", &GrowthSettings::energy_curve);
  refuseCurve("orbital_curve", &GrowthSettings::orbital_curve);
  s = good;
  s.factory = "polar";
  refuse("unknown factory", s, true, "polar");

  GrowthSettings a = good, b = good;
  a.clarity_distance = 350;
  b.clarity_distance = 200;
  double distance = 0;
  std::string error;
  check::isTrue("two values of clarity_distance are refused",
                !clarityDistance({a, b}, distance, error));
  check::contains("clarity_distance", error, "one value for the run");
  check::isTrue("one group may leave it out",
                clarityDistance({b, good}, distance, error) &&
                  distance == 200);
  check::isTrue("default", clarityDistance({good}, distance, error) &&
                             distance == 350);

  // What is accepted, and the remarks for the log
  GrowthFactors factors;
  std::vector<std::string> notes;
  s = good;
  s.factory = "tropical";
  check::isTrue("tropical", completeGrowth(s, false, factors, notes, error));
  check::near("its light at 20 m", factors.depth.value(-20), 0.96534, 1e-4);
  check::near("its clarity at 0.02 m/ka", factors.clarity.value(0.02), 0.7, 0);
  check::isTrue("no remarks", notes.empty());
  s.level_curve = check::curve({{-10, 0.5}, {2, 0.5}, {2, 0}});
  check::isTrue("own curve with a factory",
                completeGrowth(s, false, factors, notes, error));
  check::near("the own curve wins", factors.depth.value(-5), 0.5, 0);
  check::isTrue("remark on growth above the sea",
                notes.size() == 1 &&
                  notes[0].find("above the sea") != std::string::npos);
  notes.clear();
  s = good;
  s.factory = "cool_water";
  check::isTrue("cool_water", completeGrowth(s, false, factors, notes, error));
  check::near("its factor at 100 m", factors.depth.value(-100),
              0.4 + 0.5 * 50 / 70, 1e-15);
  s.factory = "mud_mound";
  check::isTrue("mud_mound", completeGrowth(s, false, factors, notes, error));
  check::near("its factor at 5 m", factors.depth.value(-5), 0, 0);
  check::isTrue("no remarks", notes.empty());
  s = good;
  s.light = LightSettings{0.5, 1000, 500, 1};
  check::isTrue("light outside the published ranges",
                completeGrowth(s, false, factors, notes, error));
  check::isTrue("three remarks", notes.size() == 3);
}

} // namespace

int main(int count, char** arguments) {
  return check::runCase(count, arguments,
                        {{"light", light},
                         {"transfer", transfer},
                         {"settings", settings}});
}

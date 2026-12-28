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
    Laws and settings for sediment that grows in place
\*---------------------------------------------------------------------------*/

#include "processes/growth_laws.h"

#include <algorithm>
#include <cmath>
#include <limits>

#include "core/detmath.h"
#include "core/number_text.h"

namespace stdsa {

namespace {

using PointList = std::vector<std::pair<double, double>>;

// Greatest distance of the curve from the light law. Growth of 10 m/ka is
// then right to 1 mm/ka.
constexpr double kCurveError = 1e-4;
// Share of that distance used when points are chosen. The distance is only
// sampled between two points, so a little is kept in hand.
constexpr double kCurveMargin = 0.98;
constexpr int kCurveSamples = 32;
// The light curve ends where the law falls below this: less than a
// thousandth of a millimetre in 1 ka at the usual rates
constexpr double kDarkness = 1e-6;
// Longest piece of the light curve, in units of 1 / extinction. The law
// bends over about one such unit, so samples cannot miss the bend.
constexpr double kLongestPiece = 0.5;

// Water at about 25 degrees and nitrate dissolved in it
constexpr double kViscosity = 1e-6;       // m2/s
constexpr double kDiffusivity = 1.9e-9;   // m2/s
constexpr double kSecondsPerDay = 86400;
constexpr double kPi = 3.14159265358979323846;
// Greatest friction factor: the water moves less far than the roughness
constexpr double kGreatestFriction = 0.30;

constexpr double kClarityDistance = 350;  // m, assumption

std::string refused(const std::string& key, double value,
                    const std::string& limits) {
  return key + " = " + numberText(value) + " is refused: it must be " + limits;
}

bool checkAboveZero(const std::string& key, double value, std::string& error) {
  if (std::isfinite(value) && value > 0) return true;
  error = refused(key, value, "a finite number above 0");
  return false;
}

bool checkNotNegative(const std::string& key, double value,
                      std::string& error) {
  if (std::isfinite(value) && value >= 0) return true;
  error = refused(key, value, "a finite number, 0 or more");
  return false;
}

bool checkLight(const LightSettings& s, std::string& error) {
  return checkAboveZero("light.extinction", s.extinction, error) &&
         checkAboveZero("light.surface", s.surface, error) &&
         checkAboveZero("light.saturation", s.saturation, error) &&
         checkNotNegative("light.tidal_depth", s.tidal_depth, error);
}

bool checkWaterMotion(const WaterMotionSettings& s, std::string& error) {
  if (!checkAboveZero("water_motion.full_transfer", s.full_transfer, error) ||
      !checkAboveZero("water_motion.roughness", s.roughness, error)) {
    return false;
  }
  if (s.still_water >= 0 && s.still_water <= 1) return true;
  error = refused("water_motion.still_water", s.still_water, "from 0 to 1");
  return false;
}

/// Light at a depth under water, without the fading near the surface
double lightAlone(double depth, const LightSettings& s) {
  return dm::tanh(s.surface / s.saturation * dm::exp(-s.extinction * depth));
}

/// Light law just below the depth `d`. Differs from the law only at d = 0
/// without a tidal depth, where the law jumps.
double lightBelow(double d, const LightSettings& s) {
  const double fade = d < s.tidal_depth ? d / s.tidal_depth : 1;
  return lightAlone(d, s) * fade;
}

/// Whether a straight line from depth a to b stays close to the light law
bool lineIsClose(double a, double b, const LightSettings& s) {
  const double at_a = lightBelow(a, s);
  const double at_b = lightBelow(b, s);
  for (int i = 1; i < kCurveSamples; ++i) {
    const double w = static_cast<double>(i) / kCurveSamples;
    const double line = (1 - w) * at_a + w * at_b;
    if (std::abs(lightBelow(a + w * (b - a), s) - line) >
        kCurveMargin * kCurveError) {
      return false;
    }
  }
  return true;
}

/// Adds depths from `from`, which is in the list, down to `to`: each piece is
/// as long as the greatest distance from the law allows
void addDepths(double from, double to, const LightSettings& s,
               std::vector<double>& depths) {
  const double longest = kLongestPiece / s.extinction;
  while (from < to) {
    double good = 0;
    double bad = std::min(longest, to - from);
    if (lineIsClose(from, from + bad, s)) {
      good = bad;
    } else {
      for (int i = 0; i < 40; ++i) {
        const double middle = (good + bad) / 2;
        (lineIsClose(from, from + middle, s) ? good : bad) = middle;
      }
    }
    const double next = good >= to - from ? to : from + good;
    // Only settings beyond the 64-bit numbers can stop the progress
    from = next > from ? next : to;
    depths.push_back(from);
  }
}

/// Remark if a value lies outside the range found in publications
void noteRange(const std::string& key, double value, double low, double high,
               std::vector<std::string>& notes) {
  if (value >= low && value <= high) return;
  notes.push_back("growth: " + key + " = " + numberText(value) +
                  " lies outside the published range " + numberText(low) +
                  " to " + numberText(high));
}

PiecewiseCurve curveOf(const PointList& points) {
  PiecewiseCurve curve;
  std::string error;      // the fixed lists of this file are in order
  PiecewiseCurve::make(points, curve, error);
  return curve;
}

/// What a factory gives to a group
bool factoryCurves(const std::string& name, PiecewiseCurve& depth,
                   PiecewiseCurve& clarity, std::string& error) {
  if (name == "tropical") {
    clarity = curveOf({{0, 1}, {0.02, 0.7}, {0.1, 0.2}, {0.3, 0}});
    return lightCurve(LightSettings(), depth, error);
  }
  if (name == "cool_water") {
    depth = curveOf({{-250, 0}, {-150, 0.4}, {-80, 0.9}, {-40, 1}, {-15, 1},
                     {-5, 0.5}, {0, 0}});
    clarity = curveOf({{0, 1}, {0.1, 0.8}, {0.5, 0.3}, {1.5, 0}});
    return true;
  }
  if (name == "mud_mound") {
    depth = curveOf({{-300, 0}, {-200, 0.5}, {-120, 1}, {-50, 1}, {-20, 0.3},
                     {-10, 0}, {0, 0}});
    clarity = curveOf({{0, 1}, {0.05, 0.6}, {0.2, 0.2}, {0.5, 0}});
    return true;
  }
  error = "factory = \"" + name + "\" is not known: give tropical, "
          "cool_water or mud_mound";
  return false;
}

std::string noDissolution(const std::string& what) {
  return what + " of growth must be finite and not negative; use [karst] to "
         "dissolve sediment";
}

bool checkSigns(const GrowthSettings& s, std::string& error) {
  if (!std::isfinite(s.factor) || s.factor < 0) {
    error = noDissolution("factor = " + numberText(s.factor));
    return false;
  }
  for (const double value : s.map) {
    if (std::isfinite(value) && value >= 0) continue;
    error = noDissolution("map with the value " + numberText(value));
    return false;
  }
  return checkGrowthCurve("level_curve", s.level_curve, error) &&
         checkGrowthCurve("time_curve", s.time_curve, error) &&
         checkGrowthCurve("clarity_curve", s.clarity_curve, error) &&
         checkGrowthCurve("energy_curve", s.energy_curve, error) &&
         checkGrowthCurve("orbital_curve", s.orbital_curve, error);
}

} // namespace

PiecewiseCurve underWaterCurve() { return curveOf({{0, 1}, {0, 0}}); }

double lightFactor(double depth, const LightSettings& s) {
  return depth > 0 ? lightBelow(depth, s) : 0;
}

bool lightCurve(const LightSettings& s, PiecewiseCurve& depth,
                std::string& error) {
  if (!checkLight(s, error)) return false;
  // tanh(x) = x at this size, so the end follows from the exponential
  const double end = std::max(
    0.0, dm::log(s.surface / s.saturation / kDarkness) / s.extinction);
  if (!std::isfinite(end)) {
    error = refused("light.extinction", s.extinction,
                    "large enough for the light to end at some depth");
    return false;
  }
  std::vector<double> depths{0.0};
  const double fade_end = std::min(s.tidal_depth, end);
  addDepths(0, fade_end, s, depths);
  addDepths(fade_end, end, s, depths);

  PointList points;       // from the deepest point up
  if (end < s.tidal_depth) points.emplace_back(-s.tidal_depth, 0.0);
  for (std::size_t i = depths.size(); i-- > 0;) {
    const bool dark = i + 1 == depths.size();
    points.emplace_back(-depths[i], dark ? 0.0 : lightBelow(depths[i], s));
  }
  // From the sea upward there is no growth. Without a tidal depth the law
  // jumps here.
  points.back().first = 0;
  if (points.back().second != 0) points.emplace_back(0.0, 0.0);
  return PiecewiseCurve::make(points, depth, error);
}

double waveFriction(double orbital, double period, double roughness) {
  const double excursion = orbital * period / (2 * kPi);
  if (!(excursion > 0)) return kGreatestFriction;
  const double power = dm::pow(excursion / roughness, -0.194);
  return std::min(kGreatestFriction, dm::exp(5.213 * power - 5.977));
}

double transferSpeed(double orbital, double period, double roughness) {
  if (!(orbital > 0)) return 0;
  const double friction_velocity =
    std::sqrt(waveFriction(orbital, period, roughness) / 2) * orbital;
  const double reynolds = friction_velocity * roughness / kViscosity;
  const double schmidt = kViscosity / kDiffusivity;
  return kSecondsPerDay * friction_velocity /
         (dm::pow(reynolds, 0.2) * dm::pow(schmidt, 0.6));
}

double waterMotionFactor(double orbital, double period,
                         const WaterMotionSettings& s) {
  const double speed = transferSpeed(orbital, period, s.roughness);
  return s.still_water +
         (1 - s.still_water) * std::min(1.0, speed / s.full_transfer);
}

double valueBefore(const PiecewiseCurve& curve, double x, double if_empty) {
  const std::vector<double>& points = curve.points();
  const auto [first, last] = std::equal_range(points.begin(), points.end(), x);
  if (last - first < 2) return curve.value(x, if_empty);
  if (first == points.begin()) {
    return curve.value(std::numeric_limits<double>::lowest());
  }
  // The curve is a straight line from the point before to the jump, so its
  // mean lies halfway between the values at both ends
  const double before = *(first - 1);
  return 2 * curve.mean(before, x) - curve.value(before);
}

bool checkGrowthCurve(const std::string& name, const PiecewiseCurve& curve,
                      std::string& error) {
  // The value before a jump is computed, and rounding can bring a 0 there a
  // little below 0
  double rounding = 0;
  for (const double x : curve.points()) {
    rounding = std::max(rounding, 1e-14 * std::abs(curve.value(x)));
  }
  for (const double x : curve.points()) {
    const double before = valueBefore(curve, x);
    const double lowest =
      std::min(curve.value(x), before < -rounding ? before : 0.0);
    if (lowest >= 0) continue;
    error = noDissolution(name + " with the value " + numberText(lowest) +
                          " at " + numberText(x));
    return false;
  }
  return true;
}

bool growsAboveSea(const PiecewiseCurve& depth) {
  if (depth.empty()) return false;       // counts as growth under water only
  if (depth.value(0) > 0) return true;
  for (const double x : depth.points()) {
    if (x > 0 && std::max(depth.value(x), valueBefore(depth, x)) > 0) {
      return true;
    }
  }
  return false;
}

bool completeGrowth(const GrowthSettings& settings, bool has_waves,
                    GrowthFactors& factors, std::vector<std::string>& notes,
                    std::string& error) {
  if (!checkSigns(settings, error)) return false;
  if (settings.light && !settings.level_curve.empty()) {
    error = "light and level_curve both describe the growth against the "
            "depth: give one of them";
    return false;
  }
  if (settings.water_motion) {
    if (!has_waves) {
      error = "water_motion needs waves: add a [[wave]] or remove it";
      return false;
    }
    if (!checkWaterMotion(*settings.water_motion, error)) return false;
  }
  if (settings.clarity_distance &&
      !checkNotNegative("clarity_distance", *settings.clarity_distance,
                        error)) {
    return false;
  }

  GrowthFactors made;
  made.depth = underWaterCurve();
  if (!settings.factory.empty() &&
      !factoryCurves(settings.factory, made.depth, made.clarity, error)) {
    return false;
  }
  if (settings.light) {
    if (!lightCurve(*settings.light, made.depth, error)) return false;
    noteRange("light.extinction", settings.light->extinction, 0.04, 0.16,
              notes);
    noteRange("light.surface", settings.light->surface, 2000, 2250, notes);
    noteRange("light.saturation", settings.light->saturation, 50, 450, notes);
  }
  if (!settings.level_curve.empty()) made.depth = settings.level_curve;
  if (!settings.clarity_curve.empty()) made.clarity = settings.clarity_curve;
  if (growsAboveSea(made.depth)) {
    notes.push_back("growth: level_curve gives growth above the sea");
  }
  made.rate = settings.factor;
  made.time = settings.time_curve;
  made.energy = settings.energy_curve;
  made.orbital = settings.orbital_curve;
  made.water_motion = settings.water_motion;
  made.map = settings.map;
  factors = std::move(made);
  return true;
}

bool clarityDistance(const std::vector<GrowthSettings>& groups,
                     double& distance, std::string& error) {
  std::optional<double> given;
  for (const GrowthSettings& group : groups) {
    if (!group.clarity_distance) continue;
    if (!checkNotNegative("clarity_distance", *group.clarity_distance,
                          error)) {
      return false;
    }
    if (given && *given != *group.clarity_distance) {
      error = "clarity_distance = " + numberText(*given) + " and " +
              numberText(*group.clarity_distance) +
              " in two groups of growth: give one value for the run";
      return false;
    }
    given = group.clarity_distance;
  }
  distance = given.value_or(kClarityDistance);
  return true;
}

} // namespace stdsa

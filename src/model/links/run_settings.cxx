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

#include "model/links/run_settings.h"

#include <cmath>

#include "core/number_text.h"
#include "processes/growth_laws.h"
#include "processes/sheet_flow.h"
#include "processes/wave_physics.h"
#include "processes/wave_transport.h"

namespace stdsa {

Grains grainProperties(const ModelInput& in, int classes, int sources) {
  Grains g;
  g.classes = classes;
  g.sources = sources;
  g.diameters_mm = in.sed_diameters;
  const int types = g.types();
  for (int t = 0; t < types; ++t) {
    const int k = t / sources;
    const double mm = in.sed_diameters[t];
    const double metres = mm * 1e-3;
    const double own = in.sed_settling.is_empty() ? 0 : in.sed_settling[k];
    g.diameter.push_back(metres);
    g.porosity.push_back(in.compaction.porosity.is_empty()
                             ? wave::kDefaultPorosity
                             : in.compaction.porosity[t]);
    g.settling_waves.push_back(settlingSpeed(metres, own));
    g.settling_flow.push_back(own > 0 ? own : settlingVelocity(mm));
    if (t % sources == 0) {
      g.class_diameter.push_back(g.diameter.back());
      g.class_porosity.push_back(g.porosity.back());
      g.class_settling_waves.push_back(g.settling_waves.back());
      g.class_settling_flow.push_back(g.settling_flow.back());
      g.class_roughness.push_back(
          in.sed_roughness.is_empty() ? 0 : in.sed_roughness[k]);
    }
  }
  return g;
}

Curve pointsInPass(const PiecewiseCurve& curve, double begin, double end) {
  Curve points;
  if (curve.empty()) return points;
  points.push_back(Point(begin, curve.value(begin)));
  double last = begin;
  for (const double x : curve.points()) {
    if (x <= last || x >= end) continue;
    const double before = valueBefore(curve, x);
    const double after = curve.value(x);
    points.push_back(Point(x, before));
    if (after != before) points.push_back(Point(x, after));
    last = x;
  }
  points.push_back(Point(end, valueBefore(curve, end)));
  return points;
}

PiecewiseCurve curveInPass(const PiecewiseCurve& curve, double begin,
                           double end) {
  PiecewiseCurve part;
  if (curve.empty()) return part;
  std::string error;
  // The points come from a valid curve and are in order
  if (!PiecewiseCurve::make(pointsInPass(curve, begin, end), part, error))
    return curve;
  return part;
}

void SettingsCheck::atLeastZero(const std::string& table, const char* key,
                                double value) {
  if (!std::isfinite(value) || value < 0)
    fault(table, std::string(key) + " must be 0 or more, not " +
                     numberText(value));
}

void SettingsCheck::aboveZero(const std::string& table, const char* key,
                              double value) {
  if (!std::isfinite(value) || !(value > 0))
    fault(table, std::string(key) + " must be above 0, not " +
                     numberText(value));
}

void SettingsCheck::within(const std::string& table, const char* key,
                           double value, double low, double high) {
  if (!(value >= low && value <= high))
    fault(table, std::string(key) + " must be from " + numberText(low) +
                     " to " + numberText(high) + ", not " +
                     numberText(value));
}

bool SettingsCheck::oneForEach(const std::string& table, const char* key,
                               const Vec& values) {
  if (static_cast<int>(values.n_elem) != classes) {
    fault(table, std::string(key) + " needs one value for each of the " +
                     std::to_string(classes) + " sediments, not " +
                     std::to_string(values.n_elem));
    return false;
  }
  return true;
}

bool SettingsCheck::sedimentNumbers(const std::string& table, const char* key,
                                    const Vec& values) {
  bool good = true;
  for (const double v : values)
    if (!(v >= 1 && v <= classes) || v != std::floor(v)) {
      fault(table, std::string(key) + ": there is no sediment " +
                       numberText(v) + " (1 to " + std::to_string(classes) +
                       ")");
      good = false;
    }
  return good;
}

void SettingsCheck::composition(const std::string& table, const char* key,
                                const Vec& values) {
  if (!oneForEach(table, key, values)) return;
  double sum = 0;
  for (const double v : values) {
    if (!std::isfinite(v) || v < 0) {
      fault(table, std::string(key) + ": the parts must be 0 or more");
      return;
    }
    sum += v;
  }
  if (!(sum > 0)) fault(table, std::string(key) + ": all parts are 0");
}

void SettingsCheck::mapSize(const std::string& table, const char* key,
                            const Grid& map) {
  if (map.is_empty()) return;
  if (static_cast<int>(map.n_rows) != nx || static_cast<int>(map.n_cols) != ny)
    fault(table, std::string(key) + " has " + std::to_string(map.n_rows) +
                     " x " + std::to_string(map.n_cols) +
                     " nodes instead of " + std::to_string(nx) + " x " +
                     std::to_string(ny));
}

void SettingsCheck::factorCurve(const std::string& table, const char* key,
                                const PiecewiseCurve& curve) {
  for (const double x : curve.points())
    if (curve.value(x) < 0 || valueBefore(curve, x) < 0) {
      fault(table, std::string(key) + " must be 0 or more; it is below 0 at " +
                       numberText(x));
      return;
    }
}

void checkColumns(SettingsCheck& c) {
  const auto density = [&](const std::string& table, const Vec& values) {
    if (values.is_empty()) return;
    if (values.n_elem != 1 && static_cast<int>(values.n_elem) != c.classes)
      c.fault(table, "grain_density needs one value, or one for each of the " +
                         std::to_string(c.classes) + " sediments");
    for (const double v : values) c.aboveZero(table, "grain_density", v);
  };

  const CompactionInput& compaction = c.in.compaction;
  const std::string name = "[compaction]";
  const bool given = !compaction.porosity.is_empty() ||
                     !compaction.decay.is_empty() ||
                     !compaction.grain_density.is_empty();
  if (given) {
    if (c.oneForEach(name, "porosity", compaction.porosity))
      for (const double v : compaction.porosity)
        if (!(v >= 0 && v < 1))
          c.fault(name, "porosity must be 0 or more and below 1, not " +
                            numberText(v));
    if (c.oneForEach(name, "decay_length", compaction.decay))
      for (const double v : compaction.decay)
        c.aboveZero(name, "decay_length", v);
    density(name, compaction.grain_density);
  }

  const BackstripInput& backstrip = c.in.backstrip;
  if (!backstrip.on) return;
  const std::string table = "[backstrip]";
  if (!given || !compactionOn(compaction))
    c.fault(table, "needs [compaction]");
  density(table, backstrip.grain_density);
  c.aboveZero(table, "water_density", backstrip.water_density);
  if (!(backstrip.mantle_density > backstrip.water_density))
    c.fault(table, "mantle_density must be above water_density");
  for (const double v : backstrip.grain_density)
    if (!(v > backstrip.water_density)) {
      c.fault(table, "grain_density must be above water_density");
      break;
    }
}

std::vector<std::string> checkSettings(const ModelInput& in, int classes,
                                       int nx, int ny) {
  SettingsCheck check(in, classes, nx, ny);
  checkLand(check);
  checkRivers(check);
  checkCoast(check);
  checkDeepWater(check);
  checkDispersion(check);
  checkCarbonates(check);
  checkColumns(check);
  return check.faults;
}

} // namespace stdsa

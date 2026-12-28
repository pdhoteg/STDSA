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
    What the links share: the settings of the run, the properties of the
    grains, the sea level within a pass, and checks of settings
\*---------------------------------------------------------------------------*/

#pragma once

#include <string>
#include <vector>

#include "core/piecewise_curve.h"
#include "core/types.h"
#include "model/model_input.h"

namespace stdsa {

/// Properties of the grains. A type is a grain class from one source:
/// type = class * sources + source
struct Grains {
  int classes = 0;
  int sources = 1;
  int types() const { return classes * sources; }

  Vec diameters_mm;                      // per type
  std::vector<double> diameter;          // per type, m
  std::vector<double> porosity;          // per type, at the surface

  /// Settling speeds in m/s: the ones of the settings, else after Soulsby
  /// for waves and turbidity currents, and after Ferguson and Church for
  /// all others
  std::vector<double> settling_waves;    // per type
  std::vector<double> settling_flow;     // per type

  /// The same per grain class, for the processes that take classes
  std::vector<double> class_diameter;    // m
  std::vector<double> class_porosity;
  std::vector<double> class_settling_waves;
  std::vector<double> class_settling_flow;
  std::vector<double> class_roughness;   // m; 0: from the diameter
};

/// All that a link needs of the run. The settings are those for each type
/// (expandProvenance), and they must outlive the links
struct LinkSettings {
  const ModelInput* in = nullptr;
  Grains grains;
  PiecewiseCurve sea;                    // sea level against time; never empty
  double start = 0;                      // of the run, ka
  int nx = 0, ny = 0;
  double cellside() const { return in->cellside; }
  double cellArea() const { return in->cellside * in->cellside; }

  /// Mean sea level from begin to end
  double seaMean(double begin, double end) const {
    return sea.mean(begin, end);
  }
};

/// Grain properties from the settings for each type
Grains grainProperties(const ModelInput& in, int classes, int sources);

/// The part of a curve that lies in a pass. If the curve jumps at the end
/// of the pass, its value there is the one before the jump. An empty curve
/// stays empty
PiecewiseCurve curveInPass(const PiecewiseCurve& curve, double begin,
                           double end);
Curve pointsInPass(const PiecewiseCurve& curve, double begin, double end);

/// Collects the faults of the settings, so that all of them can be told at
/// once
class SettingsCheck {
public:
  SettingsCheck(const ModelInput& in, int classes, int nx, int ny)
      : in(in), classes(classes), nx(nx), ny(ny) {}

  const ModelInput& in;
  const int classes, nx, ny;
  std::vector<std::string> faults;

  void fault(const std::string& table, const std::string& text) {
    faults.push_back(table + " " + text);
  }
  void atLeastZero(const std::string& table, const char* key, double value);
  void aboveZero(const std::string& table, const char* key, double value);
  void within(const std::string& table, const char* key, double value,
              double low, double high);

  /// One finite value for each sediment type
  bool oneForEach(const std::string& table, const char* key,
                  const Vec& values);
  /// Whole numbers from 1 to the number of sediments
  bool sedimentNumbers(const std::string& table, const char* key,
                       const Vec& values);
  /// Parts of each sediment: one for each, 0 or more, not all 0
  void composition(const std::string& table, const char* key,
                   const Vec& values);
  void mapSize(const std::string& table, const char* key, const Grid& map);
  /// No value of a factor against time below 0
  void factorCurve(const std::string& table, const char* key,
                   const PiecewiseCurve& curve);
};

// The checks of each family, in the file of its links -----------------------

void checkLand(SettingsCheck& check);
void checkRivers(SettingsCheck& check);
void checkCoast(SettingsCheck& check);
void checkDeepWater(SettingsCheck& check);
void checkDispersion(SettingsCheck& check);
void checkCarbonates(SettingsCheck& check);

/// Compaction and backstripping, which are no links
void checkColumns(SettingsCheck& check);

/// All of them. `in` holds the settings for each grain class, before
/// expandProvenance
std::vector<std::string> checkSettings(const ModelInput& in, int classes,
                                       int nx, int ny);

} // namespace stdsa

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
    Beds with a bar for the test and speed programs of the overwash, and
    passes of overwash alone

    The bar is flat and lies at the sea level. Its beach is Dean's profile
    of the test sand down to 13.5 m, the depth to which waves of 1.5 m move
    the shoreface; from there the sea floor falls by 1:500. Behind the bar
    lies a lagoon, and behind that the mainland.
\*---------------------------------------------------------------------------*/

#pragma once

#include "drift_scene.h"
#include "processes/overwash.h"

namespace scene {

constexpr double kBarDepth = 13.5;    // of the shoreface, m
constexpr double kLagoon = 1500.0;    // width of the lagoon, m
constexpr double kMainland = 5.0;     // height of the mainland, m

struct BarShape {
  double width = 150.0;      // of the bar, m
  double lagoon = 3.0;       // depth, m
};

/// Height of the bed at a distance seaward of the shore of the bar
inline double barProfile(double seaward, const BarShape& shape) {
  if (seaward <= 0.0) {
    if (seaward >= -shape.width) return 0.0;
    return seaward > -shape.width - kLagoon ? -shape.lagoon : kMainland;
  }
  const double a = deanFactor(settlingSpeed(kSand, 0.0));
  const double width = std::pow(kBarDepth / a, 1.5);
  if (seaward < width) return -a * std::pow(seaward, 2.0 / 3.0);
  return -kBarDepth - 0.002 * (seaward - width);
}

/// Place of the shore of the straight bar, m
constexpr double kShore = 2130.0;

/// Bar that runs north and faces east, on a bed 5 km wide
inline Grid straightBar(double cellside, double length,
                        const BarShape& shape, double shore = kShore) {
  const int nx = static_cast<int>(std::lround(5000.0 / cellside)) + 1;
  const int ny = static_cast<int>(std::lround(length / cellside)) + 1;
  Grid top(nx, ny);
  for (int iy = 0; iy < ny; ++iy)
    for (int ix = 0; ix < nx; ++ix)
      top(ix, iy) = barProfile(ix * cellside - shore, shape);
  return top;
}

/// The overwash that belongs to the settings of the drift of a scene
inline OverwashSettings washSettings(const Scene& s) {
  OverwashSettings settings;
  settings.cellside = s.settings.cellside;
  settings.sea_level = s.settings.sea_level;
  settings.active_depth = s.settings.active_depth;
  settings.diameter = s.settings.diameter;
  settings.settling = s.settings.settling;
  settings.porosity = s.settings.porosity;
  return settings;
}

/// One pass of overwash alone. The scene collects what was taken and laid;
/// `drift` holds the thickness of the deposits.
inline bool wash(Scene& s, double years, OverwashReport& report,
                 const OverwashSettings& settings) {
  std::string error;
  const bool good =
      washOver(s.top, s.strata, 0.0, years / 1000.0, s.conditions, settings,
               s.waiting, s.drift, report, error);
  if (!good) std::printf("error: %s\n", error.c_str());
  CHECK_THAT(good, "the overwash ends without an error");
  for (std::size_t t = 0; t < report.taken.size(); ++t) {
    s.taken[t] += report.taken[t];
    s.laid[t] += report.laid[t];
  }
  return good;
}

inline OverwashReport wash(Scene& s, double years) {
  OverwashReport report;
  wash(s, years, report, washSettings(s));
  return report;
}

}  // namespace scene

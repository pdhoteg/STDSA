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

    The reader of the run file fills a `TurbidityGroup`; the function here
    checks it and makes the input of `runTurbidity` from it.
\*---------------------------------------------------------------------------*/

#pragma once

#include <string>
#include <vector>

#include "core/types.h"
#include "processes/river_settings.h"  // curveMean
#include "processes/turbidity_currents.h"

namespace stdsa {

/// The values of one group as they stand in the run file
struct TurbidityGroup {
  /// x, y, width (m), water (m3/s), then sediment of each class (m3/s)
  std::vector<std::vector<double>> sources;
  double event_period = 0;       // ka
  double event_duration = 0;     // hours
  Curve time_curve;              // factor against time (ka); empty: 1

  /// Parker et al. (1986), for sandy submarine canyons
  double drag = 0.004;
  /// Assumed; soft to firm mud spans about 0.1 to 5 Pa
  double mud_strength = 1.0;
  /// Assumed; about 3e-4 kg/m2/s, inside the usual 1e-5 to 5e-4
  double mud_erosion = 1.0e-7;
  bool full_duration = false;
};

/// What the group needs to know of the run
struct TurbidityBasin {
  int nx = 0, ny = 0;
  double cellside = 0;
  std::vector<double> diameter, settling, porosity;  // per class
  int origins = 1;   // sources of grains in the strata
  int origin = 0;    // the one to which the grains of this group belong
};

/// Checks a group. On an error the text says why, and the output is
/// unchanged. The supply of the sources is per type of the strata.
bool readTurbidityGroup(const TurbidityGroup& group,
                        const TurbidityBasin& basin,
                        std::vector<TurbiditySource>& sources,
                        TurbiditySettings& settings, std::string& error);

/// Refuses the settings of events in a [[channel]] group
bool checkChannelEvents(bool has_event_period, bool has_event_duration,
                        std::string& error);

/// Sources with water and sediment times a factor; none if it is 0
std::vector<TurbiditySource> scaledSources(
  const std::vector<TurbiditySource>& sources, double factor);

} // namespace stdsa

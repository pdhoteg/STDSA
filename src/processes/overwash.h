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
    Overwash: sand that storm waves wash over thin bars

    A bar is a place on the coast with water behind it within the reach of
    the waves that run over it. There the shoreface moves landward with the
    shape it has, and the sand of it is laid on the bar and in the water
    behind it. The amount grows with the volume that the bar lacks in width
    and height, up to a greatest rate. So a bar that is wide and high keeps
    still, and a thin one follows a rising sea.

    Grains finer than 0.1 mm do not stay on a bar. They are added to the
    sediment that waits, and the drift along the coast lets them settle in
    deeper water.
\*---------------------------------------------------------------------------*/

#pragma once

#include <string>
#include <vector>

#include "core/strata.h"
#include "core/types.h"
#include "processes/longshore_drift.h"
#include "processes/wave_field.h"

namespace stdsa {

struct OverwashSettings {
  double cellside = 0, sea_level = 0;    // m
  double width = 200;                    // critical width: how far overwash
                                         // reaches from the coast, m
  double crest = 2;                      // height above the sea to which it
                                         // builds the top of a bar, m
  double rate = 5;                       // greatest amount, m³ per m of
                                         // coast and year
  double active_depth = 0;               // of the moving shoreface, m; 0: as
                                         // in the drift
  // Per class: diameter in m, settling speed in m/s (<= 0: from the
  // diameter), porosity
  std::vector<double> diameter, settling, porosity;
};

/// What `washOver` did. Volumes include pores: taken = laid + freed
struct OverwashReport {
  std::vector<double> taken, laid;   // m³ per type
  std::vector<double> freed;         // m³ per type: fine grains that went to
                                     // the waiting sediment
  double wanted = 0;                 // what the law asks for, m³
  double bars = 0;                   // length of coast that has bars, m
  double greatest = 0;               // rate, m³ per m and year
};

/// Washes sand over the bars from `begin` to `end` (ka). Fine grains go to
/// `waiting`. `thickness` receives the deposit of each node, m. On an error
/// nothing is changed.
bool washOver(Grid& top, Strata& strata, double begin, double end,
              const std::vector<WaveCondition>& conditions,
              const OverwashSettings& settings, WaitingSand& waiting,
              Grid& thickness, OverwashReport& report, std::string& error);

}  // namespace stdsa

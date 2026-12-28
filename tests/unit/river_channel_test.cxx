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
    Tests of the size and the transport of a river
\*---------------------------------------------------------------------------*/

#include "processes/river_channel.h"

#include <algorithm>

#include "river_check.h"

using stdsa::RiverChannel;

namespace {

const double kPart = 0.005;  // required agreement of the sizes

void size(check::Report& report, double water, double diameter, double width,
          double depth, double slope, double load) {
  RiverChannel river;
  std::string error;
  report.isTrue("river made", RiverChannel::make(water, diameter, river, error));
  report.near("width, m", river.width(), width, kPart);
  report.near("depth, m", river.depth(), depth, kPart);
  report.near("slope", river.slope(), slope, kPart);
  if (load > 0.0) {
    report.near("load in flood, m3/s", river.floodLoad(), load, kPart);
  }
  double derivative = 0.0;
  report.near("transport at the slope in flood",
              river.transport(river.slope(), derivative), river.floodLoad(),
              1.0e-12);
}

void sandSize(check::Report& report) {
  size(report, 300.0, 0.3e-3, 88.5, 2.54, 5.91e-4, 0.179);
}

void gravelSize(check::Report& report) {
  size(report, 300.0, 30.0e-3, 69.9, 2.37, 1.03e-3, 0.0);
  size(report, 100.0, 50.0e-3, 38.4, 1.53, 2.33e-3, 0.0);
}

void law(check::Report& report) {
  for (double diameter : {0.3e-3, 30.0e-3}) {
    RiverChannel river;
    std::string error;
    RiverChannel::make(300.0, diameter, river, error);
    double worst = 0.0;
    double last = 0.0;
    bool rises = true;
    const int count = 4000;
    for (int i = 0; i <= count; ++i) {
      const double slope = std::pow(10.0, -5.0 + 4.0 * i / count);
      double derivative = 0.0;
      double other = 0.0;
      const double load = river.transport(slope, derivative);
      if (load < last) rises = false;
      last = load;
      const double h = 1.0e-7 * slope;
      const double high = river.transport(slope + h, other);
      const double low = river.transport(slope - h, other);
      const double central = (high - low) / (2.0 * h);
      if (low > 0.0) {
        worst = std::max(worst, std::fabs(derivative / central - 1.0));
      } else if (load == 0.0) {
        worst = std::max(worst, derivative);  // below the critical stress
      }
    }
    report.atMost("derivative against central difference", worst, 1.0e-5);
    report.isTrue("load never falls with the slope", rises);
    double derivative = 1.0;
    report.atMost("load on level ground", river.transport(0.0, derivative),
                  0.0);
  }
}

void refusals(check::Report& report) {
  RiverChannel river;
  std::string error;
  report.isTrue("no water is refused",
                !RiverChannel::make(0.0, 1.0e-3, river, error));
  report.isTrue("no diameter is refused",
                !RiverChannel::make(1.0, 0.0, river, error));
}

} // namespace

int main(int argc, char** argv) {
  return check::run(argc, argv, {{"sand_size", sandSize},
                                 {"gravel_size", gravelSize},
                                 {"transport_law", law},
                                 {"refusals", refusals}});
}

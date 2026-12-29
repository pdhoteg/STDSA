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
    Events of turbidity currents in one step of the run

    Each event is a current that its sources feed for some hours. The events
    of a step are computed in groups: one current stands for several alike,
    and its change of the bed is multiplied by their number. Between two
    computed currents the floor is new.

    Volumes in the strata and in the report are with pores. A source gives
    volumes per type, type = class * sources + source as in `Strata`.
\*---------------------------------------------------------------------------*/

#pragma once

#include <string>
#include <vector>

#include "core/strata.h"
#include "core/types.h"
#include "processes/turbidity_flow.h"
#include "processes/turbidity_laws.h"

namespace stdsa {

struct TurbiditySource {
  double x = 0, y = 0, width = 0, water = 0;   // m, m, m, m3/s in an event
  std::vector<double> supply;                  // per type, m3/s with pores
};

struct TurbiditySettings {
  double cellside = 0, period = 0 /* ka */, duration = 0 /* s */,
         drag = 0.004, mud_strength = 1, mud_erosion = 1e-7;
  bool full_duration = false;
  std::vector<double> diameter, settling, porosity;   // per type
};

struct TurbidityReport {
  std::vector<double> in, out, laid, taken;    // per type, m3 with pores
  std::vector<double> refused;                 // of sources that were dry
  long events = 0, computed = 0, increments = 0;
  double fastest = 0, thickest = 0, densest = 0;  // m/s, m, share
  std::string notes;
};

/// All events of one group in one step. `speed` and `thickness` get the
/// largest values of the step at each node.
///
/// The caller has begun the layer of the step. Both grids are raised where
/// this group is larger, so that several groups can share them; a grid of
/// another size is set to zeros first. `laid` and `taken` sum the net gain
/// and the net loss of the bed in each exchange, so in = laid - taken + out.
/// What the rock sheds is a loss of the bed, too. One origin of a class can
/// gain where another one loses, so only laid - taken of a class does not
/// depend on how it is split into origins.
///
/// `erodible` is the depth (m) by which each node may be cut below its
/// height at the call, for hard rock and cemented layers; null if there is no
/// limit. What was laid since then can always be taken again.
bool runTurbidity(Grid& top, Strata& strata, double begin_ka, double end_ka,
                  double start_ka, double sea_level,
                  const std::vector<TurbiditySource>& sources,
                  const TurbiditySettings& settings, Grid& speed,
                  Grid& thickness, TurbidityReport& report,
                  std::string& error, const Grid* erodible = nullptr);

/// Choices of the method. The values here are those of `runTurbidity`.
struct TurbidityMethod {
  /// Most events computed as one current. More would dig or build so much
  /// at once that the current no longer fits its floor.
  int together = 10;

  /// Increments of the flow for one exchange with the bed. 1 is the most
  /// accurate; 5 move the centre of a fan by about 70 m.
  int exchange_every = 1;
};

/// The same with other choices of the method
bool runTurbidityWith(const TurbidityMethod& method, Grid& top,
                      Strata& strata, double begin_ka, double end_ka,
                      double start_ka, double sea_level,
                      const std::vector<TurbiditySource>& sources,
                      const TurbiditySettings& settings, Grid& speed,
                      Grid& thickness, TurbidityReport& report,
                      std::string& error, const Grid* erodible = nullptr);

/// Gives grains back and forth between a current and the strata
class TurbidityExchange {
public:
  /// `lowest` is the height below which the floor cannot be cut, or null.
  /// The object keeps references to all of its arguments.
  TurbidityExchange(TurbidityFlow& flow, Strata& strata,
                    const TurbiditySettings& settings, double sea_level,
                    const Grid* lowest);

  /// Exchange over dt seconds. `times` is the number of events that the
  /// current stands for.
  void run(double dt, double times);

  /// All that is in the current comes to rest
  void settleAll(double times);

  /// Net gain and net loss of the bed so far, with pores, in metres summed
  /// over the cells
  double laid(int type) const { return sum(laid_, type); }
  double taken(int type) const { return sum(taken_, type); }

private:
  struct Work;

  double sum(const std::vector<double>& values, int type) const;
  void rowExchange(int iy, double dt, double times, Work& work);
  void settleCell(int ix, int iy, double times, double* load);
  void countGain(int iy, int type, double gain);
  bool rockWears(int ix, int iy) const;

  TurbidityFlow& flow_;
  Strata& strata_;
  const std::vector<double>& porosity_;
  MixtureLaws laws_;
  double sea_;
  const Grid* lowest_;
  std::vector<double> laid_, taken_;  // per row and type, m
};

/// Number of events with their time in begin_ka <= time < end_ka. Event i
/// is at start_ka + (i + 1/2) * period.
long countEvents(double begin_ka, double end_ka, double start_ka,
                 double period);

/// Steepest fall of the floor from a point, over the distance at which a
/// source looks: 5 cells, at least 1 km, or to the edge of the grid
struct FloorFall { double slope = 0.0; double x = 1.0, y = 0.0; };
FloorFall steepestFall(const Grid& top, double cellside, double x, double y);

/// Nodes of a source that lies across the direction of `fall`
std::vector<Node> sourceCells(int nx, int ny, double cellside,
                              const TurbiditySource& source,
                              const FloorFall& fall);

/// Volume of grains per volume of current
double sourceConcentration(const TurbiditySource& source,
                           const TurbiditySettings& settings);

/// Text for the log at the start of a run: the state of each source and the
/// distance in which each type settles, with notes on what cannot work
std::string describeSources(const Grid& top, double sea_level,
                            const std::vector<TurbiditySource>& sources,
                            const TurbiditySettings& settings);

/// Text for the log of a step: events, and volumes in, laid, taken and out
std::string describeStep(const TurbidityReport& report);

} // namespace stdsa

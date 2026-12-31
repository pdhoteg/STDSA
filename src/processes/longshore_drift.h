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
    Movement of sand and gravel along the coast by waves

    The coast is followed as a line. In each increment it is found anew in
    the bed; the waves of all conditions carry sand along its pieces, and
    each point of it grows or retreats by what comes in minus what goes out.
    The volumes are placed in the grid node by node, through Strata, so that
    every grain type closes.

    A coast in a small grid also gives sand to the coast beyond the edges, or
    receives some from it. This balance can be given, per metre of coast that
    the waves reach and year. Then the edges bring nothing themselves: what
    comes in over one end of a coast leaves over the other.

    Grains finer than 0.1 mm do not travel along the coast. The waves keep
    what a retreat sets free of them in the water. At the end of the step it
    settles in the open sea, where the bed lies deeper than half the depth of
    the shoreface: more where there is more room, and less with the distance
    from the place where it was set free.
\*---------------------------------------------------------------------------*/

#pragma once

#include <string>
#include <vector>

#include "core/strata.h"
#include "core/types.h"
#include "processes/wave_field.h"

namespace stdsa {

struct DriftSettings {
  double cellside = 0, sea_level = 0;    // m
  // Depth to which the shoreface moves with the coast, m; 0: 9 times the
  // mean significant height of the conditions, and at least twice the
  // breaker height of the largest one
  double active_depth = 0;
  // Per class: diameter in m, settling speed in m/s (<= 0: from the
  // diameter), porosity
  std::vector<double> diameter, settling, porosity;
  // True: the coast gains or loses `sand_balance`, and over both ends of an
  // open coast goes the same amount. False: over an edge goes as much as
  // through the last piece of the coast
  bool balance_given = false;
  // Sand and gravel, pores included, that a coast reached by waves gains, or
  // loses if negative, m³ per m of coast and year
  double sand_balance = 0;
  // For tests only; the program leaves them as they are
  double largest_advance = 0.5;          // of the coast in an increment, cells
  bool closed_edges = false;             // true: no sand over the edges
};

/// The part of the bed that moves with the coast
struct MovingShoreface {
  double factor = 0;   // A of Dean's profile, m^(1/3)
  double depth = 0;    // down to which the shoreface moves, m
  double width = 0;    // from the shore to this depth on the profile, m
};

/// The moving shoreface for the given waves and grains. `diameter`,
/// `settling` and `active_depth` are as in DriftSettings. All values are 0
/// without waves or without sand and gravel.
MovingShoreface movingShoreface(const std::vector<WaveCondition>& conditions,
                                const std::vector<double>& diameter,
                                const std::vector<double>& settling,
                                double active_depth);

/// Sediment that found no room yet, fine grains included. It is kept between
/// passes and has to be saved with the state. A negative volume is owed to
/// the coast.
struct WaitingSand {
  std::vector<double> x, y;     // place, m
  std::vector<double> volume;   // m³, all types of a place next to each other
};

/// The drift along one coast in the last increment
struct LineDrift {
  bool closed = false;    // an island
  double length = 0;      // m
  double greatest = 0;    // m³ a year
  double mean = 0;        // m³ a year, over its length
};

/// What `moveAlongCoast` did. Volumes are in m³ per type, pores included:
/// laid - taken = in - out + gained - lost
///                - (waiting at the end - waiting at the start)
struct DriftReport {
  std::vector<double> taken, laid;
  std::vector<double> in, out;       // over the edges of the grid
  std::vector<double> gained, lost;  // by the given balance
  std::vector<double> waiting;       // at the end
  // What the given balance asked for and the coast could not do, m³: a loss
  // of more sand than there was, or a gain where no sand shows its mix
  double unmet = 0;
  // Length of the coast that the waves reach, mean over the time, m. An
  // open coast reaches to the outer sides of the cells at the edges.
  // Only found if the balance is given; times the balance and the years it
  // is gained - lost, but for what is unmet
  double exposed = 0;
  int increments = 0;
  bool limit_reached = false;        // the last increment had to take all the
                                     // time that was left
  double depth = 0;                  // to which the shoreface moves, m
  double width = 0;                  // of the shoreface, m
  // Largest part that waited after an increment, of the sand and gravel
  // that had been taken or had come in by then
  double most_waiting = 0;
  std::vector<LineDrift> lines;
};

/// Moves sand and gravel along the coasts from `begin` to `end` (ka).
/// `fields` are those of the conditions on the bed at the begin. `drift`
/// receives the net volume carried along the coast, m³ a year, at the nodes
/// nearest to it, and 0 elsewhere. On an error nothing is changed.
bool moveAlongCoast(Grid& top, Strata& strata, double begin, double end,
                    const std::vector<WaveCondition>& conditions,
                    const std::vector<WaveFieldResult>& fields,
                    const DriftSettings& settings, WaitingSand& waiting,
                    Grid& drift, DriftReport& report, std::string& error);

}  // namespace stdsa

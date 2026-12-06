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
    Shoreline trajectory and systems tracts ([sequence])

    In every step the shoreline of the whole grid is measured at the start
    and at the end: the land (nodes at or above sea level, and the lakes:
    water not joined to the sea at the grid edge) and the length of the
    shoreline (the contour of sea level between the sea and the land,
    marching squares). Its mean move is the land gained divided by the
    mean length (m, + basinward: regression). The relative sea-level
    change at the shoreline is the sea-level change less the mean uplift
    of the step at the sea nodes next to the land at the start. The step's
    systems tract follows from both:
      FSST  relative sea level falling (forced regression)
      TST   rising, shoreline moving landward by more than still_move
      LST   rising, moving basinward, after a forced regression
      HST   rising, moving basinward, after a transgression
    and a still shoreline keeps the tract before. The key surface at the
    base of a step where the tract changes: BSFR, SB, MRS, MFS.

    Maps of each step: ACCOMMODATION (sea-level change less uplift, m),
    A_TO_S (accommodation over the deposit of the step where it is 1 cm or
    more), SYSTEMS_TRACT (1 FSST, 2 LST, 3 TST, 4 HST where the step left
    1 cm or more). A CSV per step and a table at the end of the log.
\*---------------------------------------------------------------------------*/

#pragma once

#include <array>
#include <fstream>
#include <iosfwd>
#include <string>
#include <vector>

#include "../core/column_grid.h"
#include "../core/types.h"
#include "checkpoint.h"

namespace stdsa {

struct SequenceInput {
  bool on = false;
  std::string file; // CSV per step (optional)
  float still_move = -1; // m; below: a still shoreline (-1: half a cell)
};

class Sequence {
public:
  void setup(const SequenceInput& in, float cellside);
  bool on() const { return in_.on; }

  /// Settings, for the log
  void describe(std::ostream& log) const;
  /// Open the CSV; a restart from step first keeps the rows up to it
  bool openFile(int first, std::ostream& log);

  /// Start of a step: the surface (with all uplift so far), the uplift
  /// since the start (may be empty), the columns (their layers so far),
  /// the sea level and the time (ka)
  void beginStep(const Grid& top, const Grid& uplift,
    const ColumnGrid& columns, float sealevel, double time);
  /// End of step istep (from 0): the same at the end; fills the maps
  void endStep(int istep, double time, const Grid& top, const Grid& uplift,
    const ColumnGrid& columns, float sealevel, Grid& accommodation,
    Grid& a_to_s, Grid& tract);

  /// Table of the tracts and the key surfaces after the run
  void report(std::ostream& log) const;

  /// What a restart needs, for a checkpoint
  void save(StateWriter& w) const;
  void load(StateReader& r);

  static const char* tractName(int t);

private:
  SequenceInput in_;
  float cellside_ = 100;
  Grid top0_, uplift0_;
  std::vector<size_t> nlayers0_; // Layers of each column at the start
  float sea0_ = 0;
  double time0_ = 0;
  int prev_ = 0, last_ = 0; // Tract before; last FSST or TST
  std::array<int, 5> steps_{}; // Steps per tract (0: none)
  std::array<double, 5> volume_{}; // Deposit per tract (m3)
  std::string surfaces_; // Key surfaces with their times, for the log
  std::ofstream csv_;
};

} // namespace stdsa

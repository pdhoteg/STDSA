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
    Start of a run: the sediment columns from a surface or from an earlier
    result

    The functions read and write no files and no screen, except
    writeStart(), which writes to an open result.
\*---------------------------------------------------------------------------*/

#pragma once

#include <string>
#include <vector>

#include "io/result_export.h"
#include "model/model_input.h"
#include "model/model_state.h"
#include "model/result_file.h"

namespace stdsa {

/// A map of the start of the result with its name
struct StartMap {
  std::string name;
  Grid values;
};

/// One written surface of an earlier result, and what was written with it
struct StartLayer {
  double time = 0;             // ka
  double sealevel = 0;         // m
  Grid surface;                // without the motion of the crust, m
  std::vector<Grid> fractions; // per grain class
  std::vector<StartMap> maps;  // the others, in the order of the result
};

/// All with which a run begins
struct RunStart {
  double time = 0;             // ka
  double sealevel = 0;         // m, if the settings do not tell it
  Grid top;                    // with the motion of the crust, m
  Grid tectonics;              // that motion, m; empty: none is known
  Strata strata;

  /// The surfaces of an earlier result, the first one included. Empty for a
  /// start from a surface
  std::vector<StartLayer> layers;
  int layersBefore() const {
    return layers.empty() ? 0 : static_cast<int>(layers.size()) - 1;
  }

  /// Maps that the processes and the structure go on from
  CarriedMaps carried;

  /// The surfaces that were written, with the first one
  std::vector<Grid> surfaces;
};

/// How the sediment of the rock and of the initial layers is booked
struct GrainSources {
  int count = 1;               // sources of each grain class
  int basement = 0;            // the one of the rock and the initial layers
};

/// Fills in what the settings leave out and checks what a start needs: the
/// sizes of the maps, one grain diameter for each class, fractions that
/// make sense. Adds one text for each fault, and remarks for the log
void checkStartInput(ModelInput& in, std::vector<std::string>& faults,
                     std::vector<std::string>& remarks);

/// Columns of bare rock under the surface of the settings. The composition
/// of the rock comes from `base_fractions`: a number or a map for each class,
/// brought to a sum of 1; equal parts if none are given. The `start_layers`
/// lie on this rock as loose layers, with the surface of the settings on
/// top. They are layers of the start, as those of an earlier result are,
/// with times one step apart that only give their order
bool startFromSurface(const ModelInput& in, const GrainSources& sources,
                      RunStart& start, std::string& error);

/// Columns from an earlier result: every written step becomes a layer. The
/// surfaces are lowered by the compaction since they were written, and the
/// composition is taken from where the faults have brought it from. Where a
/// surface lies below the one before, the columns are cut
bool startFromResult(const ResultSteps& result, double active_layer,
                     const GrainSources& sources, RunStart& start,
                     std::string& error);

/// Checks that an earlier result is whole: sizes, times that do not go
/// back, a composition for every step, one diameter for each grain class
bool checkResultSteps(const ResultSteps& result, std::string& error);

/// Greatest difference between the last surface and the sum of rock and
/// layers, m
double startMisfit(const RunStart& start);

/// Heading of a result
struct ResultHead {
  std::string title;
  Vec diameters;               // of the grain classes, mm
  double cellside = 100, xorigin = 0, yorigin = 0, rotation = 0;
};

/// Writes the heading and one block for each layer of the start. `maps` are
/// those that this run will write with its steps, as they are before it: they
/// go to the first block, unless the earlier result has them already
bool writeStart(const ResultHead& head, const RunStart& start,
                const std::vector<StartMap>& maps, ResultFile& out);

} // namespace stdsa

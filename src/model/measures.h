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
    Measures of a finished run ([[measure]] tables of a measures or
    ensemble file): numbers taken from the sediment columns and the
    surface at the end, over a region of the grid, written to
    measures.csv next to the result. Used by the ensemble runner
    (ensemble.h) to compare its members.
      thickness     mean thickness (m) of the deposit (of the sediments
                    listed, default all, and of the [provenance] sources
                    listed, default all) over the region
      volume        volume (km3) of the deposit (of the sediments listed)
      fraction      part of the deposit made of the sediments listed
      net_to_gross  part of the deposit in layers in which the sediments
                    listed make at least cutoff (default 0.5)
      elevation     mean surface (m) over the region
      shoreline     mean distance (km, from the grid origin) of the
                    shoreline: along each row (or column) of the region
                    the first node below sea level coming from the side
                    named by from (west, east, south, north)
      thickness_misfit  root mean square (m) of the deposit thickness (of
                    the sediments listed) less the map given by map (an
                    observed isopach, .grid)
      surface_misfit    root mean square (m) of the surface at the end
                    less the map given by map (an observed horizon)
    The deposit is everything above the basement (layer 0). The region
    is x and y (m from the grid origin, as channel sources): a number
    (the nearest node) or [min, max]; the whole grid when not given. A
    map path is relative as the paths of a run file (run_file.h); a map
    of another size than the grid gives NaN.
\*---------------------------------------------------------------------------*/

#pragma once

#include <string>
#include <vector>

#include "../core/column_grid.h"
#include "../core/types.h"
#include "../io/toml.h"

namespace stdsa {

struct Measure {
  std::string name;
  std::string kind; // thickness, volume, fraction, net_to_gross, ...
  std::vector<int> sediments; // From 1; empty: all
  std::vector<std::string> sources; // [provenance] sources; empty: all
  float cutoff = 0.5F; // net_to_gross
  std::string from = "west"; // shoreline
  bool has_x = false, has_y = false;
  float x0 = 0, x1 = 0, y0 = 0, y1 = 0; // Region (m)
  std::string map; // thickness_misfit, surface_misfit: the map file
  Grid observed; // Its values
};

/// Read the [[measure]] tables of a parsed TOML file (other keys are left
/// to the caller); map paths are taken from folder dir (runPath). On
/// error return false and set err.
bool readMeasures(const toml::Value& root, std::vector<Measure>& measures,
  std::string& err, const std::string& dir = "");
/// Read the [[measure]] tables of a file (other keys are ignored)
bool readMeasureFile(const std::string& path, std::vector<Measure>& measures,
  std::string& err);
/// Values of the measures at the end of a run (NaN where a measure has
/// nothing to measure, e.g. no shoreline)
std::vector<double> computeMeasures(const std::vector<Measure>& measures,
  const ColumnGrid& columns, const Grid& top, float cellside,
  float sealevel);
/// Write name,value lines
bool writeMeasures(const std::string& path,
  const std::vector<Measure>& measures, const std::vector<double>& values);
/// A value as written to the .csv files ("nan" for NaN)
std::string measureText(double v);

} // namespace stdsa

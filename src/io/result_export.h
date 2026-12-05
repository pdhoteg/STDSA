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
    Export of STDSA results for ParaView and other
    programs

    A result (.grid or .gridb) is exported, chosen by the output name:
      .pvd  ParaView time series: one VTK structured grid (.vts) per time
            step in the folder <name>_vts/, with the layers deposited until
            then (surfaces as eroded at that time) and a sea-level plane
      .vts  VTK structured grid of the final state (all layers)
      .nc   NetCDF (classic 64-bit offset format, CF conventions) with all
            time steps: the surface and the maps of each step, the final
            (eroded) horizons and layer thicknesses

    In the VTK grids, the points are the grid nodes of the surfaces, from the
    bathymetry (k = 0) up; cell k lies between surfaces k and k + 1 and holds
    the layer deposited in step k + 1. Cell values are the means of the four
    node values of the layer (SED1.., POR, ... as in the result), plus
    THICKNESS, DEPOSITION_TIME, LAYER and, with sediment fractions,
    DOMINANT_SED (1 = SED1, ...) and MEAN_DIAMETER (mm). Point data holds
    the ELEVATION. Before the first step (time step 0) the grid is the
    bathymetry with the base fractions.

    Coordinates are world coordinates (XORIGIN, YORIGIN, ROTATION clockwise
    in degrees, CELLSIDE). Values in the files are little-endian (VTK) or
    big-endian (NetCDF, as the format requires).
\*---------------------------------------------------------------------------*/

#pragma once

#include <map>
#include <string>
#include <vector>

#include "../core/types.h"

namespace stdsa {

/// Time steps of a STDSA result
struct ResultSteps {
  std::string title;
  Vec diameters; // SED_DIAMETERS
  double cellside = 100.0;
  double xorigin = 0.0;
  double yorigin = 0.0;
  double rotation = 0.0;
  int nx = 0; // Nodes west-east
  int ny = 0; // Nodes south-north
  std::vector<double> time; // Per step
  std::vector<double> sealevel; // Per step
  std::vector<Grid> surface; // Per step, as written (not eroded); (ix, iy)
  std::vector<Grid> shift; // Per step, lowering of the surface by later
                           // compaction (HORIZON_SHIFT; empty: none);
                           // with lateral motion, the surface written
                           // less the horizon now at the node
  std::vector<Grid> dx, dy; // Per step, lateral motion of the layer since
                            // it was written (HORIZON_DX, HORIZON_DY, m;
                            // empty: none)
  std::vector<std::string> names; // Maps of the steps, in first-seen order
  std::vector<std::map<std::string, Grid>> maps; // Per step
};

/// Read a result file (.grid or .gridb)
bool readResultSteps(const std::string& path, ResultSteps& res,
  std::string& err);

/// Whether a file name is an export name (.pvd, .vts or .nc, any case)
bool isExportPath(const std::string& path);

/// Export a result to outpath (.pvd, .vts or .nc). every: with .pvd,
/// write every n-th time step (the last one is always written)
bool exportResult(const ResultSteps& res, const std::string& outpath,
  int every, std::string& err);

/// Read a result file and export it
bool exportResultFile(const std::string& inpath, const std::string& outpath,
  int every, std::string& err);

} // namespace stdsa

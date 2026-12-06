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

    Reservoir and mapping formats (reservoir_export.cxx), all of the final
    state:
      .grdecl  Eclipse corner-point grid (ASCII): one cell per node and
               layer (K = 1 the youngest), pillars at the cell corners,
               corner depths the mean of the horizon at the nodes around;
               ACTNUM (layers of 1 cm or more), and per cell SED1.., DOMSED,
               MEANDIAM, DEPTIME, LAYER, FACIES, NTG (net facies), NETBODY,
               PROV1.., and PORO (Athy porosity of the deposit at its depth
               below the final surface) when the porosity law is known
      .zmap    ZMAP+ grids, .cps CPS-3 grids: the final surface in the file,
               every horizon (eroded, k = 0: bathymetry) in <name>_zmap/
               or <name>_cps/ (not for rotated grids)
      .csv     one row per node and layer: position, top, base, thickness,
               age and the maps of the layer
      .xyz     the horizons as points: x y z horizon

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
  std::vector<Grid> net_body; // [[facies]]: per step (from 1), rank of
                              // the net body of its deposit at the end of
                              // the run (NET_BODY; empty: none)
  std::vector<std::string> names; // Maps of the steps, in first-seen order
  std::vector<std::map<std::string, Grid>> maps; // Per step
};

/// Settings of the reservoir export that the result does not hold
struct ExportOptions {
  Vec porosity; // Surface porosity per sediment (empty: no PORO)
  Vec decay; // Athy decay length per sediment (m; empty: constant)
};

/// Export names, for messages
inline const char* const kExportNames =
  ".pvd, .vts, .nc, .grdecl, .zmap, .cps, .csv or .xyz";

/// Read a result file (.grid or .gridb)
bool readResultSteps(const std::string& path, ResultSteps& res,
  std::string& err);

/// Whether a file name is an export name (any case)
bool isExportPath(const std::string& path);

/// Export a result to outpath (chosen by its extension). every: with .pvd,
/// write every n-th time step (the last one is always written)
bool exportResult(const ResultSteps& res, const std::string& outpath,
  int every, std::string& err, const ExportOptions& opt = ExportOptions());

/// Read a result file and export it
bool exportResultFile(const std::string& inpath, const std::string& outpath,
  int every, std::string& err, const ExportOptions& opt = ExportOptions());

/// Surfaces 0..last as they lie at the end of step last (eroded by the
/// later surfaces, lowered by compaction)
std::vector<Grid> resultHorizons(const ResultSteps& res, int last);
/// Map name of layer L as it lies at the end of step last (moved with the
/// columns); empty when the step has no such map
Grid resultLayerMap(const ResultSteps& res, const std::string& name, int L,
  int last);
/// World coordinates of grid position (gx, gy), in cells from the origin
void resultWorldXY(const ResultSteps& res, double gx, double gy, double& x,
  double& y);

/// Reservoir and mapping formats (reservoir_export.cxx)
bool exportGrdecl(const ResultSteps& res, const std::string& path,
  const ExportOptions& opt, std::string& err);
bool exportHorizonGrids(const ResultSteps& res, const std::string& path,
  std::string& err);
bool exportCsv(const ResultSteps& res, const std::string& path,
  const ExportOptions& opt, std::string& err);
bool exportXyz(const ResultSteps& res, const std::string& path,
  std::string& err);

} // namespace stdsa

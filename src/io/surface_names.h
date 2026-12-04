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
    Names of the surface (elevation) grids in grid files

    The first surface of a run is called BATHYMETRY; the surface written at
    the end of each step is called SURFACE_<time>, with the time in ka:
      N for a negative (past) time, P for a positive (future) time,
      p for the decimal point, e.g. SURFACE_N45955, SURFACE_0, SURFACE_P12p5.
    GridReader gives all these
    names the one internal keyword SURFACE, so a program reads the surfaces of
    all layers as one property.
\*---------------------------------------------------------------------------*/

#pragma once

#include <string>

namespace stdsa {

/// Internal keyword of all surface grids (BATHYMETRY, SURFACE_<time>)
extern const std::string kSurfaceKeyword; // "SURFACE"
/// Internal keyword of the surface standard deviation (<surface>_STDV)
extern const std::string kSurfaceStdvKeyword; // "SURFACE_STDV"
/// Name of the first surface of a run
extern const std::string kBathymetryName; // "BATHYMETRY"

/// Name of the surface at a time in ka, e.g. -45955 -> "SURFACE_N45955"
std::string surfaceName(float time);
/// Name of the surface of layer ilay (0 = BATHYMETRY) at a time in ka
std::string layerSurfaceName(int ilay, float time);
/// Same for the standard deviation of the surface (mcstats)
std::string layerSurfaceStdvName(int ilay, float time);
/// Whether a keyword is a surface name (BATHYMETRY, SURFACE,
/// SURFACE_<time>)
bool isSurfaceName(const std::string& keyword);
/// Keyword as used inside the programs: surface names become SURFACE,
/// <surface name>_STDV becomes SURFACE_STDV, others unchanged
std::string canonicalKeyword(const std::string& keyword);

} // namespace stdsa

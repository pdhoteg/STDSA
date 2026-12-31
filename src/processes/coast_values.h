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
    How the moving coast is found in the grid: the values that all processes
    along the coast use alike, so that they see the same coast
\*---------------------------------------------------------------------------*/

#pragma once

namespace stdsa {

// The coast is the contour this far below the sea level, m: under the flat
// top of a beach that is filled up to the sea level
constexpr double kCoastDepth = 0.3;

// A bed higher than this far below the sea level stops the waves, m
constexpr double kLeeDepth = 0.1;

// Distance of the points and width of the smoothing, as parts of the width
// of the shoreface; the least smoothing in cells. Choices
constexpr double kPointsPerWidth = 9.0;
constexpr double kSmoothPart = 1.0 / 3.0;
constexpr double kSmoothCells = 2.0;

// Shorter coasts are left out, cells
constexpr double kLeastLine = 6.0;

// The way that is looked at for land begins this far in front of a place on
// the coast, and this far from there toward the waves (cells), and ends at
// the size of the grid or here (m)
constexpr double kLeeFront = 2.0;
constexpr double kLeeNearest = 3.0;
constexpr double kLeeFarthest = 20000.0;

// Reach of a point of the coast: in widths of the shoreface, at least in
// cells
constexpr double kReachWidths = 1.5;
constexpr double kReachCells = 12.0;

// Largest shift of the profile in one increment of the drift, cells. The
// strips of the shoreface are wider by it on both sides
constexpr double kLargestShift = 3.0;

}  // namespace stdsa

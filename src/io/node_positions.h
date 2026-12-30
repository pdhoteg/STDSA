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
    Positions of the grid nodes on the map, for files of other programs
\*---------------------------------------------------------------------------*/

#pragma once

#include <vector>

namespace stdsa {

/// Positions of all nodes, m. Node (ix, iy) is at index ix + iy * nx.
struct NodePositions {
  std::vector<double> easting;
  std::vector<double> northing;
};

/// Nodes of a grid of nx by ny nodes, both at least 1, `cellside` metres
/// apart. Node (0, 0) lies at (xorigin, yorigin). `rotation` turns the grid
/// clockwise about it, in degrees, seen from above; at 0 the first index runs
/// to the east and the second to the north. All values are finite and
/// `cellside` is above 0.
NodePositions nodePositions(int nx, int ny, double cellside, double xorigin,
                            double yorigin, double rotation);

} // namespace stdsa

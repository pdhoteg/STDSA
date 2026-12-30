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
    Positions of the grid nodes on the map

    Turned clockwise by the angle a, the first index runs along (cos a, -sin
    a) and the second along (sin a, cos a), as (east, north).
\*---------------------------------------------------------------------------*/

#include "io/node_positions.h"

#include <cassert>
#include <cmath>
#include <cstddef>

#include "core/detmath.h"

namespace stdsa {

namespace {

const double kPi = 3.14159265358979323846;  // pi to 21 digits

struct Direction { double cosine, sine; };

/// Cosine and sine of an angle in degrees. The angle is split into quarter
/// turns and a rest of at most 45 degrees. `std::remainder` has no rounding
/// error, so multiples of 90 have the rest 0 and give exactly 0, 1 or -1,
/// and full turns change nothing.
Direction directionOf(double degrees) {
  const double turned = std::remainder(degrees, 360.0);  // -180 to 180
  const double rest = std::remainder(turned, 90.0);
  const long quarters = std::lround((turned - rest) / 90.0);  // -2 to 2
  const double angle = rest * (kPi / 180.0);  // in radians
  const double c = dm::cos(angle);
  const double s = dm::sin(angle);
  switch (quarters) {
    case 0: return {c, s};
    case 1: return {-s, c};
    case -1: return {s, -c};
    default: return {-c, -s};  // half a turn, either way
  }
}

} // namespace

NodePositions nodePositions(int nx, int ny, double cellside, double xorigin,
                            double yorigin, double rotation) {
  assert(nx >= 1 && ny >= 1);
  assert(std::isfinite(cellside) && cellside > 0.0);
  assert(std::isfinite(xorigin) && std::isfinite(yorigin));
  assert(std::isfinite(rotation));
  const Direction along = directionOf(rotation);
  const std::size_t nodes = static_cast<std::size_t>(nx) * ny;
  NodePositions positions;
  positions.easting.resize(nodes);
  positions.northing.resize(nodes);
  std::size_t node = 0;
  for (int iy = 0; iy < ny; ++iy) {
    const double y = iy * cellside;
    for (int ix = 0; ix < nx; ++ix, ++node) {
      const double x = ix * cellside;
      // The large origin comes last, so that it is rounded only once
      positions.easting[node] =
        xorigin + (x * along.cosine + y * along.sine);
      positions.northing[node] =
        yorigin + (y * along.cosine - x * along.sine);
    }
  }
  return positions;
}

} // namespace stdsa

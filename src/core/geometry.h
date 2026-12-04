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
    Operations on points (Point) in grid units
\*---------------------------------------------------------------------------*/

#pragma once

#include "types.h"

namespace stdsa {

// Binary operators of Point and Node
float scaPro(const Point& p1, const Point& p2);
float vecPro(const Point& p1, const Point& p2);
// Distance
Point distXY(const Point& p1, const Point& p2); // Component
float distMan(const Point& p1, const Point& p2); // Manhattan
double dist2(const Point& p1, const Point& p2); // Squared
double dist(const Point& p1, const Point& p2); // Euclidean
// Geometry
Point unitVec(const Point& p1);
Point unitVec(const Point& p1, const Point& p2); // Unit vector
float projpt(const Point& s1, const Point& s2, const Point& px); // Seg. projection
float distpt(const Point& s1, const Point& s2, const Point& px); // Line. distance
float distptseg(const Point& s1, const Point& s2, const Point& px); // Seg. distance
// Angles
float ang(const Point& p1, const Point& p2); // Angle in radians of p1_p2 rel to x
float angdif(const Point& p1, const Point& p2); // Angle in radians of p2 rel to p1
// Angle in radians of q1,q2 rel to p1,p2
float angdif(const Point& p1, const Point& p2, const Point& q1, const Point& q2);
void rotate(Point& p, float ang); // Rotate p rel to origin in radians cclock
void rotate(const Point& p1, Point& p2, float ang); // Rotate p2 rel to p1 in rad

} // namespace stdsa

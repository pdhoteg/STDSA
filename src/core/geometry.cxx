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

#include "geometry.h"
#include "detmath.h"

#include <cmath>

using namespace std;

namespace stdsa {

// Basic dot operations
/// Scalar product
float scaPro(const Point& p1, const Point& p2) {
  return p1.x * p2.x + p1.y * p2.y;
}
/// Vector product
float vecPro(const Point& p1, const Point& p2) {
  return p1.x * p2.y - p1.y * p2.x;
}
/// Distance
Point distXY(const Point& p1, const Point& p2) { // Component
  return p2 - p1;
}
float distMan(const Point& p1, const Point& p2) { // Manhattan
  return (p2 - p1).x + (p2 - p1).y;
}
double dist2(const Point& p1, const Point& p2) { // Euclidean squared
  return (p2.x - p1.x) * (p2.x - p1.x) +
    (p2.y - p1.y) * (p2.y - p1.y);
}
double dist(const Point& p1, const Point& p2) { // Euclidean
  return dm::dotAbs(p2 - p1);
};

/// Geometry
Point unitVec(const Point& p1) { // Unit vector of p1
  double d = dm::dotAbs(p1);
  return d > 0.0 ? p1 / (float)d : p1;
}
Point unitVec(const Point& p1, const Point& p2) { // Unit vector p1 to p2
  return unitVec(p2 - p1);
}
// Dot-to-segment projection. Result is fraction of projection on segment.
float projpt(const Point& s1, const Point& s2, const Point& px) {
  Point d12 = s2 - s1;
  Point d1x = px - s1;
  float dlen2 = dist2(s1, s2); // d12* d12; // Length of segment squared
  if (dlen2 == 0.0F)
    return 0.0f;
  return scaPro(d12, d1x) / dlen2; // (d12 * d1x) / dlen2;
}
/// Dot-to-line distance (positive if point is left of segment)
float distpt(const Point& s1, const Point& s2, const Point& px) {
  Point d12 = s2 - s1;
  Point d1x = px - s1;
  float dlen = (float)dist(s1, s2); // Length of segment
  if (dlen == 0.0F)
    return (float)dist(s1, px);
  float pt = vecPro(d12, d1x); // d12^ d1x;
  return pt / dlen;
}
/// Dot-to-segment abs distance (bound by segment ends)
float distptseg(const Point& s1, const Point& s2, const Point& px) {
  float proj = projpt(s1, s2, px);
  if (proj <= 0.0F)
    return (float)dist(s1, px);
  if (proj >= 1.0F)
    return (float)dist(s2, px);
  return (float)distpt(s1, s2, px);
}
/// Angle in radians of p1_p2 rel to x
float ang(const Point& p1, const Point& p2) {
  return (float)dm::atan2((double)(p2 - p1).y, (double)(p2 - p1).x);
}
/// Angle in radians of p2 relative to p1 positive counterclock
float angdif(const Point& p1, const Point& p2) {
  return dm::atan2(vecPro(p1, p2), scaPro(p1, p2)); // atan2(p1 ^ p2, p1 * p2);
}
/// Angle in radians of segment q1,q2 relative to p1,p2 positive counterclock
float angdif(const Point& p1, const Point& p2, const Point& q1, const Point& q2) {
  return angdif(p2 - p1, q2 - q1);
}
/// Rotate p relative to origin in radians counterclock
void rotate(Point& p, float ang) {
  Point sincos(dm::sin(ang), dm::cos(ang)); // See also GNU function sincos() in math.h
  p = Point(vecPro(p, sincos), scaPro(p, sincos)); // Dot(p ^ sincos, p * sincos);
}
/// Rotate p2 relative to p1 in radians counterclock
void rotate(const Point& p1, Point& p2, float ang) {
  Point p12 = p2 - p1;
  rotate(p12, ang);
  p2 = p1 + p12;
}

} // namespace stdsa

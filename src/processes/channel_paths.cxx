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
    Channel path geometry: down-slope paths, shifting, resampling
\*---------------------------------------------------------------------------*/

#include "channel_paths.h"
#include "basins.h"
#include "../core/grid_ops.h"
#include "../core/geometry.h"
#include "../core/detmath.h"

#include <algorithm>
#include <cassert>
#include <cmath>
#include <iostream>

using namespace std;

namespace stdsa {

/// Interpolation in a path
inline Point linear(float t, const Point& p0, const Point& p1) { // Linear at t
  Point result = p0 * (1.0F - t) + p1 * t;
  return result;
}
inline Point bezier(float t, const Point& p0, const Point& p1,
  const Point& p2, const Point& p3) { // Cubic at t with tangents
// Curve contains p0 and p3 and is tangent to segs p0,p1, and p2,p3
  Point result =
    p0 * (1.0F - t) * (1.0F - t) * (1.0F - t) +
    p1 * (1.0F - t) * (1.0F - t) * t * 3.0F +
    p2 * (1.0F - t) * t * t * 3.0F +
    p3 * t * t * t;
  return result;
}
Point interBezier(float t, const Point& b0, const Point& b1,
  const Point& b2, const Point& b3) { // Bezier with 2 adjacent points
// b1, b2: segment points between which to interpolate
// b0, b3: adjacent points in path

  float dis = (float)dist(b1, b2);

  /* Advanced(but slow) : Find optimum Bezier factor for circle of arc fit
  float factor = 0.0f;
  if (dis > 0.0f) {
      float da = distpt(b1, b2, b0) / dis; // Usually negative
      float rel = projpt(b1, b2, b0); // Usually negative
      float a1 = da / rel;
      da = distpt(b2, b1, b3) / dis; // Usually negative
      rel = projpt(b2, b1, b3); // Usually negative
      float a2 = da / rel;
      // Divide by 2 for average and again by 2 because of geometry
      float a = (abs(a2) + abs(a1))*0.25f;
      // Following is the formula for optimum arc
      factor = a == 0.0f ? 0.0f : 1.333333f * (sqrt(a*a + 1.0f) - 1.0f) / (a*a) / 2.0F;
      // Note: factor = 0.333333f works almost as well and is much simpler
  } //*/

  // Fast alternative
  float factor = 0.333333f;
  Point q0 = unitVec(unitVec(b0, b1) + unitVec(b1, b2));
  Point q3 = unitVec(unitVec(b1, b2) + unitVec(b2, b3));
  Point r0 = b1 + q0 * dis * factor;
  Point r3 = b2 - q3 * dis * factor;
  return bezier(t, b1, r0, r3, b2);
}

double pathLength(const vector<Point>& path) {
  double total = 0.0F;
  for (size_t i = 0; i < path.size() - 1; i++) {
    // Current segment end points
    Point b1 = path[i];
    Point b2 = path[i + 1];
    double dis = (float)dist(b1, b2);
    total += dis;
  }
  return total;
}

/// Resample regularly as a smooth curve with points separated by step
/// Check results to ensure they are bounded by 0, ny and 0, nx
/// If ny is INT_MAX will not check y
/// If nx is INT_MAX, will not check x
bool resamplePath(vector<Point>& path, float step, int ny, int nx,
  bool dobezier) {
  if (step <= 0.0)
    return false;
  if (path.size() < 2)
    return false;

  // Adjust step for approximately equal intervals
  float total = (float)pathLength(path);
  int num = (int)(floor(total / step)) + 1;
  step = total / num * 1.0001f;

  // Find dot before first and dot after last
  Point priordot = path.front() - (path[1] - path.front());
  Point afterdot = path.back() + (path.back() - path[path.size() - 2]);
  // Use better points if path has 3 or more
  if (path.size() >= 3) {
    // priordot:
    // Angle in radians cclock of segment 1 relative to segment 0
    float angrad = angdif(path[0], path[1], path[1], path[2]);
    // Move segment 1 to origin
    Point p1o = path[2] - path[1];
    // Counter rotate
    rotate(p1o, -1.5F * angrad);
    // Subtract
    priordot = path.front() - p1o;
    // afterdot:
    angrad = angdif(path.back(), path[path.size()-2],
      path[path.size() - 2], path[path.size() - 3]);
    p1o = path[path.size() - 3] - path[path.size() - 2];
    rotate(p1o, -1.5F * angrad);
    afterdot = path.back() - p1o;
  }

  // Traverse points adding distance
  vector<Point> newpath;
  newpath.push_back(path.front()); // First dot
  float segment = 0.0f; // Current segment length (from prevdot to dot)
  Point newdot;
  for (size_t i = 0; i < path.size() - 1; i++) {
    // Current segment end points
    Point b1 = path[i];
    Point b2 = path[i + 1];
    float dis = dist(b1, b2); // sqrt((b1.x - b2.x) * (b1.x - b2.x) + (b1.y - b2.y) * (b1.y - b2.y));
    segment += dis;
    float remainder = segment;
    Point b0 = i <= 0 ? priordot : path[i - 1];
    Point b3 = i >= path.size() - 2 ? afterdot : path[i + 2];
    while (remainder > step) {
      // Do interpolation
      remainder -= step;
      float t = 1.0f - remainder / dis;
      if (dobezier)
        newdot = interBezier(t, b0, b1, b2, b3);
      else
        newdot = linear(t, b1, b2);
      
      // Check if out of area
      if (nx != INT_MAX && 
        (newdot.x < 0.0F || newdot.x > (float)(nx - 1)) ) {
        path = newpath;
        return false;
      }
      if (ny != INT_MAX &&
        (newdot.y < 0.0F || newdot.y > (float)(ny - 1))) {
        path = newpath;
        return false;
      }

      newpath.push_back(newdot);
    }
    segment = remainder;
  }
  newdot = path.back(); // Last point
  if (newdot.x >= 0.0F && newdot.x <= (float)(nx - 1) &&
    newdot.y >= 0.0F && newdot.y <= (float)(ny - 1))
    newpath.push_back(path.back()); // Last point
  // Assign
  path = newpath;
  return true;
}

/// Smooth a path
void smoothPath(vector<Point>& path) {
  float factor = 0.5F; // Smoothing factor (0 to 0.5)
  if (path.size() < 3)
    return;
  vector<Point> newpath;
  newpath.push_back(path.front());
  for (size_t i = 1; i < path.size() - 1; i++) {
    Point& b0 = path[i - 1];
    Point& b1 = path[i];
    Point& b2 = path[i + 1];
    // Find projection of b1 onto b0,b2
    float frac = projpt(b0, b2, b1);
    Point dotproj;
    if (frac <= 0.0F)
      dotproj = b0;
    else if (frac >= 1.0F)
      dotproj = b2;
    else
      dotproj = linear(frac, b0, b2);
    Point bnew = linear(factor, b1, dotproj);
    newpath.push_back(bnew);
  }
  newpath.push_back(path.back());
  path = newpath;
}

/// Eliminate small decimals from coordinates
void roundPath(vector<Point>& path) {
  float eps = 0.00001F;
  for (Point& d : path) {
    float dotrx = d.x;
    float dotry = d.y;
    if (abs(round(d.x) - d.x) < eps * 2.0F)
      dotrx = round(d.x);
    if (abs(round(d.y) - d.y) < eps * 2.0F)
      dotry = round(d.y);
    d = Point(dotrx, dotry);
  }
}

/// Find distance from a point to a path, starting at bath point ibeg
/// iseg (0 to path.size()-1) indicates which segment produced the minimum
float distToPath(const vector<Point>& path, int ibeg, const Point& px,
  int& iseg) {
  float dismin = numeric_limits<float>::max();
  for (int i = ibeg; i < (int)path.size() - 1; i++) {
    const Point& s1 = path[i];
    const Point& s2 = path[i + 1];
    float dis = abs(distptseg(s1, s2, px));
    if (dis < dismin) {
      dismin = dis;
      iseg = i;
    }
  }
  return dismin;
}

/// Shift the path
void shiftPath(vector<Point>& path,
  int& numcalls, // calls so far in this run (updated)
  const Grid& top, // Surface
  const float deltxy,
  const float sealevel,
  const float dfact, const float afact, const float sfact,
  bool keeplast) {

  float curv;
  Point diff0, diff1, diff;
  float dist2 = 1.0F;

  if (path.size() < 2)
    return;

  vector<Point> newpath(path.size(), Point(0.0F, 0.0F));
  newpath[0] = path[0];
  newpath[1] = path[1];
  float cumslopex, cumslopey;
  slopeInCell(top, path[0].x, path[0].y, cumslopex, cumslopey);
  Point cumslope(cumslopex, cumslopey); // Cumulative slope vector
  cumslope = cumslope / deltxy;

  // Handle initial perturbation
  float pi = 3.1415926F;
  float perturbation = 0.2F;
  float devinit = perturbation * dm::sin(2.0F * pi * (float)numcalls / 16.0F);
  float cumcurv = devinit / dist2; // Cumulative curvature
  float cumsfact = 0.9F; // Slope decay

  Point shift(0.0F, 0.0F);

  // Traverse all points except ends
  bool belowsea = false;
  int ito = (int)path.size() - 1;
  if (keeplast)
    ito--;
  for (int i = 1; i < ito; i++) {

    // Calculate curvature (positive turning left) and distance to shift
    if (i < (int)path.size() - 1) {
      diff0 = path[i] - path[i - 1];
      diff1 = path[i + 1] - path[i];
      curv = vecPro(diff0, diff1 / dist2); // diff0^ diff1 / dist2;
    }
    else
      curv = 0.0f; // For last point assume no curvature
    cumcurv = cumcurv * dfact + curv * (1.0F - dfact);
    float dshift = -cumcurv * afact; // Distance to shift, positive left

    // Calculate shift, across from last vector pair
    if (i < (int)path.size() - 1) {
      diff = (path[i + 1] - path[i - 1]) / 2.0F;
    }
    else { // End point
      diff = path[i] - path[i - 1];
    }

    shift = Point(-diff.y, diff.x) * dshift;

    // Cumulative slope
    float sx, sy; // Slope
    slopeInCell(top, path[i].x, path[i].y, sx, sy);
    sx /= deltxy;
    sy /= deltxy;
    cumslope = cumslope * cumsfact + Point(sx, sy) * (1.0F - cumsfact);

    // Slope effect
    Point unitvec = unitVec(cumslope); // Slope direction
    float dis = (float)dm::dotAbs(cumslope) * sfact; // Slope magnitude
    float mag = dis > 0.0F ? -dm::log10(dis) : 0.0F; // Minus log slope
    if (mag < 1.0F)
      mag = 1.0F;

    float weight = 0.5F / mag;

    // Apply shift and slope effect
    newpath[i + 1] = (path[i + 1] + shift) * (1.0F - weight) +
      (path[i] + unitvec) * weight;

    float elevnew = valueInCell(top, newpath[i + 1].x, newpath[i + 1].y);
    if (elevnew <= sealevel)
      belowsea = true;
    else if (belowsea) { // If was below and now above, revert shift
      newpath[i + 1] = path[i + 1];
    }

  } //for (int i = 1; i < (int)path.size(); i++)

  if (keeplast)
    newpath.back() = path.back();

  path = newpath;

  numcalls++;
}

/// Avulse when channels get closer than width. Return number avulsed.
int avulsePath(vector<Point>& path, float width) {
  float width2 = width * width;
  int num = 0; // Number cut off
  // Check every point against every point after
  if (path.size() < 3)
    return false;
  for (int i = 0; i < (int)path.size() - 2; i++) {
    bool away = false; // Whether previous is farther than width
    for (int j = i + 1; j < (int)path.size(); j++) {
      float d2 = (float)dist2(path[i], path[j]);
      if (d2 < width2 && away) { // Avulse from i to j
        path.erase(path.begin() + i + 1, path.begin() + j);
        num += j - i - 1;
        away = false;
      } // if (d2<width2)
      else
        away = true;
    } // for (int j=i+2; j<path.size()-1; j++)
  } // for (int i=0; i<path.size()-1; i++)
  return num;
}

/// Move a dot to the edge of a cell by displacing it in direction sx,sy
/// Return true if it was moved
bool moveToEdge(Point& dot, float sx, float sy) {
  float eps = 0.00001F;
  int icell = (int)floor(dot.x);
  int jcell = (int)floor(dot.y);

  if (abs(sx) < eps && abs(sy) < eps)
    return false; // No direction to move

  Point p1, p2; // Segment side of cell
  Point q2 = dot + Point(sx, sy); // Moved dot
  float fracs, fracq; // Intersection fractions on side and on path
  bool toleft; // Whether side is intersected to the left
  // Which side does it cross
  for (int iside = 0; iside < 4; iside++) {
    sideOfCell(icell, jcell, iside, p1, p2);
    bool crosses = cross(p1, p2, dot, q2, fracs, fracq, toleft);
    if (!toleft && fracq > 0.0F && fracs >= 0.0F && fracs <= 1.0F) { // Crosses
      Point crossdot = p1 + (p2 - p1) * fracs;
      dot = crossdot;
      // Did we change cells?
      if (floor(dot.x) < icell)
        dot.x = (float)icell;
      if (floor(dot.x) > icell)
        dot.x = (float)icell + 1.0F - eps * 0.5F;
      if (floor(dot.y) < jcell)
        dot.y = (float)jcell;
      if (floor(dot.y) > jcell)
        dot.y = (float)jcell + 1.0F - eps * 0.5F;
      return true;
    }
  }

  return false;
}

/// Return both ends of segment that is the side of a cell (counterclock),
/// iside is the required side counterclock from bottom (bot=0; right=1; etc.)
void sideOfCell(int icellx, int jcelly, int iside, Point& s1, Point& s2) {
  iside = iside % 4;
  switch (iside) {
  case 0: // Bot
    s1.x = (float)(icellx);
    s1.y = (float)(jcelly);
    s2.x = (float)(icellx + 1);
    s2.y = (float)(jcelly);
    break;
  case 1: // Right
    s1.x = (float)(icellx + 1);
    s1.y = (float)(jcelly);
    s2.x = (float)(icellx + 1);
    s2.y = (float)(jcelly + 1);
    break;
  case 2: // Top
    s1.x = (float)(icellx + 1);
    s1.y = (float)(jcelly + 1);
    s2.x = (float)(icellx);
    s2.y = (float)(jcelly + 1);
    break;
  case 3: // Left
    s1.x = (float)(icellx);
    s1.y = (float)(jcelly + 1);
    s2.x = (float)(icellx);
    s2.y = (float)(jcelly);
    break;
  }
}

/// Return node indices (inode, jnode) of nodes surrounding a node
/// (0: below, 1: right, 2: above, 3: left)
void neighborNode(int ix, int jrow, int iside, int& inode, int& jnode) {
  inode = ix;
  jnode = jrow;
  iside = iside % 4;
  switch (iside) {
  case 0: jnode--; break;
  case 1: inode++; break;
  case 2: jnode++; break;
  case 3: inode--; break;
  }
}

/// Whether a dot is on the edge of a cell, iwhich indicates which side
/// Sides go counterclock from 0 (bottom)
/// Corners go counterclock from 0 (lower left)
/// iscorner: whether dot is on a corner, iwhich indicates which corner
bool isOnEdge(const Point& dot, int& iwhich, bool& iscorner) {
  float eps = 0.001F; // 0.00001F;
  int icell = (int)floor(dot.x); // Cell
  int jcell = (int)floor(dot.y);
  float dx = dot.x - (float)icell; // Residual
  float dy = dot.y - (float)jcell;

  int ix = 0; // Whether x is low (-1), medium(0), or high (0)
  int iy = 0; // Whether y is low (-1), medium(0), or high (0)
  if (dx < eps)
    ix = -1;
  else if (dx > 1.0F - eps)
    ix = 1;
  if (dy < eps)
    iy = -1;
  else if (dy > 1.0F - eps)
    iy = 1;

  iwhich = -1; // No side or corner
  iscorner = ix * iy != 0;
  if (iscorner) {
    // Find which corner
    iwhich = (ix + 1) / 2;
    if (iy > 0)
      iwhich = 3 - iwhich;
  }
  else {
    // Find which side
    if (ix == 0)
      iwhich = iy + 1;
    else
      iwhich = 2 - ix;
  }

  return iwhich >= 0;
  return iwhich >= 0;
}

/// Whether a node is on boundary
bool isOnBoundary(const Node& node, const int nx, const int ny) {
  return (node.y == 0 || node.y == ny - 1 ||
    node.x == 0 || node.x == nx - 1);
}

/// Express a dot on edge as a dot on the cell beside
bool edgeBeside(Point& dot) {
  float eps = 0.001F; // 0.00001F;
  int icell = (int)floor(dot.x); // Cell
  int jcell = (int)floor(dot.y);
  float dx = dot.x - (float)icell; // Residual
  float dy = dot.y - (float)jcell;

  if (dx < eps)
    dot.x = (float)icell - eps;
  else if (dx > 1.0F - eps)
    dot.x = (float)(icell + 1);
  else if (dy < eps)
    dot.y = (float)jcell - eps;
  else if (dy > 1.0F - eps)
    dot.y = (float)(jcell + 1);
  else
    return false; // Not on an edge

  return true; // Success
}

/// Express a dot on a corner as a dot on next counterclockwise corner
bool nextCorner(Point& dot) {
  float eps = 0.001F; // 0.00001F;
  int icell = (int)floor(dot.x); // Cell
  int jcell = (int)floor(dot.y);
  float dx = dot.x - (float)icell; // Residual
  float dy = dot.y - (float)jcell;

  if (dx <= 2 * eps) {
    if (dy <= 2 * eps)
      dot.x = (float)icell - eps;
    else if (dy >= 1.0F - 2 * eps)
      dot.y = (float)(jcell + 1);
  }
  else if (dx >= 1.0F - 2 * eps) {
    if (dy >= 1.0F - 2 * eps)
      dot.x = (float)(icell + 1);
    else if (dy <= 2 * eps)
      dot.y = (float)jcell - eps;
  }
  else
    return false; // Not on a corner

  return true; // Success
}

/// Find fraction distances of cross point of 2 segments or their continuation
bool cross(const Point& p1, const Point& p2, const Point& q1, const Point& q2,
  float& fracp, float& fracq, bool& toleft) {
  Point p12 = p2 - p1;
  Point q12 = q2 - q1;
  Point tails = q1 - p1; // Segment: tail of p to tail of q

  float den = vecPro(p12, q12);
  toleft = den > 0.0f; // Whether q crosses p to the left
  if (den == 0.0f) { // Segments are parallel
    fracp = -1.0F; // Set results so that callers never use undefined values
    fracq = -1.0F;
    return false;
  }

  float deta = vecPro(tails, q12);
  float detb = vecPro(tails, p12);

  fracp = deta / den; // a
  fracq = detb / den; // b

  bool pcross = fracp >= 0.0F && fracp <= 1.0F;
  bool qcross = fracq >= 0.0F && fracq <= 1.0F;

  return pcross && qcross;;
}

/// Find nearest node to a dot
void nearestNode(const Point& dot, int& ix, int& iy,
  int nx, int ny) {
  iy = (int)(round(dot.y));
  if (iy < 0)
    iy = 0;
  if (iy > ny - 1)
    iy = ny - 1;
  ix = (int)(round(dot.x));
  if (ix < 0)
    ix = 0;
  if (ix > nx - 1)
    ix = nx - 1;
}

/// Whether a node is a local minimum
bool isNodeHole(int ix, int iy,
  const Grid& matrix, const int nstrict) {
  float f4[4];
  getAdjacent4(matrix, ix, iy, f4);
  float zcenter = matrix(ix, iy);
  if (zcenter <= f4[0] &&
    zcenter <= f4[1] &&
    zcenter <= f4[2] &&
    zcenter <= f4[3]) {
    int ns = 0;
    if (zcenter < f4[0])
      ns++;
    if (zcenter < f4[1])
      ns++;
    if (zcenter < f4[2])
      ns++;
    if (zcenter < f4[3])
      ns++;
    if (ns >= nstrict)
      return true;
  }
  return false;
}

/// Whether the slope in center of cell points into cell from dot
bool inwardSlope(const Point& dot, const Grid& matrix,
  float& sx, float& sy) {
  int icellx = (int)floor(dot.x); // Cell
  int jcelly = (int)floor(dot.y);
  float dx = dot.x - (float)icellx; // Residual
  float dy = dot.y - (float)jcelly;

  slopeInCellCenter(matrix, icellx, jcelly, sx, sy);
  bool inx = (dx < 0.5F && sx >= 0.0F) || (dx >= 0.5F && sx <= 0.0F);
  bool iny = (dy < 0.5F && sy >= 0.0F) || (dy >= 0.5F && sy <= 0.0F);

  return inx && iny;
}

/// Find downslope path from a source to edge or local minimum
bool downSlope(const Grid& z, // surface
  const Point& source, // source position
  const float sealevel,
  vector<Point>& path, // resulting path (result)
  bool& endedatlow) { // whether ended at local minimum (vs. to edge) (result)

  endedatlow = true;
  float eps = 0.00001F;
  int ny = z.n_cols; // (int)z.size();
  int nx = z.n_rows; // (int)z[0].size();
  path.clear();

  // Push first point (source)
  path.push_back(source);
  float zval = interpolateGrid(z, source.x, source.y);
  float ceiling = zval;

  // Find cell and slope at center
  int icell = (int)floor(source.x);
  int jcell = (int)floor(source.y);
  float sxlast = 2.0F * eps; // Last slope
  float sylast = 0.0F;
  float sx, sy; // Slopes
  slopeInCell(z, source.x, source.y, sx, sy);
  if (sx == 0.0F && sy == 0.0F) {
    sx = sxlast;
    sy = sylast;
  }
  else {
    sxlast = sx;
    sylast = sy;
  }

  // Move to edge (if not already on edge)
  Point dot = source; // Current dot
  bool moved = moveToEdge(dot, sx, sy);
  if (moved) {
    path.push_back(dot); // Append the dot if it was moved
    zval = interpolateGrid(z, dot.x, dot.y);
    if (path.size() >= 3)
      ceiling = zval; // (ceiling * (path.size() - 1) + zval) / path.size();
  }

  // Whether on model boundary
  bool onbound = dot.x<eps || dot.x>(float)(nx - 1) - eps ||
    dot.y<eps || dot.y>(float)(ny - 1) - eps;

  int iwhich;// Which edge or corner
  bool iscorner;
  bool onedge = isOnEdge(dot, iwhich, iscorner);
  assert(onedge); // Must be on edge or corner

  bool localhole = false;
  if (iscorner) {
    int iy;
    int ix;
    nearestNode(dot, ix, iy, nx, ny);
    localhole = isNodeHole(ix, iy, z);
  }
  while (!onbound && !localhole) {
    if ((int)path.size() > (ny + nx) * 10)
      return false; // Error (should not happen)

    bool bb = advanceDown(z, dot, onbound, localhole, sxlast, sylast);
    if ((path.size() > 0 && path.back() == dot) ||
      path.size() > 1 && path[path.size() - 2] == dot) {
      localhole = true;
      endedatlow = localhole && !onbound;
      return false;
    }
    path.push_back(dot); // Append the dot
    zval = interpolateGrid(z, dot.x, dot.y);
    ceiling = zval; // (ceiling * (path.size() - 1) + zval) / path.size();

    // Check situation
    onbound = dot.x<eps || dot.x>(float)(nx - 1) - eps ||
      dot.y<eps || dot.y>(float)(ny - 1) - eps;
    onedge = isOnEdge(dot, iwhich, iscorner);
    assert(onedge); // Must be on edge or corner
    if (iscorner) {
      int iy, ix; // Nearest node
      nearestNode(dot, ix, iy, nx, ny);
      localhole = isNodeHole(ix, iy, z);
    }

    // If local hole and not on boundary, find lowest neighbor not in path
    if (localhole && !onbound) {
      int iy, ix;
      std::vector<NodeDist> nodezpath; // Node elevation path
      for (const Point& p : path) {
        nearestNode(p, ix, iy, nx, ny);
        NodeDist nodez(ix, iy, z(ix, iy));

        // Find iy, ix in nodezpath
        bool found = false;
        for (int i = nodezpath.size(); i > 0; ) {
          i--;
          if (nodezpath[i].node.x == ix && nodezpath[i].node.y == iy) {
            found = true;
            break;
          }
        }
        if (!found)
          nodezpath.push_back(nodez);
      }
      
      nearestNode(dot, ix, iy, nx, ny);
      float f8[8];
      getAdjacent8(z, ix, iy, f8);

      std::vector<NodeDist> neighbors(8);
      int icount = 0;
      for (NodeDist & id : neighbors) {
        id.d2 = f8[icount];
        id.node.x = ix;
        id.node.y = iy;
        switch (icount) {
        case 0: id.node.x = ix - 1; break;
        case 1: id.node.y = iy - 1; break;
        case 2: id.node.x = ix + 1; break;
        case 3: id.node.y = iy + 1; break;
        case 4: id.node.y = iy - 1; id.node.x = ix - 1; break;
        case 5: id.node.y = iy - 1; id.node.x = ix + 1; break;
        case 6: id.node.y = iy + 1; id.node.x = ix + 1; break;
        case 7: id.node.y = iy + 1; id.node.x = ix - 1; break;
        }
        icount++;
      } // for (NodeDist & id : neighbors)

      NodeDistLess d2Less;
      std::sort(neighbors.begin(), neighbors.end(), d2Less);
      bool added = false;
      for (NodeDist & id : neighbors) {
        // Check if in bounds
        if (id.node.y == 0 || id.node.y == ny - 1 ||
          id.node.x == 0 || id.node.x == nx - 1)
          continue; // Out of bounds

        // Check if already in path
        bool found = false;
        for (int i = nodezpath.size(); i > 0; ) {
          i--;
          if (nodezpath[i].iCol() == id.iCol() && nodezpath[i].iRow() == id.iRow()) {
            found = true;
            break;
          }
        }
        if (found)
          continue; // Already in nodezpath

        // Check if above ceiling
        float elev = interpolateGrid(z, (float)id.iCol(), (float)id.iRow());
        if (elev > ceiling)
          continue; // Above ceiling

        nodezpath.push_back(id);
        added = true;
        break;
      } // for (NodeDist & id : neighbors)
      if (added)
        localhole = false;

      Point dotnew((float)nodezpath.back().iCol(), (float)nodezpath.back().iRow());
      dot = dotnew;
      if ((path.size() > 0 && path.back() == dot) ||
        path.size() > 1 && path[path.size() - 2] == dot) {
        localhole = true;
        endedatlow = localhole && !onbound;
        return false;
      }
      path.push_back(dot);
      zval = interpolateGrid(z, dot.x, dot.y);
      ceiling = zval; // (ceiling * (path.size() - 1) + zval) / path.size();

    } // if (localhole && !onbound)
  } // while (!onbound && !localhole)

  endedatlow = localhole && !onbound;

  return true;
}

/// Make a profile of vertical elevations from a path
void buildProfile(const Grid& z,
  const vector<Point>& path, float sealevel, Vec& profile) {
  profile.clear();
  profile.set_size(path.size());
  size_t i = 0;
  for (const Point& dot : path) {
    float val = valueInCell(z, dot.x, dot.y);
    profile(i) = val;
    i++;
  }
}

/// Make a profile of vertical elevations from a nodepath
void buildProfile(const Grid& z,
  const std::vector<Node>& nodepath, float sealevel, Vec& profile) {
  profile.clear();
  profile.set_size(nodepath.size());
  size_t i = 0;
  for (const Node& node : nodepath) {
    float val = z(node.x, node.y);
    profile(i) = val;
    i++;
  }
}

/// Advance vertical profile, returning change (erodep, negative down)
void advanceProfile(const Vec& profile, Vec& erodep,
  bool openbeg, bool openend,
  float transport, float inflow_equiv,
  float deltxy, // Cell side (now ignored)
  float sealevel) {

  int numpoints = (int)(profile.size());

  // erodep and newerodep are working profiles.
  // After iterations, erodep is converted to the difference
  // from original profile
  erodep = profile;
  float sum = 0.0F;
  for (int i = 0; i < numpoints; i++) {
    if (erodep(i) < sealevel)
      erodep(i) = sealevel;
    sum += erodep(i);
  }
  for (int i = 0; i < numpoints; i++)
    erodep(i) /= sum;

  erodep -= profile;

}

/// Convert a path to a node path
void pathToNodePath(const vector<Point>& path, vector<Node>& nodepath) {
  nodepath.clear();
  if (path.empty())
    return;
  // Find nearest node to source
  int icur = (int)(round(path.front().x));
  int jcur = (int)(round(path.front().y));

  nodepath.push_back(Node(icur, jcur));

  int irec[4] = { 2, 3, 0, 1 }; // Reciprocal side
  // (South side is 0, increase counterclockwise)

  int isidelast = -1; // Last side moved (initialized to undefined)
  int ibeg = 0; // First segment of path to check
  int inext = icur; // Candidate for next node
  int jnext = jcur;
  while (ibeg < path.size() - 2) {
    float dismin = 1.0F; // Minimum distance (assigned 1 because it must be less)
    int iseg; // Segment of path that gave minimum distance to px
    int isidemin = -1; // Which of 4 sides gave node of minimum distance
    for (int iside = 0; iside < 4; iside++) { // 0: below, 1: right, 2: above, 3: left
      if (isidelast >= 0 && irec[isidelast] == iside)
        continue; // Skip reciprocal of last direction moved
      int inode, jnode; // Nodes to try
      neighborNode(icur, jcur, iside, inode, jnode);
      Point px((float)inode, (float)jnode);
      float dis = distToPath(path, ibeg, px, iseg);
      if (dis < dismin) {
        dismin = dis;
        ibeg = iseg;
        isidemin = iside;
        inext = inode;
        jnext = jnode;
      }
    } // for (iside=0; iside<4; iside++)
    if (dismin < 1.0F && isidemin >= 0) { // Found a node
      isidelast = isidemin;
      icur = inext;
      jcur = jnext;
      // If node already present, break
      Node newnode(icur, jcur);
      auto it = std::find(nodepath.begin(), nodepath.end(), newnode);
      if (it != nodepath.end()) // Found
        break;
      nodepath.push_back(Node(icur, jcur));
    }
    else {
      break; // Error: Path ended
    }
  } // while (ipmin!=path.size()-1)
}

/// Find node points that are nearest each path point
void nodesNearestPath(const vector<Point>& path,
  int ny, int nx, // number of rows and cols of nodes
  float dist2max, // maximum distance squared to consider
  vector<vector<NodeDist>>& near_paths) { // near nodes and distances (result)
  near_paths.clear();
  near_paths.resize(path.size());
  // Traverse nodes
  for (int iy = 0; iy < ny; iy++) {
    for (int ix = 0; ix < nx; ix++) {
      // Find nearest path point
      NodeDist idotnear(0, 0, numeric_limits<float>::max());
      int inear = 0; // Index of nearest path point
      for (int i = 0; i < (int)path.size(); i++) {
        const Point& dot = path[i];
        Point fnode((float)ix, (float)iy);
        float d2 = (float)dist2(dot, fnode);
        if (d2 < idotnear.d2) {
          idotnear.d2 = d2;
          idotnear.iCol(ix);
          idotnear.iRow(iy);
          inear = i;
        }
      } // for (const Dot &dot : path)
      if (idotnear.d2 <= dist2max)
        near_paths[inear].push_back(idotnear);
    } // for (int ix=0; ix<nx; ix++)
  } // for (int iy=0; iy<ny; iy++)
  // Sort each subvector of near_paths by ascending d2
  NodeDistLess d2Less;
  for (int i = 0; i < (int)near_paths.size(); i++) {
    std::sort(near_paths[i].begin(), near_paths[i].end(), d2Less);
  }
}

} // namespace stdsa

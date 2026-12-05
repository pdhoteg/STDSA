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

#pragma once

#include <climits>
#include <vector>
#include "../core/types.h"

namespace stdsa {

// Pair of indices to a node or cell and distance squared to a point or line
struct NodeDist {
  NodeDist(int ixin = 0, int iyin = 0, float d2in = 0.0F) {
    node = Node(ixin, iyin);
    d2 = d2in;
  };
  int iCol() const { return node.x; };
  int iRow() const { return node.y; };
  void iCol(int ix) { node.x = ix; };
  void iRow(int iy) { node.y = iy; };
  Node node;
  float d2;
};

// Compare NodeDist according to d2.
struct NodeDistLess {
  bool operator()(const NodeDist& p1, const NodeDist& p2) const {
    if (p1.d2 != p2.d2) return p1.d2 < p2.d2;
    if (p1.iRow() != p2.iRow()) return p1.iRow() < p2.iRow();
    return p1.iCol() < p2.iCol();
  };
};

// Interpolation
Point linear(float t, const Point& p0, const Point& p1); // Linear
Point bezier(float t, const Point& p0, const Point& p1,
  const Point& p2, const Point& p3); // Cubic

/// Paths
/// Interpolate: b1,b2: segment points, b0, b3: adjacent points
Point interBezier(float t, const Point& b0, const Point& b1,
  const Point& b2, const Point& b3);
/// Find total length of path
double pathLength(const std::vector<Point>& path);
/// Resample regularly as a smooth curve with points separated by step
/// Check results to ensure they are bounded by 0, ny and 0, nx
/// If ny is INT_MAX will not check y
/// If nx is INT_MAX, will not check x
bool resamplePath(std::vector<Point>& path, float step,
  int nx = INT_MAX, int ny = INT_MAX, bool dobezier = false);
/// Smooth a path
void smoothPath(std::vector<Point>& path);
/// Eliminate small decimals from coordinates
void roundPath(std::vector<Point>& path);
/// Find distance from a point to a path, starting at path point ibeg
/// iseg (0 to path.size()-1) indicates which segment produced the minimum
float distToPath(const std::vector<Point>& path, int ibeg, const Point& px,
  int& iseg);
/// Shift the path
/// dfact: decay factor (0 to 1), example: 0.8
/// afact: amplitude factor (0 to 1), example: 0.2
/// numcalls: calls so far in this run (sets the initial perturbation),
/// incremented
void shiftPath(std::vector<Point>& path,
  int& numcalls, // calls so far in this run (updated)
  const Grid& top, // Surface
  const float deltxy, // Cell side
  const float sea_level, // Sea level
  const float dfact, const float afact, const float sfact,
  bool keeplast = false);
/// Avulse when channels get closer than width. Return number avulsed.
int avulsePath(std::vector<Point>& path, float width);

/// Path in grid operations
/// Move a dot to the edge of a cell by displacing it in direction sx,sy
/// Return true if it was moved
bool moveToEdge(Point& dot, float sx, float sy);
/// Return both end of segment that is the side of a cell (counterclock),
/// iside is the required side counterclock from bottom (bot=0; right=1; etc.)
void sideOfCell(int icellx, int jcelly, int iside, Point& s1, Point& s2);
/// Return node indices (inode, jnode) of nodes surrounding a node
/// (0: below, 1: right, 2: above, 3: left)
void neighborNode(int ix, int jrow, int iside, int& inodex, int& jnodey);
/// Whether a dot is on the edge of a cell, iwhich indicates whih side
/// iscorner: whether dot is on a corner, iwhich indicates which corner
bool isOnEdge(const Point& dot, int& iwhich, bool& iscorner);
/// Whether a node is on boundary
bool isOnBoundary(const Node& node, const int nx, const int ny);
/// Express a dot on edge as a dot on the cell beside
bool edgeBeside(Point& dot);
/// Express a dot on a corner as a dot on next counterclockwise corner
bool nextCorner(Point& dot);
/// Find fraction distances of cross point of 2 segments or their continuation
bool cross(const Point& p1, const Point& p2, const Point& q1, const Point& q2,
  float& fracp, float& fracq, bool& toleft);
/// Find nearest node to a dot
void nearestNode(const Point& dot, int& ix, int& iy,
  int nx, int ny);

/// Path in z-grid operations
/// Whether a node is a local minimum (or at least nstrict not flat)
bool isNodeHole(int ix, int iy,
  const Grid& matrix, const int nstrict = 4);
/// Whether the slope in center of cell points into cell from dot
bool inwardSlope(const Point& dot, const Grid& matrix,
  float& sx, float& sy);
/// Find downslope path from a source to edge or local minimum
bool downSlope(const Grid& z, // surface
  const Point& source, // source position
  const float sealevel,
  std::vector<Point>& path, // resulting path (result)
  bool& endedatlow); // whether ended at local minimum (vs. to edge) (result)
/// Make a profile of vertical elevations from a path
void buildProfile(const Grid& z,
  const std::vector<Point>& path, float sealevel, Vec& profile);
/// Make a profile of vertical elevations from a nodepath
void buildProfile(const Grid& z,
  const std::vector<Node>& nodepath, float sealevel, Vec& profile);
/// Advance vertical profile, returning change (erodep, negative down)
void advanceProfile(const Vec& profile, Vec& erodep,
  bool openbeg, bool openend,
  float transport, float inflow_equiv, float deltxy, float sealevel);
/// Convert a path to a node path
void pathToNodePath(const std::vector<Point>& path, std::vector<Node>& nodepath);
/// Find node points that are nearest each path point
void nodesNearestPath(const std::vector<Point>& path,
  int nx, int ny, // number of rows and cols of nodes
  float dist2max, // maximum distance squared to consider
  std::vector<std::vector<NodeDist>>& near_paths); // near nodes and distances (result)

} // namespace stdsa

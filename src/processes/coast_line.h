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
    The coast as lines in the grid

    The coast is a contour of the bed a little below the sea level. It is
    found by marching squares, joined to lines that have the land on their
    left, given points at even distances and smoothed along its length. Only
    coasts of water that is joined to the open sea are kept.

    Between two nodes the coast is placed by the shape of Dean's profile. A
    straight line between them would misplace it by up to about a third of a
    cell, more at some places between the nodes than at others, and give a
    straight coast false bends.

    Also here: what stands between a place and the waves (the lee), and the
    strip of nodes that belongs to each point of the coast.

    All places are in metres; node (ix, iy) lies at (ix, iy) * cellside.
\*---------------------------------------------------------------------------*/

#pragma once

#include <vector>

#include "core/types.h"

namespace stdsa {

/// Height of the bed between the nodes, linear in x and in y. A place
/// outside the grid has the height of the nearest place on its edge.
double bedAt(const Grid& top, double cellside, const Point& place);

struct CoastSettings {
  double cellside = 0;    // m
  double level = 0;       // height of the contour, m
  double sea_level = 0;   // m, not below the contour
  double spacing = 0;     // distance of the points along the coast wanted, m
  double smoothing = 0;   // standard deviation of the Gaussian, m
  double least_length = 0;           // shorter lines are left out, m
  // Sides of the grid that waves can enter: west, east, south, north
  bool open_side[4] = {true, true, true, true};
};

struct CoastLine {
  bool closed = false;          // an island; otherwise from edge to edge
  double spacing = 0;           // distance of the points along the contour, m
  std::vector<Point> points;    // smoothed; land on the left of the line
  std::vector<Point> normals;   // toward the sea, one per point; (0, 0) if
                                // the line has no direction there

  int size() const { return static_cast<int>(points.size()); }
  /// Pieces between two points; a closed line has one from its last point
  /// to its first
  int pieces() const { return closed ? size() : size() - 1; }
};

/// Finds the coasts. Keeps its arrays between calls.
class CoastFinder {
public:
  void find(const Grid& top, const CoastSettings& settings,
            std::vector<CoastLine>& lines);
  /// Marks the nodes of the water that is joined to the open sea with 1
  void openSea(const Grid& top, const CoastSettings& settings,
               std::vector<char>& open);

private:
  void findSea(const Grid& top, const CoastSettings& settings);

  std::vector<int> next_, previous_;  // for each side between two nodes
  std::vector<int> used_;             // the sides that a contour crosses
  std::vector<int> body_;             // the wet body of each node, or -1
  std::vector<int> stack_;
  std::vector<char> sea_;             // for each wet body
};

/// Weights of a Gaussian from its middle outward; those of both sides sum
/// to 1. `sigma` is in steps, and the weights end at `reach` times sigma.
std::vector<double> gaussWeights(double sigma, double reach);

/// Gaussian smoothing along a line, with the shrinking of bends undone. An
/// open line keeps its ends.
void smoothLine(std::vector<Point>& points, bool closed, double spacing,
                double sigma);

/// Finds land on straight ways toward the waves
class LeeFinder {
public:
  /// `level`: a bed above it stands in the way of the waves
  void set(const Grid& top, double cellside, double level);

  /// True if land lies on the way from `place` toward the unit vector
  /// `toward`, between the distances `nearest` and `farthest` (m). The way
  /// is looked at every half cell. `line` is the coast that the place belongs
  /// to. Beyond the edges of the grid an open coast goes on in the direction
  /// that it has at its end: a place outside has the bed that lies in this
  /// direction from it, at the edge of the grid. Where nothing of the grid
  /// lies there, and without an open line of at least 4 points, it has the
  /// bed of the nearest place on the edge.
  bool behindLand(const Point& place, const Point& toward, double nearest,
                  double farthest, const CoastLine* line = nullptr) const;

private:
  const Grid* top_ = nullptr;
  double cellside_ = 0, level_ = 0;
  // Steps to the nearest node above the level, diagonal ones included
  std::vector<int> away_;
};

/// The nodes that belong to each point of all lines
struct CoastStrips {
  std::vector<int> start;    // of each point in the lists below, and the end
  std::vector<int> node;     // ix + iy * nx, ascending within a point
  std::vector<double> sea;   // distance seaward of the point along its
                             // normal, m
};

struct StripSettings {
  double cellside = 0;      // m
  double level = 0;         // height of the coast contour, m
  double sea_level = 0;     // m
  double reach = 0;         // largest distance of a node to its point, m
  // Nodes that can never change are left out: those farther seaward than
  // `seaward`, and those farther landward than `landward` whose bed is not
  // below the sea level
  double seaward = 0, landward = 0;
};

/// Gives each node to the nearest point, but not across another coast
class StripFinder {
public:
  void find(const Grid& top, const std::vector<CoastLine>& lines,
            const StripSettings& settings, CoastStrips& strips);

private:
  std::vector<int> owner_;        // point of each node, or -1
  std::vector<double> distance_;  // to it, squared
  std::vector<double> sea_;
  std::vector<int> touched_;
};

}  // namespace stdsa

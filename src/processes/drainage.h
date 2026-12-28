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
    Filled surface, flow directions and lakes

    A node is numbered as in the grid: node = ix + iy * nx. Water stands on the
    nodes more than 1 mm below the sea level. Without such a node it leaves the
    grid at one open edge. All other edges are closed.
\*---------------------------------------------------------------------------*/

#pragma once

#include <vector>

#include "core/types.h"

namespace stdsa {

/// Ground less than this below the water level counts as dry, m. A choice:
/// far below any river depth, far above rounding
constexpr double kDryDepth = 1.0e-3;

/// Two filled heights closer than this are the same level, m
constexpr double kSameLevel = 1.0e-9;

enum class Edge { west, east, south, north, lowest };

struct Drainage {
  Grid filled;              // F, level at which water leaves each node
  std::vector<long> next;   // node each one drains to, -1 where water leaves
};

/// Fills all hollows and finds the way of the water. `open` counts only if
/// no node is under the sea.
void drain(const Grid& top, double sea_level, Edge open, Drainage& out);

/// A drainage that follows a surface that changes a little at a time. Each
/// result is the same as that of drain() to the last bit, but only the nodes
/// that the changes can reach are worked on.
class DrainageUpdate {
public:
  /// Brings the result up to date with the surface and the sea as they are.
  /// It finds by itself what has changed since the last call.
  void update(const Grid& top, double sea_level, Edge open);

  const Drainage& result() const { return result_; }

  /// How often the whole grid was flooded: the first time, and when a change
  /// reached too many nodes
  long floods() const { return floods_; }

private:
  /// Level and way over level ground, by which the flood takes the nodes.
  /// The level of the sea is written as minus infinity: then its movement
  /// changes only the nodes that come under it or out of it.
  struct Label {
    double level;
    double way;
    bool operator==(const Label& o) const {
      return level == o.level && way == o.way;
    }
    bool operator<(const Label& o) const {
      return level < o.level || (level == o.level && way < o.way);
    }
  };
  struct Entry {
    Label key;
    long node;
  };

  static double groundAt(double height, double sea_level, bool sea);
  Label through(const Label& from, long node, double distance) const;
  Label fromAround(long node) const;
  void push(long node);
  void touch(long node);
  bool repair(long most);
  void startAnew(const Grid& top, double sea_level, Edge open, bool sea);
  void setNext(long node);

  long nx_ = 0, ny_ = 0;
  double sea_ = 0.0;
  long floods_ = 0;
  Drainage result_;
  std::vector<double> ground_;    // height, or minus infinity up to the sea
  std::vector<char> leaves_;      // whether water leaves the grid here
  std::vector<Label> label_;
  std::vector<Label> wanted_;     // what the nodes around give
  std::vector<Entry> heap_;
  std::vector<long> touched_;     // nodes whose label was changed
  std::vector<char> isTouched_;
};

struct Lake {
  std::vector<char> inside; // 1 for each node of the lake
  double level = 0;
  long sill = -1;
};

/// The lake that holds this node: the connected nodes with its filled height
Lake lakeAt(const Drainage& drainage, const Grid& top, long node);

/// The edge that `open` stands for: the one with the lowest mean height for
/// Edge::lowest, else `open` itself
Edge openEdge(const Grid& top, Edge open);

/// Whether a node lies on an edge of the grid
bool onEdge(const Grid& top, long node, Edge edge);

} // namespace stdsa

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

    The flood starts where water leaves the grid and always goes on from the
    lowest node it has reached (Barnes et al. 2014). On level ground it goes on
    from the node nearest to where it came onto the level, so the ways over
    level ground are short. Equal ones are taken by node number. The result
    does not depend on the order in memory.

    For an update: each node has a label (level, way over level ground), the
    least that a neighbour's label gives it, and always above that one. So
    there is only one set of labels that fits, however it is found. Where a
    label no longer fits, it is repaired from the lowest up (the method of
    Ramalingam and Reps for shortest ways). The flow directions follow from
    the labels of a node and its neighbours.
\*---------------------------------------------------------------------------*/

#include "processes/drainage.h"

#include <algorithm>
#include <cmath>
#include <limits>
#include <queue>

namespace stdsa {

namespace {

/// A node that the flood has reached
struct Reached {
  double level;
  double way;     // over ground of this level, in cells
  long node;
};

struct Later {
  bool operator()(const Reached& a, const Reached& b) const {
    if (a.level != b.level) return a.level > b.level;
    if (a.way != b.way) return a.way > b.way;
    return a.node > b.node;
  }
};

/// Level of a node that the flood has not reached
const double kNever = std::numeric_limits<double>::infinity();

/// Part of all nodes that an update repairs before it floods the whole grid
/// instead. A choice, by measurement; the result does not depend on it.
const double kRepairPart = 0.1;

/// Order of the queue of the update: the lowest label comes first
template <class Entry>
bool laterEntry(const Entry& a, const Entry& b) {
  if (b.key < a.key) return true;
  return !(a.key < b.key) && a.node > b.node;
}

/// Calls use(neighbour, distance in cells) for the nodes around a node, in
/// the order of their numbers
template <class Use>
void around(long node, long nx, long ny, const Use& use) {
  const double diagonal = std::sqrt(2.0);
  const long ix = node % nx;
  const long iy = node / nx;
  for (long dy = -1; dy <= 1; ++dy) {
    if (iy + dy < 0 || iy + dy >= ny) continue;
    for (long dx = -1; dx <= 1; ++dx) {
      if ((dx == 0 && dy == 0) || ix + dx < 0 || ix + dx >= nx) continue;
      use(node + dx + dy * nx, dx != 0 && dy != 0 ? diagonal : 1.0);
    }
  }
}

} // namespace

bool onEdge(const Grid& top, long node, Edge edge) {
  const long nx = static_cast<long>(top.n_rows);
  const long ny = static_cast<long>(top.n_cols);
  switch (edge) {
    case Edge::west: return node % nx == 0;
    case Edge::east: return node % nx == nx - 1;
    case Edge::south: return node / nx == 0;
    case Edge::north: return node / nx == ny - 1;
    case Edge::lowest: break;
  }
  return false;
}

Edge openEdge(const Grid& top, Edge open) {
  if (open != Edge::lowest) return open;
  double lowest = std::numeric_limits<double>::infinity();
  for (Edge edge : {Edge::west, Edge::east, Edge::south, Edge::north}) {
    double sum = 0.0;
    long count = 0;
    for (long node = 0; node < static_cast<long>(top.n_elem); ++node) {
      if (!onEdge(top, node, edge)) continue;
      sum += top[node];
      ++count;
    }
    const double mean = sum / static_cast<double>(count);
    if (mean < lowest) {
      lowest = mean;
      open = edge;
    }
  }
  return open;
}

namespace {

/// The flood over the whole grid. `way` and `leaves` get the way of each node
/// over level ground and whether water leaves the grid there.
void drainAll(const Grid& top, double sea_level, Edge open, Drainage& out,
              std::vector<double>& way, std::vector<char>& leaves) {
  const long nx = static_cast<long>(top.n_rows);
  const long ny = static_cast<long>(top.n_cols);
  const long nodes = nx * ny;
  out.filled.set_size(top.n_rows, top.n_cols);
  out.filled.fill(std::numeric_limits<double>::infinity());
  out.next.assign(nodes, -1);
  way.assign(nodes, 0.0);
  leaves.assign(nodes, 0);
  std::vector<char> done(nodes, 0);
  std::priority_queue<Reached, std::vector<Reached>, Later> flood;

  bool sea = false;
  for (long node = 0; node < nodes; ++node) {
    if (top[node] < sea_level - kDryDepth) {
      out.filled[node] = sea_level;
      leaves[node] = 1;
      sea = true;
    }
  }
  if (!sea) {
    const Edge edge = openEdge(top, open);
    for (long node = 0; node < nodes; ++node) {
      if (!onEdge(top, node, edge)) continue;
      out.filled[node] = top[node];
      leaves[node] = 1;
    }
  }
  // Nodes in the midst of the sea have nothing to flood
  for (long node = 0; node < nodes; ++node) {
    if (!leaves[node]) continue;
    bool useful = false;
    around(node, nx, ny, [&](long i, double) {
      useful = useful || !leaves[i];
    });
    if (useful) flood.push({out.filled[node], 0.0, node});
  }

  while (!flood.empty()) {
    const Reached now = flood.top();
    flood.pop();
    if (done[now.node]) continue;
    done[now.node] = 1;
    around(now.node, nx, ny, [&](long i, double distance) {
      if (done[i] || leaves[i]) return;
      const double level = std::fmax(top[i], now.level);
      const double length = level > now.level ? 0.0 : now.way + distance;
      double& filled = out.filled[i];
      if (level < filled || (level == filled && length < way[i])) {
        filled = level;
        way[i] = length;
        out.next[i] = now.node;
        flood.push({level, length, i});
      }
    });
  }

  // Where the filled surface falls, the way is the steepest one
  for (long node = 0; node < nodes; ++node) {
    if (leaves[node]) continue;
    double steepest = 0.0;
    around(node, nx, ny, [&](long i, double distance) {
      const double fall = (out.filled[node] - out.filled[i]) / distance;
      if (fall > steepest) {
        steepest = fall;
        out.next[node] = i;
      }
    });
  }
}

} // namespace

void drain(const Grid& top, double sea_level, Edge open, Drainage& out) {
  std::vector<double> way;
  std::vector<char> leaves;
  drainAll(top, sea_level, open, out, way, leaves);
}

/// Label that a node gets from a neighbour
DrainageUpdate::Label DrainageUpdate::through(const Label& from, long node,
                                              double distance) const {
  if (ground_[node] > from.level) return {ground_[node], 0.0};
  return {from.level, from.way + distance};
}

/// Label that a node should have
DrainageUpdate::Label DrainageUpdate::fromAround(long node) const {
  if (leaves_[node]) return {ground_[node], 0.0};
  Label best{kNever, 0.0};
  around(node, nx_, ny_, [&](long i, double distance) {
    if (label_[i].level == kNever) return;
    const Label label = through(label_[i], node, distance);
    if (label < best) best = label;
  });
  return best;
}

/// Puts a node whose label does not fit into the queue, at the lower one of
/// what it has and what it should have
void DrainageUpdate::push(long node) {
  if (label_[node] == wanted_[node]) return;
  heap_.push_back({std::min(label_[node], wanted_[node]), node});
  std::push_heap(heap_.begin(), heap_.end(), laterEntry<Entry>);
}

void DrainageUpdate::touch(long node) {
  if (isTouched_[node]) return;
  isTouched_[node] = 1;
  touched_.push_back(node);
}

/// Repairs all labels that do not fit. Returns false if that takes more than
/// `most` steps.
bool DrainageUpdate::repair(long most) {
  long steps = 0;
  while (!heap_.empty()) {
    std::pop_heap(heap_.begin(), heap_.end(), laterEntry<Entry>);
    const Entry now = heap_.back();
    heap_.pop_back();
    const long node = now.node;
    const Label old = label_[node];
    // Entries that later changes have overtaken
    if (old == wanted_[node] || !(now.key == std::min(old, wanted_[node]))) {
      continue;
    }
    if (++steps > most) return false;
    touch(node);
    if (wanted_[node] < old) {
      const Label label = wanted_[node];
      label_[node] = label;
      around(node, nx_, ny_, [&](long i, double distance) {
        if (leaves_[i]) return;
        const Label offer = through(label, i, distance);
        if (!(offer < wanted_[i])) return;
        wanted_[i] = offer;
        push(i);
      });
      continue;
    }
    // The label is too low: take it away, also from those that have theirs
    // from it
    label_[node] = {kNever, 0.0};
    push(node);
    around(node, nx_, ny_, [&](long i, double distance) {
      if (leaves_[i] || !(through(old, i, distance) == wanted_[i])) return;
      wanted_[i] = fromAround(i);
      push(i);
    });
  }
  return true;
}

/// Flow direction: the steepest fall, the first one if equal. On level ground
/// the neighbour from which the flood came first.
void DrainageUpdate::setNext(long node) {
  long& next = result_.next[node];
  next = -1;
  if (leaves_[node]) return;
  const Grid& filled = result_.filled;
  double steepest = 0.0;
  long level = -1;
  around(node, nx_, ny_, [&](long i, double distance) {
    const double fall = (filled[node] - filled[i]) / distance;
    if (fall > steepest) {
      steepest = fall;
      next = i;
    }
    if (through(label_[i], node, distance) == label_[node] &&
        (level < 0 || label_[i] < label_[level])) {
      level = i;
    }
  });
  if (next < 0) next = level;
}

/// Ground as the flood sees it: all up to the sea is the same
double DrainageUpdate::groundAt(double height, double sea_level, bool sea) {
  return sea && height <= sea_level ? -kNever : height;
}

/// Floods the whole grid
void DrainageUpdate::startAnew(const Grid& top, double sea_level, Edge open,
                               bool sea) {
  const long nodes = static_cast<long>(top.n_elem);
  nx_ = static_cast<long>(top.n_rows);
  ny_ = static_cast<long>(top.n_cols);
  std::vector<double> way;
  drainAll(top, sea_level, open, result_, way, leaves_);
  ++floods_;
  ground_.resize(nodes);
  label_.resize(nodes);
  for (long node = 0; node < nodes; ++node) {
    ground_[node] = groundAt(top[node], sea_level, sea);
    label_[node] = {groundAt(result_.filled[node], sea_level, sea), way[node]};
  }
  wanted_ = label_;
  heap_.clear();
  touched_.clear();
  isTouched_.assign(nodes, 0);
  sea_ = sea_level;
}

void DrainageUpdate::update(const Grid& top, double sea_level, Edge open) {
  const long nodes = static_cast<long>(top.n_elem);
  bool sea = false;
  for (long node = 0; node < nodes && !sea; ++node) {
    sea = top[node] < sea_level - kDryDepth;
  }
  if (nx_ != static_cast<long>(top.n_rows) ||
      ny_ != static_cast<long>(top.n_cols)) {
    startAnew(top, sea_level, open, sea);
    return;
  }

  // What has changed
  const Edge edge = sea ? open : openEdge(top, open);
  for (long node = 0; node < nodes; ++node) {
    const double ground = groundAt(top[node], sea_level, sea);
    const char leaves = sea ? top[node] < sea_level - kDryDepth
                            : onEdge(top, node, edge);
    if (ground == ground_[node] && leaves == leaves_[node]) continue;
    ground_[node] = ground;
    leaves_[node] = leaves;
    touch(node);
  }
  // On wide level ground one node can change the ways of very many. Then it is
  // quicker to flood the whole grid.
  const long most = static_cast<long>(kRepairPart * static_cast<double>(nodes));
  bool repaired = static_cast<long>(touched_.size()) <= most;
  if (repaired) {
    for (long node : touched_) wanted_[node] = fromAround(node);
    for (long node : touched_) push(node);
    repaired = repair(most);
  }
  if (!repaired) {
    startAnew(top, sea_level, open, sea);
    return;
  }

  for (long node : touched_) {
    const double level = label_[node].level;
    result_.filled[node] = level == -kNever ? sea_level : level;
  }
  if (sea && sea_level != sea_) {
    // The slopes down to the sea have changed
    for (long node = 0; node < nodes; ++node) {
      if (label_[node].level == -kNever) result_.filled[node] = sea_level;
    }
    for (long node = 0; node < nodes; ++node) {
      if (label_[node].level == -kNever) continue;
      bool coast = false;
      around(node, nx_, ny_, [&](long i, double) {
        coast = coast || label_[i].level == -kNever;
      });
      if (coast) setNext(node);
    }
  }
  sea_ = sea_level;
  for (long node : touched_) {
    setNext(node);
    around(node, nx_, ny_, [&](long i, double) { setNext(i); });
  }
  for (long node : touched_) isTouched_[node] = 0;
  touched_.clear();
}

Lake lakeAt(const Drainage& drainage, const Grid& top, long node) {
  const long nx = static_cast<long>(top.n_rows);
  const long ny = static_cast<long>(top.n_cols);
  Lake lake;
  lake.level = drainage.filled[node];
  lake.inside.assign(static_cast<std::size_t>(nx * ny), 0);
  lake.inside[node] = 1;
  std::vector<long> open{node};
  while (!open.empty()) {
    const long now = open.back();
    open.pop_back();
    around(now, nx, ny, [&](long i, double) {
      if (lake.inside[i] ||
          std::fabs(drainage.filled[i] - lake.level) > kSameLevel) {
        return;
      }
      lake.inside[i] = 1;
      open.push_back(i);
    });
  }
  lake.sill = node;
  while (true) {
    const long next = drainage.next[lake.sill];
    if (next < 0 || !lake.inside[next]) break;
    lake.sill = next;
  }
  return lake;
}

} // namespace stdsa

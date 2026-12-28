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
    Load that settles where a river comes into the sea or a lake

    Of each type that comes to a node a part 1 - exp(-W A / Q) comes to rest,
    as over an area A with the discharge Q. No node rises above the water. What
    finds no room goes on.
\*---------------------------------------------------------------------------*/

#include "processes/river_water.h"

#include <algorithm>
#include <cmath>
#include <numeric>
#include <queue>
#include <utility>

#include "processes/drainage.h"

namespace stdsa {

namespace {

// In the sea the spreading ends when less than this part of the load is
// left; the rest has gone out of the grid
const double kSeaRest = 1.0e-6;

// In a lake a type of which less than this part is left comes to rest: the
// size of the rounding error of the shares before
const double kLakeRest = 1.0e-15;

/// Squared distance of two nodes in cells
double distance2(long a, long b, long nx) {
  const double x = static_cast<double>(a % nx - b % nx);
  const double y = static_cast<double>(a / nx - b / nx);
  return x * x + y * y;
}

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

bool isUnder(const Grid& top, const StandingWater& water, long node) {
  return top[node] < water.level - kDryDepth && water.holds(node);
}

std::vector<long> nodesNear(const Grid& top, const StandingWater& water,
                            long mouth, double reach2) {
  const long nx = static_cast<long>(top.n_rows);
  const long ny = static_cast<long>(top.n_cols);
  const long width = static_cast<long>(std::sqrt(reach2)) + 1;
  std::vector<long> nodes;
  for (long y = std::max(0L, mouth / nx - width);
       y <= std::min(ny - 1, mouth / nx + width); ++y) {
    for (long x = std::max(0L, mouth % nx - width);
         x <= std::min(nx - 1, mouth % nx + width); ++x) {
      const long node = x + y * nx;
      if (distance2(node, mouth, nx) <= reach2 && isUnder(top, water, node)) {
        nodes.push_back(node);
      }
    }
  }
  return nodes;
}

/// The river flows over the part of its bar that is filled
bool passable(const Grid& top, const StandingWater& water, long node,
              long mouth, double reach2) {
  if (isUnder(top, water, node)) return true;
  return top[node] <= water.level + kDryDepth && water.holds(node) &&
         distance2(node, mouth, static_cast<long>(top.n_rows)) <= reach2;
}

std::vector<long> barNodes(const Grid& top, const StandingWater& water,
                           long mouth, double reach2) {
  const long nx = static_cast<long>(top.n_rows);
  const long ny = static_cast<long>(top.n_cols);
  // The box around the mouth that holds all nodes within the distance
  const long width = static_cast<long>(std::sqrt(reach2)) + 1;
  const long side = 2 * width + 1;
  const long west = mouth % nx - width;
  const long south = mouth / nx - width;
  std::vector<char> seen(static_cast<std::size_t>(side * side), 0);
  std::vector<long> open{mouth};
  std::vector<long> nodes;
  seen[width + width * side] = 1;
  while (!open.empty()) {
    const long node = open.back();
    open.pop_back();
    if (isUnder(top, water, node)) nodes.push_back(node);
    around(node, nx, ny, [&](long i, double) {
      if (distance2(i, mouth, nx) > reach2) return;
      char& here = seen[(i % nx - west) + (i / nx - south) * side];
      if (here || !passable(top, water, i, mouth, reach2)) return;
      here = 1;
      open.push_back(i);
    });
  }
  std::sort(nodes.begin(), nodes.end());
  return nodes;
}

double roomOver(const Grid& top, const StandingWater& water,
                const std::vector<long>& nodes) {
  double room = 0.0;
  for (long node : nodes) room += std::max(0.0, water.level - top[node]);
  return room;
}

MouthWater::MouthWater(long nodes, const std::vector<double>& diameter)
  : way_(nodes, 0.0), stamp_(nodes, 0), done_(nodes, 0) {
  std::vector<int> order(diameter.size());
  std::iota(order.begin(), order.end(), 0);
  std::stable_sort(order.begin(), order.end(), [&](int a, int b) {
    return diameter[a] > diameter[b];
  });
  for (int type : order) {
    if (groups_.empty() || diameter[groups_.back()[0]] != diameter[type]) {
      groups_.emplace_back();
    }
    groups_.back().push_back(type);
  }
}

void MouthWater::spread(Grid& top, Strata* strata, const StandingWater& water,
                        long mouth, double reach2,
                        const std::vector<double>& share,
                        std::vector<double>& load, RiverLedger* ledger) {
  const long nx = static_cast<long>(top.n_rows);
  const long ny = static_cast<long>(top.n_cols);
  const std::size_t types = load.size();
  double total = 0.0;
  for (double v : load) total += v;
  if (!(total > 0.0)) return;
  const std::vector<double> first = load;
  std::vector<double> rests(types);

  ++now_;
  using Item = std::pair<double, long>;   // way through the water, node
  std::priority_queue<Item, std::vector<Item>, std::greater<Item>> open;
  way_[mouth] = 0.0;
  stamp_[mouth] = now_;
  open.push({0.0, mouth});
  double left = total;
  while (!open.empty()) {
    const Item item = open.top();
    open.pop();
    const long node = item.second;
    if (done_[node] == now_) continue;
    done_[node] = now_;
    around(node, nx, ny, [&](long i, double step) {
      if (done_[i] == now_) return;
      const double way = item.first + step;
      if (stamp_[i] == now_ && way_[i] <= way) return;
      if (!passable(top, water, i, mouth, reach2)) return;
      stamp_[i] = now_;
      way_[i] = way;
      open.push({way, i});
    });
    if (!isUnder(top, water, node)) continue;

    double room = water.level - top[node];
    double laid = 0.0;
    for (const std::vector<int>& group : groups_) {
      double wanted = 0.0;
      for (int k : group) {
        rests[k] = load[k] * share[k];
        if (water.inside && load[k] <= kLakeRest * first[k]) {
          rests[k] = load[k];
        }
        wanted += rests[k];
      }
      if (wanted > room) {   // equal grains share the room
        const double part = room > 0.0 ? room / wanted : 0.0;
        for (int k : group) rests[k] *= part;
        wanted = room;
      }
      room -= wanted;
      laid += wanted;
    }
    if (laid > 0.0) {
      if (strata) top[node] += strata->settle(node, rests.data());
      left = 0.0;
      for (std::size_t k = 0; k < types; ++k) {
        const double after = std::max(0.0, load[k] - rests[k]);
        if (ledger) ledger->book(static_cast<int>(k), load[k], after);
        load[k] = after;
        left += after;
      }
    }
    if (!(left > 0.0)) break;
    if (!water.inside && left < kSeaRest * total) break;
  }
}

bool MouthWater::linked(const Grid& top, const StandingWater& water,
                        long mouth, double reach2, long sill) {
  const long nx = static_cast<long>(top.n_rows);
  const long ny = static_cast<long>(top.n_cols);
  ++now_;
  std::vector<long> open{mouth};
  done_[mouth] = now_;
  bool found = false;
  while (!open.empty() && !found) {
    const long node = open.back();
    open.pop_back();
    around(node, nx, ny, [&](long i, double) {
      found = found || i == sill;
      if (done_[i] == now_ || !passable(top, water, i, mouth, reach2)) return;
      done_[i] = now_;
      open.push_back(i);
    });
  }
  return found;
}

} // namespace stdsa

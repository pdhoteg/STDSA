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
    Tests of the filled surface, the flow directions and the lakes
\*---------------------------------------------------------------------------*/

#include "processes/drainage.h"

#include <algorithm>

#include "river_check.h"

using namespace stdsa;

namespace {

/// Calls use(i) for the neighbours of a node
template <class Use>
void around(const Grid& top, long node, const Use& use) {
  const long nx = top.n_rows;
  const long ny = top.n_cols;
  for (long y = std::max(0L, node / nx - 1); y <= std::min(ny - 1, node / nx + 1); ++y) {
    for (long x = std::max(0L, node % nx - 1); x <= std::min(nx - 1, node % nx + 1); ++x) {
      if (x + y * nx != node) use(x + y * nx);
    }
  }
}

/// F by repetition of F = max(z, lowest F of the neighbours)
Grid relaxed(const Grid& top, double sea, Edge open) {
  const long nodes = top.n_elem;
  Grid filled(top.n_rows, top.n_cols);
  filled.fill(1.0e30);
  std::vector<char> fixed(nodes, 0);
  bool any = false;
  for (long i = 0; i < nodes; ++i) {
    if (top[i] < sea - 1.0e-3) {
      filled[i] = sea;
      fixed[i] = 1;
      any = true;
    }
  }
  if (!any) {
    const Edge edge = openEdge(top, open);
    for (long i = 0; i < nodes; ++i) {
      if (!onEdge(top, i, edge)) continue;
      filled[i] = top[i];
      fixed[i] = 1;
    }
  }
  bool changed = true;
  while (changed) {
    changed = false;
    for (long i = 0; i < nodes; ++i) {
      if (fixed[i]) continue;
      double lowest = 1.0e30;
      around(top, i, [&](long j) { lowest = std::min(lowest, filled[j]); });
      const double level = std::max(top[i], lowest);
      if (level < filled[i]) {
        filled[i] = level;
        changed = true;
      }
    }
  }
  return filled;
}

/// Worst error of F; the count of nodes whose way does not reach the water
/// or the open edge, or goes up
void compare(const Grid& top, double sea, Edge open, double& error,
             long& lost) {
  Drainage drainage;
  drain(top, sea, open, drainage);
  const Grid other = relaxed(top, sea, open);
  bool any = false;
  for (long i = 0; i < static_cast<long>(top.n_elem); ++i) {
    error = std::max(error, std::fabs(drainage.filled[i] - other[i]));
    any = any || top[i] < sea - 1.0e-3;
  }
  const Edge edge = openEdge(top, open);
  for (long i = 0; i < static_cast<long>(top.n_elem); ++i) {
    long node = i;
    long steps = 0;
    bool good = true;
    while (drainage.next[node] >= 0 && good) {
      const long next = drainage.next[node];
      good = drainage.filled[next] <= drainage.filled[node] &&
             ++steps <= static_cast<long>(top.n_elem);
      node = next;
    }
    good = good && (any ? top[node] < sea - 1.0e-3 : onEdge(top, node, edge));
    if (!good) ++lost;
  }
}

void surfaces(check::Report& report) {
  double error = 0.0;
  long lost = 0;
  for (int seed = 0; seed < 60; ++seed) {
    check::Random random(seed);
    const int nx = 20 + static_cast<int>(random.between(0, 30));
    const int ny = 20 + static_cast<int>(random.between(0, 30));
    Grid top(nx, ny);
    const double slope = random.between(0.0, 0.2);
    const double noise = random.between(0.0, 3.0);
    for (int y = 0; y < ny; ++y) {
      for (int x = 0; x < nx; ++x) {
        double z = slope * (nx - x) + noise * random.next();
        // Pits in pits, and an island in the larger one
        const double r = std::hypot(x - 0.4 * nx, y - 0.5 * ny);
        if (r < 8.0) z -= 6.0;
        if (r < 4.0) z -= 4.0;
        if (r < 1.5 && seed % 2) z += 20.0;
        if (seed % 3 == 0) z = std::floor(z);  // much level ground
        top(x, y) = z;
      }
    }
    if (seed % 5 == 0) top.fill(1.0);
    const double sea = seed % 4 ? random.between(-8.0, 2.0) : -100.0;
    const Edge edges[] = {Edge::west, Edge::east, Edge::south, Edge::north,
                          Edge::lowest};
    compare(top, sea, edges[seed % 5], error, lost);
  }
  report.atMost("filled height against relaxation, m", error, 1.0e-9);
  report.atMost("nodes without a way out", static_cast<double>(lost), 0.0);
}

/// The updated drainage against a full one, after each of many changes of
/// the ground and the sea
void updates(check::Report& report) {
  long differ = 0;         // nodes where anything is not the same
  long compared = 0;
  long withSea = 0;
  long without = 0;
  long turned = 0;         // changes between the two
  long floods = 0;         // updates that flooded the whole grid
  for (int seed = 0; seed < 200; ++seed) {
    check::Random random(static_cast<unsigned long long>(seed) * 104729ULL);
    const int nx = 1 + static_cast<int>(random.between(0, 50));
    const int ny = 1 + static_cast<int>(random.between(0, 50));
    const long nodes = static_cast<long>(nx) * ny;
    // Whole numbers make level ground and equal ways
    const bool whole = seed % 3 == 0;
    const double slope = seed % 4 == 0 ? 0.0 : random.between(0.0, 0.3);
    const double noise = random.between(0.0, 3.0);
    Grid top(nx, ny);
    for (int y = 0; y < ny; ++y) {
      for (int x = 0; x < nx; ++x) {
        double z = slope * (nx - x) + noise * random.next();
        if (std::hypot(x - 0.4 * nx, y - 0.5 * ny) < 6.0) z -= 5.0;
        top(x, y) = whole ? std::floor(z) : z;
      }
    }
    const Edge edges[] = {Edge::west, Edge::east, Edge::south, Edge::north,
                          Edge::lowest};
    Edge edge = edges[seed % 5];
    double sea = seed % 5 == 4 ? -100.0 : random.between(-4.0, 1.0);
    if (whole) sea = std::floor(sea);
    DrainageUpdate updated;
    Drainage full;
    int before = -1;
    for (int change = 0; change < 60; ++change) {
      if (change > 0) {
        const auto node = [&]() {
          return std::min(nodes - 1, static_cast<long>(random.next() * nodes));
        };
        const double size = whole ? 1.0 : random.between(0.0, 2.0);
        const int kind = static_cast<int>(random.between(0, 10));
        if (kind <= 2) {          // single nodes up or down
          for (int i = 0; i < 1 + change % 4; ++i) {
            top[node()] += random.next() < 0.5 ? size : -size;
          }
        } else if (kind <= 4) {   // a patch up or down, as a bar or a cut
          const long at = node();
          const double by = kind == 3 ? size : -size;
          for (long i = 0; i < nodes; ++i) {
            if (std::hypot(i % nx - at % nx, i / nx - at / nx) < 3.0) {
              top[i] += by;
            }
          }
        } else if (kind == 5) {   // filled up to the sea, or nearly
          for (int i = 0; i < 20; ++i) {
            const long at = node();
            const double off[] = {0.0, 1.0e-3, -1.0e-3, -5.0e-4, -2.0e-3};
            if (top[at] < sea) top[at] = sea + off[i % 5];
          }
        } else if (kind == 6) {   // a hollow filled up to its level
          const long at = node();
          top[at] = full.filled[at];
        } else if (kind == 7) {
          sea += whole ? 1.0 : random.between(0.0, 0.5);
        } else if (kind == 8) {
          sea -= whole ? 1.0 : random.between(0.0, 0.5);
        } else if (change % 3 == 0) {   // the sea comes or goes
          sea = sea < -50.0 ? (whole ? 0.0 : random.between(-3.0, 1.0))
                            : -100.0;
        } else if (change % 3 == 1) {
          edge = edges[static_cast<int>(random.between(0, 5))];
        }                               // else nothing changes
      }
      drain(top, sea, edge, full);
      updated.update(top, sea, edge);
      const Drainage& other = updated.result();
      for (long i = 0; i < nodes; ++i) {
        if (full.filled[i] != other.filled[i] ||
            full.next[i] != other.next[i]) {
          ++differ;
        }
      }
      compared += nodes;
      const int there = top.min() < sea - 1.0e-3 ? 1 : 0;
      ++(there ? withSea : without);
      if (before >= 0 && there != before) ++turned;
      before = there;
    }
    floods += updated.floods();
  }
  std::printf("      %ld surfaces with a sea, %ld without; it came or went "
              "%ld times; %ld nodes\n", withSea, without, turned, compared);
  std::printf("      %ld updates flooded the whole grid, the others repaired "
              "it\n", floods);
  const long all = withSea + without;
  report.isTrue("many of both ways to update",
                floods > all / 10 && floods < all / 2);
  report.isTrue("both kinds, and changes between them",
                withSea > 1000 && without > 1000 && turned > 100);
  report.atMost("nodes that are not the same", static_cast<double>(differ),
                0.0);
}

void bowl(check::Report& report) {
  // A round bowl in a plain at 10 m, with a gap in its rim at 8 m, an
  // island, and heights that 64 bits hold exactly
  const int n = 41;
  Grid top(n, n);
  double volume = 0.0;
  long count = 0;
  for (int y = 0; y < n; ++y) {
    for (int x = 0; x < n; ++x) {
      const int r2 = (x - 20) * (x - 20) + (y - 20) * (y - 20);
      double z = 10.0;
      if (r2 <= 100) z = r2 / 16.0;
      if (r2 <= 4) z = 12.0;                // island
      if (y == 20 && x > 30) z = 8.0 - (x - 31) / 8.0;  // way out
      top(x, y) = z;
      if (r2 <= 100 && r2 > 4) {
        if (z < 8.0) volume += 8.0 - z;
        if (z <= 8.0) ++count;
      }
    }
  }
  Drainage drainage;
  drain(top, -100.0, Edge::east, drainage);
  const Lake lake = lakeAt(drainage, top, 14 + 20 * n);
  double found = 0.0;
  long inside = 0;
  for (long i = 0; i < static_cast<long>(top.n_elem); ++i) {
    if (!lake.inside[i]) continue;
    found += lake.level - top[i];
    ++inside;
  }
  report.isTrue("the sill is the gap in the rim", lake.sill == 31 + 20 * n);
  report.near("level, m", lake.level, top[lake.sill], 0.0);
  report.near("volume, cells m", found, volume, 1.0e-12);
  report.near("nodes with the sill", static_cast<double>(inside),
              static_cast<double>(count + 1), 0.0);
  bool one = true;
  for (long i = 0; i < static_cast<long>(top.n_elem); ++i) {
    if (!lake.inside[i] || i % 7) continue;
    one = one && lakeAt(drainage, top, i).inside == lake.inside;
  }
  report.isTrue("the same lake from each of its nodes", one);
  report.isTrue("the island is not in the lake", !lake.inside[20 + 20 * n]);
}

} // namespace

int main(int argc, char** argv) {
  return check::run(argc, argv, {{"surfaces", surfaces},
                                 {"updates", updates},
                                 {"lake", bowl}});
}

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
    Routing of the sediment of the current

    One sub-step of length dt:
    1. The roughness, the wave field of each condition and the current, from
       the bed at the start of the sub-step.
    2. The faces of the grid carry grains from their upstream node; a face
       slower than 0.01 m/s carries nothing. A node sends class k through
       its outgoing faces at the rate P'_k q_k sum(u_f) / dx, q_k Bailard's
       Q_k / |V| and P'_k the share of class k at the bed surface at the END
       of the sub-step. Strata::exchange solves this implicit balance of a
       node, old content + inflow = new content + outflow + burial, with
       the capacity q_max sum(u_f) dt / dx and the mobility q_k / q_max; its
       rise is limited to the sea. Bare rock wears as in slope dispersion.
    3. The nodes are taken from upstream to downstream: the strongly
       connected parts of the graph of the faces (Tarjan) in topological
       order. A part with a cycle, and an edge node that receives over the
       edge what it sends on, is solved by sweeps over trial exchanges that
       change nothing, until no face flux changes by more than 1e-9 m. Then
       its nodes are exchanged in their order; a face back to an earlier
       node keeps the flux of the last sweep, and the outflow of the later
       node is what is left after it, so that the volumes close exactly.
       A face opens with the depth of the shallower of its two nodes: its
       flow is that of the current times min(1, depth / 0.1 m). So a node
       that fills up closes evenly, and what it no longer takes stays with
       its neighbours or leaves them by their other sides. Of what finds no
       room in a node with all sides nearly closed, they take only the part
       that the widest is open; the rest is spilled as follows.
    4. What a node cannot hold below the sea and cannot send on is spilled:
       it fills the nodes around it that were wet at the start of the
       sub-step, the lowest first, each up to the sea, until nothing is
       left. Nodes already full pass it on. If the whole connected sea is
       full, the rest leaves the grid over the lowest wet edge node that
       it reached (the sea beyond the edge), or, with no such node, stays
       where it was.
    5. `diffuse` of slope dispersion with Bailard's down-slope diffusivity, over dt.

    Step control: each sub-step is compared with two halves from the same
    start. The mean difference of the bed over the nodes that changed must
    be at most the height tolerance; the two halves are kept. The first
    sub-step is 1/64 of the step. The next length is the last times
    0.9 (tolerance / difference)^(1/2), within 1/4 and 4: the difference
    of a sub-step against its halves grows about with the square of its
    length (a splitting of first order). At most 256 are accepted:
    the 256th takes what is left of the step, whatever its difference.

    Threads: the wave field, the current and `diffuse` use their own; the
    routing runs on one thread in a fixed order.
\*---------------------------------------------------------------------------*/

#include "processes/wave_routing.h"

#include <algorithm>
#include <cmath>
#include <limits>
#include <queue>
#include <utility>

#include "core/bed_diffusion.h"
#include "core/bed_exchange.h"
#include "processes/longshore_current.h"
#include "processes/wave_physics.h"
#include "processes/wave_transport.h"

namespace stdsa {

using namespace wave;

namespace {

// A face slower than this carries nothing, m/s
const double kLeastFaceSpeed = 0.01;

// Sweeps over a cycle stop when no face flux changes by more than this,
// m
const double kSweepChange = 1.0e-9;

// Sweeps of one cycle beyond which it is taken as it is. Each sweep shrinks
// the change by the part of its grains that a cycle passes round; this
// allows a part of 0.98 per round to reach 1e-9 from 1 m. A choice
const int kMaxSweeps = 1000;

// The first sub-step is this part of the step, and at most this many
// sub-steps are taken
const int kFirstPart = 64;
const int kMaxSubsteps = 256;

// Change of the length of the sub-steps after one is compared with its
// halves: the difference of a first-order splitting grows with dt², so
// the length goes with its square root, kept within a factor of 4 either
// way, times a safety factor of 0.9. Choices
const double kSafety = 0.9;
const double kGrowth = 4.0;
const double kShrink = 0.25;

// A node counts as changed in the comparison if one of the two results
// moved it by more than this, m: the size of the sweep change
const double kChanged = 1.0e-9;

// A rest of the step shorter than this part of it joins the sub-step
// before it, so that no sub-step of rounding size is left; no sub-step is
// made shorter than it either, so that rejections end. A choice
const double kSliver = 1.0e-9;

// A node this close below the sea is full, m. On its way up to the sea a node
// can end short of it by rounding: up to 1e5 times the active layer passes
// through it, some 1e4 m with an error of 1e-12 m. As a wet node it would
// let all that arrives pass on, as a dry one nothing. The same distance as
// in the shoreface
const double kFull = 1.0e-9;

// A face is fully open where both of its nodes have at least this much water,
// m; below it the flow through it goes to 0 with the depth, in a straight
// line. Without it a film of water would carry as much as deep water. A
// choice, not a measured value: the active layer of example 22
const double kOpenDepth = 0.1;

// Sides of a node: east, west, north, south
enum Side { kEast = 0, kWest = 1, kNorth = 2, kSouth = 3 };
const int kSides = 4;
const int kOpposite[kSides] = {kWest, kEast, kSouth, kNorth};

bool sameSize(const Grid& a, int nx, int ny) {
  return static_cast<int>(a.n_rows) == nx && static_cast<int>(a.n_cols) == ny;
}

double sum(const double* v, int n) {
  double s = 0.0;
  for (int t = 0; t < n; ++t) s += v[t];
  return s;
}

bool any(const double* v, int n) {
  for (int t = 0; t < n; ++t) {
    if (v[t] > 0.0) return true;
  }
  return false;
}

/// Pointers to the arrays of a Strata, as Strata::visit gives them: rock
/// fractions, rock lost, the active layer, then for each layer its volumes
/// below the active layer and its shares
struct StrataArrays {
  const double* rock = nullptr;
  const double* active = nullptr;
  std::vector<const double*> below;  // layer 1 first

  explicit StrataArrays(const Strata& strata) {
    int count = 0;
    strata.visit([&](const void* data, size_t) {
      const double* p = static_cast<const double*>(data);
      if (count == 0) rock = p;
      else if (count == 2) active = p;
      else if (count >= 3 && (count - 3) % 2 == 0) below.push_back(p);
      ++count;
    });
  }
};

/// The layers below the active layer of one node, from the top down,
/// skipping the empty ones
class Below final : public LayersBelow {
public:
  Below(const StrataArrays& arrays, long node, int types)
      : arrays_(arrays), node_(node), types_(types),
        layer_(static_cast<int>(arrays.below.size())) {}

  const double* next() override {
    while (layer_ > 0) {
      const double* v = arrays_.below[layer_ - 1] + node_ * types_;
      --layer_;
      if (any(v, types_)) return v;
    }
    return nullptr;
  }
  void restart() override { layer_ = static_cast<int>(arrays_.below.size()); }

private:
  const StrataArrays& arrays_;
  long node_;
  int types_;
  int layer_;
};

/// Work arrays of one exchange
struct Scratch {
  std::vector<double> active, down, load, gross, carry, back;
  explicit Scratch(int types)
      : active(types), down(types), load(types), gross(types), carry(types),
        back(types) {}
  BedArrays arrays() {
    return {active.data(), down.data(), load.data(), gross.data(),
            carry.data()};
  }
};

/// The volumes of the edges and what the routing of one sub-step did
struct Tally {
  std::vector<double> out, in;  // per type, m per unit cell area
  double spilled = 0, above_sea = 0, unbalanced = 0;
  int largest_sweeps = 0, unconverged = 0;
  long diffusion_increments = 0;
  explicit Tally(int types = 0) : out(types, 0.0), in(types, 0.0) {}
  void add(const Tally& o) {
    for (std::size_t t = 0; t < out.size(); ++t) {
      out[t] += o.out[t];
      in[t] += o.in[t];
    }
    spilled += o.spilled;
    above_sea += o.above_sea;
    unbalanced += o.unbalanced;
    largest_sweeps = std::max(largest_sweeps, o.largest_sweeps);
    unconverged += o.unconverged;
    diffusion_increments += o.diffusion_increments;
  }
};

/// Routing of one sub-step over fixed fields and current
class Router {
public:
  Router(Grid& top, Strata& strata, double dt, double dx, double sea,
         const std::vector<WaveCondition>& conditions,
         const std::vector<WaveFieldResult>& fields, const Grid& vx,
         const Grid& vy, const RoutingSettings& settings, Tally& tally)
      : top_(top), strata_(strata), nx_(strata.nx()), ny_(strata.ny()),
        n_(static_cast<long>(strata.nx()) * strata.ny()),
        classes_(strata.classes()), sources_(strata.sources()),
        types_(strata.types()), sea_(sea), tally_(tally),
        arrays_(strata), scratch_(strata.types()) {
    wet_.assign(n_, 0);
    for (long i = 0; i < n_; ++i) wet_[i] = sea_ - top_[i] > kFull ? 1 : 0;

    // Q_k / |V| of each node, the conditions in their order
    q_.assign(n_ * classes_, 0.0);
    fastest_.assign(n_, 0.0);
    for (long i = 0; i < n_; ++i) {
      if (!wet_[i]) continue;
      for (std::size_t c = 0; c < fields.size(); ++c) {
        const double tau = conditions[c].share;
        const double ub = fields[c].orbital[i];
        const double fw = fields[c].friction[i];
        for (int k = 0; k < classes_; ++k) {
          q_[i * classes_ + k] += tau * bailardLongshore(
              ub, fw, settings.settling[k], settings.porosity[k]);
        }
      }
      for (int k = 0; k < classes_; ++k)
        fastest_[i] = std::max(fastest_[i], q_[i * classes_ + k]);
    }

    // Outgoing speed of each side: the mean of the two nodes across an
    // inner face (0.5 times their sum), that of the node itself at a grid
    // edge. All times the opening of the face, by the shallower node
    speed_.assign(n_ * kSides, 0.0);
    inward_.assign(n_ * kSides, 0);
    open_.assign(n_, 0.0);
    for (long i = 0; i < n_; ++i) {
      if (!wet_[i]) continue;
      const int ix = static_cast<int>(i % nx_), iy = static_cast<int>(i / nx_);
      const auto side = [&](int s, long j, double u, bool edge) {
        if (!edge && !wet_[j]) return;
        if (u > kLeastFaceSpeed) {
          const double least = edge ? depth(i) : std::min(depth(i), depth(j));
          const double open = std::min(1.0, least / kOpenDepth);
          speed_[i * kSides + s] = u * open;
          open_[i] = std::max(open_[i], open);
        } else if (edge && -u > kLeastFaceSpeed) {
          inward_[i * kSides + s] = 1;
        }
      };
      side(kEast, i + 1,
           ix + 1 < nx_ ? 0.5 * (vx[i] + vx[i + 1]) : vx[i], ix + 1 == nx_);
      side(kWest, i - 1,
           ix > 0 ? -0.5 * (vx[i] + vx[i - 1]) : -vx[i], ix == 0);
      side(kNorth, i + nx_,
           iy + 1 < ny_ ? 0.5 * (vy[i] + vy[i + nx_]) : vy[i], iy + 1 == ny_);
      side(kSouth, i - nx_,
           iy > 0 ? -0.5 * (vy[i] + vy[i - nx_]) : -vy[i], iy == 0);
    }

    // Capacity, mobility and the shares of the sides
    capacity_.assign(n_, 0.0);
    mobility_.assign(n_ * types_, 0.0);
    share_.assign(n_ * kSides, 0.0);
    self_.assign(n_, 0.0);
    const double scale = dt / dx;
    for (long i = 0; i < n_; ++i) {
      if (!wet_[i]) continue;
      double total = 0.0;
      for (int s = 0; s < kSides; ++s) total += speed_[i * kSides + s];
      if (total > 0.0) {
        for (int s = 0; s < kSides; ++s)
          share_[i * kSides + s] = speed_[i * kSides + s] / total;
      }
      if (fastest_[i] > 0.0) {
        capacity_[i] = fastest_[i] * total * scale;
        for (int t = 0; t < types_; ++t)
          mobility_[i * types_ + t] =
              q_[i * classes_ + t / sources_] / fastest_[i];
      }
      // Over an edge where the current comes in, the node receives what it
      // sends on in the same direction: a share of its own
      // outflow
      for (int s = 0; s < kSides; ++s) {
        if (inward_[i * kSides + s])
          self_[i] += share_[i * kSides + kOpposite[s]];
      }
    }
    inflow_.assign(n_ * types_, 0.0);
  }

  /// Routes all nodes and spills what found no room
  void run() {
    order();
    std::vector<double> load(types_), back(types_);
    for (const std::vector<long>& part : parts_) {
      if (part.size() == 1) {
        const long i = part[0];
        std::copy(&inflow_[i * types_], &inflow_[(i + 1) * types_],
                  load.begin());
        if (self_[i] > 0.0 && fastest_[i] > 0.0) {
          selfFed(i, load.data());
        } else {
          commit(i, load.data());
        }
        hold(i, arrays_.active + i * types_, load.data(), back.data());
        if (any(back.data(), types_)) spills_.emplace_back(i, back);
        send(i, load.data());
      } else {
        cycle(part);
      }
    }
    spill();
  }

private:
  long neighbour(long i, int s) const {
    const int ix = static_cast<int>(i % nx_), iy = static_cast<int>(i / nx_);
    switch (s) {
      case kEast: return ix + 1 < nx_ ? i + 1 : -1;
      case kWest: return ix > 0 ? i - 1 : -1;
      case kNorth: return iy + 1 < ny_ ? i + nx_ : -1;
      default: return iy > 0 ? i - nx_ : -1;
    }
  }

  /// The strongly connected parts of the graph of the faces, upstream
  /// first (Tarjan's algorithm without recursion, nodes and sides in
  /// their order)
  void order() {
    std::vector<long> index(n_, -1), low(n_, 0);
    std::vector<char> onStack(n_, 0);
    std::vector<long> stack;
    std::vector<std::pair<long, int>> calls;  // node, next side to look at
    long counter = 0;
    std::vector<std::vector<long>> found;
    for (long root = 0; root < n_; ++root) {
      if (!wet_[root] || index[root] >= 0) continue;
      calls.emplace_back(root, 0);
      index[root] = low[root] = counter++;
      stack.push_back(root);
      onStack[root] = 1;
      while (!calls.empty()) {
        const long v = calls.back().first;
        int& s = calls.back().second;
        if (s < kSides) {
          const int side = s++;
          if (!(speed_[v * kSides + side] > 0.0)) continue;
          const long w = neighbour(v, side);
          if (w < 0) continue;
          if (index[w] < 0) {
            index[w] = low[w] = counter++;
            stack.push_back(w);
            onStack[w] = 1;
            calls.emplace_back(w, 0);
          } else if (onStack[w]) {
            low[v] = std::min(low[v], index[w]);
          }
          continue;
        }
        if (low[v] == index[v]) {
          std::vector<long> part;
          long w;
          do {
            w = stack.back();
            stack.pop_back();
            onStack[w] = 0;
            part.push_back(w);
          } while (w != v);
          std::sort(part.begin(), part.end());
          found.push_back(std::move(part));
        }
        calls.pop_back();
        if (!calls.empty()) {
          const long u = calls.back().first;
          low[u] = std::min(low[u], low[v]);
        }
      }
    }
    // Tarjan gives every part after all parts downstream of it
    parts_.assign(found.rbegin(), found.rend());
  }

  Strata::Limits limits(long i) const {
    return {std::max(0.0, sea_ - top_[i]),
            std::numeric_limits<double>::infinity(), true};
  }

  /// Raises node i by dz. A node filled to the sea is set to the sea
  /// exactly: by rounding it can end a little below, and the fields of the
  /// next sub-step would then find it wet or dry by that (with one or more
  /// sources per class, say). The height then differs from its column by
  /// kFull at most.
  void raise(long i, double dz) {
    const double room = sea_ - top_[i];
    const bool full = room > 0.0 && dz > 0.0 && dz >= room - kFull;
    top_[i] = full ? sea_ : top_[i] + dz;
  }

  /// The part of `amount` arriving at node i that fits below the sea
  double fits(long i, double amount) const {
    const double room = std::max(0.0, sea_ - top_[i]);
    return amount > room ? room / amount : 1.0;
  }

  double depth(long i) const { return sea_ - top_[i]; }

  /// Splits the load that leaves node i. What the current carries by its
  /// capacity goes through the sides: the capacity has their opening in it.
  /// The rest found no room below the sea. Of that the sides take only the
  /// part that the widest of them is open, and `back` gets what is left, to be
  /// spilled: so the node goes evenly over to one with all sides closed.
  /// `active` is its active layer after the exchange
  void hold(long i, const double* active, double* load, double* back) const {
    std::fill(back, back + types_, 0.0);
    if (open_[i] >= 1.0) return;
    std::vector<double> through(types_, 0.0);
    if (capacity_[i] > 0.0) carried(i, active, through.data());
    for (int t = 0; t < types_; ++t) {
      back[t] = (1.0 - open_[i]) * std::max(0.0, load[t] - through[t]);
      load[t] -= back[t];
    }
  }

  /// What the capacity of node i carries of each type with this active
  /// layer, and with the wear of bare rock
  void carried(long i, const double* active, double* through) const {
    const double depth = strata_.activeDepth();
    const double* mobility = &mobility_[i * types_];
    const double* rock = strata_.rock(i);
    const double filled = sum(active, types_);
    const double bare =
        filled < depth ? capacity_[i] * (1.0 - filled / depth) *
                             rockMobility(types_, rock, mobility)
                       : 0.0;
    for (int t = 0; t < types_; ++t)
      through[t] =
          capacity_[i] * mobility[t] * active[t] / depth + rock[t] * bare;
  }

  /// The exchange of node i with `load` arriving; `load` receives what
  /// leaves. Changes the bed. Where the waves move nothing (q = 0, so no
  /// mobility to choose what leaves), the load settles as far as there is
  /// room below the sea and the rest goes on.
  void commit(long i, double* load) {
    if (!(fastest_[i] > 0.0)) {
      const double part = fits(i, sum(load, types_));
      if (!(part > 0.0)) return;
      std::vector<double> put(types_);
      for (int t = 0; t < types_; ++t) {
        put[t] = part >= 1.0 ? load[t] : load[t] * part;
        load[t] = part >= 1.0 ? 0.0 : load[t] - put[t];
      }
      raise(i, strata_.settle(i, put.data()));
      return;
    }
    if (!(capacity_[i] > 0.0) && !any(load, types_)) return;
    const BedChange made = strata_.exchange(i, load, capacity_[i],
                                            &mobility_[i * types_], limits(i));
    raise(i, made.dz);
  }

  /// The exchange of an edge node that receives the part s of its own
  /// outflow X over the edge, and `load` from inside the grid. With the
  /// load G = A + u + s X and the carry c = C m, the exchange keeps
  /// G L / (L + N + c) in the active layer and sends c a / L on: the
  /// active layer a solves a (L + N + (1 - s) c) / L = A + u, the
  /// exchange of u alone with the capacity (1 - s) C. So that exchange is
  /// made, and the flux through the node, T = C m a / L (and the wear of
  /// bare rock with C), follows from its active layer. The edge brings
  /// s T; what leaves is s T and what the exchange sent on. A sweep would
  /// get there by a factor near 1 - L / (C m) per sweep, too slowly
  /// where C is much more than L. Where the rock is bare the worn grains
  /// pass on without coming back over the edge, a small difference.
  void selfFed(long i, double* load) {
    const double s = std::min(1.0, self_[i]);
    const double* mobility = &mobility_[i * types_];
    const BedChange made = strata_.exchange(
        i, load, (1.0 - s) * capacity_[i], mobility, limits(i));
    raise(i, made.dz);
    std::vector<double> through(types_);
    carried(i, arrays_.active + i * types_, through.data());
    for (int t = 0; t < types_; ++t) {
      tally_.in[t] += s * through[t];
      load[t] += s * through[t];
    }
  }

  /// The same exchange as a trial that changes nothing (as
  /// Strata::exchange does it); `out` receives what leaves by the sides
  void trial(long i, const double* in, double* out) {
    if (!(fastest_[i] > 0.0)) {
      const double part = fits(i, sum(in, types_));
      for (int t = 0; t < types_; ++t)
        out[t] = part >= 1.0 ? 0.0 : in[t] - in[t] * part;
      hold(i, arrays_.active + i * types_, out, scratch_.back.data());
      return;
    }
    if (!(capacity_[i] > 0.0) && !any(in, types_)) {
      std::copy(in, in + types_, out);
      return;
    }
    const Bed bed{types_, strata_.activeDepth(),
                  arrays_.active + i * types_, arrays_.rock + i * types_};
    Below below(arrays_, i, types_);
    const BedArrays a = scratch_.arrays();
    const Strata::Limits lim = limits(i);
    BedResult result =
        exchangeBed(bed, below, in, capacity_[i], &mobility_[i * types_], a);
    if (result.dz > lim.rise) {
      below.restart();
      result = exchangeBedTo(bed, below, in, lim.rise, &mobility_[i * types_],
                             a);
    }
    std::copy(a.load, a.load + types_, out);
    hold(i, a.active, out, scratch_.back.data());
  }

  /// Sends the load that leaves node i through its sides, by their
  /// shares; with no side open it is spilled
  void send(long i, const double* load) {
    if (!any(load, types_)) return;
    double total = 0.0;
    for (int s = 0; s < kSides; ++s) total += share_[i * kSides + s];
    if (!(total > 0.0)) {
      spills_.emplace_back(i, std::vector<double>(load, load + types_));
      return;
    }
    for (int s = 0; s < kSides; ++s) {
      const double part = share_[i * kSides + s];
      if (!(part > 0.0)) continue;
      const long j = neighbour(i, s);
      double* to = j >= 0 ? &inflow_[j * types_] : tally_.out.data();
      for (int t = 0; t < types_; ++t) to[t] += load[t] * part;
    }
  }

  /// A part with a cycle, or an edge node that feeds itself (step 3)
  void cycle(const std::vector<long>& part) {
    const std::size_t m = part.size();
    const auto at = [&](long node) -> long {
      const auto it = std::lower_bound(part.begin(), part.end(), node);
      return it != part.end() && *it == node ? it - part.begin() : -1;
    };
    // Sides that lead to a node of the part
    std::vector<long> inside(m * kSides, -1);
    for (std::size_t a = 0; a < m; ++a) {
      for (int s = 0; s < kSides; ++s) {
        if (!(speed_[part[a] * kSides + s] > 0.0)) continue;
        const long j = neighbour(part[a], s);
        if (j >= 0) inside[a * kSides + s] = at(j);
      }
    }

    // Sweeps over trials
    std::vector<double> estimate(m * types_, 0.0), in(types_), out(types_);
    // Who sends to whom inside the part, once
    std::vector<std::vector<std::pair<std::size_t, double>>> from(m);
    for (std::size_t b = 0; b < m; ++b) {
      for (int s = 0; s < kSides; ++s) {
        const long a = inside[b * kSides + s];
        if (a >= 0) from[a].emplace_back(b, share_[part[b] * kSides + s]);
      }
    }
    const auto gather = [&](std::size_t a, double* to) {
      const long i = part[a];
      for (int t = 0; t < types_; ++t)
        to[t] = inflow_[i * types_ + t] + self_[i] * estimate[a * types_ + t];
      for (const auto& f : from[a]) {
        for (int t = 0; t < types_; ++t)
          to[t] += f.second * estimate[f.first * types_ + t];
      }
    };
    int sweeps = 0;
    bool converged = false;
    while (sweeps < kMaxSweeps) {
      ++sweeps;
      double change = 0.0;
      for (std::size_t a = 0; a < m; ++a) {
        const long i = part[a];
        gather(a, in.data());
        trial(i, in.data(), out.data());
        double largest = 0.0;
        for (int s = 0; s < kSides; ++s)
          largest = std::max(largest, share_[i * kSides + s]);
        for (int t = 0; t < types_; ++t) {
          change = std::max(change, largest * std::fabs(
                                        out[t] - estimate[a * types_ + t]));
          estimate[a * types_ + t] = out[t];
        }
      }
      if (!(change > kSweepChange)) {
        converged = true;
        break;
      }
    }
    tally_.largest_sweeps = std::max(tally_.largest_sweeps, sweeps);
    if (!converged) ++tally_.unconverged;

    // Exchanges in the order of the part. A node receives from the nodes
    // before it what they sent, from the nodes after it the flux of the
    // last sweep, and over the edge the share of its estimate.
    std::vector<double> given(m * types_, 0.0);  // credited to later nodes
    for (std::size_t a = 0; a < m; ++a) {
      const long i = part[a];
      for (const auto& f : from[a]) {
        if (f.first <= a) continue;  // sent at its exchange, or itself
        for (int t = 0; t < types_; ++t) {
          const double v = f.second * estimate[f.first * types_ + t];
          inflow_[i * types_ + t] += v;
          given[f.first * types_ + t] += v;
        }
      }
      for (int t = 0; t < types_; ++t) {
        const double v = self_[i] * estimate[a * types_ + t];
        inflow_[i * types_ + t] += v;
        tally_.in[t] += v;
      }
      std::copy(&inflow_[i * types_], &inflow_[(i + 1) * types_], in.begin());
      commit(i, in.data());
      std::vector<double> back(types_);
      hold(i, arrays_.active + i * types_, in.data(), back.data());
      if (any(back.data(), types_)) spills_.emplace_back(i, back);
      // What leaves: the fluxes already credited to earlier nodes, then the
      // rest by the shares of the other sides
      double rest = 0.0;
      for (int s = 0; s < kSides; ++s) {
        const long b = inside[a * kSides + s];
        if (b >= 0 && static_cast<std::size_t>(b) < a) continue;
        rest += share_[i * kSides + s];
      }
      std::vector<double> left(types_);
      for (int t = 0; t < types_; ++t) left[t] = in[t] - given[a * types_ + t];
      // A cycle that took more than the node gives up: from its bed
      for (int t = 0; t < types_; ++t) {
        if (left[t] < 0.0) {
          const double taken = takeFrom(i, t, -left[t]);
          tally_.unbalanced += -left[t] - taken;
          left[t] = 0.0;
        }
      }
      if (!any(left.data(), types_)) continue;
      if (!(rest > 0.0)) {
        spills_.emplace_back(i, left);
        continue;
      }
      for (int s = 0; s < kSides; ++s) {
        const long b = inside[a * kSides + s];
        if (b >= 0 && static_cast<std::size_t>(b) < a) continue;
        const double portion = share_[i * kSides + s] / rest;
        if (!(portion > 0.0)) continue;
        const long j = neighbour(i, s);
        double* to = j >= 0 ? &inflow_[j * types_] : tally_.out.data();
        for (int t = 0; t < types_; ++t) to[t] += left[t] * portion;
      }
    }
  }

  /// Takes up to `amount` of type t from the deposits of node i, the
  /// newest layers first. Returns the amount taken.
  double takeFrom(long i, int t, double amount) {
    double taken = 0.0;
    for (int layer = strata_.layers(); layer >= 1 && taken < amount;
         --layer) {
      taken += strata_.remove(i, layer, t, amount - taken);
    }
    top_[i] -= taken;
    return taken;
  }

  /// Rule 4: what found no room fills the wet nodes around, the lowest
  /// first, each up to the sea
  void spill() {
    using Entry = std::pair<double, long>;  // height, node
    std::vector<char> seen(n_, 0);
    std::vector<long> touched;
    for (auto& s : spills_) {
      std::vector<double>& load = s.second;
      double amount = sum(load.data(), types_);
      if (!(amount > 0.0)) continue;
      tally_.spilled += amount;
      std::priority_queue<Entry, std::vector<Entry>, std::greater<Entry>> next;
      for (long i : touched) seen[i] = 0;
      touched.assign(1, s.first);
      seen[s.first] = 1;
      long edge = -1;  // lowest wet edge node reached
      const auto look = [&](long i) {
        for (int side = 0; side < kSides; ++side) {
          const long j = neighbour(i, side);
          if (j < 0 || !wet_[j] || seen[j]) continue;
          seen[j] = 1;
          touched.push_back(j);
          next.emplace(top_[j], j);
        }
      };
      look(s.first);
      while (amount > 0.0 && !next.empty()) {
        const long j = next.top().second;
        next.pop();
        const int jx = static_cast<int>(j % nx_), jy = static_cast<int>(j / nx_);
        if (edge < 0 && (jx == 0 || jy == 0 || jx + 1 == nx_ || jy + 1 == ny_))
          edge = j;
        const double room = sea_ - top_[j];
        if (room > 0.0) {
          const double part = std::min(1.0, room / amount);
          std::vector<double> put(types_);
          for (int t = 0; t < types_; ++t) {
            put[t] = part >= 1.0 ? load[t] : load[t] * part;
            load[t] -= put[t];
          }
          if (part >= 1.0) std::fill(load.begin(), load.end(), 0.0);
          raise(j, strata_.settle(j, put.data()));
          amount = sum(load.data(), types_);
        }
        look(j);
      }
      if (amount > 0.0 && edge >= 0) {
        // The whole connected sea is full: the rest goes to the sea beyond
        for (int t = 0; t < types_; ++t) tally_.out[t] += load[t];
      } else if (amount > 0.0) {
        // ... and has no edge: the rest stays at the node
        tally_.above_sea += amount;
        top_[s.first] += strata_.settle(s.first, load.data());
      }
    }
  }

  Grid& top_;
  Strata& strata_;
  int nx_, ny_;
  long n_;
  int classes_, sources_, types_;
  double sea_;
  Tally& tally_;
  StrataArrays arrays_;
  Scratch scratch_;
  std::vector<char> wet_, inward_;
  std::vector<double> open_;  // opening of the widest side out, 0 to 1
  std::vector<double> q_, fastest_, speed_, capacity_, mobility_, share_,
      self_, inflow_;
  std::vector<std::vector<long>> parts_;
  std::vector<std::pair<long, std::vector<double>>> spills_;
};

/// Everything one sub-step needs that does not change
struct Context {
  const std::vector<WaveCondition>& conditions;
  const RoutingSettings& settings;
  std::vector<DepthTable> tables;
  int classes;
};

/// One sub-step of length dt from the state (top, strata)
bool substep(Grid& top, Strata& strata, double dt, const Context& c,
             Tally& tally, std::string& error) {
  const RoutingSettings& s = c.settings;
  const double dx = s.waves.cellside, sea = s.waves.sea_level;
  Grid ks;
  bedRoughness(strata, s.diameter, s.class_roughness, ks);
  BedGradient toShore;
  if (!shoreGradient(top, c.conditions, s.waves, toShore, error)) return false;
  std::vector<WaveFieldResult> fields(c.conditions.size());
  for (std::size_t k = 0; k < c.conditions.size(); ++k) {
    if (!waveField(top, ks, c.conditions[k], s.waves, toShore, fields[k],
                   error))
      return false;
  }
  if (s.current) {
    CurrentSettings cs;
    cs.cellside = dx;
    cs.sea_level = sea;
    cs.mixing = s.mixing;
    Grid vx, vy;
    if (!longshoreCurrent(top, c.conditions, fields, cs, vx, vy, error))
      return false;
    Router router(top, strata, dt, dx, sea, c.conditions, fields, vx, vy, s,
                  tally);
    router.run();
  }
  const DiffusivityAt k = [&](double, const Grid& h, double* d) {
    waveDiffusivity(c.conditions, c.tables, fields, s.settling, s.porosity,
                    ks, sea, h, c.classes, d);
  };
  DiffusionSettings ds;
  ds.cellside = dx;
  ds.height_tolerance = s.height_tolerance;
  DiffusionReport report;
  if (!diffuse(top, strata, 0.0, dt, k, ds, report, error)) return false;
  tally.diffusion_increments += report.increments;
  return true;
}

/// Mean of |a - b| over the nodes that a or b moved away from `start`
double meanDifference(const Grid& start, const Grid& a, const Grid& b) {
  double total = 0.0;
  long count = 0;
  for (arma::uword i = 0; i < start.n_elem; ++i) {
    if (std::fabs(a[i] - start[i]) > kChanged ||
        std::fabs(b[i] - start[i]) > kChanged) {
      total += std::fabs(a[i] - b[i]);
      ++count;
    }
  }
  return count > 0 ? total / count : 0.0;
}

bool check(const Grid& top, const Strata& strata, double begin, double end,
           const std::vector<WaveCondition>& conditions,
           const RoutingSettings& s, std::string& error) {
  const int classes = strata.classes();
  if (!sameSize(top, strata.nx(), strata.ny()) || !top.is_finite()) {
    error = "the heights do not have the size of the layers, or hold a "
            "value that is not a number";
    return false;
  }
  if (static_cast<int>(s.diameter.size()) != classes ||
      static_cast<int>(s.settling.size()) != classes ||
      static_cast<int>(s.porosity.size()) != classes) {
    error = "the waves need a diameter, a settling speed and a porosity for "
            "each grain class";
    return false;
  }
  for (int k = 0; k < classes; ++k) {
    if (!(s.diameter[k] > 0.0) || !(s.settling[k] > 0.0) ||
        !(s.porosity[k] >= 0.0 && s.porosity[k] < 1.0)) {
      error = "diameters and settling speeds must be above 0 and "
              "porosities in [0, 1)";
      return false;
    }
  }
  if (!(s.waves.cellside > 0.0) || !std::isfinite(s.waves.sea_level) ||
      !(s.height_tolerance > 0.0) || !(s.mixing >= 0.0) ||
      !std::isfinite(begin) || !(end >= begin) || !std::isfinite(end)) {
    error = "the waves need a cell side, a height tolerance above 0, a "
            "mixing of at least 0, a sea level and a step of at least 0";
    return false;
  }
  double total = 0.0;
  for (double l : s.lengths) {
    if (!(l > 0.0) || !std::isfinite(l)) {
      error = "given sub-steps must be above 0";
      return false;
    }
    total += l;
  }
  if (!s.lengths.empty() &&
      !(std::fabs(total - (end - begin)) <= kSliver * (end - begin))) {
    error = "the given sub-steps do not make up the step";
    return false;
  }
  if (strata.layers() < 1 && end > begin && !conditions.empty()) {
    error = "the waves need a layer to lay the grains in";
    return false;
  }
  return true;
}

}  // namespace

bool routeByWaves(Grid& top, Strata& strata, double begin, double end,
                  const std::vector<WaveCondition>& conditions,
                  const RoutingSettings& settings, RoutingReport& report,
                  std::string& error) {
  report = RoutingReport();
  const int types = strata.types();
  report.type_out.assign(types, 0.0);
  report.type_in.assign(types, 0.0);
  if (!check(top, strata, begin, end, conditions, settings, error))
    return false;
  if (end == begin || conditions.empty()) return true;

  const Context context{conditions, settings, depthTables(conditions),
                        strata.classes()};
  Tally tally(types);
  const double span = end - begin;

  if (!settings.lengths.empty()) {
    for (double l : settings.lengths) {
      if (!substep(top, strata, l, context, tally, error)) return false;
      report.lengths.push_back(l);
      ++report.substeps;
    }
  } else {
    double t = begin;
    double dt = span / kFirstPart;
    while (t < end) {
      const double left = end - t;
      // The last sub-step that the limit allows takes what is left, and so
      // does one that the control would make shorter than a sliver
      bool forced = false;
      if (report.substeps + 1 >= kMaxSubsteps) {
        dt = left;
        forced = true;
      } else if (dt <= kSliver * span) {
        dt = kSliver * span;
        forced = true;
      }
      if (dt >= left || left - dt <= kSliver * span) dt = left;

      Grid topA = top, topB = top;
      Strata strataA = strata, strataB = strata;
      Tally tallyA(types), tallyB(types);
      if (!substep(topA, strataA, dt, context, tallyA, error)) return false;
      if (!substep(topB, strataB, 0.5 * dt, context, tallyB, error) ||
          !substep(topB, strataB, 0.5 * dt, context, tallyB, error))
        return false;
      const double difference = meanDifference(top, topA, topB);
      const double tolerance = settings.height_tolerance;
      if (difference <= tolerance || forced) {
        top = std::move(topB);
        strata = std::move(strataB);
        tally.add(tallyB);
        report.lengths.push_back(0.5 * dt);
        report.lengths.push_back(0.5 * dt);
        ++report.substeps;
        report.largest_difference =
            std::max(report.largest_difference, difference);
        if (difference > tolerance) report.limit_reached = true;
        t = dt == left ? end : t + dt;
      } else {
        ++report.rejected;
      }
      const double factor =
          difference > 0.0
              ? std::min(kGrowth, std::max(kShrink, kSafety * std::sqrt(
                                                      tolerance / difference)))
              : kGrowth;
      dt *= factor;
    }
  }

  const double area = settings.waves.cellside * settings.waves.cellside;
  for (int t = 0; t < types; ++t) {
    report.type_out[t] = tally.out[t] * area;
    report.type_in[t] = tally.in[t] * area;
    report.out += report.type_out[t];
    report.in += report.type_in[t];
  }
  report.spilled = tally.spilled * area;
  report.above_sea = tally.above_sea * area;
  report.unbalanced = tally.unbalanced * area;
  report.largest_sweeps = tally.largest_sweeps;
  report.unconverged = tally.unconverged;
  report.diffusion_increments = tally.diffusion_increments;
  return true;
}

}  // namespace stdsa

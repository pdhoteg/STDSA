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
    Sediment layers of all nodes, with an active layer at the top

    Shares in fixed point. The shares of a column are added to and taken from
    many times, and their sum has to stay the thickness of the active layer.
    So every share is a whole multiple of one step, the spacing of 64 bit
    numbers just below the full thickness L. Sums and differences of such
    numbers up to L have no rounding error at all, so no error can build up.
    The step is about 1e-17 m for L = 0.1 m.

    Two invariants hold between calls:
    - a layer above the lowest one with a share has no volumes below the
      active layer;
    - if any layer has volumes below the active layer, the sum of the shares
      is L exactly.
\*---------------------------------------------------------------------------*/

#include "core/strata.h"

#include <algorithm>
#include <cassert>
#include <climits>
#include <cmath>
#include <new>
#include <stdexcept>
#include <utility>

namespace stdsa {

namespace {

// Fractions often come from input in 32 bits, where a sum of a few numbers
// is 1 within about 1e-7 for each of them.
const double kFractionTolerance = 1.0e-6;

// Largest error of the active thickness that is accepted, as a part of L:
// far above the rounding of its sum, 1e-16 for each type, and far below any
// change that matters.
const double kDepthTolerance = 1.0e-12;

// Bounds of L. They only keep all sums and products of thicknesses inside
// the range of 64 bit numbers, 1e-308 to 1e308.
const double kLeastDepth = 1.0e-100;
const double kLargestDepth = 1.0e100;

/// Arrays for the work on one node. They lie on the stack unless there are
/// very many types.
class Scratch {
public:
  explicit Scratch(int types) : types_(types) {
    if (types > kTypes) {
      many_.resize(static_cast<std::size_t>(types) * kArrays);
      data_ = many_.data();
    }
  }
  double* operator[](int i) { return data_ + i * types_; }

  BedArrays arrays() {
    return {(*this)[0], (*this)[1], (*this)[2], (*this)[3], (*this)[4]};
  }

private:
  static const int kTypes = 32;  // 6 classes from 5 sources, and some room
  static const int kArrays = 5;  // as many as BedArrays has
  int types_;
  double few_[kTypes * kArrays];
  double* data_ = few_;
  std::vector<double> many_;
};

/// Sum that carries the rounding error of each addition along
class ExactSum {
public:
  void add(double value) {
    const double next = total_ + value;
    // The part that was lost, from the larger of the two numbers
    if (std::fabs(total_) >= std::fabs(value)) {
      lost_ += (total_ - next) + value;
    } else {
      lost_ += (value - next) + total_;
    }
    total_ = next;
  }
  double value() const { return total_ + lost_; }

private:
  double total_ = 0.0;
  double lost_ = 0.0;
};

bool validVolumes(int n, const double* v) {
  for (int k = 0; k < n; ++k) {
    if (!(v[k] >= 0.0) || !std::isfinite(v[k])) return false;
  }
  return true;
}

} // namespace

/// Gives the volumes below the active layer of one node, layer by layer
class Strata::Walk final : public LayersBelow {
public:
  Walk(const Strata& strata, long node)
    : strata_(strata), place_(strata.places_[node]), node_(node) {}

  const double* next() override {
    if (done_) return nullptr;
    const int from =
      layer_ ? strata_.nextLower(place_, layer_) : place_.filled;
    layer_ = strata_.findFilled(place_, node_, from);
    done_ = layer_ == 0;
    return done_ ? nullptr : strata_.volumeOf(node_, layer_);
  }
  void restart() override { layer_ = 0; done_ = false; }

private:
  const Strata& strata_;
  const Place& place_;
  long node_;
  int layer_ = 0;      // the last layer given
  bool done_ = false;
};

// Small helpers ----------------------------------------------------------

double Strata::sum(const double* v) const {
  double total = 0.0;
  for (int k = 0; k < types_; ++k) total += v[k];
  return total;
}

/// The nearest whole multiple of the share step
double Strata::toStep(double thickness) const {
  return std::rint(thickness / step_) * step_;
}

/// The next layer below `layer` that can hold anything
int Strata::nextLower(const Place& place, int layer) const {
  return layer == place.top ? place.below : layer - 1;
}

/// The next layer with a share above `layer`, or else the newest layer
int Strata::nextWithShare(long node, int layer) const {
  const Place& place = places_[node];
  if (layer == place.below) layer = place.top - 1;
  for (++layer; layer <= place.top; ++layer) {
    if (shareOf(node, layer) > 0.0) return layer;
  }
  return layers();
}

/// The highest layer with volumes below the active layer, from `layer` down
int Strata::findFilled(const Place& place, long node, int layer) const {
  while (layer > 0 && !(sum(volumeOf(node, layer)) > 0.0)) {
    layer = nextLower(place, layer);
  }
  return layer;
}

// Shares of the layers ---------------------------------------------------

/// Adds to the share of the highest layer with a share, or one above it
void Strata::growShare(long node, int layer, double thickness) {
  if (!(thickness > 0.0)) return;
  Place& place = places_[node];
  assert(layer >= place.top);
  shareOf(node, layer) += thickness;
  place.share += thickness;
  if (layer > place.top) {
    place.below = place.top;
    place.top = layer;
  }
  if (place.low == 0) place.low = layer;
}

/// Takes shares away from the top down until their sum is `target`
void Strata::cutShares(long node, double target) {
  Place& place = places_[node];
  double excess = place.share - target;
  if (!(excess > 0.0)) return;
  int layer = place.top;
  while (layer > 0) {
    double& share = shareOf(node, layer);
    if (share > excess) {
      share -= excess;
      break;
    }
    excess -= share;
    share = 0.0;
    layer = layer <= place.low ? 0 : nextLower(place, layer);
  }
  place.share = target;
  if (layer == 0) {
    place = Place{0.0, 0, 0, 0, place.filled};
  } else if (layer != place.top) {
    place.top = layer;
    place.below = layer - 1;
  }
}

/// Changes the sum of the shares at the top. A rising bed adds to the newest
/// layer. A rounding error in a bed that does not rise goes to the highest
/// layer that is there.
void Strata::setShares(long node, double target, bool rises) {
  const Place& place = places_[node];
  if (place.share > target) {
    cutShares(node, target);
  } else {
    const int layer = rises || place.top == 0 ? layers() : place.top;
    growShare(node, layer, target - place.share);
  }
}

/// The lower boundary of the active layer rises: the lowest shares go below
/// it, and the volumes are shared out to their layers. At the same time the
/// share of the newest layer grows until the sum is `target`.
void Strata::moveDown(long node, double target, double thickness,
                      double* volume) {
  Place& place = places_[node];
  const int newest = layers();
  // Shares to take away. If all of them go, the rest of the thickness lies
  // in the newest layer and never was in a share.
  const bool all = thickness >= place.share;
  double left = all ? thickness : toStep(thickness);
  const double kept = all ? 0.0 : place.share - left;
  double rest = thickness;
  int layer = place.low ? place.low : newest;
  while (layer < newest) {
    double& share = shareOf(node, layer);
    if (share >= left) break;  // the last layer that gives
    const double part = std::min(1.0, share / rest);
    double* below = volumeOf(node, layer);
    for (int k = 0; k < types_; ++k) {
      const double moved = volume[k] * part;
      below[k] += moved;
      volume[k] -= moved;
    }
    left -= share;
    rest -= share;
    share = 0.0;
    layer = nextWithShare(node, layer);
  }
  double* below = volumeOf(node, layer);
  for (int k = 0; k < types_; ++k) below[k] += volume[k];
  place.filled = layer;

  if (layer < newest) {
    shareOf(node, layer) -= left;
    shareOf(node, newest) += target - kept;
  } else {
    shareOf(node, newest) = target;  // all older shares are gone
  }
  place.share = target;
  if (place.top < newest && shareOf(node, newest) > 0.0) {
    place.below = place.top;
    place.top = newest;
  }
  place.low =
    shareOf(node, layer) > 0.0 ? layer : nextWithShare(node, layer);
}

/// The lower boundary of the active layer sinks: a layer gives `thickness`
/// to it. Shares above L are taken away at the top.
void Strata::takeShare(long node, int layer, double thickness) {
  Place& place = places_[node];
  const double grown = thickness >= depth_ ? depth_ : toStep(thickness);
  if (!(grown > 0.0)) return;
  if (grown > depth_ - place.share) cutShares(node, depth_ - grown);
  shareOf(node, layer) += grown;
  place.share += grown;
  place.low = layer;
  if (place.top == 0) {
    place.top = layer;
    place.below = layer - 1;
  }
}

/// Fills the active layer from below, up to L or until nothing is left
void Strata::refill(long node) {
  Place& place = places_[node];
  double* active = activeOf(node);
  double missing = depth_ - sum(active);
  while (missing > 0.0) {
    place.filled = findFilled(place, node, place.filled);
    if (place.filled == 0) return;
    double* below = volumeOf(node, place.filled);
    const double thickness = sum(below);
    if (thickness <= missing) {
      for (int k = 0; k < types_; ++k) {
        active[k] += below[k];
        below[k] = 0.0;
      }
      takeShare(node, place.filled,
                std::min(thickness, depth_ - place.share));
      missing -= thickness;
    } else {
      const double part = missing / thickness;
      for (int k = 0; k < types_; ++k) {
        const double moved = below[k] * part;
        active[k] += moved;
        below[k] -= moved;
      }
      takeShare(node, place.filled, depth_ - place.share);
      return;
    }
  }
  // The active layer is full, so the shares have to be L without an error
  const double error = depth_ - place.share;
  if (error > 0.0) {
    if (place.low) {
      shareOf(node, place.low) += error;
      place.share = depth_;
    } else {
      growShare(node, layers(), error);
    }
  }
}

// Set up -----------------------------------------------------------------

bool Strata::make(int nx, int ny, int classes, int sources,
                  double active_depth, Strata& strata, std::string& error) {
  if (nx < 1 || ny < 1) {
    error = "the grid needs at least one node in each direction";
    return false;
  }
  if (classes < 1 || sources < 1) {
    error = "at least one grain class and one source are needed";
    return false;
  }
  if (!std::isfinite(active_depth) || !(active_depth > 0.0)) {
    error = "the thickness of the active layer must be above 0";
    return false;
  }
  if (active_depth < kLeastDepth || active_depth > kLargestDepth) {
    error = "the thickness of the active layer is out of range";
    return false;
  }
  const long long types = static_cast<long long>(classes) * sources;
  const long long nodes = static_cast<long long>(nx) * ny;
  // `moveColumns` numbers the nodes with int
  if (types > INT_MAX || nodes > INT_MAX ||
      types > LLONG_MAX / static_cast<long long>(sizeof(double)) / nodes) {
    error = "the grid has too many nodes or grain types";
    return false;
  }
  try {
    Strata made;
    made.nx_ = nx;
    made.ny_ = ny;
    made.classes_ = classes;
    made.sources_ = sources;
    made.types_ = static_cast<int>(types);
    made.depth_ = active_depth;
    // Distance from L down to the next number, or half of the distance if L
    // is a power of 2
    made.step_ = active_depth - std::nextafter(active_depth, 0.0);
    const std::size_t values = static_cast<std::size_t>(nodes * types);
    made.rock_ = ZeroedVector(values);
    std::fill(made.rock_.begin(), made.rock_.end(), 1.0 / made.types_);
    made.rockLost_ = ZeroedVector(nodes);
    made.active_ = ZeroedVector(values);
    made.places_.resize(nodes);
    strata = std::move(made);
  } catch (const std::bad_alloc&) {
    error = "not enough memory for the sediment columns";
    return false;
  } catch (const std::length_error&) {
    error = "not enough memory for the sediment columns";
    return false;
  }
  return true;
}

bool Strata::setRock(long node, const double* fractions, std::string& error) {
  assert(validNode(node));
  if (!validVolumes(types_, fractions)) {
    error = "a fraction of the rock is negative or not a number";
    return false;
  }
  const double total = sum(fractions);
  if (std::fabs(total - 1.0) > kFractionTolerance) {
    error = "the fractions of the rock do not sum to 1";
    return false;
  }
  double* rock = &rock_[node * types_];
  for (int k = 0; k < types_; ++k) rock[k] = fractions[k] / total;
  return true;
}

const double* Strata::rock(long node) const {
  assert(validNode(node));
  return &rock_[node * types_];
}

double Strata::rockLost(long node) const {
  assert(validNode(node));
  return rockLost_[node];
}

void Strata::beginLayer() {
  Layer layer{ZeroedVector(active_.size()), ZeroedVector(rockLost_.size())};
  layers_.push_back(std::move(layer));
}

// Reading ----------------------------------------------------------------

double Strata::thickness(long node, int layer) const {
  assert(validNode(node) && layer >= 0 && layer <= layers());
  if (layer == 0 || layer > places_[node].top) return 0.0;
  return sum(volumeOf(node, layer)) + shareOf(node, layer);
}

void Strata::volumes(long node, int layer, double* out) const {
  assert(validNode(node) && layer >= 0 && layer <= layers());
  std::fill(out, out + types_, 0.0);
  if (layer == 0 || layer > places_[node].top) return;
  const double* active = activeOf(node);
  const double* below = volumeOf(node, layer);
  const double height = sum(active);
  const double part = height > 0.0 ? shareOf(node, layer) / height : 0.0;
  for (int k = 0; k < types_; ++k) out[k] = below[k] + active[k] * part;
}

double Strata::deposits(long node) const {
  assert(validNode(node));
  double total = sum(activeOf(node));
  const Place& place = places_[node];
  int layer = findFilled(place, node, place.filled);
  while (layer > 0) {
    total += sum(volumeOf(node, layer));
    layer = nextLower(place, layer);
  }
  return total;
}

double Strata::cover(long node) const {
  assert(validNode(node));
  return std::min(1.0, sum(activeOf(node)) / depth_);
}

void Strata::surface(long node, double* fractions) const {
  assert(validNode(node));
  const double* active = activeOf(node);
  const double* rock = &rock_[node * types_];
  const double height = sum(active);
  const double cover = std::min(1.0, height / depth_);
  for (int k = 0; k < types_; ++k) {
    const double grains = height > 0.0 ? active[k] / height : 0.0;
    fractions[k] = grains * cover + rock[k] * (1.0 - cover);
  }
}

double Strata::coverFractions(long node, double* fractions) const {
  assert(validNode(node));
  const double* active = activeOf(node);
  const double height = sum(active);
  for (int k = 0; k < types_; ++k) {
    fractions[k] = height > 0.0 ? active[k] / height : 0.0;
  }
  return std::min(1.0, height / depth_);
}

bool Strata::holds(long node, double thickness) const {
  assert(validNode(node));
  double total = sum(activeOf(node));
  const Place& place = places_[node];
  int layer = place.filled;
  while (layer > 0 && total < thickness) {
    total += sum(volumeOf(node, layer));
    layer = nextLower(place, layer);
  }
  return total >= thickness;
}

// Exchange ---------------------------------------------------------------

/// Writes the result of an exchange into the column
void Strata::commit(long node, const BedResult& result,
                    const BedArrays& arrays, double* load) {
  double* active = activeOf(node);
  for (int k = 0; k < types_; ++k) {
    active[k] = arrays.active[k];
    load[k] = arrays.load[k];
  }
  rockLost_[node] += result.rock;
  if (result.down > 0.0) {
    moveDown(node, depth_, result.down, arrays.down);
    return;
  }
  Place& place = places_[node];
  for (int i = 0; i < result.layers; ++i) {
    place.filled = findFilled(place, node, place.filled);
    double* below = volumeOf(node, place.filled);
    takeShare(node, place.filled, sum(below));
    std::fill(below, below + types_, 0.0);
  }
  if (result.part > 0.0) {
    place.filled = findFilled(place, node, place.filled);
    double* below = volumeOf(node, place.filled);
    takeShare(node, place.filled, result.part * sum(below));
    for (int k = 0; k < types_; ++k) below[k] -= result.part * below[k];
  }
  const double target =
    result.full ? depth_ : std::min(depth_, toStep(sum(arrays.active)));
  // The deposits can grow while the bed falls, if rock is lost under them
  setShares(node, target, result.dz + result.rock > 0.0);
}

BedChange Strata::exchange(long node, double* load, double capacity,
                           const double* mobility, const Limits& limits) {
  assert(validNode(node) && layers() > 0);
  assert(validVolumes(types_, load) && validVolumes(types_, mobility));
  assert(limits.rise >= 0.0 && limits.fall >= 0.0);
  assert(std::isfinite(limits.rockSpeed));
  if (!(capacity > 0.0) && !(sum(load) > 0.0)) return {0.0, 0.0};
  Scratch scratch(types_);
  const BedArrays arrays = scratch.arrays();
  const Bed bed{types_, depth_, activeOf(node),
                limits.rock ? &rock_[node * types_] : nullptr,
                limits.rockSpeed};
  // Down to the highest layer that holds volumes, so that the walks of
  // this and later exchanges do not search through the same empty layers
  Place& place = places_[node];
  place.filled = findFilled(place, node, place.filled);
  Walk walk(*this, node);
  BedResult result =
    exchangeBed(bed, walk, load, capacity, mobility, arrays);
  if (result.dz > limits.rise || result.dz < -limits.fall) {
    const double dz = result.dz > 0.0 ? limits.rise : -limits.fall;
    walk.restart();
    result = exchangeBedTo(bed, walk, load, dz, mobility, arrays);
  }
  commit(node, result, arrays, load);
  return {result.dz, result.rock};
}

BedChange Strata::exchangeTo(long node, double* load, double dz,
                             const double* mobility, bool rock) {
  assert(validNode(node) && layers() > 0);
  assert(validVolumes(types_, load) && validVolumes(types_, mobility));
  if (dz == 0.0 && !(sum(load) > 0.0)) return {0.0, 0.0};
  Scratch scratch(types_);
  const BedArrays arrays = scratch.arrays();
  const Bed bed{types_, depth_, activeOf(node),
                rock ? &rock_[node * types_] : nullptr};
  // Down to the highest layer that holds volumes, so that the walks of
  // this and later exchanges do not search through the same empty layers
  Place& place = places_[node];
  place.filled = findFilled(place, node, place.filled);
  Walk walk(*this, node);
  const BedResult result =
    exchangeBedTo(bed, walk, load, dz, mobility, arrays);
  commit(node, result, arrays, load);
  return {result.dz, result.rock};
}

double Strata::settle(long node, const double* load) {
  assert(validNode(node) && layers() > 0);
  assert(validVolumes(types_, load));
  const double amount = sum(load);
  if (!(amount > 0.0)) return 0.0;
  Scratch scratch(types_);
  double* rest = scratch[0];
  double* step = scratch[1];
  double* down = scratch[2];
  std::copy(load, load + types_, rest);
  double* active = activeOf(node);
  double left = amount;

  // A thin active layer is filled first
  const double room = depth_ - sum(active);
  if (room > 0.0) {
    const double part = std::min(1.0, room / amount);
    for (int k = 0; k < types_; ++k) {
      const double moved = rest[k] * part;
      active[k] += moved;
      rest[k] -= moved;
    }
    if (part >= 1.0) {
      setShares(node, std::min(depth_, toStep(sum(active))), true);
      return amount;
    }
    setShares(node, depth_, true);
    left = amount - room;
  }

  // Then the mixture that goes below changes with time. Each layer has to
  // get what went below while the boundary was in it, so the load is split
  // where the boundary passes from one layer to the next.
  while (left > 0.0) {
    const int low = places_[node].low;
    const double share = shareOf(node, low);
    const bool last = low == layers() || share >= left;
    const double thickness = last ? left : share;
    const double part = last ? 1.0 : thickness / left;
    for (int k = 0; k < types_; ++k) {
      step[k] = rest[k] * part;
      rest[k] -= step[k];
    }
    settleOnFull(types_, depth_, active, step, thickness, down);
    moveDown(node, depth_, thickness, down);
    if (last) break;
    left -= thickness;
  }
  return amount;
}

BedChange Strata::cut(long node, double thickness, bool rock, double* load) {
  assert(validNode(node) && thickness >= 0.0 && std::isfinite(thickness));
  if (!(thickness > 0.0)) return {0.0, 0.0};
  Place& place = places_[node];
  double* active = activeOf(node);
  const double height = sum(active);
  BedChange change{-thickness, 0.0};
  if (thickness < height) {
    const double part = thickness / height;
    for (int k = 0; k < types_; ++k) {
      const double taken = active[k] * part;
      load[k] += taken;
      active[k] -= taken;
    }
    cutShares(node, toStep(height - thickness));
  } else {
    for (int k = 0; k < types_; ++k) {
      load[k] += active[k];
      active[k] = 0.0;
    }
    cutShares(node, 0.0);
    double left = thickness - height;
    while (left > 0.0) {
      place.filled = findFilled(place, node, place.filled);
      if (place.filled == 0) break;
      double* below = volumeOf(node, place.filled);
      const double there = sum(below);
      if (there <= left) {
        for (int k = 0; k < types_; ++k) {
          load[k] += below[k];
          below[k] = 0.0;
        }
        left -= there;
      } else {
        const double part = left / there;
        for (int k = 0; k < types_; ++k) {
          const double taken = below[k] * part;
          load[k] += taken;
          below[k] -= taken;
        }
        left = 0.0;
      }
    }
    if (left > 0.0) {
      if (rock) {
        const double* fractions = &rock_[node * types_];
        for (int k = 0; k < types_; ++k) load[k] += fractions[k] * left;
        rockLost_[node] += left;
        change.rock = left;
      } else {
        change.dz = left - thickness;
      }
    }
  }
  refill(node);
  return change;
}

// Changes inside the column ----------------------------------------------

double Strata::remove(long node, int layer, int type, double amount) {
  assert(validNode(node) && validLayer(layer));
  assert(type >= 0 && type < types_ && amount >= 0.0);
  Place& place = places_[node];
  if (layer > place.top) return 0.0;
  double* active = activeOf(node);
  double& below = volumeOf(node, layer)[type];
  double& share = shareOf(node, layer);
  const double height = sum(active);
  const double mixed =
    height > 0.0 ? std::min(active[type], active[type] * (share / height))
                 : 0.0;
  const double there = below + mixed;
  if (!(there > 0.0) || !(amount > 0.0)) return 0.0;
  const bool all = amount >= there;
  const double fromBelow = all ? below : below * (amount / there);
  const double fromMixed = all ? mixed : mixed * (amount / there);
  below -= fromBelow;
  if (fromMixed > 0.0) {
    active[type] -= fromMixed;
    // The share is set from the thickness that is left, so that rounding
    // errors of many calls do not add up
    const double target = std::min(place.share, toStep(sum(active)));
    const double lost = std::min(share, place.share - target);
    share -= lost;
    place.share -= lost;
    if (!(share > 0.0)) {
      if (layer == place.low && layer == place.top) {
        place = Place{0.0, 0, 0, 0, place.filled};
      } else if (layer == place.low) {
        place.low = nextWithShare(node, layer);
      } else if (layer == place.top) {
        int top = nextLower(place, layer);
        while (!(shareOf(node, top) > 0.0)) --top;
        place.top = top;
        place.below = top - 1;
      }
    }
    refill(node);
  }
  return all ? there : amount;
}

double Strata::convert(long node, int layer, int from, int to,
                       double amount) {
  assert(validNode(node) && validLayer(layer));
  assert(from >= 0 && from < types_ && to >= 0 && to < types_);
  assert(amount >= 0.0);
  if (layer > places_[node].top) return 0.0;
  double* active = activeOf(node);
  double* below = volumeOf(node, layer);
  const double height = sum(active);
  const double mixed =
    height > 0.0 ? std::min(active[from],
                            active[from] * (shareOf(node, layer) / height))
                 : 0.0;
  const double there = below[from] + mixed;
  if (!(there > 0.0) || !(amount > 0.0)) return 0.0;
  const bool all = amount >= there;
  if (from != to) {
    const double fromBelow = all ? below[from] : below[from] * (amount / there);
    const double fromMixed = all ? mixed : mixed * (amount / there);
    below[from] -= fromBelow;
    below[to] += fromBelow;
    active[from] -= fromMixed;
    active[to] += fromMixed;
  }
  return all ? there : amount;
}

void Strata::stretch(long node, const double* factor) {
  assert(validNode(node) && validVolumes(layers(), factor));
  Place& place = places_[node];
  const bool same = std::all_of(factor, factor + layers(),
                                [](double f) { return f == 1.0; });
  if (place.top == 0 || same) return;
  double* active = activeOf(node);
  const double height = sum(active);

  // From the top down. What does not fit into the active layer goes below
  // it, in the layer in which it lies.
  double kept = 0.0;     // thickness that stays in the active layer
  double shares = 0.0;   // the same as shares, whole steps
  int top = 0;
  int low = 0;
  int filled = place.filled;
  int layer = place.top;
  // Below the lowest share a layer only scales its volumes
  const int lowest = place.low;
  while (layer > 0 && layer >= lowest) {
    const double f = factor[layer - 1];
    double* below = volumeOf(node, layer);
    double& share = shareOf(node, layer);
    if (f != 1.0) {
      for (int k = 0; k < types_; ++k) below[k] *= f;
    }
    if (share > 0.0) {
      const double wanted = share * f;
      const double room = depth_ - shares;
      if (wanted > room) {
        const double part = (wanted - room) / height;
        for (int k = 0; k < types_; ++k) below[k] += active[k] * part;
        kept += room;
        share = room;
        filled = std::max(filled, layer);
      } else {
        kept += wanted;
        share = toStep(wanted);
      }
      shares += share;
      if (share > 0.0) {
        if (top == 0) top = layer;
        low = layer;
      }
    }
    layer = nextLower(place, layer);
  }
  for (; layer > 0; --layer) {
    const double f = factor[layer - 1];
    if (f == 1.0) continue;
    double* below = volumeOf(node, layer);
    for (int k = 0; k < types_; ++k) below[k] *= f;
  }
  for (int k = 0; k < types_; ++k) active[k] *= kept / height;
  if (top != place.top) {
    place.top = top;
    place.below = top > 0 ? top - 1 : 0;
  }
  place.low = low;
  place.share = shares;
  place.filled = filled;
  refill(node);
}

void Strata::layDown(long node, const double* volume) {
  assert(validNode(node) && layers() > 0);
  assert(validVolumes(types_, volume));
  const double amount = sum(volume);
  if (!(amount > 0.0)) return;
  Scratch scratch(types_);
  double* down = scratch[0];
  double* active = activeOf(node);
  const double height = sum(active);

  if (amount < depth_) {
    const double excess = height + amount - depth_;
    const double part =
      excess > 0.0 ? std::min(1.0, excess / height) : 0.0;
    for (int k = 0; k < types_; ++k) {
      down[k] = active[k] * part;
      active[k] = (active[k] - down[k]) + volume[k];
    }
    if (part > 0.0) {
      moveDown(node, depth_, excess, down);
    } else {
      setShares(node, std::min(depth_, toStep(sum(active))), true);
    }
    return;
  }

  // The new deposit fills the whole active layer
  const double part = depth_ / amount;
  std::copy(active, active + types_, down);
  if (height > 0.0) {
    moveDown(node, depth_, places_[node].share, down);
  } else {
    setShares(node, depth_, true);
  }
  double* below = volumeOf(node, layers());
  for (int k = 0; k < types_; ++k) {
    active[k] = volume[k] * part;
    below[k] += volume[k] - active[k];
  }
  places_[node].filled = layers();
}

void Strata::moveColumns(const std::vector<int>& source) {
  const long count = nodes();
  assert(static_cast<long>(source.size()) == count);
  for (int from : source) {
    assert(validNode(from));
    (void)from;
  }
  // Each array is copied into a spare one, which then takes its place
  const auto move = [&](ZeroedVector& values, ZeroedVector& spare, int n) {
    for (long i = 0; i < count; ++i) {
      const double* from = &values[static_cast<long>(source[i]) * n];
      std::copy(from, from + n, &spare[i * n]);
    }
    values.swap(spare);
  };
  ZeroedVector spareVolume(active_.size());
  ZeroedVector spareShare(rockLost_.size());
  move(rock_, spareVolume, types_);
  move(active_, spareVolume, types_);
  move(rockLost_, spareShare, 1);
  int highest = 0;
  for (const Place& place : places_) highest = std::max(highest, place.top);
  for (int layer = 0; layer < highest; ++layer) {  // all above are empty
    move(layers_[layer].volume, spareVolume, types_);
    move(layers_[layer].share, spareShare, 1);
  }
  std::vector<Place> places(count);
  for (long i = 0; i < count; ++i) places[i] = places_[source[i]];
  places_.swap(places);
}

// Totals and storage -----------------------------------------------------

std::vector<double> Strata::totals() const {
  std::vector<ExactSum> sums(types_);
  const long count = nodes();
  int highest = 0;
  for (long node = 0; node < count; ++node) {
    const double* active = activeOf(node);
    for (int k = 0; k < types_; ++k) sums[k].add(active[k]);
    highest = std::max(highest, places_[node].filled);
  }
  for (int layer = 1; layer <= highest; ++layer) {
    for (long node = 0; node < count; ++node) {
      if (layer > places_[node].filled) continue;
      const double* below = volumeOf(node, layer);
      for (int k = 0; k < types_; ++k) sums[k].add(below[k]);
    }
  }
  std::vector<double> totals(types_);
  for (int k = 0; k < types_; ++k) totals[k] = sums[k].value();
  return totals;
}

void Strata::visit(
  const std::function<void(const void*, size_t)>& out) const {
  const auto give = [&](const ZeroedVector& values) {
    out(values.data(), values.size() * sizeof(double));
  };
  give(rock_);
  give(rockLost_);
  give(active_);
  for (const Layer& layer : layers_) {
    give(layer.volume);
    give(layer.share);
  }
}

bool Strata::restore(int layers,
                     const std::function<bool(void*, size_t)>& in,
                     std::string& error) {
  if (layers < 0) {
    error = "the number of layers is negative";
    return false;
  }
  const auto take = [&](ZeroedVector& values, const char* name) {
    if (in(values.data(), values.size() * sizeof(double))) return true;
    error = std::string("the stored data end before or in the ") + name;
    return false;
  };
  try {
    Strata read;
    if (!make(nx_, ny_, classes_, sources_, depth_, read, error)) {
      return false;
    }
    if (!take(read.rock_, "fractions of the rock")) return false;
    if (!take(read.rockLost_, "lost thickness of rock")) return false;
    if (!take(read.active_, "volumes of the active layer")) return false;
    for (int layer = 0; layer < layers; ++layer) {
      read.beginLayer();
      if (!take(read.layers_.back().volume, "volumes of the layers") ||
          !take(read.layers_.back().share, "shares of the layers")) {
        return false;
      }
    }
    const long count = nodes();
    for (long node = 0; node < count; ++node) {
      if (!read.checkNode(node, error)) {
        error = "node " + std::to_string(node) + ": " + error;
        return false;
      }
      read.locate(node);
    }
    *this = std::move(read);
  } catch (const std::bad_alloc&) {
    error = "not enough memory for the stored layers";
    return false;
  }
  return true;
}

/// Checks the stored values of one node and how they fit together
bool Strata::checkNode(long node, std::string& error) const {
  const double* rock = &rock_[node * types_];
  const double* active = activeOf(node);
  if (!validVolumes(types_, rock)) {
    error = "a fraction of the rock is negative or not a number";
    return false;
  }
  if (std::fabs(sum(rock) - 1.0) > kFractionTolerance) {
    error = "the fractions of the rock do not sum to 1";
    return false;
  }
  if (!validVolumes(1, &rockLost_[node])) {
    error = "the lost thickness of rock is negative or not a number";
    return false;
  }
  if (!validVolumes(types_, active)) {
    error = "a volume in the active layer is negative or not a number";
    return false;
  }
  double shares = 0.0;
  bool filled = false;  // some layer has volumes below the active layer
  for (int layer = 1; layer <= layers(); ++layer) {
    const std::string name = "layer " + std::to_string(layer);
    const double* below = volumeOf(node, layer);
    const double share = shareOf(node, layer);
    if (!validVolumes(types_, below)) {
      error = name + ": a volume is negative or not a number";
      return false;
    }
    if (!validVolumes(1, &share) || share > depth_ ||
        toStep(share) != share) {
      error = name + ": the share of the active layer is not valid";
      return false;
    }
    if (sum(below) > 0.0) {
      if (shares > 0.0) {
        error = name + ": it has volumes below the active layer, but the "
                       "active layer reaches deeper";
        return false;
      }
      filled = true;
    }
    shares += share;
    if (shares > depth_) break;
  }
  if (std::fabs(shares - sum(active)) > kDepthTolerance * depth_ ||
      (filled && std::fabs(shares - depth_) > kDepthTolerance * depth_)) {
    error = "the shares of the layers do not fit the active layer";
    return false;
  }
  return true;
}

/// Finds the place of the active layer from the arrays
void Strata::locate(long node) {
  Place place;
  for (int layer = 1; layer <= layers(); ++layer) {
    const double share = shareOf(node, layer);
    if (sum(volumeOf(node, layer)) > 0.0) place.filled = layer;
    if (share > 0.0) {
      place.share += share;
      place.top = layer;
      if (place.low == 0) place.low = layer;
    }
  }
  place.below = place.top > 0 ? place.top - 1 : 0;
  places_[node] = place;
}

} // namespace stdsa

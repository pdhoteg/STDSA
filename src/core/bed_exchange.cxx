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
    Exchange of grains between the flow and the bed at one node

    Symbols in the comments: L full thickness of the active layer, G[k] all
    grains of type k that take part (active layer, load, taken from below),
    c[k] = capacity * mobility[k], N thickness that goes to the layers below.

    Two equations are solved by Newton's method. Both have the form

        s(x) = sum G[k] / (p[k] + q[k] x) = t,     p, q >= 0

    1/s is a harmonic sum of straight lines, so it rises and is concave.
    Newton's method for 1/s = 1/t from below the root therefore comes nearer
    from one side only. If the last step was a part r of p/q + x, the error
    that is left is below r * r of it.
\*---------------------------------------------------------------------------*/

#include "core/bed_exchange.h"
#include "core/detmath.h"

#include <algorithm>
#include <cassert>
#include <cmath>
#include <limits>

namespace stdsa {

namespace {

const double kInfinity = std::numeric_limits<double>::infinity();

// A Newton step below this part of the value is the last one: the error
// left is its square, 1e-16, the rounding of 64 bits.
const double kLastStep = 1.0e-8;

// The same with bare rock, where the bound of the error is not proved. The
// step is as small as the error that is allowed for the capacity, 1e-12. The
// error left is far below that, again near the square of the step.
const double kRockStep = 1.0e-12;

// Bound of the loops. Newton's method needs about 5 steps and halving an
// interval in 64 bits about 60, so this is only a guard against a dead loop.
const int kMaxSteps = 200;

double sum(int n, const double* v) {
  double total = 0.0;
  for (int k = 0; k < n; ++k) total += v[k];
  return total;
}

/// c = capacity * mobility. A type that cannot move has 0 even if the
/// capacity is infinite.
void setCarry(int n, double capacity, const double* mobility, double* c) {
  for (int k = 0; k < n; ++k) {
    c[k] = mobility[k] > 0.0 ? capacity * mobility[k] : 0.0;
  }
}

/// Thickness N that goes down when the bed rises:
/// sum G / (L + N + c) = 1, with sum G / (L + c) > 1
double solveDown(int n, double depth, const double* gross, const double* c) {
  // Start below the root: 1/x is convex, so with the mean carry
  // m = sum G c / sum G it holds that sum G / (L + N + c) >= sum G /
  // (L + N + m), which is 1 at N = sum G - L - m. With equal carries
  // this is the root itself.
  double total = 0.0;
  double carried = 0.0;
  for (int k = 0; k < n; ++k) {
    total += gross[k];
    carried += gross[k] * c[k];
  }
  double down = std::max(0.0, total - depth - carried / total);
  for (int i = 0; i < kMaxSteps; ++i) {
    double s = 0.0;
    double slope = 0.0;
    for (int k = 0; k < n; ++k) {
      if (gross[k] == 0.0) continue;  // adds nothing
      const double d = depth + down + c[k];
      const double part = gross[k] / d;
      s += part;
      slope += part / d;
    }
    const double step = s * (s - 1.0) / slope;
    if (!(step > 0.0)) break;  // at the root, to rounding
    down += step;
    if (step <= kLastStep * (depth + down)) break;
  }
  return down;
}

/// Capacity C with sum G / (p + C m) = t over the types that can move.
/// The sum of these G is above t * p, and t is above 0.
double solveCapacity(int n, double p, double t, const double* gross,
                     const double* mobility) {
  double most = 0.0;
  double moving = 0.0;
  for (int k = 0; k < n; ++k) {
    if (mobility[k] > 0.0) {
      moving += gross[k];
      if (gross[k] > 0.0) most = std::max(most, mobility[k]);
    }
  }
  if (!(most > 0.0)) return 0.0;
  // With the largest mobility for all types the capacity is too low
  double capacity = std::max(0.0, (moving / t - p) / most);
  for (int i = 0; i < kMaxSteps; ++i) {
    double s = 0.0;
    double slope = 0.0;
    for (int k = 0; k < n; ++k) {
      if (!(mobility[k] > 0.0)) continue;
      const double d = p + capacity * mobility[k];
      const double part = gross[k] / d;
      s += part;
      slope += part * (mobility[k] / d);
    }
    const double step = s * (s / t - 1.0) / slope;
    if (!(step > 0.0)) break;
    capacity += step;
    if (step <= kLastStep * capacity) break;
  }
  return capacity;
}

/// Capacity C at which a bed with bare rock ends at the height `rest` above
/// the old rock surface:
///   H'(C) - C rockSpeed (1 - H'(C) / L) = rest,  H' = sum G L / (L + C m)
/// The left side falls with C. It is neither convex nor concave, so Newton's
/// method is kept inside an interval that holds the root. `most` is the
/// largest of the mobilities and of a speed given for the rock.
double solveBareRock(int n, double depth, double rest, double rockSpeed,
                     double most, const double* gross,
                     const double* mobility) {
  // All that leaves is C times a mean mobility, which is at most `most`
  double low = std::max(0.0, (sum(n, gross) - rest) / most);
  double high = kInfinity;
  double capacity = low;
  for (int i = 0; i < kMaxSteps; ++i) {
    double left = 0.0;   // H'
    double fall = 0.0;   // -dH'/dC
    for (int k = 0; k < n; ++k) {
      const double d = depth + capacity * mobility[k];
      const double part = gross[k] * (depth / d);
      left += part;
      fall += part * (mobility[k] / d);
    }
    const double bare = std::max(0.0, 1.0 - left / depth);
    const double value = left - capacity * rockSpeed * bare - rest;
    // No rock is bare as long as H' is above L
    const double slope =
      bare > 0.0
        ? fall * (1.0 + capacity * rockSpeed / depth) + rockSpeed * bare
        : fall;
    // The rounding error of `value`; below it the sign means nothing
    const double noise = std::numeric_limits<double>::epsilon() *
      (left + std::fabs(rest) + capacity * rockSpeed);
    if (std::fabs(value) <= noise) break;
    if (value > 0.0) low = capacity; else high = capacity;
    double next = capacity + value / slope;
    if (!(next >= low && next <= high)) {
      // Outside the interval: halve it, or double the value if it is open
      next = high < kInfinity ? low + (high - low) / 2.0
                              : 2.0 * capacity + depth / most;
    }
    const double step = std::fabs(next - capacity);
    capacity = next;
    if (step <= kRockStep * capacity) break;
  }
  return capacity;
}

/// Shares out G when the bed rises. The largest of the three parts is the
/// difference, so their sum is G to rounding and none is negative.
void splitRising(int n, double depth, double down, const BedArrays& out) {
  for (int k = 0; k < n; ++k) {
    const double g = out.gross[k];
    if (g == 0.0) {  // the same zeros as below, without the division
      out.active[k] = out.down[k] = out.load[k] = 0.0;
      continue;
    }
    const double c = out.carry[k];
    const double part = g / (depth + down + c);
    double stays = part * depth;
    double sinks = part * down;
    double leaves;
    if (c >= depth && c >= down) {
      leaves = (g - stays) - sinks;
    } else {
      leaves = part * c;
      if (down >= depth) {
        sinks = (g - stays) - leaves;
      } else {
        stays = (g - sinks) - leaves;
      }
    }
    out.active[k] = stays;
    out.down[k] = sinks;
    out.load[k] = leaves;
  }
}

/// Shares out G when nothing goes down. Returns the new active thickness.
double splitFalling(int n, double depth, const BedArrays& out) {
  double thickness = 0.0;
  for (int k = 0; k < n; ++k) {
    const double g = out.gross[k];
    out.down[k] = 0.0;
    if (g == 0.0) {  // the same zeros as below, without the division
      out.active[k] = out.load[k] = 0.0;
      continue;
    }
    const double c = out.carry[k];
    const double part = g / (depth + c);
    if (c > depth) {
      out.active[k] = part * depth;
      out.load[k] = g - out.active[k];
    } else {
      out.load[k] = part * c;
      out.active[k] = g - out.load[k];
    }
    thickness += out.active[k];
  }
  return thickness;
}

/// Speed at which the bare rock wears, relative to the capacity
double speedOfRock(const Bed& bed, const double* mobility) {
  if (!bed.rock) return 0.0;
  return bed.rockSpeed >= 0.0
           ? bed.rockSpeed
           : rockMobility(bed.types, bed.rock, mobility);
}

void addRock(const Bed& bed, double thickness, const BedArrays& out) {
  for (int k = 0; k < bed.types; ++k) {
    out.load[k] += bed.rock[k] * thickness;
  }
}

/// The exchange for the values of out.carry. Bare rock wears with the given
/// capacity.
BedResult exchangeWithCarry(const Bed& bed, LayersBelow& below,
                            const double* load, double capacity,
                            const double* mobility, const BedArrays& out) {
  const int n = bed.types;
  const double depth = bed.depth;
  BedResult result;

  // Thickness of the active layer if nothing crosses its lower boundary
  double thickness = 0.0;
  for (int k = 0; k < n; ++k) {
    out.gross[k] = bed.active[k] + load[k];
    if (out.gross[k] != 0.0)  // a type that is not there adds nothing
      thickness += out.gross[k] * (depth / (depth + out.carry[k]));
  }

  if (thickness > depth) {
    result.full = true;
    result.down = solveDown(n, depth, out.gross, out.carry);
    splitRising(n, depth, result.down, out);
  } else {
    // Part of each type that would stay in the active layer
    double* weight = out.down;  // free until the parts are shared out
    for (int k = 0; k < n; ++k) weight[k] = depth / (depth + out.carry[k]);
    while (thickness < depth) {
      const double* layer = below.next();
      if (!layer) break;
      double stays = 0.0;  // what would stay of the whole layer
      for (int k = 0; k < n; ++k) stays += layer[k] * weight[k];
      const double room = depth - thickness;
      if (stays <= room) {
        for (int k = 0; k < n; ++k) out.gross[k] += layer[k];
        thickness += stays;
        ++result.layers;
      } else {
        result.part = room / stays;
        for (int k = 0; k < n; ++k) out.gross[k] += result.part * layer[k];
        thickness = depth;
      }
    }
    result.full = thickness >= depth;
    splitFalling(n, depth, out);
    if (!result.full && bed.rock) {
      result.rock = capacity * speedOfRock(bed, mobility) *
                    (1.0 - thickness / depth);
      addRock(bed, result.rock, out);
    }
  }
  for (int k = 0; k < n; ++k) result.dz += load[k] - out.load[k];
  return result;
}

/// 1 - exp(-x) for x > 0, to full precision also for small x. Below 1/8
/// the Taylor series x - x^2/2! + x^3/3! - ... is cut after x^13/13!: the
/// next term is below 2e-16 of the value (8^-13 / 14!), less than the
/// rounding of 64 bits, and the polynomial needs no call of the library.
double decayed(double x) {
  if (x >= 0.125) return -dm::expm1(-x);
  // 1/n! for n = 13 down to 2, in alternating sign
  static const double c[] = {-1.0 / 6227020800.0, 1.0 / 479001600.0,
    -1.0 / 39916800.0, 1.0 / 3628800.0, -1.0 / 362880.0, 1.0 / 40320.0,
    -1.0 / 5040.0, 1.0 / 720.0, -1.0 / 120.0, 1.0 / 24.0, -1.0 / 6.0, 0.5};
  double p = c[0];
  for (int i = 1; i < 12; ++i) p = p * x + c[i];
  return x - (x * x) * p;  // x - x^2 (1/2 - x/6 + ...)
}

} // namespace

double rockMobility(int types, const double* rock, const double* mobility) {
  double slowness = 0.0;
  for (int k = 0; k < types; ++k) {
    if (!(rock[k] > 0.0)) continue;
    if (!(mobility[k] > 0.0)) return 0.0;
    slowness += rock[k] / mobility[k];
  }
  return slowness > 0.0 ? 1.0 / slowness : 0.0;
}

BedResult exchangeBed(const Bed& bed, LayersBelow& below, const double* load,
                      double capacity, const double* mobility,
                      const BedArrays& out) {
  assert(capacity >= 0.0 && std::isfinite(capacity));
  setCarry(bed.types, capacity, mobility, out.carry);
  BedResult result =
    exchangeWithCarry(bed, below, load, capacity, mobility, out);
  result.capacity = capacity;
  return result;
}

BedResult exchangeBedTo(const Bed& bed, LayersBelow& below,
                        const double* load, double dz,
                        const double* mobility, const BedArrays& out) {
  assert(std::isfinite(dz));
  const int n = bed.types;
  const double depth = bed.depth;
  const double arriving = sum(n, load);
  double fastest = 0.0;
  for (int k = 0; k < n; ++k) fastest = std::max(fastest, mobility[k]);
  // With a speed of its own the rock can wear beside grains that cannot move
  if (bed.rock) fastest = std::max(fastest, bed.rockSpeed);
  if (dz >= arriving || !(fastest > 0.0)) {
    return exchangeBed(bed, below, load, 0.0, mobility, out);
  }

  // The flow takes all that can move and still leaves the bed above dz.
  // The rock is not worn then: it is protected, it cannot wear, or it is
  // covered. Hence the capacity 0 for it.
  const auto takeAllThatMoves = [&]() {
    setCarry(n, kInfinity, mobility, out.carry);
    BedResult most =
      exchangeWithCarry(bed, below, load, 0.0, mobility, out);
    most.capacity = kInfinity;
    return most;
  };

  double fixed = 0.0;  // grains that cannot move
  for (int k = 0; k < n; ++k) {
    out.gross[k] = bed.active[k] + load[k];
    if (!(mobility[k] > 0.0)) fixed += out.gross[k];
  }
  BedResult result;
  result.dz = dz;

  // Thickness that crosses the lower boundary if the active layer ends full
  const double down = dz + (sum(n, bed.active) - depth);
  if (down >= 0.0) {
    const double height = depth + down;
    if (fixed >= height) return takeAllThatMoves();
    result.capacity =
      solveCapacity(n, height, 1.0 - fixed / height, out.gross, mobility);
    setCarry(n, result.capacity, mobility, out.carry);
    result.full = true;
    result.down = down;
    splitRising(n, depth, down, out);
    return result;
  }

  // The same thickness is taken from below, as far as there is any
  double missing = -down;
  while (missing > 0.0 && fixed < depth) {
    const double* layer = below.next();
    if (!layer) break;
    const double thickness = sum(n, layer);
    double part = 1.0;
    if (thickness <= missing) {
      ++result.layers;
      missing -= thickness;
    } else {
      part = missing / thickness;
      result.part = part;
      missing = 0.0;
    }
    for (int k = 0; k < n; ++k) {
      out.gross[k] += part * layer[k];
      if (!(mobility[k] > 0.0)) fixed += part * layer[k];
    }
  }
  if (fixed >= depth) {
    below.restart();
    return takeAllThatMoves();
  }
  result.full = !(missing > 0.0);

  // Thickness of cover that is left; below 0 if rock has to be lost
  const double rest = depth - missing;
  const double rockSpeed =
    result.full ? 0.0 : speedOfRock(bed, mobility);
  if (rockSpeed > 0.0) {
    result.capacity =
      solveBareRock(n, depth, rest, rockSpeed, fastest, out.gross, mobility);
  } else if (rest > fixed) {
    result.capacity = solveCapacity(n, depth, (rest - fixed) / depth,
                                    out.gross, mobility);
  } else {
    below.restart();
    return takeAllThatMoves();
  }
  setCarry(n, result.capacity, mobility, out.carry);
  const double cover = splitFalling(n, depth, out);
  if (rockSpeed > 0.0) {
    result.rock = std::max(0.0, cover - rest);
    addRock(bed, result.rock, out);
  }
  return result;
}

void settleOnFull(int types, double depth, double* active,
                  const double* load, double amount, double* down) {
  const double x = amount / depth;
  const double lost = decayed(x);          // part of the active layer that sinks
  const double mean = lost / x;            // part of the load that stays
  for (int k = 0; k < types; ++k) {
    // The smaller part is computed, the larger one is the difference
    double sinks;
    if (lost <= 0.5) {  // half: the two parts are equal
      sinks = active[k] * lost;
    } else {
      sinks = active[k] - active[k] * (1.0 - lost);
    }
    const double stays = std::min(load[k], load[k] * mean);
    down[k] = sinks + (load[k] - stays);
    active[k] = (active[k] - sinks) + stays;
  }
}

} // namespace stdsa

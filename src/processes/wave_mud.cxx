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
    Mud under waves

    Critical depth. The stress grows with the orbital speed u, so for one
    period the limit of the stress is a limit u_c of the speed. Linear waves
    of height H have u = omega H / (2 sinh kh), so they reach u_c at
    sinh kh = omega H / (2 u_c), and the depth follows from
    omega² = g k tanh kh without a search at each node. Waves of the largest
    height that the depth allows, H_m = (0.88 / k) tanh(gamma kh / 0.88)
    (Battjes and Janssen 1978), have
    u_m = 0.44 (g / omega) tanh(gamma kh / 0.88) / cosh kh. This has one
    maximum, and passes u_c once on each side of it.

    Taking up. Each node on its own: fresh mud layer by layer, then the mud
    of a sandy active layer, or a cut into firm mud.

    Settling. -div(Lambda h grad f) + chi f = s on the cells of the grid,
    five points, in rounds: a node that is full gives what is too much to
    the next round. Water that is not connected is solved apart: each part
    gets a source of sum 1 and its solution is scaled to the mud it has. So
    the error of the solver moves no mud from one lake to another, and the
    volumes close. Water shallower than 2 cm lets no mud through: a film of
    water that links a basin with the sea is too weak a link for 64 bits.

    Open edges. Mud leaves at f sqrt(Lambda h) per m with f on the edge. f is
    known half a cell inside, where it is larger by 1 + dx / 2l,
    l = sqrt(Lambda h).

    Threads: nodes are taken up each on its own, and the types are solved
    each on its own; all sums are formed on one thread in the order of the
    nodes.
\*---------------------------------------------------------------------------*/

#include "processes/wave_mud.h"

#include <algorithm>
#include <cmath>
#include <cstddef>

#include "core/detmath.h"
#include "core/five_point.h"
#include "processes/wave_physics.h"
#include "processes/wave_transport.h"

namespace stdsa {

using namespace wave;

namespace {

// Classes finer than this are mud, m
const double kMudLimit = 6.25e-5;

// Roughness of a muddy bed: 2.5 times its grain size, m
const double kMudRoughness = kRoughnessPerDiameter * 6.3e-5;

// Soulsby (1997): f_w of a smooth bed, laminar 2 Re^-0.5 up to
// Re = 5e5 and turbulent 0.0521 Re^-0.187 above it
const double kLaminarFactor = 2.0;
const double kLaminarLimit = 5.0e5;
const double kTurbulentFactor = 0.0521;
const double kTurbulentExponent = -0.187;

// Mud never fills the last 2 cm of water, and does not pass through less, m
const double kLeastWater = 0.02;

// A bed surface with more mud than this is firm
const double kFirmShare = 0.3;

// A cut into firm mud: thickest slice and deepest cut, m
const double kSlice = 0.02;
const double kDeepestCut = 20.0;

// Heights (m) closer than this are equal: a node this near to its critical
// depth has reached it, and one with less room is full. The critical depth
// itself is asked to 1e-6 m
const double kSameHeight = 1.0e-9;

// Mud of a node, or of one kind of it, below this thickness (m) is left
// where it is: it would move less than the rounding of the layers allows to
// follow
const double kLeastMud = 1.0e-8;

// Taking mud from a mixed layer draws older grains into the mix, so it is
// repeated until it gives less than this (m), far below kLeastMud so that
// a second call finds nothing. In a firm bed each time leaves at most 70 %
// of the last one: 60 times are enough from 0.1 m on
const double kLeastTaken = 1.0e-10;
const int kTakings = 1000;

// Rounds of spreading, a choice of the method
const int kRounds = 30;

// Part of the dropped fill that is taken off the pivots of the factor. Not
// 1: in closed water the last pivot would be 0
const double kDroppedFill = 0.98;

// The solved source, which is 1, must come out within this; the residual of
// the solver is 1e-12
const double kSolved = 1.0e-6;

// Bisection ends when the numbers meet; 200 halvings are enough for any
// range of 64 bit numbers used here
const int kHalvings = 200;

// Grids with fewer rows run on one thread
const int kParallelRows = 16;

/// Sum that carries the rounding error of each addition along (Neumaier)
class Sum {
public:
  void add(double v) {
    const double next = total_ + v;
    lost_ += std::fabs(total_) >= std::fabs(v) ? (total_ - next) + v
                                               : (v - next) + total_;
    total_ = next;
  }
  double value() const { return total_ + lost_; }

private:
  double total_ = 0.0;
  double lost_ = 0.0;
};

/// The place between a and b where `above` changes from true to false
template <class F>
double boundary(double a, double b, F&& above) {
  for (int i = 0; i < kHalvings; ++i) {
    const double mid = 0.5 * (a + b);
    if (mid == a || mid == b) break;
    (above(mid) ? a : b) = mid;
  }
  return b;
}

/// kh with sinh kh = s, s >= 0
double inverseSinh(double s) { return dm::log(s + std::sqrt(s * s + 1.0)); }

double hyperbolicCosine(double x) { return 0.5 * (dm::exp(x) + dm::exp(-x)); }

/// True if water of depth h lets mud through. A node that was filled up to
/// the least water still does
bool passable(double h) { return h >= kLeastWater - kSameHeight; }

bool positive(double v) { return std::isfinite(v) && v > 0.0; }

}  // namespace

// Stress -------------------------------------------------------------------

double mudBedStress(double orbital, double period) {
  if (!(orbital > 0.0)) return 0.0;
  const double excursion = orbital * period / (2.0 * kPi);
  const double reynolds = orbital * excursion / kViscosity;
  const double smooth =
      reynolds <= kLaminarLimit
          ? kLaminarFactor / std::sqrt(reynolds)
          : kTurbulentFactor * dm::pow(reynolds, kTurbulentExponent);
  const double rough = swartFriction(orbital, period, kMudRoughness);
  return 0.5 * kRho * std::max(smooth, rough) * orbital * orbital;
}

double mudBedStress(const DepthTable& table, double period, double hrms,
                    double depth) {
  if (!(depth > 0.0) || !(hrms > 0.0)) return 0.0;
  const double height = std::min(hrms, table.largestHeight(depth));
  return mudBedStress(table.orbital(height, depth), period);
}

StirredDepth::StirredDepth(double period, double gamma, double stress)
    : omega_(2.0 * kPi / period) {
  double high = 1.0;  // m/s
  while (mudBedStress(high, period) <= stress) high *= 2.0;
  speed_ = boundary(0.0, high, [&](double u) {
    return mudBedStress(u, period) <= stress;
  });
  // Speed and its slope under the highest waves, against x = kh
  const double g = gamma / kBreakerDepthFactor;
  const double scale = 0.5 * kBreakerDepthFactor * kGravity / omega_;
  const auto speed = [&](double x) {
    return scale * dm::tanh(g * x) / hyperbolicCosine(x);
  };
  const double peak = boundary(0.0, kDeepKh, [&](double x) {
    const double y = 2.0 * g * x;
    return 2.0 * g > dm::tanh(x) * dm::tanh(y) * hyperbolicCosine(y);
  });
  any_ = speed(peak) > speed_;
  if (!any_) return;
  shallow_ = boundary(0.0, peak, [&](double x) { return speed(x) <= speed_; });
  double end = kDeepKh;
  while (speed(end) > speed_) end *= 2.0;
  deep_ = boundary(peak, end, [&](double x) { return speed(x) > speed_; });
  least_ = depth(shallow_);
}

double StirredDepth::depth(double kh) const {
  return kh * dm::tanh(kh) * kGravity / (omega_ * omega_);
}

bool StirredDepth::range(double hrms, double& least, double& greatest) const {
  if (!any_ || !(hrms > 0.0)) return false;
  const double kh = inverseSinh(0.5 * omega_ * hrms / speed_);
  if (!(kh > shallow_)) return false;
  least = least_;
  greatest = depth(std::min(kh, deep_));
  return true;
}

namespace {

// Taking up ----------------------------------------------------------------

/// Takes the mud of one node
class Taker {
public:
  Taker(Strata& strata, const std::vector<int>& mud, int fresh_from)
      : strata_(strata), mud_(mud), fresh_(std::max(fresh_from, 1)),
        volume_(strata.types()), load_(strata.types()) {}

  /// Takes mud until the bed has fallen by `most` (m). `firm` gives how far
  /// it may fall, from the fall so far, while firm mud gives way. The mud is
  /// added to `taken`, one value per type of mud; returns the fall
  template <class F>
  double take(long node, double most, F&& firm, double* taken) {
    double fallen = fresh(node, most, taken);
    if (!(most - fallen > kSameHeight)) return fallen;
    strata_.surface(node, volume_.data());
    const double share = mudOf(volume_);
    if (!(share > 0.0)) return fallen;
    if (share <= kFirmShare) return fallen + loose(node, most - fallen, taken);
    const double give = std::min(firm(fallen), most - fallen);
    if (give > kSameHeight) fallen += cut(node, give, taken);
    return fallen;
  }

private:
  double mudOf(const std::vector<double>& v) const {
    double total = 0.0;
    for (int t : mud_) total += v[t];
    return total;
  }

  /// True if the fresh layers have mud worth taking
  bool anyFresh(long node) {
    double mud = 0.0;
    for (int layer = strata_.layers(); layer >= fresh_; --layer) {
      strata_.volumes(node, layer, volume_.data());
      mud += mudOf(volume_);
      if (mud > kLeastMud) return true;
    }
    return false;
  }

  /// Mud of the fresh layers, the newest first
  double fresh(long node, double most, double* taken) {
    double fallen = 0.0;
    if (!anyFresh(node)) return fallen;
    for (int k = 0; k < kTakings; ++k) {
      double now = 0.0, above = 0.0;
      for (int layer = strata_.layers(); layer >= fresh_; --layer) {
        strata_.volumes(node, layer, volume_.data());
        const double mud = mudOf(volume_);
        if (mud > 0.0) {
          const double part = (most - fallen - now) / mud;
          for (std::size_t m = 0; m < mud_.size(); ++m) {
            double wanted = volume_[mud_[m]] * part;
            if (part >= 1.0) {
              // All of it, as it is now: taking the types before this one
              // drew deeper grains into the mix
              if (m > 0) strata_.volumes(node, layer, volume_.data());
              wanted = std::min(volume_[mud_[m]], most - fallen - now);
            }
            if (!(wanted > 0.0)) continue;
            const double got = strata_.remove(node, layer, mud_[m], wanted);
            taken[m] += got;
            now += got;
          }
          if (!(most - fallen - now > kSameHeight)) return fallen + now;
        }
        if (k > 0) {
          // Only the mixed active layer can have got new mud. Layers below
          // it are done; twice its thickness is surely below
          above += strata_.thickness(node, layer);
          if (above > 2.0 * strata_.activeDepth()) break;
        }
      }
      fallen += now;
      if (!(now > kLeastTaken)) break;
      // In a sandy bed `loose` takes what is left in the mix, all at once
      strata_.surface(node, volume_.data());
      if (mudOf(volume_) <= kFirmShare) break;
    }
    return fallen;
  }

  /// Thickness of the active layer, and its fractions in `volume_`
  double active(long node) {
    return strata_.coverFractions(node, volume_.data()) *
           strata_.activeDepth();
  }

  /// Mud of a sandy active layer
  double loose(long node, double most, double* taken) {
    const double height = active(node);
    if (!(height * mudOf(volume_) > kLeastMud)) return 0.0;
    std::fill(load_.begin(), load_.end(), 0.0);
    strata_.cut(node, height, false, load_.data());
    const double part = std::min(1.0, most / mudOf(load_));
    double fallen = 0.0;
    for (std::size_t m = 0; m < mud_.size(); ++m) {
      double& there = load_[mud_[m]];
      const double gone = there * part;
      taken[m] += gone;
      fallen += gone;
      there -= gone;
    }
    strata_.layDown(node, load_.data());
    return fallen;
  }

  /// Cut into firm mud; the sand goes back on top. The active layer is
  /// mixed, so a slice of it can be as thick as the limits allow exactly
  double cut(long node, double most, double* taken) {
    const double cover = strata_.activeDepth();  // of sand that ends the cut
    std::fill(load_.begin(), load_.end(), 0.0);
    double deep = 0.0, mud = 0.0, sand = 0.0;
    for (;;) {
      const double height = active(node);
      const double muddy = mudOf(volume_);
      double sandy = 0.0;
      for (double v : volume_) sandy += v;
      sandy -= muddy;
      double slice = std::min({kSlice, height, kDeepestCut - deep});
      // Products, not quotients, so that a share of 0 sets no limit
      if (slice * sandy > cover - sand) slice = (cover - sand) / sandy;
      if (slice * muddy > most - mud) slice = (most - mud) / muddy;
      if (!(slice > kLeastTaken)) break;
      strata_.cut(node, slice, false, load_.data());
      deep += slice;
      mud = mudOf(load_);
      sand = -mud;
      for (double v : load_) sand += v;
    }
    for (std::size_t m = 0; m < mud_.size(); ++m) {
      taken[m] += load_[mud_[m]];
      load_[mud_[m]] = 0.0;
    }
    strata_.layDown(node, load_.data());
    return mud;
  }

  Strata& strata_;
  const std::vector<int>& mud_;
  int fresh_;
  std::vector<double> volume_, load_;
};

// Settling -----------------------------------------------------------------

/// Spreads mud through the water. All arrays of mud have the values of one
/// type of mud after those of the other, in the order of the nodes
class Spreading {
public:
  Spreading(int nx, int ny, int muds, double cellside, double reach)
      : nx_(nx), ny_(ny), muds_(muds), nodes_(static_cast<long>(nx) * ny),
        cell_(cellside), reach_(reach) {}

  /// Spreads `mud` (m) over water of the given depths, where mud rests
  /// below `limit`. Leaves in `mud` what found no place, adds to `laid` what
  /// was laid down and to `left` (m times cells) what left over the edges.
  /// False if a system was not solved
  bool run(std::vector<double>& depth, const std::vector<double>& limit,
           std::vector<double>& mud, std::vector<double>& laid,
           std::vector<Sum>& left, int& rounds) {
    findParts(depth);
    bool good = true;
    while (good && rounds < kRounds && prepare(depth, limit, mud)) {
      ++rounds;
      good = round(depth, limit, mud, laid, left);
    }
    return good;
  }

private:
  /// Connected waters, and the sides of the grid that are open sea. Films
  /// of water are land for the mud, but do not close a side
  void findParts(const std::vector<double>& depth) {
    part_.assign(nodes_, -1);
    parts_ = 0;
    std::vector<long> stack;
    for (long i = 0; i < nodes_; ++i) {
      if (part_[i] >= 0 || !passable(depth[i])) continue;
      const auto visit = [&](long j) {
        if (part_[j] >= 0 || !passable(depth[j])) return;
        part_[j] = parts_;
        stack.push_back(j);
      };
      visit(i);
      while (!stack.empty()) {
        const long j = stack.back();
        stack.pop_back();
        const long ix = j % nx_;
        if (ix > 0) visit(j - 1);
        if (ix + 1 < nx_) visit(j + 1);
        if (j >= nx_) visit(j - nx_);
        if (j + nx_ < nodes_) visit(j + nx_);
      }
      ++parts_;
    }
    bool west = true, east = true, south = true, north = true;
    for (int iy = 0; iy < ny_; ++iy) {
      const long row = static_cast<long>(iy) * nx_;
      west = west && depth[row] > 0.0;
      east = east && depth[row + nx_ - 1] > 0.0;
    }
    for (int ix = 0; ix < nx_; ++ix) {
      south = south && depth[ix] > 0.0;
      north = north && depth[nodes_ - nx_ + ix] > 0.0;
    }
    open_.assign(nodes_, 0);
    for (int iy = 0; iy < ny_; ++iy) {
      const long row = static_cast<long>(iy) * nx_;
      open_[row] += west;
      open_[row + nx_ - 1] += east;
    }
    for (int ix = 0; ix < nx_; ++ix) {
      open_[ix] += south;
      open_[nodes_ - nx_ + ix] += north;
    }
  }

  /// Finds the waters that have mud and a place for it; false if none
  bool prepare(const std::vector<double>& depth,
               const std::vector<double>& limit,
               const std::vector<double>& mud) {
    std::vector<char> place(parts_, 0);
    for (long i = 0; i < nodes_; ++i)
      if (part_[i] >= 0 &&
          (open_[i] > 0 || depth[i] - limit[i] > kSameHeight))
        place[part_[i]] = 1;
    std::vector<Sum> sums(static_cast<std::size_t>(parts_) * muds_);
    for (int m = 0; m < muds_; ++m)
      for (long i = 0; i < nodes_; ++i)
        if (part_[i] >= 0) sums[at(part_[i], m)].add(mud[i + m * nodes_]);
    amount_.assign(sums.size(), 0.0);
    used_.assign(parts_, 0);
    bool any = false;
    for (int p = 0; p < parts_; ++p)
      for (int m = 0; m < muds_ && place[p]; ++m) {
        amount_[at(p, m)] = sums[at(p, m)].value();
        if (!(amount_[at(p, m)] > 0.0)) continue;
        used_[p] = 1;
        any = true;
      }
    return any;
  }

  std::size_t at(int part, int m) const {
    return static_cast<std::size_t>(part) * muds_ + m;
  }

  bool round(std::vector<double>& depth, const std::vector<double>& limit,
             std::vector<double>& mud, std::vector<double>& laid,
             std::vector<Sum>& left) {
    // The box around the waters that are used: the rest needs no work
    int x0 = nx_, x1 = -1, y0 = ny_, y1 = -1;
    for (long i = 0; i < nodes_; ++i) {
      if (part_[i] < 0 || !used_[part_[i]]) continue;
      const int ix = static_cast<int>(i % nx_), iy = static_cast<int>(i / nx_);
      x0 = std::min(x0, ix);
      x1 = std::max(x1, ix);
      y0 = std::min(y0, iy);
      y1 = std::max(y1, iy);
    }
    const int bx = x1 - x0 + 1, by = y1 - y0 + 1;
    const long cells = static_cast<long>(bx) * by;
    const auto nodeOf = [&](long c) {
      return x0 + c % bx + (y0 + c / bx) * static_cast<long>(nx_);
    };
    FivePoint matrix(bx, by);
    std::vector<double> out(cells, 0.0);  // leaves the grid, per f
    std::vector<char> room(cells, 0);
    const auto isUsed = [&](long i) { return part_[i] >= 0 && used_[part_[i]]; };
    const auto couple = [&](long c, long d, std::vector<double>& side) {
      const long i = nodeOf(c), j = nodeOf(d);
      if (!isUsed(i) || !isUsed(j)) return;
      side[c] = reach_ * std::min(depth[i], depth[j]) / (cell_ * cell_);
      matrix.diag[c] += side[c];
      matrix.diag[d] += side[c];
    };
    for (long c = 0; c < cells; ++c) {
      const long i = nodeOf(c);
      if (!isUsed(i)) {
        matrix.diag[c] = 1.0;  // not part of the system
        continue;
      }
      room[c] = depth[i] - limit[i] > kSameHeight;
      const double length = std::sqrt(reach_ * depth[i]);
      out[c] = open_[i] * length / cell_ / (1.0 + 0.5 * cell_ / length);
      matrix.diag[c] += room[c] + out[c];
      if (c % bx + 1 < bx) couple(c, c + 1, matrix.east);
      if (c + bx < cells) couple(c, c + bx, matrix.north);
    }
    matrix.factor(kDroppedFill);

    std::vector<std::vector<double>> f(muds_);
    std::vector<char> good(muds_, 1);
#ifdef _OPENMP
#pragma omp parallel for schedule(static, 1) if (muds_ > 1)
#endif
    for (int m = 0; m < muds_; ++m)
      good[m] = solve(matrix, out, room, nodeOf, m, mud, f[m]);
    if (std::find(good.begin(), good.end(), 0) != good.end()) return false;

    // All mud of the round is in f and has left its nodes
    for (int m = 0; m < muds_; ++m)
      for (long c = 0; c < cells; ++c) {
        const long i = nodeOf(c);
        if (!isUsed(i)) continue;
        left[m].add(f[m][c] * out[c]);
        mud[i + m * nodes_] = 0.0;
      }
    for (long c = 0; c < cells; ++c) {
      if (!room[c]) continue;
      const long i = nodeOf(c);
      const double space = depth[i] - limit[i];
      double total = 0.0;
      for (int m = 0; m < muds_; ++m) total += f[m][c];
      const bool full = total >= space;
      for (int m = 0; m < muds_; ++m) {
        const double stays = full ? f[m][c] * (space / total) : f[m][c];
        laid[i + m * nodes_] += stays;
        mud[i + m * nodes_] = f[m][c] - stays;
      }
      depth[i] = full ? limit[i] : depth[i] - total;
    }
    return true;
  }

  /// f of one type of mud (m), scaled so that each water keeps its mud
  template <class N>
  bool solve(const FivePoint& matrix, const std::vector<double>& out,
             const std::vector<char>& room, N&& nodeOf, int m,
             const std::vector<double>& mud, std::vector<double>& f) const {
    const long cells = static_cast<long>(out.size());
    std::vector<double> source(cells, 0.0);
    for (long c = 0; c < cells; ++c) {
      const long i = nodeOf(c);
      if (part_[i] < 0) continue;
      const double amount = amount_[at(part_[i], m)];
      if (amount > 0.0) source[c] = mud[i + m * nodes_] / amount;
    }
    if (!matrix.solve(source, f)) return false;
    std::vector<Sum> sums(parts_);
    for (long c = 0; c < cells; ++c) {
      const long i = nodeOf(c);
      // The exact solution is nowhere below 0
      f[c] = std::max(f[c], 0.0);
      if (part_[i] >= 0) sums[part_[i]].add(f[c] * (room[c] + out[c]));
    }
    std::vector<double> scale(parts_, 0.0);
    for (int p = 0; p < parts_; ++p) {
      const double amount = amount_[at(p, m)];
      if (!(amount > 0.0)) continue;
      const double total = sums[p].value();
      if (!(std::fabs(total - 1.0) <= kSolved)) return false;
      scale[p] = amount / total;
    }
    for (long c = 0; c < cells; ++c) {
      const long i = nodeOf(c);
      f[c] = part_[i] >= 0 ? f[c] * scale[part_[i]] : 0.0;
    }
    return true;
  }

  int nx_, ny_, muds_;
  long nodes_;
  double cell_, reach_;
  int parts_ = 0;
  std::vector<int> part_;       // water of each node, -1: land or a film
  std::vector<int> open_;       // open sides of each node
  std::vector<char> used_;      // waters with mud and a place for it
  std::vector<double> amount_;  // mud of each of these, per type
};

// Input --------------------------------------------------------------------

bool valid(const Grid& top, const Strata& strata,
           const std::vector<WaveCondition>& conditions,
           const std::vector<WaveFieldResult>& fields,
           const WaveMudSettings& s, const std::vector<double>& waiting,
           std::string& error) {
  const auto fail = [&](const char* text) {
    error = std::string("mud under waves: ") + text;
    return false;
  };
  if (!positive(s.cellside)) return fail("the cell side must be above 0");
  if (!std::isfinite(s.sea_level)) return fail("the sea level is not a number");
  if (!positive(s.critical_stress))
    return fail("the critical stress must be above 0");
  if (!positive(s.mud_strength))
    return fail("the strength of firm mud must be above 0");
  if (!positive(s.mixing)) return fail("the mixing must be above 0");
  if (!positive(s.floc_settling))
    return fail("the settling speed of the flocs must be above 0");
  if (!positive(s.mixing / s.floc_settling))
    return fail("mixing and settling speed are out of range");
  if (!(s.height == 0.0 && s.period == 0.0) &&
      !(positive(s.height) && positive(s.period)))
    return fail("height and period of the mean waves must both be above 0, "
                "or both 0");
  if (s.fresh_from < 1)
    return fail("the number of the first fresh layer must be above 0");
  if (strata.layers() < 1) return fail("there is no layer to lay mud down in");
  if (static_cast<int>(s.diameter.size()) != strata.classes())
    return fail("one diameter is needed for each grain class");
  for (double d : s.diameter)
    if (!positive(d)) return fail("a diameter is not above 0");
  const auto fits = [&](const Grid& g) {
    return static_cast<int>(g.n_rows) == strata.nx() &&
           static_cast<int>(g.n_cols) == strata.ny();
  };
  if (!fits(top)) return fail("the bed and the layers differ in size");
  for (double z : top)
    if (!std::isfinite(z)) return fail("a height of the bed is not a number");
  if (conditions.size() != fields.size())
    return fail("one wave field is needed for each wave condition");
  for (std::size_t c = 0; c < conditions.size(); ++c) {
    const WaveCondition& w = conditions[c];
    if (!positive(w.period) || !positive(w.share) ||
        !std::isfinite(w.height) || w.height < 0.0)
      return fail("a wave condition is not valid");
    if (!fits(fields[c].hrms))
      return fail("a wave field and the layers differ in size");
    for (double h : fields[c].hrms)
      if (!std::isfinite(h) || h < 0.0)
        return fail("a wave height is negative or not a number");
  }
  const int types = strata.types();
  const std::size_t all = static_cast<std::size_t>(top.n_elem) * types;
  if (!waiting.empty() && waiting.size() != all)
    return fail("the waiting mud and the layers differ in size");
  for (std::size_t k = 0; k < waiting.size(); ++k) {
    if (!std::isfinite(waiting[k]) || waiting[k] < 0.0)
      return fail("a thickness of waiting mud is negative or not a number");
    const int type = static_cast<int>(k % types);
    if (waiting[k] > 0.0 &&
        !(s.diameter[type / strata.sources()] < kMudLimit))
      return fail("only mud can wait");
  }
  return true;
}

}  // namespace

// The function -------------------------------------------------------------

bool restMud(Grid& top, Strata& strata,
             const std::vector<WaveCondition>& conditions,
             const std::vector<WaveFieldResult>& fields,
             const WaveMudSettings& settings, std::vector<double>& waiting,
             WaveMudReport& report, std::string& error) {
  if (!valid(top, strata, conditions, fields, settings, waiting, error))
    return false;
  error.clear();
  const int nx = strata.nx(), ny = strata.ny(), types = strata.types();
  const long nodes = static_cast<long>(nx) * ny;
  std::vector<int> mud;
  for (int t = 0; t < types; ++t)
    if (settings.diameter[t / strata.sources()] < kMudLimit) mud.push_back(t);
  const int muds = static_cast<int>(mud.size());

  // Mean waves. A condition of height 0 is calm time and does not count
  std::vector<std::size_t> waves;
  double time = 0.0, runHeight = 0.0, period = 0.0;
  for (std::size_t c = 0; c < conditions.size(); ++c) {
    const WaveCondition& w = conditions[c];
    if (!(w.height > 0.0)) continue;
    waves.push_back(c);
    time += w.share;
    runHeight += w.share * w.height;
    period += w.share * w.period;
  }
  double height = 0.0;
  if (time > 0.0) {
    runHeight /= time;
    period /= time;
    height = runHeight;
    if (settings.height > 0.0) {
      height = settings.height;
      period = settings.period;
    }
  }
  std::vector<StirredDepth> mean;  // none without waves
  if (time > 0.0)
    mean.emplace_back(period, breakerIndex(height, period),
                      settings.critical_stress);
  std::vector<StirredDepth> strong;  // one per condition with waves
  for (std::size_t c : waves)
    strong.emplace_back(conditions[c].period,
                        breakerIndex(conditions[c].height,
                                     conditions[c].period),
                        settings.mud_strength);

  // Least depth in which mud rests, and the mud that is taken up. The mud
  // of a node lies together here, as the layers do it
  std::vector<double> depth(nodes), limit(nodes, kLeastWater);
  std::vector<double> lifted(static_cast<std::size_t>(nodes) * muds, 0.0);
#ifdef _OPENMP
#pragma omp parallel if (ny >= kParallelRows)
#endif
  {
    Taker taker(strata, mud, settings.fresh_from);
#ifdef _OPENMP
#pragma omp for schedule(dynamic, 1)
#endif
    for (int iy = 0; iy < ny; ++iy)
      for (int ix = 0; ix < nx; ++ix) {
        const long i = ix + static_cast<long>(iy) * nx;
        const double h = settings.sea_level - top[i];
        depth[i] = h;
        if (!(h > 0.0) || muds == 0) continue;
        double least, greatest;
        if (!mean.empty()) {
          double here = 0.0;
          for (std::size_t c : waves)
            here += conditions[c].share * fields[c].hrms[i];
          here *= height / runHeight / time;
          if (mean[0].range(here, least, greatest))
            limit[i] = std::max(greatest, kLeastWater);
        }
        if (!(limit[i] - h > kSameHeight)) continue;
        // How far the bed may fall until no condition passes the strength
        const auto firm = [&](double fallen) {
          const double start = h + fallen;
          double reached = start;
          for (bool deeper = true; deeper;) {
            deeper = false;
            for (std::size_t k = 0; k < waves.size(); ++k)
              if (strong[k].range(fields[waves[k]].hrms[i], least,
                                  greatest) &&
                  least < reached && reached < greatest) {
                reached = greatest;
                deeper = true;
              }
          }
          return reached - start;
        };
        const double fall =
            taker.take(i, limit[i] - h, firm, lifted.data() + i * muds);
        depth[i] = h + fall;
      }
  }

  // All mud in the water, type by type
  const double area = settings.cellside * settings.cellside;
  const auto volumes = [&](const std::vector<Sum>& sums,
                           std::vector<double>& out) {
    out.assign(types, 0.0);
    for (int m = 0; m < muds; ++m) out[mud[m]] = sums[m].value() * area;
  };
  WaveMudReport made;
  std::vector<Sum> taken(muds), settled(muds), left(muds), rest(muds);
  std::vector<double> water(lifted.size()), laid(lifted.size(), 0.0);
  for (int m = 0; m < muds; ++m)
    for (long i = 0; i < nodes; ++i) {
      const double up = lifted[i * muds + m];
      taken[m].add(up);
      water[i + m * nodes] =
          up + (waiting.empty() ? 0.0 : waiting[i * types + mud[m]]);
    }
  Spreading spreading(nx, ny, muds, settings.cellside,
                      settings.mixing / settings.floc_settling);
  if (!spreading.run(depth, limit, water, laid, left, made.rounds))
    error = "mud under waves: a linear system was not solved, its mud waits";

#ifdef _OPENMP
#pragma omp parallel for schedule(static) if (ny >= kParallelRows)
#endif
  for (int iy = 0; iy < ny; ++iy) {
    std::vector<double> load(types, 0.0);
    for (int ix = 0; ix < nx; ++ix) {
      const long i = ix + static_cast<long>(iy) * nx;
      double change = 0.0, rise = 0.0;
      for (int m = 0; m < muds; ++m) {
        load[mud[m]] = laid[i + m * nodes];
        rise += laid[i + m * nodes];
        change += laid[i + m * nodes] - lifted[i * muds + m];
      }
      if (rise > 0.0) strata.settle(i, load.data());
      if (change != 0.0) top[i] += change;
    }
  }
  waiting.assign(static_cast<std::size_t>(nodes) * types, 0.0);
  for (int m = 0; m < muds; ++m)
    for (long i = 0; i < nodes; ++i) {
      settled[m].add(laid[i + m * nodes]);
      rest[m].add(water[i + m * nodes]);
      waiting[i * types + mud[m]] = water[i + m * nodes];
    }
  volumes(taken, made.taken);
  volumes(settled, made.settled);
  volumes(left, made.left);
  volumes(rest, made.waiting);
  report = made;
  return true;
}

}  // namespace stdsa

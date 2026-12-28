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
    Exchange of grains at one node, against exact solutions
\*---------------------------------------------------------------------------*/

#include <algorithm>
#include <limits>

#include "bed_check.h"
#include "core/bed_exchange.h"

using stdsa::Bed;
using stdsa::BedArrays;
using stdsa::BedChange;
using stdsa::BedResult;
using stdsa::Strata;

namespace {

const double kInfinite = std::numeric_limits<double>::infinity();
const Strata::Limits kWear{kInfinite, kInfinite, true};
const Strata::Limits kProtected{kInfinite, kInfinite, false};
const double kDepth = 0.1;

/// Layers kept as plain vectors, the top one first
class PlainLayers final : public stdsa::LayersBelow {
public:
  std::vector<std::vector<double>> layers;
  const double* next() override {
    return at_ < layers.size() ? layers[at_++].data() : nullptr;
  }
  void restart() override { at_ = 0; }

private:
  size_t at_ = 0;
};

/// One node with one layer of the given volumes
Strata oneLayer(const std::vector<double>& volume, double depth = kDepth) {
  Strata s = test::makeStrata(1, 1, static_cast<int>(volume.size()), 1, depth);
  s.beginLayer();
  s.layDown(0, volume.data());
  return s;
}

void oneType() {
  test::Random random(1);
  double errorLoad = 0.0;
  double errorHeight = 0.0;
  double errorRock = 0.0;
  for (int i = 0; i < 20000; ++i) {
    // Enough deposits for any capacity below
    Strata s = oneLayer({5.0});
    double m = random.decades(-3.0, 3.0);
    const double out = random.decades(-6.0, 0.0);
    const double in = random.decades(-6.0, 0.0);
    double load = in;
    const BedChange change = s.exchange(0, &load, out / m, &m, kProtected);
    const double scale = in + out + kDepth;
    errorLoad = std::max(errorLoad, std::fabs(load - out) / scale);
    errorHeight =
      std::max(errorHeight, std::fabs(change.dz - (in - out)) / scale);
    // Rock of the same type as the grains: the bed always supplies C m
    Strata bare = oneLayer({0.03});
    load = in;
    const BedChange worn = bare.exchange(0, &load, out / m, &m, kWear);
    errorRock = std::max(errorRock, std::fabs(load - out) / scale);
    errorRock =
      std::max(errorRock, std::fabs(worn.dz - (in - out)) / scale);
  }
  const double rounding = 1.0e-15;  // about 5 roundings in 64 bits
  test::check("one type: load C m", errorLoad, rounding);
  test::check("one type: height Q - C m", errorHeight, rounding);
  test::check("one type: the same on bare rock", errorRock, rounding);
}

void equalMobility() {
  test::Random random(2);
  double error = 0.0;
  for (int i = 0; i < 20000; ++i) {
    std::vector<double> v(4), load(4), f(4);
    for (int k = 0; k < 4; ++k) {
      v[k] = random.unit();
      load[k] = random.decades(-5.0, 0.0);
    }
    Strata s = oneLayer(v);
    const std::vector<double> m(4, random.decades(-2.0, 2.0));
    s.exchange(0, load.data(), random.decades(-4.0, 0.0) / m[0], m.data(),
               kProtected);
    if (s.deposits(0) < kDepth) continue;  // no full bed surface
    s.surface(0, f.data());
    const double total = test::sum(load);
    for (int k = 0; k < 4; ++k) {
      error = std::max(error, std::fabs(load[k] / total - f[k]));
    }
  }
  test::check("equal mobility: load has the fractions of the bed", error,
              1.0e-14);
}

/// Error of F after erosion with the total capacity X in n increments
double erosionError(int n) {
  const double f = 0.3;         // type 1 below
  const double start = 0.7;     // type 1 in the active layer at first
  const double m[2] = {2.0, 0.5};
  const double total = 0.08;    // m
  Strata s = test::makeStrata(1, 1, 2, 1, kDepth);
  s.beginLayer();
  const double below[2] = {f * 10.0, (1.0 - f) * 10.0};
  s.layDown(0, below);
  s.beginLayer();
  const double cover[2] = {start * kDepth, (1.0 - start) * kDepth};
  s.layDown(0, cover);
  for (int i = 0; i < n; ++i) {
    double load[2] = {0.0, 0.0};
    s.exchange(0, load, total / n, m, kProtected);
  }
  double now[2];
  s.surface(0, now);
  const double speed = m[0] * (1.0 - f) + m[1] * f;
  const double balance = f * m[1] / speed;
  const double exact =
    balance + (start - balance) * std::exp(-speed * total / kDepth);
  return std::fabs(now[0] - exact);
}

void erosionOrder() {
  const double e40 = erosionError(40);
  const double e80 = erosionError(80);
  std::printf("      two types: error of F %.4g and %.4g\n", e40, e80);
  test::near("two types: order from 40 to 80 increments",
             std::log2(e40 / e80), 1.0, 0.1);
}

void longErosion() {
  const std::vector<double> f = {0.2, 0.5, 0.3};
  const double m[3] = {4.0, 1.0, 0.1};
  std::vector<double> volume = f;
  for (double& v : volume) v *= 100.0;
  Strata s = oneLayer(volume);
  double load[3];
  for (int i = 0; i < 4000; ++i) {
    std::fill(load, load + 3, 0.0);
    s.exchange(0, load, 0.02, m, kProtected);
  }
  double surface[3];
  s.surface(0, surface);
  double total = 0.0;
  for (int k = 0; k < 3; ++k) total += f[k] / m[k];
  const double out = load[0] + load[1] + load[2];
  double errorBed = 0.0;
  double errorLoad = 0.0;
  for (int k = 0; k < 3; ++k) {
    errorBed = std::max(errorBed, std::fabs(surface[k] - f[k] / m[k] / total));
    errorLoad = std::max(errorLoad, std::fabs(load[k] / out - f[k]));
  }
  test::check("long erosion: bed in proportion to f/m", errorBed, 1.0e-10);
  test::check("long erosion: load equal to f", errorLoad, 1.0e-10);
}

void typeThatCannotMove() {
  const double f = 0.2;
  Strata s = oneLayer({f * 10.0, (1.0 - f) * 10.0});
  const double m[2] = {0.0, 1.0};
  double fall = 0.0;
  const int n = 2000;
  for (int i = 0; i < n; ++i) {
    double load[2] = {0.0, 0.0};
    fall -= s.exchange(0, load, 200.0 * kDepth / n, m, kProtected).dz;
  }
  test::near("one type cannot move: erosion stops, part of L",
             fall / kDepth, (1.0 - f) / f, 1.0e-6);
}

/// Errors of the cover and of the rock lost after n increments
void coverErrors(int n, double& cover, double& rock) {
  const std::vector<double> a = {0.02, 0.05};
  const double b[2] = {0.4, 0.6};
  const double m[2] = {2.0, 0.5};
  const double total = 0.12;
  std::string error;
  Strata s = oneLayer(a);
  s.setRock(0, b, error);
  for (int i = 0; i < n; ++i) {
    double load[2] = {0.0, 0.0};
    s.exchange(0, load, total / n, m, kWear);
  }
  double now[2];
  s.volumes(0, 1, now);
  const double speed = 1.0 / (b[0] / m[0] + b[1] / m[1]);
  double lost = total;
  cover = 0.0;
  for (int k = 0; k < 2; ++k) {
    const double left = std::exp(-m[k] * total / kDepth);
    cover = std::max(cover, std::fabs(now[k] - a[k] * left));
    lost -= a[k] * (1.0 - left) / m[k];
  }
  rock = std::fabs(s.rockLost(0) - speed * lost);
}

void thinCover() {
  double cover40, rock40, cover80, rock80;
  coverErrors(40, cover40, rock40);
  coverErrors(80, cover80, rock80);
  std::printf("      thin cover: errors %.3g, %.3g m, of the rock %.3g, "
              "%.3g m\n", cover40, cover80, rock40, rock80);
  test::near("thin cover: order of the cover", std::log2(cover40 / cover80),
             1.0, 0.15);
  test::near("thin cover: order of the rock lost",
             std::log2(rock40 / rock80), 1.0, 0.15);
}

void protectedRock() {
  const double m[2] = {2.0, 0.5};
  const std::vector<double> a = {0.3, 0.4};
  Strata s = oneLayer(a);
  double load[2] = {0.0, 0.0};
  double worn = 0.0;
  double out[2] = {0.0, 0.0};
  for (int i = 0; i < 400; ++i) {
    std::fill(load, load + 2, 0.0);
    worn += s.exchange(0, load, 0.05, m, kProtected).rock;
    for (int k = 0; k < 2; ++k) out[k] += load[k];
  }
  test::check("rock protected: rock lost", worn + s.rockLost(0), 0.0);
  test::check("rock protected: deposits left", s.deposits(0), 1.0e-12);
  test::check("rock protected: all is in the load",
              std::fabs(out[0] - 0.3) + std::fabs(out[1] - 0.4), 1.0e-14);
  Strata t = oneLayer(a);
  std::fill(load, load + 2, 0.0);
  const BedChange all = t.exchangeTo(0, load, -5.0, m, false);
  test::near("rock protected: exchangeTo takes all deposits", all.dz, -0.7,
             1.0e-15);
  test::check("rock protected: nothing is left", t.deposits(0), 0.0);
}

/// Random beds of 1 to 6 types on plain arrays
void givenHeight() {
  test::Random random(3);
  double balance = 0.0;
  double lowest = 0.0;
  double same = 0.0;
  double reached = 0.0;
  double part = 0.0;
  long compared = 0;
  long rocky = 0;
  long limited = 0;
  for (int i = 0; i < 200000; ++i) {
    const int n = 1 + random.below(6);
    std::vector<double> active(n), rock(n), load(n), m(n);
    double height = 0.0;
    double shed = 0.0;
    for (int k = 0; k < n; ++k) {
      height += (active[k] = random.unit() + 1.0e-3);
      shed += (rock[k] = random.unit());
      load[k] = random.below(3) == 0 ? 0.0 : random.decades(-6.0, 0.0);
      m[k] = random.below(12) == 0 ? 0.0 : random.decades(-3.0, 3.0);
    }
    PlainLayers below;
    const bool full = random.below(3) > 0;
    const double wanted = full ? kDepth : kDepth * random.unit();
    for (int k = 0; k < n; ++k) {
      active[k] *= wanted / height;
      rock[k] /= shed;
    }
    for (int l = full ? random.below(8) : 0; l > 0; --l) {
      std::vector<double> layer(n);
      const double size = random.decades(-4.0, 0.0);
      for (int k = 0; k < n; ++k) {
        layer[k] = size * random.unit();
      }
      below.layers.push_back(layer);
    }
    const Bed bed{n, kDepth, active.data(),
                  random.below(2) == 0 ? rock.data() : nullptr};
    std::vector<double> work(10 * n);
    const auto arrays = [&](int set) {
      double* p = work.data() + 5 * n * set;
      return BedArrays{p, p + n, p + 2 * n, p + 3 * n, p + 4 * n};
    };
    const BedArrays a = arrays(0);
    const BedArrays b = arrays(1);

    const double dz = random.below(2) == 0 ? random.decades(-6.0, 0.0)
                                           : -random.decades(-6.0, 1.0);
    const BedResult r =
      stdsa::exchangeBedTo(bed, below, load.data(), dz, m.data(), a);

    // What is taken from the layers, by the rule of section 5
    std::vector<double> taken(n);
    for (int l = 0; l <= r.layers; ++l) {
      const double x = l < r.layers ? 1.0 : r.part;
      if (x > 0.0) {
        for (int k = 0; k < n; ++k) taken[k] += x * below.layers[l][k];
      }
    }
    double scale = kDepth;
    for (int k = 0; k < n; ++k) scale += load[k] + taken[k];
    scale += r.rock;
    double change = 0.0;
    for (int k = 0; k < n; ++k) {
      const double in =
        active[k] + load[k] + taken[k] + (bed.rock ? rock[k] * r.rock : 0.0);
      const double out = a.active[k] + a.down[k] + a.load[k];
      balance = std::max(balance, std::fabs(in - out) / scale);
      lowest = std::max({lowest, -a.active[k], -a.down[k], -a.load[k],
                         -r.rock});
      change += load[k] - a.load[k];
    }
    reached = std::max(reached, std::fabs(change - r.dz) / scale);
    if (r.rock > 0.0) ++rocky;
    if (r.dz != dz) {
      // Only two reasons are allowed: more than the load is asked for, or
      // all grains that can move are in the load
      ++limited;
      double most = 0.0;
      for (int k = 0; k < n; ++k) {
        if (m[k] > 0.0) most += a.active[k] + a.down[k];
      }
      const bool nothingMoves = *std::max_element(m.begin(), m.end()) == 0.0;
      if (dz < test::sum(load) - 1.0e-15 * scale && !nothingMoves) {
        part = std::max(part, most);
      }
    }
    if (std::isfinite(r.capacity)) {
      below.restart();
      const BedResult again =
        stdsa::exchangeBed(bed, below, load.data(), r.capacity, m.data(), b);
      double error = std::fabs(again.dz - r.dz) +
                     std::fabs(again.rock - r.rock);
      for (int k = 0; k < n; ++k) {
        error = std::max(error, std::fabs(a.active[k] - b.active[k]));
        error = std::max(error, std::fabs(a.load[k] - b.load[k]));
        error = std::max(error, std::fabs(a.down[k] - b.down[k]));
      }
      same = std::max(same, error / scale);
      ++compared;
    }
  }
  std::printf("      exchangeTo: %ld compared, %ld with rock lost, %ld could "
              "not reach the height\n", compared, rocky, limited);
  test::check("exchangeTo: balance of each type", balance, 1.0e-15);
  test::check("exchangeTo: change of height as returned", reached, 2.0e-15);
  test::check("exchangeTo: most negative value", lowest, 0.0);
  test::check("exchangeTo against exchange", same, 1.0e-12);
  test::check("exchangeTo: not reached only if all that can move left", part,
              0.0);
}

void limits() {
  test::Random random(4);
  double error = 0.0;
  double column = 0.0;
  double balance = 0.0;
  long rises = 0;
  long falls = 0;
  for (int i = 0; i < 40000; ++i) {
    std::vector<double> v(3), load(3), m(3);
    for (int k = 0; k < 3; ++k) {
      v[k] = random.unit();
      load[k] = random.decades(-4.0, 0.0);
      m[k] = random.decades(-2.0, 2.0);
    }
    Strata s = oneLayer(v);
    const std::vector<double> given = load;
    const Strata::Limits limit{random.decades(-5.0, -1.0),
                               random.decades(-5.0, 0.0),
                               random.below(2) == 0};
    const double capacity = random.decades(-4.0, 1.0);
    std::vector<double> free = load;
    Strata copy = s;
    const double wanted =
      copy.exchange(0, free.data(), capacity, m.data(),
                    {kInfinite, kInfinite, limit.rock}).dz;
    const BedChange change =
      s.exchange(0, load.data(), capacity, m.data(), limit);
    double expected = wanted;
    if (wanted > limit.rise) { expected = limit.rise; ++rises; }
    if (wanted < -limit.fall) { expected = -limit.fall; ++falls; }
    error = std::max(error, std::fabs(change.dz - expected));
    const auto now = test::column(s, 0);
    for (int k = 0; k < 3; ++k) {
      const double in = v[k] + given[k] + change.rock / 3.0;
      balance = std::max(balance, std::fabs(in - now[k] - load[k]) /
                                    (test::sum(v) + test::sum(given)));
    }
    column = std::max(column, std::fabs(s.deposits(0) - test::sum(v) -
                                        change.dz - change.rock));
  }
  std::printf("      limits: %ld rises and %ld falls limited\n", rises,
              falls);
  test::check("limits: height reached", error, 0.0);
  test::check("limits: change of the deposits, m", column, 1.0e-14);
  test::check("limits: volumes close", balance, 1.0e-15);
}

void makeRefuses() {
  Strata s = test::makeStrata(2, 3, 2, 2, 0.5);
  const double nan = std::numeric_limits<double>::quiet_NaN();
  const auto refused = [&](int nx, int ny, int c, int g, double depth) {
    std::string error;
    return !Strata::make(nx, ny, c, g, depth, s, error) && !error.empty() &&
           s.nx() == 2 && s.ny() == 3 && s.types() == 4;
  };
  test::check("make refuses wrong arguments",
              refused(0, 1, 1, 1, 0.1) && refused(1, -1, 1, 1, 0.1) &&
              refused(1, 1, 0, 1, 0.1) && refused(1, 1, 1, 0, 0.1) &&
              refused(1, 1, 1, 1, 0.0) && refused(1, 1, 1, 1, -1.0) &&
              refused(1, 1, 1, 1, nan) && refused(1, 1, 1, 1, kInfinite) &&
              refused(2000000000, 2000000000, 9, 9, 0.1));
  std::string error;
  const double wrong[4] = {0.5, 0.6, -0.1, 0.0};
  const double little[4] = {0.5, 0.1, 0.1, 0.0};
  test::check("setRock refuses wrong fractions",
              !s.setRock(1, wrong, error) && !s.setRock(1, little, error) &&
              s.rock(1)[0] == 0.25 && s.rock(1)[3] == 0.25);
}

} // namespace

int main() {
  oneType();
  equalMobility();
  erosionOrder();
  longErosion();
  typeThatCannotMove();
  thinCover();
  protectedRock();
  givenHeight();
  limits();
  makeRefuses();
  return test::finish();
}

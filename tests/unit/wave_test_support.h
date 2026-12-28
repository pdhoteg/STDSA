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
    Helpers of the wave tests: a random number generator, beds, layers, and
    reference formulas written apart from the code under test, by other
    methods where there is a choice (the wave number by Newton's method on
    k from the deep-water value, Q_b by plain bisection).
\*---------------------------------------------------------------------------*/

#pragma once

#include <cmath>
#include <cstdint>
#include <string>
#include <vector>

#include "core/strata.h"
#include "core/types.h"
#include "diffusion_test_support.h"

namespace stdsa {
namespace test {

// Constants of the tests
const double kRho = 1027.0;
const double kRhoS = 2650.0;
const double kNu = 1.36e-6;
const double kG = 9.81;
const double kPi = 3.14159265358979323846;
const double kKa = 3.15576e10;

/// Deterministic generator (64-bit linear congruential, Knuth's MMIX
/// constants), so that every run sees the same beds
class Random {
public:
  explicit Random(std::uint64_t seed) : state_(seed) {}
  double uniform() {
    state_ = state_ * 6364136223846793005ULL + 1442695040888963407ULL;
    return static_cast<double>(state_ >> 11) * (1.0 / 9007199254740992.0);
  }
  double range(double a, double b) { return a + (b - a) * uniform(); }

private:
  std::uint64_t state_;
};

/// Wave number by Newton's method on k, from the deep-water k
inline double refK(double period, double h) {
  const double w = 2.0 * kPi / period;
  double k = w * w / kG;
  if (k * h > 20.0) return k;
  k = w / std::sqrt(kG * h) > k ? w / std::sqrt(kG * h) : k;  // shallow start
  for (int i = 0; i < 200; ++i) {
    const double t = std::tanh(k * h);
    const double f = kG * k * t - w * w;
    const double fp = kG * t + kG * k * h * (1.0 - t * t);
    const double next = k - f / fp;
    if (std::fabs(next - k) <= 1e-15 * k) { k = next; break; }
    k = next;
  }
  return k;
}

inline double refCg(double period, double h) {
  const double k = refK(period, h);
  const double w = 2.0 * kPi / period;
  const double kh = k * h;
  const double n = kh > 20.0 ? 0.5 : 0.5 * (1.0 + 2.0 * kh / std::sinh(2.0 * kh));
  return n * w / k;
}

inline double refGamma(double hs, double period) {
  const double l0 = kG * period * period / (2.0 * kPi);
  return 0.5 + 0.4 * std::tanh(33.0 * (hs / std::sqrt(2.0)) / l0);
}

inline double refHm(double k, double h, double gamma) {
  return 0.88 / k * std::tanh(gamma * k * h / 0.88);
}

/// Q_b by bisection of 1 - Q + b² ln Q on (0, b²)
inline double refQb(double b) {
  if (b <= 0.2) return 0.0;
  if (b >= 1.0) return 1.0;
  const double b2 = b * b;
  double lo = 0.0, hi = b2;
  for (int i = 0; i < 200; ++i) {
    const double mid = 0.5 * (lo + hi);
    if (mid == lo || mid == hi) break;
    const double g = 1.0 - mid + b2 * std::log(mid);
    if (g < 0.0) lo = mid; else hi = mid;
  }
  return 0.5 * (lo + hi);
}

inline double refSwart(double ub, double period, double ks) {
  const double a = ub * period / (2.0 * kPi);
  const double r = a / ks;
  // Swart (1974), eq. 6.73
  if (r <= 1.57) return 0.3;
  return std::exp(5.213 * std::pow(r, -0.194) - 5.977);
}

/// Layers on rock: `deposit` metres of an even mix of the classes over
/// each node, except where `bare` says so. Rock sheds all classes evenly.
inline bool makeLayers(int nx, int ny, int classes, int sources,
                       double active, const Grid& deposit, Strata& strata,
                       Random& random, std::string& error) {
  if (!Strata::make(nx, ny, classes, sources, active, strata, error))
    return false;
  const int types = classes * sources;
  std::vector<double> rock(types, 1.0 / types), v(types);
  strata.beginLayer();
  for (long i = 0; i < static_cast<long>(nx) * ny; ++i) {
    if (!strata.setRock(i, rock.data(), error)) return false;
    if (!(deposit[i] > 0.0)) continue;
    double total = 0.0;
    for (int t = 0; t < types; ++t) {
      v[t] = 0.2 + random.uniform();
      total += v[t];
    }
    for (int t = 0; t < types; ++t) v[t] *= deposit[i] / total;
    strata.layDown(i, v.data());
  }
  strata.beginLayer();
  return true;
}

/// Bed with a slope toward the east, bumps (shoals) and islands
inline Grid randomBed(int nx, int ny, double cellside, Random& random,
                      int bumps) {
  Grid bed(nx, ny);
  const double depth = random.range(15.0, 40.0);
  const double slope = random.range(0.0, 1.5) * depth / ((nx - 1) * cellside);
  std::vector<double> bx(bumps), by(bumps), bh(bumps), bw(bumps);
  for (int b = 0; b < bumps; ++b) {
    bx[b] = random.range(0, nx - 1) * cellside;
    by[b] = random.range(0, ny - 1) * cellside;
    bh[b] = random.range(0.3, 1.4) * depth;
    bw[b] = random.range(2.0, 8.0) * cellside;
  }
  for (int iy = 0; iy < ny; ++iy) {
    for (int ix = 0; ix < nx; ++ix) {
      const double x = ix * cellside, y = iy * cellside;
      double z = -depth + slope * x;
      for (int b = 0; b < bumps; ++b) {
        const double r2 = ((x - bx[b]) * (x - bx[b]) + (y - by[b]) * (y - by[b])) /
                          (bw[b] * bw[b]);
        z += bh[b] * std::exp(-r2);
      }
      bed(ix, iy) = z;
    }
  }
  return bed;
}

}  // namespace test
}  // namespace stdsa

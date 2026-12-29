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
    Sediment moved by waves

    Bailard (1981), its two down-slope terms, for u = u_b cos(omega t):
      K = S rho c_f [eps_B <|u|³> / tan² phi + eps_S² <|u|⁵> / W²]
          / ((rho_s - rho) g (1 - p)),
    <|u|³> = 4 u_b³ / (3 pi), <|u|⁵> = 16 u_b⁵ / (15 pi), c_f = f_w / 2.

    Threads: the diffusivity of each node is computed from its own values
    only, the conditions summed in their order.
\*---------------------------------------------------------------------------*/

#include "processes/wave_transport.h"

#include <algorithm>
#include <cmath>
#include <limits>
#include <numeric>

#include "core/detmath.h"
#include "processes/piecewise.h"
#include "processes/wave_physics.h"

namespace stdsa {

using namespace wave;

namespace {

// Grids with fewer rows run on one thread
const int kParallelRows = 16;

// Running volume fraction at which a class is the median
const double kMedian = 0.5;

// Period averages of the powers of |cos|: <|cos|³> = 4 / (3 pi),
// <|cos|⁵> = 16 / (15 pi), <cos²> = 1/2
const double kCube = 4.0 / (3.0 * kPi);
const double kFifth = 16.0 / (15.0 * kPi);
const double kSquare = 0.5;

// Swart's f_w between 2^e and 2^(e + 1) for r = A / k_s, e from 0 to 39
// (r up to 1e12; beyond, it is found directly): one piecewise polynomial for
// each doubling of r, since f_w goes with a power of r. With 16 intervals
// its largest relative error is 1e-14
const int kDoublings = 40;
const int kFrictionIntervals = 16;

/// f_w for r > kSwartLimit (Swart 1974, eq. 6.73)
double swartLaw(double r) {
  return dm::exp(kSwartExpFactor * dm::pow(r, kSwartExponent) -
                 kSwartOffset);
}

std::vector<Piecewise<1>> frictionTables() {
  std::vector<Piecewise<1>> tables;
  for (int e = 0; e < kDoublings; ++e)
    // r = m 2^(e + 1), with m from 1/2 to 1 as std::frexp gives it
    tables.emplace_back(0.5, 1.0, kFrictionIntervals,
                        [e](double m, double* out) {
                          out[0] = swartLaw(std::ldexp(m, e + 1));
                        });
  return tables;
}

/// (rho_s - rho) g (1 - p): the weight of a unit of bed under water
double weight(double porosity) {
  return (kRhoGrain - kRho) * kGravity * (1.0 - porosity);
}

}  // namespace

double swartFriction(double orbital, double period, double roughness) {
  const double excursion = orbital * period / (2.0 * kPi);
  if (!(excursion > 0.0)) return kSwartRough;
  const double r = roughness > 0.0
                       ? excursion / roughness
                       : std::numeric_limits<double>::infinity();
  if (r <= kSwartLimit) return kSwartRough;
  static const std::vector<Piecewise<1>> tables = frictionTables();
  int exponent = 0;
  const double m = std::frexp(r, &exponent);
  if (exponent > kDoublings || !std::isfinite(r)) return swartLaw(r);
  double fw;
  tables[exponent - 1].values(m, &fw);
  return fw;
}

double settlingSpeed(double diameter, double own_speed) {
  if (own_speed > 0.0) return own_speed;
  const double d = std::max(diameter, kFinestSand);
  const double dstar =
      d * std::cbrt(kGravity * (kRhoGrain / kRho - 1.0) /
                    (kViscosity * kViscosity));
  return kViscosity / d *
         (std::sqrt(kSoulsbyA * kSoulsbyA +
                    kSoulsbyB * dstar * dstar * dstar) -
          kSoulsbyA);
}

double bailardDiffusivity(double orbital, double friction, double settling,
                          double porosity) {
  if (!(orbital > 0.0)) return 0.0;
  const double u = orbital;
  const double u3 = u * u * u;
  const double cf = friction / 2.0;
  const double bed = kEpsilonB * kCube * u3 / (kTanPhi * kTanPhi);
  const double suspended =
      kEpsilonS * kEpsilonS * kFifth * u3 * u * u / (settling * settling);
  return kSecondsPerKa * kRho * cf * (bed + suspended) / weight(porosity);
}

double bailardLongshore(double orbital, double friction, double settling,
                        double porosity) {
  if (!(orbital > 0.0)) return 0.0;
  const double u = orbital;
  const double cf = friction / 2.0;
  const double bed = kEpsilonB * kSquare * u * u / kTanPhi;
  const double suspended = kEpsilonS * kCube * u * u * u / settling;
  return kSecondsPerKa * kRho * cf * (bed + suspended) / weight(porosity);
}

void bedRoughness(const Strata& strata, const std::vector<double>& diameter,
                  const std::vector<double>& class_roughness, Grid& ks) {
  const int nx = strata.nx(), ny = strata.ny();
  const int classes = strata.classes(), sources = strata.sources();
  const int types = strata.types();
  ks.zeros(nx, ny);
  // Classes by diameter, ties by number
  std::vector<int> order(classes);
  std::iota(order.begin(), order.end(), 0);
  std::stable_sort(order.begin(), order.end(), [&](int a, int b) {
    return diameter[a] < diameter[b];
  });
  std::vector<double> rough(classes);
  for (int k = 0; k < classes; ++k) {
    const double own = k < static_cast<int>(class_roughness.size())
                           ? class_roughness[k]
                           : 0.0;
    rough[k] = own > 0.0 ? own : kRoughnessPerDiameter * diameter[k];
  }
#ifdef _OPENMP
#pragma omp parallel for schedule(static) if (ny >= kParallelRows)
#endif
  for (int iy = 0; iy < ny; ++iy) {
    std::vector<double> fractions(types), share(classes);
    for (int ix = 0; ix < nx; ++ix) {
      const long i = ix + static_cast<long>(iy) * nx;
      // Active layer and bare rock as they show at the surface
      strata.surface(i, fractions.data());
      std::fill(share.begin(), share.end(), 0.0);
      double total = 0.0;
      for (int t = 0; t < types; ++t) {
        share[t / sources] += fractions[t];
        total += fractions[t];
      }
      int median = order[classes - 1];
      double running = 0.0;
      for (int k : order) {
        running += share[k];
        if (running >= kMedian * total) {
          median = k;
          break;
        }
      }
      ks[i] = rough[median];
    }
  }
}

std::vector<DepthTable> depthTables(
    const std::vector<WaveCondition>& conditions) {
  std::vector<DepthTable> tables;
  tables.reserve(conditions.size());
  for (const WaveCondition& c : conditions) {
    tables.emplace_back(c.period, breakerIndex(c.height, c.period));
  }
  return tables;
}

void waveDiffusivity(const std::vector<WaveCondition>& conditions,
                     const std::vector<DepthTable>& tables,
                     const std::vector<WaveFieldResult>& fields,
                     const std::vector<double>& settling,
                     const std::vector<double>& porosity, const Grid& ks,
                     double sea_level, const Grid& top, int classes,
                     double* d) {
  const int nx = static_cast<int>(top.n_rows);
  const int ny = static_cast<int>(top.n_cols);
  const std::size_t count =
      std::min({conditions.size(), fields.size(), tables.size()});
#ifdef _OPENMP
#pragma omp parallel for schedule(static) if (ny >= kParallelRows)
#endif
  for (int iy = 0; iy < ny; ++iy) {
    for (int ix = 0; ix < nx; ++ix) {
      const long i = ix + static_cast<long>(iy) * nx;
      double* out = d + i * classes;
      std::fill(out, out + classes, 0.0);
      const double h = sea_level - top[i];
      if (!(h > 0.0)) continue;  // dry: the waves build nothing above sea
      for (std::size_t c = 0; c < count; ++c) {
        double hrms = fields[c].hrms[i];
        if (!(hrms > 0.0)) continue;
        const double period = conditions[c].period;
        const WaveAtDepth w = tables[c].at(h);
        hrms = std::min(hrms, w.largest);
        const double ub = 0.5 * tables[c].omega() * hrms * w.per_sinh;
        const double fw = swartFriction(ub, period, ks[i]);
        const double tau = conditions[c].share;
        for (int kk = 0; kk < classes; ++kk) {
          out[kk] += tau * bailardDiffusivity(ub, fw, settling[kk],
                                              porosity[kk]);
        }
      }
    }
  }
}

void waveDiffusivity(const std::vector<WaveCondition>& conditions,
                     const std::vector<WaveFieldResult>& fields,
                     const std::vector<double>& settling,
                     const std::vector<double>& porosity, const Grid& ks,
                     double sea_level, const Grid& top, int classes,
                     double* d) {
  waveDiffusivity(conditions, depthTables(conditions), fields, settling,
                  porosity, ks, sea_level, top, classes, d);
}

void shoreDirection(const std::vector<WaveCondition>& conditions,
                    const std::vector<DepthTable>& tables,
                    const std::vector<WaveFieldResult>& fields,
                    const std::vector<double>& settling,
                    const std::vector<double>& porosity, const Grid& ks,
                    double sea_level, const Grid& top, int classes,
                    ShoreDirection& direction) {
  const int nx = static_cast<int>(top.n_rows);
  const int ny = static_cast<int>(top.n_cols);
  const long n = static_cast<long>(nx) * ny;
  direction.x.assign(n * classes, 0.0);
  direction.y.assign(n * classes, 0.0);
  const std::size_t count =
      std::min({conditions.size(), fields.size(), tables.size()});
#ifdef _OPENMP
#pragma omp parallel for schedule(static) if (ny >= kParallelRows)
#endif
  for (int iy = 0; iy < ny; ++iy) {
    std::vector<double> sum(classes);
    for (int ix = 0; ix < nx; ++ix) {
      const long i = ix + static_cast<long>(iy) * nx;
      const double h = sea_level - top[i];
      if (!(h > 0.0)) continue;
      double* ex = &direction.x[i * classes];
      double* ey = &direction.y[i * classes];
      std::fill(sum.begin(), sum.end(), 0.0);
      for (std::size_t c = 0; c < count; ++c) {
        const WaveFieldResult& f = fields[c];
        double hrms = f.hrms[i];
        if (!(hrms > 0.0)) continue;
        const double w = f.contours[i];
        double vx = w * f.normal_x[i] + (1.0 - w) * f.dir_x[i];
        double vy = w * f.normal_y[i] + (1.0 - w) * f.dir_y[i];
        const double length = std::hypot(vx, vy);
        if (!(length > 0.0)) continue;
        vx /= length;
        vy /= length;
        hrms = std::min(hrms, tables[c].largestHeight(h));
        const double ub = tables[c].orbital(hrms, h);
        const double fw = swartFriction(ub, conditions[c].period, ks[i]);
        const double tau = conditions[c].share;
        for (int k = 0; k < classes; ++k) {
          const double kc =
              tau * bailardDiffusivity(ub, fw, settling[k], porosity[k]);
          ex[k] += kc * vx;
          ey[k] += kc * vy;
          sum[k] += kc;
        }
      }
      for (int k = 0; k < classes; ++k) {
        if (sum[k] > 0.0) {
          ex[k] /= sum[k];
          ey[k] /= sum[k];
        } else {
          ex[k] = ey[k] = 0.0;
        }
      }
    }
  }
}

}  // namespace stdsa

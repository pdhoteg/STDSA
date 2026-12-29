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
    Tests of the longshore current
\*---------------------------------------------------------------------------*/

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <string>
#include <vector>

#include "processes/longshore_current.h"
#include "processes/wave_field.h"
#include "processes/wave_physics.h"
#include "wave_test_support.h"

using namespace stdsa;
using namespace stdsa::test;

namespace {

const int kNx = 101, kNy = 11;
const double kDx = 5.0;

/// Plane 1:50 from 10 m depth at the west edge to the shore at the east
Grid plane() {
  Grid bed(kNx, kNy);
  for (int iy = 0; iy < kNy; ++iy)
    for (int ix = 0; ix < kNx; ++ix) bed(ix, iy) = -10.0 + ix * kDx / 50.0;
  return bed;
}

bool current(const Grid& bed, double offNormal, double mixing, Grid& vx,
             Grid& vy, std::vector<WaveCondition>& conditions,
             std::vector<WaveFieldResult>& fields, Checks& check) {
  WaveCondition c;
  c.azimuth = 270.0 + offNormal;
  c.height = 1.0;
  c.period = 8.0;
  conditions = {c};
  fields.resize(1);
  Grid rough(kNx, kNy);
  rough.fill(0.001);
  WaveFieldSettings ws;
  ws.cellside = kDx;
  std::string error;
  if (!check(waveField(bed, rough, c, ws, fields[0], error), error))
    return false;
  CurrentSettings cs;
  cs.cellside = kDx;
  cs.mixing = mixing;
  return check(longshoreCurrent(bed, conditions, fields, cs, vx, vy, error),
               error);
}

int plane30() {
  Checks check;
  Grid vx, vy;
  std::vector<WaveCondition> conditions;
  std::vector<WaveFieldResult> fields;
  const Grid bed = plane();

  // M = 0: V = (pi / 2) G / (rho c_f u_*) at each node
  if (!current(bed, 30.0, 0.0, vx, vy, conditions, fields, check)) return 1;
  const WaveFieldResult& f = fields[0];
  double worst = 0.0, largest = 0.0;
  for (int iy = 0; iy < kNy; ++iy)
    for (int ix = 0; ix < kNx; ++ix) {
      double expected = 0.0;
      if (-bed(ix, iy) > 0.0) {
        const double tx = -f.normal_y(ix, iy), ty = f.normal_x(ix, iy);
        const double along = f.dir_x(ix, iy) * tx + f.dir_y(ix, iy) * ty;
        const double g = (f.breaking(ix, iy) + f.bed_loss(ix, iy)) /
                         f.celerity(ix, iy) * along * ty;
        const double ustar = std::max(f.orbital(ix, iy), wave::kLeastFrictionSpeed);
        expected = kPi / 2.0 * g / (kRho * f.friction(ix, iy) / 2.0 * ustar);
      }
      worst = std::max({worst, std::fabs(vy(ix, iy) - expected),
                        std::fabs(vx(ix, iy))});
      largest = std::max(largest, std::fabs(expected));
    }
  std::printf("M = 0: largest V %.4f m/s, largest difference %.2e m/s "
              "(1e-10)\n", largest, worst);
  check(worst <= 1e-10, "M = 0: V = (pi/2) G / (rho c_f u_*)");

  // M = 0.5 against the 1-D system of the same balance, solved
  // directly
  const double mixing = 0.5;
  if (!current(bed, 30.0, mixing, vx, vy, conditions, fields, check))
    return 1;
  const WaveFieldResult& g = fields[0];
  const int row = kNy / 2;
  std::vector<double> kappa(kNx, 0.0), r(kNx, 0.0), b(kNx, 0.0);
  std::vector<char> wet(kNx, 0);
  for (int ix = 0; ix < kNx; ++ix) {
    const double h = -bed(ix, row);
    if (!(h > 0.0)) continue;
    wet[ix] = 1;
    kappa[ix] = kRho * mixing * h * h * std::cbrt(g.breaking(ix, row) / kRho);
    r[ix] = kRho * (2.0 / kPi) * g.friction(ix, row) / 2.0 *
            std::max(g.orbital(ix, row), wave::kLeastFrictionSpeed);
    const double along = g.dir_y(ix, row) * g.normal_x(ix, row) -
                         g.dir_x(ix, row) * g.normal_y(ix, row);
    b[ix] = (g.breaking(ix, row) + g.bed_loss(ix, row)) / g.celerity(ix, row) *
            along * g.normal_x(ix, row);
  }
  // Tridiagonal: lower, main, upper; Thomas' algorithm
  std::vector<double> lo(kNx, 0.0), mid(kNx, 0.0), up(kNx, 0.0), v(kNx, 0.0);
  for (int ix = 0; ix < kNx; ++ix) {
    if (!wet[ix]) { mid[ix] = 1.0; b[ix] = 0.0; continue; }
    mid[ix] = r[ix];
    for (int j : {ix - 1, ix + 1}) {
      if (j < 0 || j >= kNx) continue;
      const double a = 0.5 * (kappa[ix] + kappa[j]) / (kDx * kDx);
      mid[ix] += a;
      if (wet[j]) (j < ix ? lo[ix] : up[ix]) = -a;
    }
  }
  for (int ix = 1; ix < kNx; ++ix) {
    const double m = lo[ix] / mid[ix - 1];
    mid[ix] -= m * up[ix - 1];
    b[ix] -= m * b[ix - 1];
  }
  v[kNx - 1] = b[kNx - 1] / mid[kNx - 1];
  for (int ix = kNx - 2; ix >= 0; --ix) v[ix] = (b[ix] - up[ix] * v[ix + 1]) / mid[ix];
  double worst1 = 0.0, largest1 = 0.0;
  for (int iy = 0; iy < kNy; ++iy)
    for (int ix = 0; ix < kNx; ++ix) {
      worst1 = std::max(worst1, std::fabs(vy(ix, iy) - v[ix]));
      largest1 = std::max(largest1, std::fabs(v[ix]));
    }
  std::printf("M = 0.5: largest V %.4f m/s, largest difference from the 1-D "
              "solution %.2e of it (1e-6)\n", largest1, worst1 / largest1);
  check(worst1 <= 1e-6 * largest1, "M = 0.5 against the 1-D solution");
  return check.result();
}

int normal() {
  Checks check;
  Grid vx, vy;
  std::vector<WaveCondition> conditions;
  std::vector<WaveFieldResult> fields;
  if (!current(plane(), 0.0, 1.0, vx, vy, conditions, fields, check))
    return 1;
  const double largest = std::max(arma::abs(vx).max(), arma::abs(vy).max());
  std::printf("normal waves: largest |V| %.2e m/s (1e-12)\n", largest);
  check(largest <= 1e-12, "V = 0");
  return check.result();
}

/// One node of the beach raised to just below the sea. The waves give it
/// all they lose on the way there, whatever its depth, and the friction goes
/// to 0 with the depth: the speed must not grow in thinner water, but go to 0
int thinWater() {
  Checks check;
  const int ix = 60, iy = kNy / 2;  // where the beach is 4 m deep
  const std::vector<double> depths = {1.0,    0.5,    0.2,    0.1,
                                      0.05,   1.0e-2, 1.0e-3, 1.0e-4,
                                      1.0e-5, 1.0e-6, 1.0e-9};
  for (double mixing : {0.0, 0.5}) {
    std::vector<double> speed;
    for (double d : depths) {
      Grid bed = plane(), vx, vy;
      bed(ix, iy) = -d;
      std::vector<WaveCondition> conditions;
      std::vector<WaveFieldResult> fields;
      if (!current(bed, 30.0, mixing, vx, vy, conditions, fields, check))
        return 1;
      speed.push_back(std::hypot(vx(ix, iy), vy(ix, iy)));
    }
    std::printf("M = %.1f, speed in m/s at depth in m:", mixing);
    for (std::size_t i = 0; i < depths.size(); ++i)
      std::printf(" %.3g (%.0e)", speed[i], depths[i]);
    std::printf("\n");
    const std::size_t from = 3;  // the depth of 0.1 m, where the fade begins
    check(speed[from] > 0.0, "there is a current at 0.1 m");
    for (std::size_t i = from + 1; i < depths.size(); ++i)
      check(speed[i] < speed[i - 1] || speed[i] < 0.02 * speed[from],
            "the thinner the water, the slower");
    // Without mixing nothing but the push moves the node
    if (mixing == 0.0)
      check(speed.back() < 1.0e-6 * speed[from], "V = 0 at depth 0");
  }
  return check.result();
}

}  // namespace

int main(int argc, char** argv) {
  const std::string name = argc > 1 ? argv[1] : "";
  if (name == "current_plane") return plane30();
  if (name == "current_normal") return normal();
  if (name == "current_thin") return thinWater();
  std::printf("unknown case '%s'\n", name.c_str());
  return 2;
}

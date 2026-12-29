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
    Longshore current. The sediment
    it carries is routed in wave_routing.cxx.

    Current: for each component, -div(rho h nu_t grad V) + R V = G with
    R = sum tau rho (2/pi) c_f u_*, finite volumes on the faces between
    nodes, the face coefficient the mean of its two nodes (a dry node
    counts with 0 and holds V = 0), no face beyond the grid edges. In less
    than 0.1 m of water the push G fades out with the depth. The system is
    solved as in core/five_point.h.
\*---------------------------------------------------------------------------*/

#include "processes/longshore_current.h"

#include <algorithm>
#include <cmath>

#include "core/five_point.h"
#include "processes/wave_physics.h"

namespace stdsa {

using namespace wave;

namespace {

// Below this depth the push of the waves fades out with the depth, in a
// straight line to 0, m. The waves give a node all they lose on the way to
// it, however little water it has, so the push stays when the depth goes to
// 0. The friction falls about with the square root of the depth, and the
// speed, push over friction, would rise as its inverse. With the fade the
// push falls faster than the friction, and the speed goes to 0. The depth is
// a choice, the one at which the faces of the routing begin to close
const double kPushDepth = 0.1;

bool sameSize(const Grid& a, int nx, int ny) {
  return static_cast<int>(a.n_rows) == nx && static_cast<int>(a.n_cols) == ny;
}

bool checkFields(const std::vector<WaveCondition>& conditions,
                 const std::vector<WaveFieldResult>& fields, int nx, int ny,
                 std::string& error) {
  if (conditions.size() != fields.size()) {
    error = "there must be one wave field for each wave condition";
    return false;
  }
  for (const WaveFieldResult& f : fields) {
    if (!sameSize(f.hrms, nx, ny) || !sameSize(f.orbital, nx, ny) ||
        !sameSize(f.friction, nx, ny) || !sameSize(f.breaking, nx, ny) ||
        !sameSize(f.bed_loss, nx, ny) || !sameSize(f.dir_x, nx, ny) ||
        !sameSize(f.dir_y, nx, ny) || !sameSize(f.celerity, nx, ny) ||
        !sameSize(f.normal_x, nx, ny) || !sameSize(f.normal_y, nx, ny) ||
        !sameSize(f.contours, nx, ny)) {
      error = "a wave field does not have the size of the grid";
      return false;
    }
  }
  return true;
}

}  // namespace

// Current -------------------------------------------------------------------

bool longshoreCurrent(const Grid& bed,
                      const std::vector<WaveCondition>& conditions,
                      const std::vector<WaveFieldResult>& fields,
                      const CurrentSettings& settings, Grid& vx, Grid& vy,
                      std::string& error) {
  const int nx = static_cast<int>(bed.n_rows);
  const int ny = static_cast<int>(bed.n_cols);
  if (nx < 1 || ny < 1 || !bed.is_finite()) {
    error = "the longshore current needs a grid with nodes and a bed";
    return false;
  }
  if (!(settings.cellside > 0.0) || !std::isfinite(settings.sea_level) ||
      !(settings.mixing >= 0.0) || !std::isfinite(settings.mixing)) {
    error = "the longshore current needs a cell side above 0, a sea level "
            "and a mixing of at least 0";
    return false;
  }
  if (!checkFields(conditions, fields, nx, ny, error)) return false;

  const long n = static_cast<long>(nx) * ny;
  const double area = settings.cellside * settings.cellside;
  std::vector<double> gx(n, 0.0), gy(n, 0.0), friction(n, 0.0), mix(n, 0.0);
  std::vector<char> wet(n, 0);
  for (long i = 0; i < n; ++i) {
    const double h = settings.sea_level - bed[i];
    if (!(h > 0.0)) continue;
    const double fade = std::min(1.0, h / kPushDepth);
    double breaking = 0.0;
    for (std::size_t c = 0; c < fields.size(); ++c) {
      const WaveFieldResult& f = fields[c];
      const double tau = conditions[c].share;
      const double loss = f.breaking[i] + f.bed_loss[i];
      const double cel = f.celerity[i];
      if (cel > 0.0 && loss > 0.0) {
        // Tangent of the contours: n turned by 90 degrees
        const double tx = -f.normal_y[i], ty = f.normal_x[i];
        const double along = f.dir_x[i] * tx + f.dir_y[i] * ty;
        // Weighted by the flat-bed blend w of the angle:
        // where the contours come from rounding they drive nothing
        const double force =
            fade * (tau * (loss / cel) * along * f.contours[i]);
        gx[i] += force * tx;
        gy[i] += force * ty;
      }
      const double cf = f.friction[i] / 2.0;
      const double ustar = std::max(f.orbital[i], kLeastFrictionSpeed);
      friction[i] += tau * kRho * (2.0 / kPi) * cf * ustar;
      breaking += tau * f.breaking[i];
    }
    if (!(friction[i] > 0.0)) continue;  // no waves at all: V = 0
    wet[i] = 1;
    // rho h nu_t, nu_t = M h (D_b / rho)^(1/3) (Battjes 1975)
    mix[i] = kRho * settings.mixing * h * h * std::cbrt(breaking / kRho);
  }

  FivePoint m(nx, ny);
  for (long i = 0; i < n; ++i) {
    if (!wet[i]) {
      m.diag[i] = 1.0;
      gx[i] = gy[i] = 0.0;
    } else {
      m.diag[i] += friction[i];
    }
  }
  const auto face = [&](long i, long j, std::vector<double>& coupling) {
    if (!wet[i] && !wet[j]) return;
    const double a = 0.5 * (mix[i] + mix[j]) / area;  // mean of the two nodes
    if (!(a > 0.0)) return;
    if (wet[i] && wet[j]) {
      coupling[i] = a;
      m.diag[i] += a;
      m.diag[j] += a;
    } else if (wet[i]) {
      m.diag[i] += a;  // V = 0 at the dry node
    } else {
      m.diag[j] += a;
    }
  };
  for (long i = 0; i < n; ++i) {
    const int ix = static_cast<int>(i % nx);
    if (ix + 1 < nx) face(i, i + 1, m.east);
    if (i + nx < n) face(i, i + nx, m.north);
  }
  m.factor();

  std::vector<double> x;
  vx.zeros(nx, ny);
  vy.zeros(nx, ny);
  if (!m.solve(gx, x)) {
    error = "the longshore current did not converge";
    return false;
  }
  std::copy(x.begin(), x.end(), vx.memptr());
  if (!m.solve(gy, x)) {
    error = "the longshore current did not converge";
    return false;
  }
  std::copy(x.begin(), x.end(), vy.memptr());
  return true;
}

}  // namespace stdsa

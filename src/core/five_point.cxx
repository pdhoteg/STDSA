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
    Symmetric systems with five points
\*---------------------------------------------------------------------------*/

#include "core/five_point.h"

#include <cmath>
#include <cstddef>

namespace stdsa {

namespace {

// Relative residual at which conjugate gradients stop
const double kResidual = 1.0e-12;

double dot(const std::vector<double>& a, const std::vector<double>& b) {
  double s = 0.0;
  for (std::size_t i = 0; i < a.size(); ++i) s += a[i] * b[i];
  return s;
}

}  // namespace

FivePoint::FivePoint(int nx_, int ny_)
    : nx(nx_), ny(ny_), diag(static_cast<std::size_t>(nx_) * ny_, 0.0),
      east(diag), north(diag) {}

void FivePoint::multiply(const std::vector<double>& p,
                         std::vector<double>& q) const {
  const long n = static_cast<long>(nx) * ny;
  for (long i = 0; i < n; ++i) {
    const int ix = static_cast<int>(i % nx);
    double v = diag[i] * p[i];
    if (ix > 0) v -= east[i - 1] * p[i - 1];
    if (ix + 1 < nx) v -= east[i] * p[i + 1];
    if (i >= nx) v -= north[i - nx] * p[i - nx];
    if (i + nx < n) v -= north[i] * p[i + nx];
    q[i] = v;
  }
}

void FivePoint::factor(double dropped) {
  const long n = static_cast<long>(nx) * ny;
  pivot_.assign(n, 0.0);
  for (long i = 0; i < n; ++i) {
    const int ix = static_cast<int>(i % nx);
    double d = diag[i];
    if (ix > 0) d -= east[i - 1] * east[i - 1] / pivot_[i - 1];
    if (i >= nx) d -= north[i - nx] * north[i - nx] / pivot_[i - nx];
    if (dropped > 0.0) {
      // Each earlier node couples its east and its north neighbour; the
      // factor has no place for that, so both pivots get it
      if (ix > 0 && i - 1 + nx < n)
        d -= dropped * east[i - 1] * north[i - 1] / pivot_[i - 1];
      if (i >= nx && ix + 1 < nx)
        d -= dropped * north[i - nx] * east[i - nx] / pivot_[i - nx];
    }
    pivot_[i] = d;
  }
}

void FivePoint::precondition(const std::vector<double>& r,
                             std::vector<double>& z) const {
  const long n = static_cast<long>(nx) * ny;
  for (long i = 0; i < n; ++i) {
    const int ix = static_cast<int>(i % nx);
    double v = r[i];
    if (ix > 0) v += east[i - 1] * z[i - 1];
    if (i >= nx) v += north[i - nx] * z[i - nx];
    z[i] = v / pivot_[i];
  }
  for (long i = n - 1; i >= 0; --i) {
    const int ix = static_cast<int>(i % nx);
    double v = 0.0;
    if (ix + 1 < nx) v += east[i] * z[i + 1];
    if (i + nx < n) v += north[i] * z[i + nx];
    z[i] += v / pivot_[i];
  }
}

/// Preconditioned conjugate gradients from x = 0
bool FivePoint::solve(const std::vector<double>& b,
                      std::vector<double>& x) const {
  const long n = static_cast<long>(b.size());
  x.assign(n, 0.0);
  const double bnorm = std::sqrt(dot(b, b));
  if (!(bnorm > 0.0)) return true;
  std::vector<double> r = b, z(n), p(n), q(n);
  precondition(r, z);
  p = z;
  double rz = dot(r, z);
  const long limit = 10 * n + 100;  // far above the iterations of an SPD system
  for (long it = 0; it < limit; ++it) {
    multiply(p, q);
    const double alpha = rz / dot(p, q);
    for (long i = 0; i < n; ++i) {
      x[i] += alpha * p[i];
      r[i] -= alpha * q[i];
    }
    if (std::sqrt(dot(r, r)) <= kResidual * bnorm) return true;
    precondition(r, z);
    const double next = dot(r, z);
    const double beta = next / rz;
    rz = next;
    for (long i = 0; i < n; ++i) p[i] = z[i] + beta * p[i];
  }
  return false;
}

}  // namespace stdsa

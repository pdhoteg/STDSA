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
    Chebyshev series of phi1 on [-beta, 0]

    With N points theta_j = pi (2j + 1) / (2N), x_j = cos(theta_j), the
    coefficients of the interpolating series are

        c_n = (2 / N) sum_j phi1(z_j) cos(n theta_j),  a_0 = c_0 / 2,

    and z_j = beta (x_j - 1) / 2 = -beta sin^2(theta_j / 2), a form without
    the cancellation of x_j - 1 near x = 1. n theta_j is pi k / (2N) with
    k = n (2j + 1) mod 4N, so one table of 4N cosines serves all terms.
    Every second entry of the table for 2N points is the table for N, to the
    last bit, because the arguments differ by exact factors of 2. So only the
    table of the largest N so far is kept.
\*---------------------------------------------------------------------------*/

#include "core/phi_series.h"

#include <cmath>

#include "core/detmath.h"

namespace stdsa {

namespace {

const double kPi = 3.14159265358979323846;  // pi to 21 digits

// The first fit uses this many points: enough for small beta, and doubling
// from here costs at most a third more than the last fit alone.
const int kFirstPoints = 16;

// Upper bound of the points; see `fit`
const int kMostPoints = 1 << 14;

// The coefficients of the upper half are below this when the points are
// enough. Each coefficient has a rounding error below 2 eps max|phi1| =
// 4.4e-16, so the test cannot fail by rounding alone; the true coefficients
// fall faster than geometrically there, so those beyond N are smaller still.
const double kAliased = 1.0e-15;

double phi1(double z) {
  return z == 0.0 ? 1.0 : dm::expm1(z) / z;
}

} // namespace

void PhiSeries::setTable(int points) {
  if (tablePoints_ >= points) return;
  const int size = 4 * points;  // the period of k in cos(pi k / (2N))
  cosines_.resize(size);
  for (int k = 0; k < size; ++k) {
    cosines_[k] = dm::cos(kPi * k / (2.0 * points));
  }
  tablePoints_ = points;
}

/// c_k for `points` points from `values_`
double PhiSeries::coefficient(int points, int k) const {
  const int stride = tablePoints_ / points;
  const int period = 4 * tablePoints_;  // of the table
  int index = k * stride;               // k (2j + 1) mod 4N for j = 0
  const int step = 2 * index;           // below 4N
  double sum = 0.0;
  for (int j = 0; j < points; ++j) {
    sum += values_[j] * cosines_[index];
    index += step;
    if (index >= period) index -= period;
  }
  return sum * (2.0 / points);
}

bool PhiSeries::fit(double beta) {
  if (beta == beta_) return true;
  for (int n = kFirstPoints; n <= kMostPoints; n *= 2) {
    setTable(n);
    values_.resize(n);
    coefficients_.resize(n);
    for (int j = 0; j < n; ++j) {
      const double s = dm::sin(kPi * (2 * j + 1) / (4.0 * n));
      values_[j] = phi1(-beta * (s * s));
    }
    // The upper half first: one large term there shows that N is too small,
    // and it is nearly always the first one
    bool enough = true;
    for (int k = n / 2; k < n && enough; ++k) {
      coefficients_[k] = coefficient(n, k);
      enough = !(std::fabs(coefficients_[k]) > kAliased);
    }
    if (!enough) continue;
    for (int k = 0; k < n / 2; ++k) coefficients_[k] = coefficient(n, k);

    // Cut: keep a[0 .. last], with the dropped magnitudes summing to at
    // most kTail
    int last = 0;
    double dropped = 0.0;
    for (int k = n - 1; k > 0; --k) {
      dropped += std::fabs(coefficients_[k]);
      if (dropped > kTail) {
        last = k;
        break;
      }
    }
    coefficients_[0] *= 0.5;  // the first term of the cosine series
    terms_ = last + 1;
    points_ = n;
    beta_ = beta;
    return true;
  }
  beta_ = -1.0;
  return false;
}

} // namespace stdsa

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
    Chebyshev series of phi1(z) = (exp(z) - 1) / z on the interval [-beta, 0]

    Private to the diffusion solver. With x = 1 + 2 z / beta, which runs over
    [-1, 1], the series is phi1 = sum a[n] T_n(x), n = 0 .. terms() - 1.
    The coefficients come from the values of phi1 at the Chebyshev points
    (a discrete cosine sum). The number of points is doubled until the
    coefficients in the upper half are at the level of rounding, so the
    aliased part is negligible. The series is then cut where the sum of the
    magnitudes of the dropped coefficients reaches `kTail`.
\*---------------------------------------------------------------------------*/

#pragma once

#include <vector>

namespace stdsa {

class PhiSeries {
public:
  /// Sum of |a[n]| over the dropped terms that the cut allows. phi1 lies in
  /// (0, 1] and |T_n| <= 1 on [-1, 1], so this bounds the error of the
  /// series. The solver applies it to heights less their middle value, at
  /// most half the largest height difference R, so the error is at most
  /// 0.5e-13 R: half the 1e-13 R that is allowed.
  static constexpr double kTail = 1.0e-13;

  /// Fits the series for `beta` >= 0. Returns false if 2^14 points are not
  /// enough, which does not happen for beta up to 2000.
  bool fit(double beta);

  double beta() const { return beta_; }
  int terms() const { return terms_; }
  int points() const { return points_; }

  /// a[0 .. terms() - 1]; a[0] is the halved first cosine coefficient
  const double* coefficients() const { return coefficients_.data(); }

private:
  void setTable(int points);
  double coefficient(int points, int k) const;

  double beta_ = -1.0;          // no fit yet
  int terms_ = 0;
  int points_ = 0;
  int tablePoints_ = 0;         // points of `cosines_`
  std::vector<double> coefficients_;
  std::vector<double> values_;  // phi1 at the points
  std::vector<double> cosines_; // cos(pi k / (2 M)), k = 0 .. 4M - 1,
                                // M = tablePoints_
};

} // namespace stdsa

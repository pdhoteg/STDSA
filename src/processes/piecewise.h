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
    Piecewise polynomials that stand for functions that are costly to compute
    many times. The range is cut into equal intervals; on each one a
    polynomial meets the functions at Chebyshev's points, which keeps the
    error between them nearly even. Several functions of the same argument
    are found together.
\*---------------------------------------------------------------------------*/

#pragma once

#include <algorithm>
#include <vector>

#include "core/detmath.h"
#include "processes/wave_physics.h"

namespace stdsa {

/// `Functions` functions of x on [first, last]
template <int Functions>
class Piecewise {
public:
  Piecewise() = default;

  /// f(x, out) gives the values of the functions at x, first < x < last
  template <class F>
  Piecewise(double first, double last, int intervals, F&& f)
      : first_(first), per_(intervals / (last - first)),
        intervals_(intervals), pieces_(intervals) {
    // Chebyshev's points t and polynomials T_j(t), and T_j in powers of t:
    // T_0 = 1, T_1 = t, T_j = 2 t T_(j-1) - T_(j-2)
    double point[kTerms], at[kTerms][kTerms], power[kTerms][kTerms] = {};
    power[0][0] = power[1][1] = 1.0;
    for (int j = 2; j < kTerms; ++j)
      for (int p = 0; p < kTerms; ++p)
        power[j][p] = (p > 0 ? 2.0 * power[j - 1][p - 1] : 0.0) -
                      power[j - 2][p];
    for (int q = 0; q < kTerms; ++q) {
      point[q] = dm::cos(wave::kPi * (q + 0.5) / kTerms);  // 0.5: midway
      at[0][q] = 1.0;
      at[1][q] = point[q];
      for (int j = 2; j < kTerms; ++j)
        at[j][q] = 2.0 * point[q] * at[j - 1][q] - at[j - 2][q];
    }
    for (int i = 0; i < intervals; ++i) {
      double value[kTerms][Functions];
      for (int q = 0; q < kTerms; ++q)
        // 0.5: from the middle of the interval, half its width to each side
        f(first + (i + 0.5 + 0.5 * point[q]) / per_, value[q]);
      for (int k = 0; k < Functions; ++k)
        for (int j = 0; j < kTerms; ++j) {
          double sum = 0.0;
          for (int q = 0; q < kTerms; ++q) sum += value[q][k] * at[j][q];
          sum *= (j > 0 ? 2.0 : 1.0) / kTerms;
          for (int p = 0; p <= j; ++p)
            pieces_[i].factor[p][k] += sum * power[j][p];
        }
    }
  }

  /// Values of the functions at x
  void values(double x, double* out) const {
    const double place = (x - first_) * per_;
    const int i = std::min(std::max(static_cast<int>(place), 0),
                           intervals_ - 1);
    const double t = 2.0 * (place - i) - 1.0;
    const Piece& piece = pieces_[i];
    double sum[Functions];
    for (int k = 0; k < Functions; ++k) sum[k] = piece.factor[kTerms - 1][k];
    for (int p = kTerms - 2; p >= 0; --p)
      for (int k = 0; k < Functions; ++k)
        sum[k] = sum[k] * t + piece.factor[p][k];
    for (int k = 0; k < Functions; ++k) out[k] = sum[k];
  }

private:
  // Terms of a polynomial, one more than its degree. A choice: with 8 the
  // functions of the waves reach 1e-13 with 128 intervals
  static constexpr int kTerms = 8;

  /// Factors of the powers of t, -1 to 1 over the interval
  struct Piece {
    double factor[kTerms][Functions] = {};
  };

  double first_ = 0.0, per_ = 0.0;  // start, and intervals per unit of x
  int intervals_ = 0;
  std::vector<Piece> pieces_;
};

}  // namespace stdsa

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
    A quantity given by points, such as sea level against time

    Between two points the curve is a straight line; outside its range it
    keeps its first or last value. Two points at the same x are a step: at
    that x the curve has the value of the last of them.
\*---------------------------------------------------------------------------*/

#pragma once

#include <cstddef>
#include <string>
#include <utility>
#include <vector>

#include "core/types.h"

namespace stdsa {

/// Curve through points in ascending x. The functions change nothing in the
/// object, so threads can share one curve
class PiecewiseCurve {
public:
  /// A curve without points
  PiecewiseCurve() = default;

  /// Make a curve from its points. False with a message, and `curve` left as
  /// it was, if a value is not finite or an x is smaller than the one before
  static bool make(const std::vector<std::pair<double, double>>& points,
                   PiecewiseCurve& curve, std::string& error);
  static bool make(const Curve& points, PiecewiseCurve& curve,
                   std::string& error);

  bool empty() const { return x_.empty(); }

  /// Value at x; `if_empty` if there are no points
  double value(double x, double if_empty = 0) const;

  /// Integral from a to b divided by the length b - a (both finite). The
  /// order of a and b has no effect; for a = b it is the value at a
  double mean(double a, double b, double if_empty = 0) const;

  /// Whether the curve is not one straight line from a to b: a point lies
  /// between them, or the curve jumps at b
  bool bends(double a, double b) const;

  /// Mean over a time step from a to b: where the curve is straight, its
  /// value at the middle; else the mean
  double stepMean(double a, double b, double if_empty = 0) const {
    return bends(a, b) ? mean(a, b, if_empty) :
      value((a + b) / 2.0, if_empty);
  }

  /// The x of the points
  const std::vector<double>& points() const { return x_; }

private:
  /// Number of points at or before x
  std::size_t pointsUpTo(double x) const;
  /// Value at x on the straight line from point i to point i + 1
  double onSegment(std::size_t i, double x) const;

  // The x stand on their own, so that the search reads as little as possible
  std::vector<double> x_;
  std::vector<double> y_;
};

} // namespace stdsa

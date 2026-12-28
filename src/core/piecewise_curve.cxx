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
    Value and mean of a curve given by points
\*---------------------------------------------------------------------------*/

#include "core/piecewise_curve.h"

#include <algorithm>
#include <cmath>

#include "core/number_text.h"

namespace stdsa {

bool PiecewiseCurve::make(
    const std::vector<std::pair<double, double>>& points,
    PiecewiseCurve& curve, std::string& error) {
  PiecewiseCurve made;
  made.x_.reserve(points.size());
  made.y_.reserve(points.size());
  for (const auto& [x, y] : points) {
    const std::string number = std::to_string(made.x_.size() + 1);
    if (!std::isfinite(x) || !std::isfinite(y)) {
      error = "point " + number + " (x = " + numberText(x) + ", y = " +
              numberText(y) + ") of the curve is not a finite number";
      return false;
    }
    if (!made.empty() && x < made.x_.back()) {
      error = "point " + number + " of the curve has x = " + numberText(x) +
              ", smaller than x = " + numberText(made.x_.back()) +
              " of the point before it";
      return false;
    }
    made.x_.push_back(x);
    made.y_.push_back(y);
  }
  curve = std::move(made);
  return true;
}

bool PiecewiseCurve::make(const Curve& points, PiecewiseCurve& curve,
                          std::string& error) {
  std::vector<std::pair<double, double>> pairs;
  pairs.reserve(points.size());
  for (const Point& p : points) pairs.emplace_back(p.x, p.y);
  return make(pairs, curve, error);
}

std::size_t PiecewiseCurve::pointsUpTo(double x) const {
  // Bisection that halves the open part in every pass. The step is a
  // product with 0 or 1, not a jump, which the processor often guesses
  // wrongly
  const double* first = x_.data();
  std::size_t open = x_.size();
  while (open > 0) {
    const std::size_t half = open - open / 2;
    first += half * static_cast<std::size_t>(first[half - 1] <= x);
    open -= half;
  }
  return static_cast<std::size_t>(first - x_.data());
}

double PiecewiseCurve::onSegment(std::size_t i, double x) const {
  const double w = (x - x_[i]) / (x_[i + 1] - x_[i]);
  const double y = (1 - w) * y_[i] + w * y_[i + 1];
  // Rounding must not give a value outside the two points
  const auto [low, high] = std::minmax(y_[i], y_[i + 1]);
  return std::min(std::max(y, low), high);
}

double PiecewiseCurve::value(double x, double if_empty) const {
  if (empty()) return if_empty;
  if (std::isnan(x)) return x;
  const std::size_t before = pointsUpTo(x);
  if (before == 0) return y_.front();
  if (before == x_.size()) return y_.back();
  return onSegment(before - 1, x);
}

bool PiecewiseCurve::bends(double a, double b) const {
  const std::size_t n = pointsUpTo(b);
  if (n > 0 && pointsUpTo(a) < n && x_[n - 1] < b) return true;
  if (n == 0 || x_[n - 1] < b) return false;
  // A point at b: a jump there, or a point before it
  return n > 1 && x_[n - 2] > a;
}

double PiecewiseCurve::mean(double a, double b, double if_empty) const {
  if (empty()) return if_empty;
  if (a > b) std::swap(a, b);
  if (!(a < b)) return value(a);

  double integral = 0;
  double low = value(a);     // range of the curve between a and b
  double high = low;
  // Add the piece from `from` to `to`, a straight line from y0 to y1
  const auto add = [&](double from, double to, double y0, double y1) {
    integral += (to - from) * ((y0 + y1) / 2);
    low = std::min({low, y0, y1});
    high = std::max({high, y0, y1});
  };

  const std::size_t n = x_.size();
  if (a < x_.front()) {
    add(a, std::min(b, x_.front()), y_.front(), y_.front());
  }
  // Segments i to i + 1, from the one that holds a. Both ends of a piece are
  // taken on its own segment, so that a step has its own value on each side
  const std::size_t before = pointsUpTo(a);
  for (std::size_t i = before > 0 ? before - 1 : 0; i + 1 < n; ++i) {
    if (x_[i] >= b) break;
    const double from = std::max(a, x_[i]);
    const double to = std::min(b, x_[i + 1]);
    if (!(from < to)) continue;
    add(from, to, from == x_[i] ? y_[i] : onSegment(i, from),
        to == x_[i + 1] ? y_[i + 1] : onSegment(i, to));
  }
  if (b > x_.back()) {
    add(std::max(a, x_.back()), b, y_.back(), y_.back());
  }
  // A mean lies within the range of the curve; rounding must not change
  // that, so a constant curve gives exactly its constant
  return std::min(std::max(integral / (b - a), low), high);
}

} // namespace stdsa

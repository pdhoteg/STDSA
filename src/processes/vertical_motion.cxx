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
    Vertical motion of the crust: uplift and subsidence
\*---------------------------------------------------------------------------*/

#include "processes/vertical_motion.h"

#include <algorithm>
#include <cmath>

#include "core/number_text.h"

namespace stdsa {

namespace {

/// Checks the size and the values of a map
bool checkMap(const std::string& name, const Grid& map, int nx, int ny,
              std::string& error) {
  if (static_cast<int>(map.n_rows) != nx ||
      static_cast<int>(map.n_cols) != ny) {
    error = name + " has " + std::to_string(map.n_rows) + " x " +
            std::to_string(map.n_cols) + " values, the grid has " +
            std::to_string(nx) + " x " + std::to_string(ny);
    return false;
  }
  if (map.is_finite()) return true;
  error = name + " has a value that is not finite";
  return false;
}

} // namespace

void addTimes(const PiecewiseCurve& curve, double a, double b,
              std::vector<double>& times) {
  const std::vector<double>& x = curve.points();
  const auto first = std::upper_bound(x.begin(), x.end(), a);
  const auto last = std::lower_bound(first, x.end(), b);
  times.insert(times.end(), first, last);
}

void sortUnique(std::vector<double>& values) {
  std::sort(values.begin(), values.end());
  values.erase(std::unique(values.begin(), values.end()), values.end());
}

bool VerticalMotion::make(int nx, int ny,
                          const std::vector<Movement>& movements,
                          VerticalMotion& motion, std::string& error) {
  if (nx < 1 || ny < 1) {
    error = "vertical motion needs a grid with at least one node";
    return false;
  }
  for (const Movement& m : movements) {
    if (!std::isfinite(m.rate)) {
      error = "factor = " + numberText(m.rate) +
              " of the vertical motion is not a finite number";
      return false;
    }
    if (!m.map.is_empty() &&
        !checkMap("map of the vertical motion", m.map, nx, ny, error)) {
      return false;
    }
  }
  VerticalMotion made;
  made.nx_ = nx;
  made.ny_ = ny;
  made.movements_ = movements;
  motion = std::move(made);
  return true;
}

bool VerticalMotion::setEvenRate(const Grid& rate, std::string& error) {
  if (!checkMap("even rate of the crust", rate, nx_, ny_, error)) {
    return false;
  }
  even_ = rate;
  return true;
}

double VerticalMotion::moved(long node, double a, double b) const {
  double rate = evenRate(node);
  for (int k = 0; k < movements(); ++k) {
    rate += weight(k, node) * time(k).mean(a, b, 1);
  }
  return rate * (b - a);
}

Grid VerticalMotion::moved(double a, double b) const {
  Grid motion(nx_, ny_, arma::fill::zeros);
  // The mean of a curve is the same for all nodes
  for (int k = 0; k < movements(); ++k) {
    const double mean = time(k).mean(a, b, 1);
    for (arma::uword i = 0; i < motion.n_elem; ++i) {
      motion[i] += weight(k, static_cast<long>(i)) * mean;
    }
  }
  for (arma::uword i = 0; i < motion.n_elem; ++i) {
    motion[i] = (motion[i] + evenRate(static_cast<long>(i))) * (b - a);
  }
  return motion;
}

std::vector<double> VerticalMotion::bends(double a, double b) const {
  std::vector<double> times;
  for (const Movement& m : movements_) addTimes(m.time, a, b, times);
  sortUnique(times);
  return times;
}

} // namespace stdsa

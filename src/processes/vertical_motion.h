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

    The rate of a node is the sum over all movements of their rate, times
    their map, times their curve in time, plus an even rate per node for the
    other movements of the crust, such as faults and the load of the
    sediment. The motion between two times is the exact integral of the rate,
    so it does not depend on how the time is divided into steps.
\*---------------------------------------------------------------------------*/

#pragma once

#include <string>
#include <vector>

#include "core/piecewise_curve.h"
#include "core/types.h"

namespace stdsa {

/// One [[tectonics]] group. All signs are allowed; up is positive.
struct Movement {
  double rate = 0;          // m/ka
  Grid map;                 // empty: 1
  PiecewiseCurve time;      // empty: 1
};

class VerticalMotion {
public:
  /// False with a message, and `motion` left as it was, if a value is not
  /// finite or a map has another size than the grid
  static bool make(int nx, int ny, const std::vector<Movement>& movements,
                   VerticalMotion& motion, std::string& error);

  /// Sets the even rate per node, m/ka, of the other movements of the crust
  bool setEvenRate(const Grid& rate, std::string& error);

  int nx() const { return nx_; }
  int ny() const { return ny_; }

  /// Motion of a node from time a to time b, m
  double moved(long node, double a, double b) const;

  /// Motion of all nodes from time a to time b, m
  Grid moved(double a, double b) const;

  /// Times between a and b, in order, at which a rate changes its slope or
  /// jumps
  std::vector<double> bends(double a, double b) const;

  // The parts of the rate, for code that follows the motion inside a step --

  int movements() const { return static_cast<int>(movements_.size()); }
  const PiecewiseCurve& time(int movement) const {
    return movements_[movement].time;
  }
  /// Rate of a node by one movement where its curve is 1, m/ka
  double weight(int movement, long node) const {
    const Movement& m = movements_[movement];
    return m.map.is_empty() ? m.rate : m.rate * m.map[node];
  }
  double evenRate(long node) const {
    return even_.is_empty() ? 0 : even_[node];
  }

private:
  int nx_ = 0;
  int ny_ = 0;
  std::vector<Movement> movements_;
  Grid even_;               // empty: 0
};

/// Adds the times of the points of a curve that lie between a and b
void addTimes(const PiecewiseCurve& curve, double a, double b,
              std::vector<double>& times);

/// Puts numbers in order and removes those that occur twice
void sortUnique(std::vector<double>& values);

} // namespace stdsa

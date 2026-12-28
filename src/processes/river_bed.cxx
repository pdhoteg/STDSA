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
    Bed of one reach of a river over one increment of time

    For each free node the volume laid is what arrives less what the slope at
    the end of the increment can carry. This gives one equation per node that
    holds its height and those of its two neighbours, and Newton's method needs
    a tridiagonal solve per step. A held node falls by its limit. It hands on
    what arrives and what it gives up, so for the next free node the load comes
    from the last free node above. Without the held nodes the system is
    tridiagonal again.
\*---------------------------------------------------------------------------*/

#include "processes/river_bed.h"

#include <algorithm>
#include <cmath>
#include <set>

namespace stdsa {

namespace {

// Largest change of height in the last Newton step, m. The error that is
// left is far smaller, because the steps shrink with their square.
const double kTolerance = 1.0e-9;

// Slope whose derivative is used on level or almost level ground, so that
// the matrix links the node with the next one. Where the bed goes up to the
// next node nothing passes, and the derivative is 0: a link there would make
// the steps very small.
const double kLeastSlope = 1.0e-7;

// Newton steps before the largest change allowed is halved. A step is at
// most one river depth, so high scarps need many good steps; halving only
// ends a jump back and forth over a bend of the volume.
const int kStepsPerLimit = 400;
const int kMaxSteps = 40 * kStepsPerLimit;  // after 40 halvings all stops

// A node is held if it falls below its limit by more than this, m: half of
// the 1e-9 m that the result may be off
const double kFallMargin = 5.0e-10;

// A held node is set free if its load is above its capacity by more than
// this part of it. Below it lies the error of the solve.
const double kLoadMargin = 1.0e-9;

class Solver {
public:
  Solver(const ReachProblem& p, const RiverChannel& channel)
    : p_(p), channel_(channel), n_(static_cast<int>(p.bed.size())),
      grains_(1.0 - p.porosity) {}

  bool run(ReachResult& result, std::string& error);

private:
  double volume(int s, double height, double& derivative) const;
  double capacity(int s, const std::vector<double>& bed,
                  double& derivative) const;
  bool solveHeights(std::vector<double>& bed, int& steps) const;
  void closeLoads(std::vector<double>& bed, std::vector<double>& load) const;

  const ReachProblem& p_;
  const RiverChannel& channel_;
  int n_;
  double grains_;             // volume of grains per volume of bed
  std::vector<char> held_;
};

/// Sand laid at a node when its bed goes to `height`, m³ of grains; below 0
/// what it gives
double Solver::volume(int s, double height, double& derivative) const {
  const double old = p_.bed[s];
  if (!(height > old)) {
    derivative = p_.fall_area[s] * grains_;
    return (height - old) * derivative;
  }
  double rise = height - old;
  double count = 1.0;
  for (double side : p_.ridge[s]) {
    const double from = std::max(side, old);
    if (height > from) {
      rise += height - from;
      count += 1.0;
    }
  }
  const double scale = p_.cell_area * grains_ / p_.mud_factor[s];
  derivative = count * scale;
  return rise * scale;
}

/// Long-term capacity at a node, m³/s of grains, and its derivative with
/// respect to the height of the node
double Solver::capacity(int s, const std::vector<double>& bed,
                        double& derivative) const {
  const double below = s + 1 < n_ ? bed[s + 1] : p_.level_below;
  const double slope = (bed[s] - below) / p_.distance[s];
  const double factor = p_.flood_share * p_.mobility[s];
  const double load = channel_.transport(slope, derivative);
  if (slope >= 0.0 && slope < kLeastSlope) {
    channel_.transport(kLeastSlope, derivative);
  }
  derivative *= factor / p_.distance[s];
  return factor * load;
}

/// Newton's method for the free nodes
bool Solver::solveHeights(std::vector<double>& bed, int& steps) const {
  const double time = p_.duration;
  // One row per free node: lower * x[i-1] + diagonal * x[i] + upper * x[i+1]
  std::vector<double> upper(n_), right(n_);
  std::vector<int> node;
  for (int s = 0; s < n_; ++s) if (!held_[s]) node.push_back(s);
  const int count = static_cast<int>(node.size());
  if (count == 0) return true;

  double most = channel_.depth();
  for (int step = 1; step <= kMaxSteps; ++step) {
    ++steps;
    double load = p_.load_in;   // that arrives at the node
    double pull = 0.0;          // its derivative by the last free node above
    int i = 0;
    for (int s = 0; s < n_; ++s) {
      double byHeight = 0.0;
      if (held_[s]) {
        load -= volume(s, bed[s], byHeight) / time;
        continue;
      }
      const double laid = volume(s, bed[s], byHeight);
      double byLoad = 0.0;
      const double leaves = capacity(s, bed, byLoad);
      double diagonal = byHeight + time * byLoad;
      if (s > 0 && !held_[s - 1]) diagonal += time * pull;
      const double lower = i > 0 ? -time * pull : 0.0;
      double value = -(laid - time * (load - leaves));
      if (i > 0) {
        diagonal -= lower * upper[i - 1];
        value -= lower * right[i - 1];
      }
      upper[i] =
        s + 1 < n_ && !held_[s + 1] ? -time * byLoad / diagonal : 0.0;
      right[i] = value / diagonal;
      load = leaves;
      pull = byLoad;
      ++i;
    }
    double largest = 0.0;
    for (int k = count - 1; k >= 0; --k) {
      if (k + 1 < count) right[k] -= upper[k] * right[k + 1];
      largest = std::max(largest, std::fabs(right[k]));
    }
    if (!std::isfinite(largest)) return false;
    for (int k = 0; k < count; ++k) {
      bed[node[k]] += std::min(most, std::max(-most, right[k]));
    }
    if (largest < kTolerance) return true;
    if (step % kStepsPerLimit == 0) most /= 2.0;
  }
  return false;
}

/// Sets the loads from the volumes, from the first node down, so that they
/// close whatever the error of the solve
void Solver::closeLoads(std::vector<double>& bed,
                        std::vector<double>& load) const {
  double arrives = p_.load_in;
  for (int s = 0; s < n_; ++s) {
    double derivative = 0.0;
    double laid = volume(s, bed[s], derivative);
    double leaves = arrives - laid / p_.duration;
    if (leaves < 0.0) {
      // More was laid than arrived, by the error of the solve. The volume
      // is made of straight lines that get steeper upwards, so Newton's
      // method from above ends after at most one step per line.
      const double there = arrives * p_.duration;
      for (std::size_t i = 0; i <= p_.ridge[s].size() + 1; ++i) {
        const double change = (laid - there) / derivative;
        if (!(change > 0.0)) break;
        bed[s] = std::max(p_.bed[s], bed[s] - change);
        laid = volume(s, bed[s], derivative);
      }
      leaves = 0.0;
    }
    load[s] = leaves;
    arrives = leaves;
  }
}

bool Solver::run(ReachResult& result, std::string& error) {
  result.bed = p_.bed;
  result.load.assign(n_, p_.load_in);
  result.solves = 0;
  result.rounds = 0;
  held_.assign(n_, 0);
  std::set<std::vector<char>> seen;
  std::vector<double> heights = p_.bed;
  while (true) {
    ++result.rounds;
    if (!solveHeights(heights, result.solves)) {
      error = "the heights of the river bed do not converge";
      return false;
    }
    result.bed = heights;
    closeLoads(result.bed, result.load);

    seen.insert(held_);
    bool changed = false;
    for (int s = 0; s < n_; ++s) {
      if (!held_[s]) {
        if (p_.bed[s] - result.bed[s] > p_.max_fall[s] + kFallMargin) {
          held_[s] = 1;
          heights[s] = p_.bed[s] - p_.max_fall[s];
          changed = true;
        }
        continue;
      }
      double derivative = 0.0;
      const double most = capacity(s, result.bed, derivative);
      if (result.load[s] > most * (1.0 + kLoadMargin) +
                           kLoadMargin * p_.load_in) {
        held_[s] = 0;
        changed = true;
      }
    }
    if (!changed) return true;
    if (seen.count(held_)) {
      error = "the firm nodes of the river bed change back and forth";
      return false;
    }
  }
}

} // namespace

bool solveReach(const ReachProblem& problem, const RiverChannel& channel,
                ReachResult& result, std::string& error) {
  const std::size_t n = problem.bed.size();
  if (problem.distance.size() != n || problem.ridge.size() != n ||
      problem.fall_area.size() != n || problem.mobility.size() != n ||
      problem.max_fall.size() != n || problem.mud_factor.size() != n) {
    error = "the arrays of a reach differ in length";
    return false;
  }
  if (!(problem.duration > 0.0) || !(problem.cell_area > 0.0) ||
      !(problem.load_in >= 0.0) || !(problem.porosity < 1.0)) {
    error = "the values of a reach are out of range";
    return false;
  }
  return Solver(problem, channel).run(result, error);
}

} // namespace stdsa

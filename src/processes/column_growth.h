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
    Growth of the sediment at one node through a time step

    With h the height of the bed relative to the sea, the node obeys
      dh/dt = sum over groups of rate * time curve * depth factor(h)
              + motion of the crust - rise of the sea.
    The step is divided at the points of all curves in time. In such a piece
    the sea is a straight line, and the time curves and the motion are
    replaced by straight lines with the exact change. The depth factors are
    piecewise linear in h, so between two of their points the equation is
    linear and has an exact solution. The column goes from point to point.

    Where a depth curve jumps and both sides push the node toward the jump,
    the node stays there, and the groups give the mixture of both sides that
    keeps it there.

    If the time curves or the motion vary in a piece, it is computed whole and
    in halves until both agree.

    The motion of the crust can come after the other processes. The bed then
    does not contain it yet. The light is that at the depth with the motion,
    but groups that cannot grow above the sea are also held below the sea as
    the bed stands without the motion.
\*---------------------------------------------------------------------------*/

#pragma once

#include <string>
#include <vector>

#include "core/piecewise_curve.h"
#include "processes/vertical_motion.h"

namespace stdsa {

/// One group of organisms that makes one type of sediment
struct GrowthGroup {
  double rate = 0;          // greatest rate, m/ka, pores included
  int type = 0;             // column in Strata, from 0
  PiecewiseCurve depth;     // factor against the height relative to the sea;
                            // empty: 1 under water and 0 from the sea upward
  PiecewiseCurve time;      // empty: 1
};

/// The depth factors of all groups on one list of heights. Between two
/// heights lies a segment, in which every factor is a straight line; segment
/// 0 lies below all heights and the last one above.
class DepthFactors {
public:
  DepthFactors() = default;
  explicit DepthFactors(const std::vector<GrowthGroup>& groups);

  int groups() const { return groups_; }
  int heights() const { return static_cast<int>(heights_.size()); }
  double height(int i) const { return heights_[i]; }

  /// Factors at the lower and at the upper end of a segment, one per group
  const double* lower(int segment) const { return &lower_[segment * groups_]; }
  const double* upper(int segment) const { return &upper_[segment * groups_]; }

  /// Whether the group makes nothing at and above the sea
  bool stopsAtSea(int group) const { return stops_[group] != 0; }

  /// Number of heights below h
  int heightsBelow(double h) const;

private:
  int groups_ = 0;
  std::vector<double> heights_;
  std::vector<double> lower_, upper_;    // groups * segments
  std::vector<char> stops_;
};

/// How a piece of the step with varying rates is divided
struct GrowthControl {
  /// Greatest difference in thickness between a piece computed whole and in
  /// halves, for a whole step, m. A millimetre is far below what is known of
  /// growth, and the halves are about three times closer than this.
  double tolerance = 1e-3;
  /// Greatest number of divisions: a millionth of the piece
  int divisions = 20;
  /// If above 0, each piece is cut into this many equal parts instead
  int equal_parts = 0;
};

/// What all nodes share in one time step
struct GrowthStep {
  /// Time between two neighbouring points of all curves. The curves in time
  /// have one value at each end, taken inside the piece.
  struct Piece {
    double begin = 0, end = 0;
    double sea_begin = 0, sea_end = 0;
    std::vector<double> time_begin, time_end;       // per group
    std::vector<double> motion_begin, motion_end;   // rate per movement
    std::vector<double> moved;     // per movement, from the step's begin on
  };

  double begin = 0, end = 0;
  bool motion_done = false;        // the bed contains the motion already
  int movements = 0;
  DepthFactors depth;
  std::vector<Piece> pieces;
  GrowthControl control;

  /// `motion` is null if the crust is at rest
  static GrowthStep make(double begin, double end, const PiecewiseCurve& sea,
                         const std::vector<GrowthGroup>& groups,
                         const VerticalMotion* motion, bool motion_done);
};

/// What happened at one node
struct ColumnResult {
  double height = 0;        // height with the motion, relative to the sea
  double thickness = 0;     // all groups
  int divisions = 0;        // greatest number of divisions of a piece
  bool resolved = true;     // false if more divisions were needed
};

/// Computes one column after another. Each thread needs its own object; the
/// step must outlive it.
class ColumnGrowth {
public:
  explicit ColumnGrowth(const GrowthStep& step);

  /// Growth on a bed at height z. `rate` has the rate of each group with all
  /// factors that are constant in the step. The crust moves at even_rate
  /// plus the movements of the step times their `weight` (null if none).
  /// `laid` receives the thickness of each group.
  ColumnResult grow(double z, const double* rate, const double* weight,
                    double even_rate, double* laid);

private:
  /// Where the bed without the motion stands relative to the sea. Only used
  /// if the motion comes after the growth.
  enum class Bed { Below, AtSea, Above };

  struct State {
    double h = 0;           // height with the motion, relative to the sea
    Bed bed = Bed::Below;
  };

  /// Constant rates over a part of a piece
  struct Span {
    double left = 0;        // time that is left, ka
    double sea = 0;         // rise of the sea, m/ka
    double motion = 0;      // motion of the crust, m/ka
    double moved = 0;       // motion that the bed lacks at present, m
  };

  /// Factors at one height as numbers per group: (1 - w) * low + w * high
  struct Factors {
    const double* low;
    const double* high;
    double w;
    double operator()(int g) const { return (1 - w) * low[g] + w * high[g]; }
  };

  void setNode(const double* rate, const double* weight, double even_rate);
  void startPiece(const GrowthStep::Piece& piece);
  bool steady() const;
  double movedAt(double time) const;
  Bed bedAt(double h, double moved) const;
  bool grows(int g, Bed bed) const {
    return bed != Bed::Above || !step_.depth.stopsAtSea(g);
  }
  double sum(const Factors& f, Bed bed) const;

  void run(double from, double to, State& state, double* laid);
  void refine(double from, double to, State& state, double* laid, int level);
  void runParts(double length, State& state, double* laid);

  void advance(Span& span, State& state, double* laid);
  void holdAtJump(int height, double below, double above, Span& span,
                  State& state, double* laid);
  void moveInSegment(int segment, int direction, Span& span, State& state,
                     double* laid);
  void followSea(Span& span, State& state, double* laid);
  void restAtSea(Span& span, State& state, double* laid);
  void pass(double time, Span& span);
  void reachSea(Bed from, double time, const Span& span);
  double* workspace(int slot) { return &work_[slot * groups_]; }

  const GrowthStep& step_;
  const int groups_;
  bool capped_ = false;     // the motion comes after the growth
  // The bed came back to the sea from this side in no time, so it does not
  // leave to this side again before time has passed
  bool not_below_ = false, not_above_ = false;

  // The node
  const double* node_rate_ = nullptr;
  const double* weight_ = nullptr;
  double even_rate_ = 0;

  // The piece of the step at this node
  const GrowthStep::Piece* piece_ = nullptr;
  double motion_begin_ = 0, motion_end_ = 0, moved_begin_ = 0;

  std::vector<double> rate_;    // rate with the time curve, one per group
  std::vector<double> work_;
  int divisions_ = 0;
  bool resolved_ = true;
};

/// (e^x - 1) / x
double growthMean(double x);

/// (e^x - 1 - x) / x^2
double growthSecondMean(double x);

/// Mean of p q / r along a way on which p, q and r change evenly from their
/// first to their second value. r keeps its sign.
double meanRatio(double p0, double p1, double q0, double q1, double r0,
                 double r1);

} // namespace stdsa

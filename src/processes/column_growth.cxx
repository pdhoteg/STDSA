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
\*---------------------------------------------------------------------------*/

#include "processes/column_growth.h"

#include <algorithm>
#include <cmath>
#include <limits>

#include "core/detmath.h"
#include "processes/growth_laws.h"

namespace stdsa {

namespace {

constexpr double kForever = std::numeric_limits<double>::infinity();

/// Distance from the sea that counts as rounding, for a bed at height h.
/// Without it, a bed that only touches the sea would change its state again
/// and again.
double rounding(double h) { return 1e-13 + 1e-15 * std::abs(h); }

/// Path of a height with the rate `rate` at first and h' = rate + slope * dh
struct Path {
  double start, rate, slope;
  double at(double t) const {
    return start + rate * t * growthMean(slope * t);
  }
};

/// First time in 0 to `end` at which the path passes the line
/// line + speed * t in the given direction (1 up, -1 down); infinite if it
/// does not. The path starts on the other side or on the line.
double timeToPass(const Path& path, double line, double speed, int direction,
                  double end) {
  const auto ahead = [&](double t) {
    return direction * (path.at(t) - (line + speed * t));
  };
  // The path is an exponential curve, so its distance from the line turns at
  // most once
  const double growth = dm::exp(path.slope * end);
  const double first = direction * (path.rate - speed);
  const double last = direction * (path.rate * growth - speed);
  double low = 0;
  double high = end;
  if ((first > 0 && last < 0) || (first < 0 && last > 0)) {
    const double turn = std::min(
      end, std::max(0.0, dm::log(speed / path.rate) / path.slope));
    (first > 0 ? high : low) = turn;
  }
  if (!(ahead(high) > rounding(path.start))) return kForever;
  if (ahead(low) >= 0) return low;
  // Between low and high the distance only rises
  while (high - low > 1e-16 * end) {
    const double middle = low + (high - low) / 2;
    if (middle <= low || middle >= high) break;
    (ahead(middle) > 0 ? high : low) = middle;
  }
  return low;
}

} // namespace

double growthSecondMean(double x) {
  if (std::abs(x) > 0.5) return (dm::expm1(x) / x - 1) / x;
  // Series with the terms x^k / (k + 2)!
  double sum = 0;
  for (int k = 14; k >= 1; --k) sum = (sum + 1) * x / (k + 2);
  return (sum + 1) / 2;
}

double growthMean(double x) {
  return std::abs(x) > 0.5 ? dm::expm1(x) / x : 1 + x * growthSecondMean(x);
}

double meanRatio(double p0, double p1, double q0, double q1, double r0,
                 double r1) {
  // With u from -1 to 1 along the way, r = middle * (1 + y u). The means of
  // 1, u and u^2 over (1 + y u) are a, b and c.
  const double y = (r1 - r0) / (r0 + r1);
  const double y2 = y * y;
  double c = 0;
  if (std::abs(y) < 0.1) {
    for (int k = 9; k >= 0; --k) c = c * y2 + 1.0 / (2 * k + 3);
  } else {
    c = (dm::log(r1 / r0) / (2 * y) - 1) / y2;
  }
  const double b = -y * c;
  const double a = 1 + y2 * c;
  const double p = (p0 + p1) / 2, dp = (p1 - p0) / 2;
  const double q = (q0 + q1) / 2, dq = (q1 - q0) / 2;
  return (p * q * a + (p * dq + q * dp) * b + dp * dq * c) / ((r0 + r1) / 2);
}

// Depth factors ------------------------------------------------------------

DepthFactors::DepthFactors(const std::vector<GrowthGroup>& groups)
  : groups_(static_cast<int>(groups.size())) {
  const PiecewiseCurve under_water = underWaterCurve();
  std::vector<const PiecewiseCurve*> curves;
  for (const GrowthGroup& group : groups) {
    curves.push_back(group.depth.empty() ? &under_water : &group.depth);
    const std::vector<double>& x = curves.back()->points();
    heights_.insert(heights_.end(), x.begin(), x.end());
    stops_.push_back(!growsAboveSea(*curves.back()));
  }
  sortUnique(heights_);

  // Below the first height and above the last one the factors are constant
  for (const PiecewiseCurve* curve : curves) {
    lower_.push_back(curve->value(std::numeric_limits<double>::lowest()));
  }
  for (const double h : heights_) {
    for (const PiecewiseCurve* curve : curves) {
      upper_.push_back(std::max(0.0, valueBefore(*curve, h)));
      lower_.push_back(curve->value(h));
    }
  }
  for (const PiecewiseCurve* curve : curves) {
    upper_.push_back(curve->value(std::numeric_limits<double>::max()));
  }
}

int DepthFactors::heightsBelow(double h) const {
  return static_cast<int>(
    std::lower_bound(heights_.begin(), heights_.end(), h) - heights_.begin());
}

// The step -----------------------------------------------------------------

GrowthStep GrowthStep::make(double begin, double end,
                            const PiecewiseCurve& sea,
                            const std::vector<GrowthGroup>& groups,
                            const VerticalMotion* motion, bool motion_done) {
  GrowthStep step;
  step.begin = begin;
  step.end = end;
  step.motion_done = motion_done;
  step.movements = motion ? motion->movements() : 0;
  step.depth = DepthFactors(groups);

  std::vector<double> times;
  if (motion) times = motion->bends(begin, end);
  addTimes(sea, begin, end, times);
  for (const GrowthGroup& group : groups) {
    addTimes(group.time, begin, end, times);
  }
  times.push_back(begin);
  times.push_back(end);
  sortUnique(times);

  std::vector<double> moved(step.movements, 0.0);
  for (std::size_t i = 0; i + 1 < times.size(); ++i) {
    Piece piece;
    piece.begin = times[i];
    piece.end = times[i + 1];
    piece.sea_begin = sea.value(piece.begin);
    piece.sea_end = valueBefore(sea, piece.end);
    for (const GrowthGroup& group : groups) {
      piece.time_begin.push_back(group.time.value(piece.begin, 1));
      piece.time_end.push_back(
        std::max(0.0, valueBefore(group.time, piece.end, 1)));
    }
    piece.moved = moved;
    for (int k = 0; k < step.movements; ++k) {
      const PiecewiseCurve& time = motion->time(k);
      piece.motion_begin.push_back(time.value(piece.begin, 1));
      piece.motion_end.push_back(valueBefore(time, piece.end, 1));
      moved[k] += time.mean(piece.begin, piece.end, 1) *
                  (piece.end - piece.begin);
    }
    step.pieces.push_back(std::move(piece));
  }
  return step;
}

// One column ---------------------------------------------------------------

ColumnGrowth::ColumnGrowth(const GrowthStep& step)
  : step_(step), groups_(step.depth.groups()), rate_(groups_),
    work_(static_cast<std::size_t>(groups_) *
          (2 * step.control.divisions + 3)) {}

void ColumnGrowth::startPiece(const GrowthStep::Piece& piece) {
  piece_ = &piece;
  motion_begin_ = motion_end_ = even_rate_;
  moved_begin_ = even_rate_ * (piece.begin - step_.begin);
  for (int k = 0; k < step_.movements; ++k) {
    motion_begin_ += weight_[k] * piece.motion_begin[k];
    motion_end_ += weight_[k] * piece.motion_end[k];
    moved_begin_ += weight_[k] * piece.moved[k];
  }
}

/// Whether nothing varies in the piece but the sea, which is a straight line
bool ColumnGrowth::steady() const {
  if (motion_begin_ != motion_end_) return false;
  for (int g = 0; g < groups_; ++g) {
    if (node_rate_[g] > 0 && piece_->time_begin[g] != piece_->time_end[g]) {
      return false;
    }
  }
  return true;
}

/// Motion from the begin of the step to a time after the begin of the piece
double ColumnGrowth::movedAt(double time) const {
  const double length = piece_->end - piece_->begin;
  return moved_begin_ + time * (motion_begin_ + (motion_end_ - motion_begin_) *
                                                  (time / (2 * length)));
}

ColumnGrowth::Bed ColumnGrowth::bedAt(double h, double moved) const {
  if (!capped_) return Bed::Below;
  const double bed = h - moved;
  return bed < 0 ? Bed::Below : bed > 0 ? Bed::Above : Bed::AtSea;
}

/// Growth of all groups that can grow with the bed at this place, m/ka
double ColumnGrowth::sum(const Factors& f, Bed bed) const {
  double total = 0;
  for (int g = 0; g < groups_; ++g) {
    if (grows(g, bed)) total += rate_[g] * f(g);
  }
  return total;
}

ColumnResult ColumnGrowth::grow(double z, const double* rate,
                                const double* weight, double even_rate,
                                double* laid) {
  node_rate_ = rate;
  weight_ = weight;
  even_rate_ = even_rate;
  divisions_ = 0;
  resolved_ = true;
  // Without motion the growth stops at the sea by itself
  capped_ = !step_.motion_done && (step_.movements > 0 || even_rate != 0);
  std::fill(laid, laid + groups_, 0.0);

  State state;
  double sea = step_.pieces.front().sea_begin;
  if (step_.motion_done) {
    // The bed at the begin of the step lay lower by the motion of the step
    startPiece(step_.pieces.back());
    z -= movedAt(piece_->end - piece_->begin);
  }
  state.h = z - sea;
  state.bed = bedAt(state.h, 0);
  for (const GrowthStep::Piece& piece : step_.pieces) {
    startPiece(piece);
    if (piece.sea_begin != sea) {
      state.h -= piece.sea_begin - sea;       // the sea jumps
      state.bed = bedAt(state.h, moved_begin_);
    }
    sea = piece.sea_end;

    const double length = piece.end - piece.begin;
    if (step_.control.equal_parts > 0) {
      runParts(length, state, laid);
      continue;
    }
    double* whole = workspace(0);
    State end = state;
    run(0, length, end, whole);
    if (steady()) {
      state = end;
    } else {
      refine(0, length, state, whole, 1);
    }
    for (int g = 0; g < groups_; ++g) laid[g] += whole[g];
  }

  ColumnResult result;
  result.height = state.h;
  for (int g = 0; g < groups_; ++g) result.thickness += laid[g];
  result.divisions = divisions_;
  result.resolved = resolved_;
  return result;
}

/// The piece in equal parts, without a check of the error
void ColumnGrowth::runParts(double length, State& state, double* laid) {
  const int parts = step_.control.equal_parts;
  double* part = workspace(0);
  for (int i = 0; i < parts; ++i) {
    run(length * i / parts, length * (i + 1) / parts, state, part);
    for (int g = 0; g < groups_; ++g) laid[g] += part[g];
  }
}

/// Replaces the growth of a part of a piece, computed whole, by that in two
/// halves, and divides the halves again until both agree. `state` is that at
/// the begin of the part, and then that at its end.
void ColumnGrowth::refine(double from, double to, State& state, double* laid,
                          int level) {
  divisions_ = std::max(divisions_, level);
  double* first = workspace(2 * level - 1);
  double* second = workspace(2 * level);
  const double middle = from + (to - from) / 2;
  State half = state;
  run(from, middle, half, first);
  State end = half;
  run(middle, to, end, second);

  // The sum over the groups, so that errors of two groups cannot cancel
  double difference = 0;
  for (int g = 0; g < groups_; ++g) {
    difference += std::abs(first[g] + second[g] - laid[g]);
  }
  const double share = (to - from) / (step_.end - step_.begin);
  const bool close = difference <= step_.control.tolerance * share;
  if (close || level >= step_.control.divisions) {
    if (!close) resolved_ = false;
    state = end;
  } else {
    refine(from, middle, state, first, level + 1);
    refine(middle, to, state, second, level + 1);
  }
  for (int g = 0; g < groups_; ++g) laid[g] = first[g] + second[g];
}

/// Growth from one time of the piece to another with constant rates.
/// `laid` is set, not added to.
void ColumnGrowth::run(double from, double to, State& state, double* laid) {
  const GrowthStep::Piece& piece = *piece_;
  const double length = piece.end - piece.begin;
  const double middle = (from + to) / 2 / length;
  // On a straight line the mean is the value in the middle
  for (int g = 0; g < groups_; ++g) {
    rate_[g] = node_rate_[g] * ((1 - middle) * piece.time_begin[g] +
                                middle * piece.time_end[g]);
    laid[g] = 0;
  }
  Span span;
  span.left = to - from;
  span.sea = (piece.sea_end - piece.sea_begin) / length;
  span.motion = (1 - middle) * motion_begin_ + middle * motion_end_;
  span.moved = movedAt(from);
  not_below_ = not_above_ = false;

  // Each pass reaches a new height, the sea or the end. The limit only
  // guards against an endless loop by rounding.
  const int limit = 1000 + 10 * step_.depth.heights();
  for (int i = 0; span.left > 0; ++i) {
    if (i == limit) {
      resolved_ = false;
      state.h += (span.motion - span.sea) * span.left;
      state.bed = bedAt(state.h, span.moved + span.motion * span.left);
      return;
    }
    advance(span, state, laid);
  }
}

/// Lets time pass in a span
void ColumnGrowth::pass(double time, Span& span) {
  const double left = time < span.left ? span.left - time : 0;
  if (left < span.left) not_below_ = not_above_ = false;
  span.moved += span.motion * time;
  span.left = left;
}

/// Notes the side from which the bed comes to the sea after `time`. Called
/// after that time has passed.
void ColumnGrowth::reachSea(Bed from, double time, const Span& span) {
  if (span.left + time != span.left) return;
  (from == Bed::Below ? not_below_ : not_above_) = true;
}

/// Goes on to the next height at which something changes, or to the end
void ColumnGrowth::advance(Span& span, State& state, double* laid) {
  if (state.bed == Bed::AtSea) {
    if (span.motion != 0) {
      followSea(span, state, laid);
    } else {
      restAtSea(span, state, laid);
    }
    return;
  }
  const DepthFactors& depth = step_.depth;
  const int below = depth.heightsBelow(state.h);
  if (below == depth.heights() || depth.height(below) != state.h) {
    moveInSegment(below, 0, span, state, laid);
    return;
  }
  const double* low = depth.upper(below);
  const double* high = depth.lower(below + 1);
  // The bed lies at one of the heights. If it also touches the sea just
  // here, and the crust does not move the other way, only one side of the
  // height lies on its side of the sea. It goes there, or stays at the sea.
  if (capped_ && std::abs(state.h - span.moved) <= rounding(state.h)) {
    if (state.bed == Bed::Below && span.motion <= 0) {
      if (sum({low, low, 0}, Bed::Below) > span.sea) {
        state.bed = Bed::AtSea;
      } else {
        moveInSegment(below, -1, span, state, laid);
      }
      return;
    }
    if (state.bed == Bed::Above && span.motion >= 0) {
      if (sum({high, high, 0}, Bed::Above) < span.sea) {
        state.bed = Bed::AtSea;
      } else {
        moveInSegment(below + 1, 1, span, state, laid);
      }
      return;
    }
  }
  // Else the rates just below and just above the height say where it goes
  const double drift = span.motion - span.sea;
  const double rate_below = drift + sum({low, low, 0}, state.bed);
  const double rate_above = drift + sum({high, high, 0}, state.bed);
  if (rate_above > 0) {
    moveInSegment(below + 1, 1, span, state, laid);
  } else if (rate_below < 0) {
    moveInSegment(below, -1, span, state, laid);
  } else {
    holdAtJump(below, rate_below, rate_above, span, state, laid);
  }
}

/// The bed stays at a height, because the rates on both sides push it there
void ColumnGrowth::holdAtJump(int height, double below, double above,
                              Span& span, State& state, double* laid) {
  double time = span.left;
  Bed bed = state.bed;
  if (capped_ && span.motion != 0) {
    // The bed without the motion is not at rest and may reach the sea
    const double reach =
      std::max(0.0, (state.h - span.moved) / span.motion);
    if (reach < time && (state.bed == Bed::Above) == (span.motion > 0)) {
      time = reach;
      bed = Bed::AtSea;
    }
  }
  // Part of the time on the lower side; both rates 0 is rest on the upper
  const double part = below > above ? -above / (below - above) : 0;
  const double* low = step_.depth.upper(height);
  const double* high = step_.depth.lower(height + 1);
  for (int g = 0; g < groups_; ++g) {
    if (!grows(g, state.bed)) continue;
    laid[g] += rate_[g] * time * (part * low[g] + (1 - part) * high[g]);
  }
  pass(time, span);
  if (bed != state.bed) reachSea(state.bed, time, span);
  state.bed = bed;
}

/// The bed moves in a segment, up to its end at most. `direction` is that of
/// a bed that starts at an end of the segment, else 0.
void ColumnGrowth::moveInSegment(int segment, int direction, Span& span,
                                 State& state, double* laid) {
  const DepthFactors& depth = step_.depth;
  const double* low = depth.lower(segment);
  const double* high = depth.upper(segment);
  const bool bounded = segment > 0 && segment < depth.heights();
  const double bottom = segment > 0 ? depth.height(segment - 1) : -kForever;
  const double top = segment < depth.heights() ? depth.height(segment)
                                               : kForever;
  const double drift = span.motion - span.sea;
  // Outside all heights the factors are constant, and any weight will do
  double w = direction < 0 ? 1 : 0;
  if (direction == 0 && bounded) w = (state.h - bottom) / (top - bottom);
  const Factors here{low, high, w};
  const double rate = drift + sum(here, state.bed);

  double slope = 0;
  if (bounded) {
    slope = (sum({low, high, 1}, state.bed) - sum({low, high, 0}, state.bed)) /
            (top - bottom);
  }
  const Path path{state.h, rate, slope};

  // Time to the end of the segment, if the bed does not come to rest before
  double time = span.left;
  double target = state.h;
  bool arrives = false;
  if (rate != 0) {
    target = rate > 0 ? top : bottom;
    const double end_weight = bounded ? (rate > 0 ? 1 : 0) : w;
    const double end_rate = drift + sum({low, high, end_weight}, state.bed);
    if (std::isfinite(target) && end_rate * rate > 0) {
      const double reach =
        (target - state.h) * meanRatio(1, 1, 1, 1, rate, end_rate);
      if (reach <= time) {
        time = reach;
        arrives = true;
      }
    }
  }

  Bed bed = state.bed;
  if (capped_) {
    const double pass_time =
      timeToPass(path, span.moved, span.motion,
                 state.bed == Bed::Below ? 1 : -1, time);
    if (pass_time <= time) {
      time = pass_time;
      bed = Bed::AtSea;
      arrives = false;
    }
  }

  // Integral of the way from the start, for factors that change along it
  const double way = rate * time * time * growthSecondMean(slope * time);
  for (int g = 0; g < groups_; ++g) {
    if (!grows(g, state.bed)) continue;
    const double change = bounded ? (high[g] - low[g]) / (top - bottom) : 0;
    laid[g] += rate_[g] * std::max(0.0, here(g) * time + change * way);
  }

  if (arrives) {
    state.h = target;
  } else if (bed != state.bed) {
    state.h = span.moved + span.motion * time;
  } else {
    // Rounding must not carry the bed past the end of the segment
    const double h = path.at(time);
    state.h = rate > 0 ? std::min(h, target) : std::max(h, target);
  }
  pass(time, span);
  if (bed != state.bed) reachSea(state.bed, time, span);
  state.bed = bed;
}

/// The bed without the motion lies at the sea and the crust moves, so the
/// depth with the motion changes evenly. As long as all groups together
/// outgrow the sea, those that stop at the sea fill just the room that the
/// others leave.
void ColumnGrowth::followSea(Span& span, State& state, double* laid) {
  const DepthFactors& depth = step_.depth;
  const bool up = span.motion > 0;
  // The segment that the bed enters
  int segment = depth.heightsBelow(state.h);
  if (up && segment < depth.heights() && depth.height(segment) == state.h) {
    ++segment;
  }
  const double* low = depth.lower(segment);
  const double* high = depth.upper(segment);
  const bool bounded = segment > 0 && segment < depth.heights();
  const double bottom = segment > 0 ? depth.height(segment - 1) : -kForever;
  const double top = segment < depth.heights() ? depth.height(segment)
                                               : kForever;
  const double target = up ? top : bottom;
  double time = span.left;
  const double reach = (target - state.h) / span.motion;
  const bool arrives = reach <= time;
  if (arrives) time = reach;

  const double width = bounded ? top - bottom : 1;
  double w0 = bounded ? (state.h - bottom) / width : 0;
  double w1 = bounded ? w0 + span.motion * time / width : 0;
  if (arrives && bounded) w1 = up ? 1 : 0;
  // Speed of the bed relative to the sea, with all groups and with only
  // those that can grow above it, at the start and at the end
  double all0 = sum({low, high, w0}, Bed::Below) - span.sea;
  double all1 = sum({low, high, w1}, Bed::Below) - span.sea;
  double few0 = sum({low, high, w0}, Bed::Above) - span.sea;
  double few1 = sum({low, high, w1}, Bed::Above) - span.sea;
  if (!not_below_ && (all0 < 0 || (all0 == 0 && all1 <= 0))) {
    state.bed = Bed::Below;
    return;
  }
  if (!not_above_ && (few0 > 0 || (few0 == 0 && few1 >= 0))) {
    state.bed = Bed::Above;
    return;
  }
  all0 = std::max(all0, 0.0);
  few0 = std::min(few0, 0.0);

  // The bed may leave the sea on the way
  double part = 1;
  Bed bed = Bed::AtSea;
  if (all1 < 0) {
    part = all0 / (all0 - all1);
    bed = Bed::Below;
  }
  if (few1 > 0 && few0 / (few0 - few1) < part) {
    part = few0 / (few0 - few1);
    bed = Bed::Above;
  }
  if (part < 1) {
    time *= part;
    w1 = w0 + part * (w1 - w0);
    all1 = std::max(0.0, all0 + part * (all1 - all0));
    few1 = std::min(0.0, few0 + part * (few1 - few0));
  }

  const Factors first{low, high, w0};
  const Factors last{low, high, w1};
  // What the groups that stop at the sea would give, and the room for them
  const double can0 = all0 - few0, can1 = all1 - few1;
  for (int g = 0; g < groups_; ++g) {
    if (!depth.stopsAtSea(g)) {
      laid[g] += rate_[g] * time * (first(g) + last(g)) / 2;
    } else if (can0 > 0 && can1 > 0) {
      laid[g] += rate_[g] * time *
                 meanRatio(first(g), last(g), -few0, -few1, can0, can1);
    }
  }
  const bool whole = arrives && part >= 1;
  state.h = whole ? target : state.h + span.motion * time;
  state.bed = bed;
  pass(time, span);
}

/// The same with the crust at rest: nothing changes until the end
void ColumnGrowth::restAtSea(Span& span, State& state, double* laid) {
  const DepthFactors& depth = step_.depth;
  const int below = depth.heightsBelow(state.h);
  const bool at_height =
    below < depth.heights() && depth.height(below) == state.h;
  const bool bounded = below > 0 && below < depth.heights();
  // A depth curve may jump at just this height, so each side has its own
  // factors
  double w = 0;
  if (at_height) {
    w = 1;
  } else if (bounded) {
    w = (state.h - depth.height(below - 1)) /
        (depth.height(below) - depth.height(below - 1));
  }
  const Factors under{depth.lower(below), depth.upper(below), w};
  const Factors over = at_height
    ? Factors{depth.lower(below + 1), depth.upper(below + 1), 0} : under;
  const double all = sum(under, Bed::Below) - span.sea;
  const double few = sum(over, Bed::Above) - span.sea;
  if (!not_below_ && all <= 0 && (all < 0 || few < 0)) {
    state.bed = Bed::Below;
    return;
  }
  if (!not_above_ && few >= 0 && (few > 0 || all > 0)) {
    state.bed = Bed::Above;
    return;
  }
  const double part =
    all > few ? std::min(1.0, std::max(0.0, -few / (all - few))) : 0;
  for (int g = 0; g < groups_; ++g) {
    double factor = (1 - part) * (depth.stopsAtSea(g) ? 0 : over(g));
    factor += part * under(g);
    laid[g] += rate_[g] * span.left * factor;
  }
  pass(span.left, span);
}

} // namespace stdsa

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
    Rivers and lakes

    The step is cut into increments. Before each one the courses are checked
    against the surface and the water. Then the beds of all reaches are solved
    from the sources down, without changing anything, until the increment keeps
    its limits. Only then is the sediment exchanged with the strata, node by
    node, and the surface changes by what they report. Loads are kept per type
    as volumes with pores, in metres over one cell.
\*---------------------------------------------------------------------------*/

#include "processes/rivers.h"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <limits>
#include <map>

#include "core/detmath.h"
#include "processes/river_run.h"
#include "processes/river_settings.h"

namespace stdsa {

namespace {

const double kHalfPi = 1.57079632679489661923;
const double kSecondsPerKa = 3.15576e10;    // 365.25 days a year

// Boundary of sand and mud, m (Wentworth)
const double kSandLimit = 6.25e-5;

// The laws of transport hold down to about this diameter, m
const double kFinestForLaws = 1.0e-4;
const double kGravelLimit = 2.0e-3;         // m (Wentworth)

// Range of discharge of the rivers behind the laws, m³/s: sand (Wilkerson
// and Parker 2011) and gravel (Parker et al. 2007)
const double kSandWaterLow = 12.0, kSandWaterHigh = 21600.0;
const double kGravelWaterLow = 2.7, kGravelWaterHigh = 5440.0;

// The bar is full if less room than this part of the sand that has come to
// it is left. The sand of one increment is no measure: it shrinks with the
// room, and the last water would take very many increments.
const double kBarRest = 0.01;
// More sand than this part of the room is not brought in one increment
const double kBarOver = 1.01;
// An increment may always bring this much sand over the area of the bar, m;
// what finds no room goes on into the next water. Without it a river over
// ground that the sea has just covered would fill one puddle of some
// millimetres after the other. A choice, small against any river depth.
const double kBarLeast = 0.01;

// Of the nodes ahead of a full bar the straightest is taken; a node at the
// far end counts as much as one 0.15 less in the cosine. A choice that
// prefers near nodes among equally straight ones.
const double kDistanceWeight = 0.15;

// Slope along the river below which it counts as level when the way to the
// side is compared with it: far below any river slope
const double kLeastSlope = 1.0e-7;

// Lengths of increments: growth after a good one, and how a trial that rose
// too high is shortened. The rise goes with a power of time below 1, so the
// limits only avoid too many trials.
const double kGrowth = 1.5;
const double kShorten = 0.9;
const double kShortest = 0.1;
const double kLeastIncrement = 1.0e-12;     // part of the step; below it: error

// A guard against a dead loop while the courses are put in order; normal
// are 1 to 3 rounds
const int kMaxRounds = 1000;

// The rounds that find the mud laid with the sand
const int kMudRounds = 2;

const long kLakeMark = -1;                  // stands before a sill in a course

std::string number(double value) {
  char text[32];
  std::snprintf(text, sizeof text, "%.3g", value);
  return text;
}

double sum(const std::vector<double>& v) {
  double total = 0.0;
  for (double x : v) total += x;
  return total;
}

} // namespace

// State -------------------------------------------------------------------

std::vector<double> RiverState::pack() const {
  std::vector<double> numbers{static_cast<double>(courses.size())};
  for (const std::vector<long>& course : courses) {
    numbers.push_back(static_cast<double>(course.size()));
    for (long node : course) numbers.push_back(static_cast<double>(node));
  }
  return numbers;
}

bool RiverState::unpack(const std::vector<double>& numbers,
                        std::string& error) {
  std::size_t at = 0;
  // Whole numbers up to 2^53 are exact in 64 bits
  const double most = 9007199254740992.0;
  const auto take = [&](double least, long& value) {
    if (at >= numbers.size()) return false;
    const double v = numbers[at++];
    if (!(v >= least && v <= most) || v != std::floor(v)) return false;
    value = static_cast<long>(v);
    return true;
  };
  std::vector<std::vector<long>> read;
  long rivers = 0;
  bool good = take(0.0, rivers) &&
              rivers <= static_cast<long>(numbers.size());
  for (long r = 0; good && r < rivers; ++r) {
    long length = 0;
    good = take(0.0, length) &&
           length <= static_cast<long>(numbers.size() - at);
    read.emplace_back();
    for (long i = 0; good && i < length; ++i) {
      long node = 0;
      good = take(static_cast<double>(kLakeMark), node);
      read.back().push_back(node);
    }
  }
  if (!good || at != numbers.size()) {
    error = "the stored courses of the rivers are damaged";
    return false;
  }
  courses.swap(read);
  return true;
}

// Set up ------------------------------------------------------------------

RiverRun::RiverRun(Grid& top, Strata& strata,
                   const std::vector<RiverSource>& sources,
                   const RiverSettings& settings, const RiverLimits& limits,
                   RiverTrace* trace)
  : top_(top), strata_(strata), sources_(sources), settings_(settings),
    limits_(limits), trace_(trace),
    nx_(static_cast<long>(top.n_rows)), ny_(static_cast<long>(top.n_cols)),
    types_(strata.types()), area_(settings.cellside * settings.cellside),
    marks_(top.n_elem), owners_(top.n_elem), bar_(top.n_elem, 0),
    mouths_(static_cast<long>(top.n_elem), settings.diameter),
    ledger_{std::vector<CarefulSum>(strata.types()),
            std::vector<CarefulSum>(strata.types())},
    in_(strata.types()), out_(strata.types()) {
  finest_ = std::numeric_limits<double>::infinity();
  for (double d : settings.diameter) {
    sand_.push_back(d >= kSandLimit);
    if (d >= kSandLimit) finest_ = std::min(finest_, d);
  }
  if (!std::isfinite(finest_)) finest_ = kSandLimit;
}

std::string RiverRun::place(long node) const {
  return "node (" + std::to_string(node % nx_) + ", " +
         std::to_string(node / nx_) + ")";
}

bool RiverRun::check(double duration, double sea_begin, double sea_end,
                     const RiverState& state, std::string& error) const {
  const std::size_t types = static_cast<std::size_t>(types_);
  if (strata_.nx() != nx_ || strata_.ny() != ny_) {
    error = "the surface and the strata differ in size";
    return false;
  }
  if (strata_.layers() < 1) {
    error = "the strata have no layer yet";
    return false;
  }
  if (!(duration > 0.0) || !std::isfinite(duration) ||
      !std::isfinite(sea_begin) || !std::isfinite(sea_end)) {
    error = "the time or the sea level of the step is not valid";
    return false;
  }
  if (settings_.diameter.size() != types ||
      settings_.settling.size() != types ||
      settings_.porosity.size() != types) {
    error = "the rivers need diameter, settling speed and porosity per type";
    return false;
  }
  for (std::size_t k = 0; k < types; ++k) {
    if (!(settings_.diameter[k] > 0.0) || !(settings_.settling[k] >= 0.0) ||
        !(settings_.porosity[k] >= 0.0 && settings_.porosity[k] < 1.0)) {
      error = "a diameter, settling speed or porosity is out of range";
      return false;
    }
  }
  if (!(settings_.cellside > 0.0) ||
      !(settings_.flood_share > 0.0 && settings_.flood_share <= 1.0) ||
      !(settings_.ridge_width >= 1.0) ||
      !(settings_.breakout_height > 0.0) ||
      !(settings_.mud_with_sand >= 0.0)) {
    error = "a setting of the rivers is out of range";
    return false;
  }
  for (std::size_t r = 0; r < sources_.size(); ++r) {
    const RiverSource& source = sources_[r];
    const std::string name = "river " + std::to_string(r + 1) + ": ";
    if (!(source.x >= 0.0 && source.x <= (nx_ - 1) * settings_.cellside) ||
        !(source.y >= 0.0 && source.y <= (ny_ - 1) * settings_.cellside)) {
      error = name + "the source lies outside the grid";
      return false;
    }
    if (!(source.water > 0.0) || !std::isfinite(source.water)) {
      error = name + "the water must be above 0 m3/s";
      return false;
    }
    if (source.supply.size() != types ||
        !std::all_of(source.supply.begin(), source.supply.end(),
                     [](double v) { return v >= 0.0 && std::isfinite(v); })) {
      error = name + "the supply needs a value of 0 or more for each type";
      return false;
    }
  }
  if (state.courses.empty()) return true;
  bool good = state.courses.size() == sources_.size();
  for (const std::vector<long>& course : state.courses) {
    long last = kLakeMark;
    for (long node : course) {
      good = good && node < nx_ * ny_ &&
             (node >= 0 || (node == kLakeMark && last >= 0));
      last = node;
    }
    good = good && last >= 0;   // not empty, no lake mark at the end
  }
  if (!good) error = "the stored courses do not fit the rivers or the grid";
  return good;
}

/// Size of the river that has the water and the supply of these sources
bool RiverRun::makeSize(const std::vector<int>& sources, Size& size,
                        bool& limited, std::string& error) const {
  size.water = 0.0;
  std::vector<double> supply(types_, 0.0);
  for (int r : sources) {
    size.water += sources_[r].water;
    for (int k = 0; k < types_; ++k) supply[k] += sources_[r].supply[k];
  }
  // Mean diameter of the sand, by volume of grains
  double volume = 0.0;
  double logs = 0.0;
  for (int k = 0; k < types_; ++k) {
    if (!sand_[k]) continue;
    const double grains = supply[k] * (1.0 - settings_.porosity[k]);
    volume += grains;
    logs += grains * dm::log(settings_.diameter[k]);
  }
  double diameter = volume > 0.0 ? dm::exp(logs / volume) : finest_;
  limited = diameter < kFinestForLaws;
  diameter = std::max(diameter, kFinestForLaws);
  if (!RiverChannel::make(size.water, diameter, size.channel, error)) {
    return false;
  }
  size.ridge = settings_.ridge_width * size.channel.width();
  const double half = size.ridge / 2.0 / settings_.cellside;
  size.reach2 = half * half;
  size.mobility.assign(types_, 0.0);
  size.all.assign(types_, 0.0);
  size.share.assign(types_, 0.0);
  for (int k = 0; k < types_; ++k) {
    size.all[k] = diameter / settings_.diameter[k];
    if (sand_[k]) size.mobility[k] = size.all[k];
    size.share[k] = -dm::expm1(-settings_.settling[k] * area_ / size.water);
  }
  return true;
}

void RiverRun::writeNotes(RiverReport& report) const {
  for (std::size_t r = 0; r < sources_.size(); ++r) {
    Size size;
    bool limited = false;
    std::string error;
    const std::string name = "river " + std::to_string(r + 1) + ": ";
    if (!makeSize({static_cast<int>(r)}, size, limited, error)) continue;
    const RiverChannel& channel = size.channel;
    // What the river can carry over a bed like its supply
    double grains = 0.0;
    double mobility = 0.0;
    double logs = 0.0;
    for (int k = 0; k < types_; ++k) {
      if (!sand_[k]) continue;
      const double part =
        sources_[r].supply[k] * (1.0 - settings_.porosity[k]);
      grains += part;
      mobility += part * size.mobility[k];
      logs += part * dm::log(settings_.diameter[k]);
    }
    report.notes += name + "in flood " + number(channel.width()) +
      " m wide, " + number(channel.depth()) + " m deep, slope " +
      number(channel.slope());
    if (grains > 0.0) {
      const double factor = settings_.flood_share * mobility / grains;
      double derivative = 0.0;
      double low = 0.0;
      double high = channel.slope();
      while (channel.transport(high, derivative) * factor < grains) {
        high *= 2.0;
      }
      for (int i = 0; i < 100; ++i) {   // 100 halvings: to rounding
        const double middle = (low + high) / 2.0;
        const bool enough =
          channel.transport(middle, derivative) * factor >= grains;
        (enough ? high : low) = middle;
      }
      report.notes += "; its supply needs the slope " + number(high) +
        " and is " + number(100.0 * grains / (factor * channel.floodLoad())) +
        " % of what it carries on the slope in flood\n";
    } else {
      report.notes += "; it brings no sand\n";
    }
    if (limited) {
      report.notes += name + "its sand is finer than 0.1 mm, the limit of "
        "the laws; 0.1 mm is used\n";
    }
    const double diameter = grains > 0.0 ? dm::exp(logs / grains) : finest_;
    const bool gravel = diameter >= kGravelLimit;
    const double least = gravel ? kGravelWaterLow : kSandWaterLow;
    const double most = gravel ? kGravelWaterHigh : kSandWaterHigh;
    if (size.water < least || size.water > most) {
      report.notes += name + "its water lies outside the data behind the "
        "laws, " + number(least) + " to " + std::to_string(
        static_cast<long>(most)) + " m3/s\n";
    }
    if (size.ridge < settings_.cellside) {
      report.notes += name + "a cell is wider than its ridge of " +
        number(size.ridge) + " m, so deposits are thinner than in nature\n";
    }
  }
}

void RiverRun::readState(const RiverState& state) {
  courses_.clear();
  if (state.courses.empty()) {
    for (const RiverSource& source : sources_) {
      const long x = std::lround(source.x / settings_.cellside);
      const long y = std::lround(source.y / settings_.cellside);
      Segment segment;
      segment.nodes.push_back(x + y * nx_);
      courses_.push_back({segment});
    }
    return;
  }
  for (const std::vector<long>& course : state.courses) {
    Course read(1);
    bool sill = false;
    for (long node : course) {
      if (node == kLakeMark) {
        sill = true;
        continue;
      }
      if (sill) {
        read.back().sill = node;
        read.emplace_back();
        sill = false;
      }
      read.back().nodes.push_back(node);
    }
    courses_.push_back(read);
  }
}

void RiverRun::writeState(RiverState& state) const {
  state.courses.clear();
  for (const Course& course : courses_) {
    std::vector<long> nodes;
    for (const Segment& segment : course) {
      if (!nodes.empty()) nodes.push_back(kLakeMark);
      nodes.insert(nodes.end(), segment.nodes.begin(), segment.nodes.end());
    }
    state.courses.push_back(nodes);
  }
}

// Courses -----------------------------------------------------------------

void RiverRun::newDrainage() {
  if (drained_) return;
  flood_.update(top_, sea_, edge_);
  drained_ = true;
  if (trace_) ++trace_->drainages;
}

bool RiverRun::isSea(long node) const {
  return top_[node] < sea_ - kDryDepth;
}

/// Whether a node is on the open edge, where rivers leave a grid without a
/// sea. There it is a base level: no river changes its height.
bool RiverRun::isOutlet(long node) const {
  return !seaThere_ && onEdge(top_, node, edge_);
}

bool RiverRun::isRiverBefore(int river, long node) const {
  return marks_[node].river >= 0 && marks_[node].river < river;
}

/// Leads a river on from its last node over the filled surface, to the sea,
/// an earlier river or the open edge. Where it comes to the course `rest`
/// it goes on in that.
void RiverRun::followWater(int river, Course rest) {
  newDrainage();
  changed_ = true;
  Course& course = courses_[river];
  course.back().sill = -1;
  course.back().water.reset();
  long node = course.back().nodes.back();
  double shallow = std::numeric_limits<double>::quiet_NaN();
  while (true) {
    if (isSea(node) || isRiverBefore(river, node)) return;
    for (std::size_t k = 0; k < rest.size(); ++k) {
      const std::vector<long>& nodes = rest[k].nodes;
      const auto found = std::find(nodes.begin(), nodes.end(), node);
      if (found == nodes.end()) continue;
      Segment& last = course.back();
      last.nodes.insert(last.nodes.end(), found + 1, nodes.end());
      last.sill = rest[k].sill;
      last.water = rest[k].water;
      course.insert(course.end(), rest.begin() + static_cast<long>(k) + 1,
                    rest.end());
      return;
    }
    const double level = drainage_.filled[node];
    if (level - top_[node] > kDryDepth &&
        !(std::fabs(level - shallow) <= kSameLevel)) {
      // The river comes to a hollow: a lake if it is deeper than the river
      Lake lake = lakeAt(drainage_, top_, node);
      double deepest = 0.0;
      for (long i = 0; i < nx_ * ny_; ++i) {
        if (lake.inside[i]) deepest = std::max(deepest, level - top_[i]);
      }
      if (deepest > ownDepth_[river]) {
        node = lake.sill;
        course.back().sill = node;
        course.back().water = std::make_shared<LakeWater>();
        course.back().water->found = top_[node];
        course.back().water->checked = top_[node];
        course.back().water->lake = std::move(lake);
        course.emplace_back();
        course.back().nodes.push_back(node);
        continue;
      }
      shallow = level;
    }
    const long next = drainage_.next[node];
    if (next < 0) return;
    course.back().nodes.push_back(next);
    node = next;
  }
}

/// Leads a river on along the straight line to a node, up to its first node
/// under the sea or a lake or on the open edge
void RiverRun::straightTo(int river, long target) {
  changed_ = true;
  std::vector<long>& nodes = courses_[river].back().nodes;
  const long from = nodes.back();
  const long dx = target % nx_ - from % nx_;
  const long dy = target / nx_ - from / nx_;
  const long count = std::max(std::labs(dx), std::labs(dy));
  const auto rounded = [count](long value) {   // value / count
    const long twice = 2 * std::labs(value) + count;
    const long whole = twice / (2 * count);
    return value < 0 ? -whole : whole;
  };
  for (long i = 1; i <= count; ++i) {
    const long node = from + rounded(i * dx) + rounded(i * dy) * nx_;
    nodes.push_back(node);
    if (isSea(node) || isOutlet(node)) return;
    for (const Reach& reach : reaches_) {
      if (reach.end == End::lake && isUnder(top_, waterAt(reach), node)) {
        return;
      }
    }
  }
}

/// The course of an earlier river from a node on, as it was at the last
/// check. If that river has left it, a river that joined it there still
/// flows in it.
RiverRun::Course RiverRun::courseBelow(int river, long node) const {
  for (int r = 0; r < river && r < static_cast<int>(before_.size()); ++r) {
    for (std::size_t k = 0; k < before_[r].size(); ++k) {
      const std::vector<long>& nodes = before_[r][k].nodes;
      const auto found = std::find(nodes.begin(), nodes.end(), node);
      if (found == nodes.end()) continue;
      Course below(before_[r].begin() + static_cast<long>(k),
                   before_[r].end());
      below[0].nodes.assign(found, nodes.end());
      return below;
    }
  }
  return {};
}

/// Cuts a course where it is under water or comes to an earlier river or the
/// open edge, and cuts out loops. Returns whether it has changed.
bool RiverRun::cutCourse(int river) {
  Course& course = courses_[river];
  bool changed = false;
  const auto end = [&](std::size_t k, std::size_t i) {   // the course ends here
    changed = changed || k + 1 < course.size() ||
              i + 1 < course[k].nodes.size();
    course.resize(k + 1);
    course[k].nodes.resize(i + 1);
    course[k].sill = -1;
    course[k].water.reset();
  };

  // Loops, also through lakes. Two diagonal steps that cross are a loop too.
  std::map<long, std::pair<std::size_t, std::size_t>> seen;
  for (std::size_t k = 0; k < course.size(); ++k) {
    for (std::size_t i = 0; i < course[k].nodes.size(); ++i) {
      const long node = course[k].nodes[i];
      const auto cut = [&](std::size_t fromK, std::size_t fromI,
                           std::size_t next) {
        // Keep up to (fromK, fromI), go on with place `next` of segment k
        Segment& tail = course[k];
        std::vector<long> joined(course[fromK].nodes.begin(),
                                 course[fromK].nodes.begin() +
                                   static_cast<long>(fromI) + 1);
        joined.insert(joined.end(),
                      tail.nodes.begin() + static_cast<long>(next),
                      tail.nodes.end());
        tail.nodes.swap(joined);
        course.erase(course.begin() + static_cast<long>(fromK),
                     course.begin() + static_cast<long>(k));
        changed_ = true;
      };
      const auto before = seen.find(node);
      if (before != seen.end()) {
        cut(before->second.first, before->second.second, i + 1);
        cutCourse(river);
        return true;
      }
      if (i > 0) {
        const long last = course[k].nodes[i - 1];
        const auto a = seen.find(node % nx_ + last / nx_ * nx_);
        const auto b = seen.find(last % nx_ + node / nx_ * nx_);
        if (node % nx_ != last % nx_ && node / nx_ != last / nx_ &&
            a != seen.end() && b != seen.end() &&
            a->second.first == b->second.first &&
            std::max(a->second.second, b->second.second) -
              std::min(a->second.second, b->second.second) == 1) {
          const auto first =
            a->second.second < b->second.second ? a->second : b->second;
          cut(first.first, first.second, i);
          cutCourse(river);
          return true;
        }
      }
      seen[node] = {k, i};
    }
  }

  for (std::size_t k = 0; k < course.size(); ++k) {
    for (std::size_t i = 0; i < course[k].nodes.size(); ++i) {
      const long node = course[k].nodes[i];
      if (i > 0) {
        // A diagonal step across a diagonal step of an earlier river
        const long last = course[k].nodes[i - 1];
        const Mark& a = marks_[node % nx_ + last / nx_ * nx_];
        const Mark& b = marks_[last % nx_ + node / nx_ * nx_];
        if (node % nx_ != last % nx_ && node / nx_ != last / nx_ &&
            a.river >= 0 && a.river < river && a.river == b.river &&
            std::labs(a.place - b.place) == 1) {
          course[k].nodes[i] = a.place > b.place
                                 ? node % nx_ + last / nx_ * nx_
                                 : last % nx_ + node / nx_ * nx_;
          end(k, i);
          changed_ = true;
          return true;
        }
      }
      if (isRiverBefore(river, node) || isSea(node) || isOutlet(node)) {
        end(k, i);
        changed_ = changed_ || changed;
        return changed;
      }
      if (course[k].water && i + 1 < course[k].nodes.size() &&
          isUnder(top_, {top_[course[k].sill], &course[k].water->lake.inside},
                  node)) {
        course[k].nodes.resize(i + 1);
        changed = true;
      }
    }
  }
  changed_ = changed_ || changed;
  return changed;
}

/// Whether a node is under the sea or filled up to it
bool RiverRun::atSea(long node) const {
  return seaThere_ && top_[node] <= sea_ + kDryDepth;
}

/// Marks the nodes of a river that later rivers can join
void RiverRun::markCourse(int river) {
  long place = 0;
  const Course& course = courses_[river];
  for (std::size_t k = 0; k < course.size(); ++k) {
    ++place;   // a gap: the nodes beside a lake are not one step
    for (std::size_t i = 0; i < course[k].nodes.size(); ++i) {
      ++place;
      const long node = course[k].nodes[i];
      if (i + 1 == course[k].nodes.size()) {
        // A mouth, or the edge, where each river leaves by itself
        if (k + 1 < course.size() || atSea(node) || isOutlet(node)) continue;
      }
      if (isRiverBefore(river, node)) continue;
      marks_[node] = {river, place};
      marked_.push_back(node);
    }
  }
}

/// Finds the lake at the end of a segment anew. Returns false if the river
/// had to find a new way.
bool RiverRun::findLake(int river, int segment) {
  newDrainage();
  Segment& at = courses_[river][segment];
  const long mouth = at.nodes.back();
  // The mouth itself may be filled; then a node of the bar beside it holds
  // the level
  long node = -1;
  double nearest = std::numeric_limits<double>::infinity();
  if (drainage_.filled[mouth] - top_[mouth] > kDryDepth) {
    node = mouth;
  } else if (std::fabs(top_[mouth] - top_[at.sill]) <= kDryDepth) {
    for (long i = 0; i < nx_ * ny_; ++i) {
      if (drainage_.filled[i] - top_[i] <= kDryDepth ||
          std::fabs(drainage_.filled[i] - top_[at.sill]) > kSameLevel) {
        continue;
      }
      const double x = static_cast<double>(i % nx_ - mouth % nx_);
      const double y = static_cast<double>(i / nx_ - mouth / nx_);
      const double d2 = x * x + y * y;
      if (d2 < nearest) {
        nearest = d2;
        node = i;
      }
    }
  }
  if (node >= 0) {
    Lake lake = lakeAt(drainage_, top_, node);
    if (lake.sill == at.sill) {
      if (!at.water) at.water = std::make_shared<LakeWater>();
      at.water->found = top_[at.sill];
      at.water->checked = top_[at.sill];
      at.water->lake = std::move(lake);
      return true;
    }
  }
  leaveMouth(river, segment);
  return false;
}

/// The river goes on from a mouth over the filled surface
bool RiverRun::leaveMouth(int river, int segment) {
  Course& course = courses_[river];
  Course rest(course.begin() + segment + 1, course.end());
  course.resize(static_cast<std::size_t>(segment) + 1);
  followWater(river, rest);
  return true;
}

StandingWater RiverRun::waterAt(const Reach& reach) const {
  if (reach.end != End::lake) return {sea_, nullptr};
  return {top_[reach.sill], &reach.water->lake.inside};
}

/// Cuts the segments into reaches, and puts these into the order in which
/// they are solved
bool RiverRun::buildReaches(std::string& error) {
  const int rivers = static_cast<int>(courses_.size());
  joins_.assign(rivers, -1);
  std::vector<std::vector<int>> all(rivers);   // sources at the end of each
  std::vector<Reach> made;
  std::map<long, int> startOf;   // reach that begins at a node
  // Later rivers join earlier ones, so they come first
  for (int r = rivers - 1; r >= 0; --r) {
    all[r] = {r};
    int last = -1;   // reach before
    const Course& course = courses_[r];
    for (std::size_t k = 0; k < course.size(); ++k) {
      const std::vector<long>& nodes = course[k].nodes;
      const bool lake = k + 1 < course.size();
      const long endNode = nodes.back();
      End end = End::edge;
      if (lake) end = End::lake;
      else if (isRiverBefore(r, endNode)) end = End::river;
      else if (atSea(endNode)) end = End::sea;
      else if (!isOutlet(endNode)) {
        error = "a river has no way on at " + place(endNode);
        return false;
      }
      const std::size_t count = nodes.size() - 1;
      if (end == End::river) joins_[r] = endNode;

      const auto begin = [&](std::size_t place) {
        Reach reach;
        reach.river = r;
        reach.segment = static_cast<int>(k);
        reach.first = static_cast<int>(place);
        if (last >= 0) made[last].next = static_cast<int>(made.size());
        last = static_cast<int>(made.size());
        made.push_back(reach);
      };
      begin(0);
      for (std::size_t i = 0; i < count; ++i) {
        bool joined = false;
        for (int other = r + 1; other < rivers; ++other) {
          joined = joined || joins_[other] == nodes[i];
        }
        if (joined) {
          if (!made[last].nodes.empty()) {
            made[last].end = End::river;
            made[last].endNode = nodes[i];
            begin(i);
          }
          // This reach has the water of its own river and of all that join
          startOf[nodes[i]] = last;
          for (int other = r + 1; other < rivers; ++other) {
            if (joins_[other] != nodes[i]) continue;
            all[r].insert(all[r].end(), all[other].begin(),
                          all[other].end());
          }
        }
        made[last].nodes.push_back(nodes[i]);
        made[last].sources = all[r];
      }
      made[last].end = end;
      made[last].endNode = endNode;
      made[last].sill = course[k].sill;
      made[last].water = course[k].water;
      made[last].sources = all[r];
    }
  }
  for (Reach& reach : made) {
    std::sort(reach.sources.begin(), reach.sources.end());
    if (reach.end == End::river && reach.next < 0) {
      const auto found = startOf.find(reach.endNode);
      if (found == startOf.end()) {
        error = "two rivers do not join at " + place(reach.endNode);
        return false;
      }
      reach.next = found->second;
    }
    bool limited = false;
    if (!makeSize(reach.sources, reach.size, limited, error)) return false;
  }

  // A reach comes after all that flow into it; of those that can come next,
  // the one of the first river, so that the rivers fill a lake in their
  // order
  std::vector<int> waits(made.size(), 0);
  for (const Reach& reach : made) if (reach.next >= 0) ++waits[reach.next];
  std::vector<int> order;
  std::vector<int> placeOf(made.size(), -1);
  while (order.size() < made.size()) {
    int best = -1;
    for (int i = 0; i < static_cast<int>(made.size()); ++i) {
      if (placeOf[i] < 0 && waits[i] == 0 &&
          (best < 0 || made[i].river < made[best].river)) {
        best = i;
      }
    }
    if (best < 0) {
      error = "the rivers flow in a circle near " + place(made[0].endNode);
      return false;
    }
    placeOf[best] = static_cast<int>(order.size());
    order.push_back(best);
    if (made[best].next >= 0) --waits[made[best].next];
  }
  reaches_.clear();
  for (int i : order) {
    reaches_.push_back(std::move(made[i]));
    if (reaches_.back().next >= 0) {
      reaches_.back().next = placeOf[reaches_.back().next];
    }
  }
  // Mouths that the rivers have left are forgotten
  std::map<long, double> came;
  for (const Reach& reach : reaches_) {
    if (reach.end != End::sea && reach.end != End::lake) continue;
    const auto old = came_.find(reach.endNode);
    came[reach.endNode] = old == came_.end() ? 0.0 : old->second;
  }
  came_.swap(came);
  shareGround();
  changed_ = false;
  return true;
}

/// Gives each node of the ridges to the nearest course node, the one with
/// the lowest number if equal
void RiverRun::shareGround() {
  for (long node : owned_) owners_[node].reach = -1;
  owned_.clear();
  for (std::size_t r = 0; r < reaches_.size(); ++r) {
    Reach& reach = reaches_[r];
    const int count = static_cast<int>(reach.nodes.size());
    // The ground nearest to a mouth or an outlet does not rise with the river
    const bool mouth = reach.end != End::river;
    const long width = static_cast<long>(std::sqrt(reach.size.reach2)) + 1;
    for (int s = 0; s < count + (mouth ? 1 : 0); ++s) {
      const long node = s < count ? reach.nodes[s] : reach.endNode;
      const long ix = node % nx_;
      const long iy = node / nx_;
      for (long y = std::max(0L, iy - width);
           y <= std::min(ny_ - 1, iy + width); ++y) {
        for (long x = std::max(0L, ix - width);
             x <= std::min(nx_ - 1, ix + width); ++x) {
          const double d2 = static_cast<double>((x - ix) * (x - ix) +
                                                (y - iy) * (y - iy));
          if (d2 > reach.size.reach2 && d2 > 0.0) continue;
          Owner& owner = owners_[x + y * nx_];
          if (owner.reach < 0) {
            owned_.push_back(x + y * nx_);
          } else if (d2 > owner.d2 || (d2 == owner.d2 && node >= owner.node)) {
            continue;
          }
          owner = {static_cast<int>(r), s, d2, node};
        }
      }
    }
    reach.ridge.assign(count, {});
    reach.sides.assign(count, {});
  }
  std::sort(owned_.begin(), owned_.end());
  for (long node : owned_) {
    const Owner& owner = owners_[node];
    Reach& reach = reaches_[owner.reach];
    if (!(owner.d2 > 0.0) ||
        owner.place >= static_cast<int>(reach.nodes.size())) {
      continue;
    }
    reach.ridge[owner.place].push_back(node);
    const double half = reach.size.channel.width() / 2.0 / settings_.cellside;
    if (owner.d2 <= half * half) reach.sides[owner.place].push_back(node);
  }
}

/// The river goes on over its full bar. Returns false if no node ahead is
/// under water.
bool RiverRun::stepForward(const Reach& reach) {
  const Course& course = courses_[reach.river];
  const std::vector<long>& nodes = course[reach.segment].nodes;
  const long mouth = reach.endNode;
  if (nodes.size() < 2) return false;   // no direction yet

  // Direction: from one ridge width back to the mouth
  double length = 0.0;
  std::size_t back = nodes.size() - 1;
  while (back > 0 && length < reach.size.ridge) {
    const long a = nodes[back];
    const long b = nodes[back - 1];
    length += settings_.cellside *
      std::hypot(static_cast<double>(a % nx_ - b % nx_),
                 static_cast<double>(a / nx_ - b / nx_));
    --back;
  }
  const double dirX = static_cast<double>(mouth % nx_ - nodes[back] % nx_);
  const double dirY = static_cast<double>(mouth / nx_ - nodes[back] / nx_);
  const double direction = std::sqrt(dirX * dirX + dirY * dirY);

  const double most = std::sqrt(reach.size.reach2) + 1.0;   // W/2 + one cell
  long target = -1;
  double best = 0.0;
  for (long node : nodesNear(top_, waterAt(reach), mouth, most * most)) {
    if (node == mouth) continue;
    const double x = static_cast<double>(node % nx_ - mouth % nx_);
    const double y = static_cast<double>(node / nx_ - mouth / nx_);
    const double r = std::sqrt(x * x + y * y);
    const double cosine = (x * dirX + y * dirY) / (r * direction);
    if (cosine < 0.0) continue;
    const double value = cosine - kDistanceWeight * r / most;
    if (target < 0 || value > best) {
      target = node;
      best = value;
    }
  }
  if (target < 0) return false;

  // The line replaces the way to the mouth; what follows a lake stays
  Course& now = courses_[reach.river];
  Course rest(now.begin() + reach.segment, now.end());
  now.resize(static_cast<std::size_t>(reach.segment) + 1);
  const Segment old = rest.front();
  straightTo(reach.river, target);
  now.back().sill = old.sill;
  now.back().water = old.water;
  now.insert(now.end(), rest.begin() + 1, rest.end());
  ++stepsForward_;
  if (trace_) {
    const long end = now[reach.segment].nodes.back();
    trace_->steps.push_back(
      Point(static_cast<double>(end % nx_ - mouth % nx_),
            static_cast<double>(end / nx_ - mouth / nx_)));
  }
  return true;
}

/// Checks a mouth against its water. Returns true if the course has changed.
bool RiverRun::checkMouth(const Reach& reach) {
  const int river = reach.river;
  const long mouth = reach.endNode;
  if (reach.end == End::lake) {
    Segment& segment = courses_[river][reach.segment];
    LakeWater& lake = *segment.water;
    const double level = top_[segment.sill];
    if (level > lake.found + limits_.sea * reach.size.channel.depth()) {
      if (!findLake(river, reach.segment)) return true;
    } else if (level < lake.checked) {
      if (!mouths_.linked(top_, waterAt(reach), mouth, reach.size.reach2,
                          segment.sill)) {
        return leaveMouth(river, reach.segment);
      }
      lake.checked = level;
    }
  }
  const StandingWater water = waterAt(reach);
  if (isUnder(top_, water, mouth)) return false;
  if (top_[mouth] <= water.level + kDryDepth) {
    if (!barNodes(top_, water, mouth, reach.size.reach2).empty()) {
      return false;
    }
    if (stepForward(reach)) return true;
  }
  return leaveMouth(river, reach.segment);
}

/// Puts the courses in order for the surface and the water as they are
bool RiverRun::prepare(std::string& error) {
  const int rivers = static_cast<int>(courses_.size());
  seaThere_ = false;
  for (long i = 0; i < nx_ * ny_ && !seaThere_; ++i) seaThere_ = isSea(i);
  for (int round = 0; round < kMaxRounds; ++round) {
    for (long node : marked_) marks_[node] = Mark();
    marked_.clear();
    for (int r = 0; r < rivers; ++r) {
      cutCourse(r);
      Course& course = courses_[r];
      // A new way can lead into lakes further down, so begin again after one
      for (std::size_t k = 0; k + 1 < course.size();) {
        if (course[k].water || findLake(r, static_cast<int>(k))) ++k;
        else k = 0;
      }
      // A river that neither ends in another nor in the sea has to be at the
      // open edge
      const auto lost = [&]() {
        const long end = course.back().nodes.back();
        const bool mouth =
          isSea(end) || (atSea(end) && course.back().nodes.size() > 1);
        return !isRiverBefore(r, end) && !mouth && !isOutlet(end);
      };
      if (lost()) {
        followWater(r, courseBelow(r, course.back().nodes.back()));
        cutCourse(r);
        // The old course may lead to a mouth that is no longer one
        if (lost()) followWater(r, {});
      }
      if (cutCourse(r)) changed_ = true;
      markCourse(r);
    }
    if (changed_ && !buildReaches(error)) return false;
    bool moved = false;
    for (std::size_t i = 0; i < reaches_.size() && !moved; ++i) {
      if (reaches_[i].end != End::sea && reaches_[i].end != End::lake) {
        continue;
      }
      moved = checkMouth(reaches_[i]);
    }
    if (!moved && !changed_) {
      before_ = courses_;
      return true;
    }
  }
  error = "a river finds no way; it was last at " +
          place(courses_[0].back().nodes.back());
  return false;
}

// One increment -----------------------------------------------------------

double RiverRun::levelBelow(const Reach& reach) const {
  switch (reach.end) {
    case End::sea: return sea_;
    case End::lake: return waterAt(reach).level;
    case End::river:
    case End::edge: break;
  }
  return top_[reach.endNode];
}

/// Reads what the trials of an increment need and what does not depend on
/// its length
void RiverRun::readBed() {
  ++increment_;
  for (const Reach& reach : reaches_) {
    if (reach.end != End::sea && reach.end != End::lake) continue;
    for (long node : barNodes(top_, waterAt(reach), reach.endNode,
                              reach.size.reach2)) {
      bar_[node] = increment_;
    }
  }
  for (Reach& reach : reaches_) {
    const std::size_t count = reach.nodes.size();
    ReachProblem& p = reach.problem;
    p.bed.resize(count);
    p.distance.resize(count);
    p.ridge.resize(count);
    p.fall_area.resize(count);
    p.mobility.resize(count);
    p.max_fall.resize(count);
    p.mud_factor.resize(count);
    p.cell_area = area_;
    p.flood_share = settings_.flood_share;
    p.level_below = levelBelow(reach);
    reach.rising.resize(count);
    reach.falling.resize(count);
    reach.surface.resize(count * types_);
    reach.rate.resize(count);
    reach.loose.assign(count, 0.0);
    for (std::size_t s = 0; s < count; ++s) {
      const long node = reach.nodes[s];
      const long next = s + 1 < count ? reach.nodes[s + 1] : reach.endNode;
      const bool diagonal =
        node % nx_ != next % nx_ && node / nx_ != next / nx_;
      p.bed[s] = top_[node];
      p.distance[s] =
        settings_.cellside * (diagonal ? std::sqrt(2.0) : 1.0);
      reach.rising[s].clear();
      reach.falling[s].clear();
      p.ridge[s].clear();
      for (long i : reach.ridge[s]) {
        if (bar_[i] == increment_) continue;
        reach.rising[s].push_back(i);
        p.ridge[s].push_back(top_[i]);
      }
      for (long i : reach.sides[s]) {
        if (bar_[i] != increment_) reach.falling[s].push_back(i);
      }
      p.fall_area[s] =
        area_ * (1.0 + static_cast<double>(reach.falling[s].size()));
      strata_.surface(node, &reach.surface[s * types_]);
    }
    for (std::size_t s = 0; s < count; ++s) {
      const double below = s + 1 < count ? p.bed[s + 1] : p.level_below;
      const double slope = std::max(0.0, (p.bed[s] - below) / p.distance[s]);
      reach.rate[s] = std::numeric_limits<double>::infinity();
      if (!settings_.max_fall) continue;
      reach.rate[s] =
        settings_.max_fall(reach.nodes[s], reach.size.water, slope);
      if (std::isinf(reach.rate[s])) {
        reach.loose[s] = strata_.deposits(reach.nodes[s]);
      }
    }
  }
}

/// Takes a load over the solved bed: from node to node the sand laid and
/// the mud laid with it leave the load, and what the bed gives joins it.
/// `factor` gets the volume laid per volume of sand.
void RiverRun::passBed(const Reach& reach, std::vector<double>& load,
                       std::vector<double>* factor) const {
  const ReachProblem& p = reach.problem;
  for (std::size_t s = 0; s < reach.nodes.size(); ++s) {
    const double rise = reach.result.bed[s] - p.bed[s];
    if (rise <= 0.0) {
      const double taken = -rise * p.fall_area[s] / area_;
      for (int k = 0; k < types_; ++k) {
        load[k] += taken * reach.surface[s * types_ + k];
      }
      if (factor) (*factor)[s] = p.mud_factor[s];
      continue;
    }
    double volume = rise;
    for (double side : p.ridge[s]) {
      volume += std::max(0.0, reach.result.bed[s] - std::max(side, p.bed[s]));
    }
    double sand = 0.0;
    double mud = 0.0;
    for (int k = 0; k < types_; ++k) (sand_[k] ? sand : mud) += load[k];
    const double laid = std::min(sand, volume / p.mud_factor[s]);
    const double wanted = settings_.mud_with_sand * laid;
    const double withIt = std::min(wanted, mud);
    if (factor) (*factor)[s] = 1.0 + (laid > 0.0 ? withIt / laid : 0.0);
    const double sandPart = sand > 0.0 ? laid / sand : 0.0;
    const double mudPart = mud > 0.0 ? withIt / mud : 0.0;
    for (int k = 0; k < types_; ++k) {
      load[k] = std::max(0.0, load[k] - load[k] * (sand_[k] ? sandPart
                                                            : mudPart));
    }
  }
}

/// Solves one reach for an increment without changing anything but the
/// reach itself. Its load becomes the one that leaves.
RiverRun::Trial RiverRun::planReach(Reach& reach, double time) {
  Trial trial;
  const std::size_t count = reach.nodes.size();
  if (count == 0) return trial;
  ReachProblem& p = reach.problem;
  double sand = 0.0;       // that arrives, with pores
  double grains = 0.0;     // the same without pores
  double mobility = 0.0;
  double mud = 0.0;
  for (int k = 0; k < types_; ++k) {
    if (!sand_[k]) {
      mud += reach.load[k];
      continue;
    }
    sand += reach.load[k];
    grains += reach.load[k] * (1.0 - settings_.porosity[k]);
    mobility += reach.load[k] * reach.size.mobility[k];
  }
  double bedSand = 0.0;
  double bedGrains = 0.0;
  for (std::size_t s = 0; s < count; ++s) {
    double part = 0.0;
    double moving = 0.0;
    for (int k = 0; k < types_; ++k) {
      if (!sand_[k]) continue;
      const double f = reach.surface[s * types_ + k];
      part += f;
      moving += f * reach.size.mobility[k];
      bedGrains += f * (1.0 - settings_.porosity[k]);
    }
    bedSand += part;
    p.mobility[s] = part > 0.0   ? moving / part
                    : sand > 0.0 ? mobility / sand
                                 : 1.0;
    p.max_fall[s] = reach.rate[s] * time / kSecondsPerKa;
    // Ground that is loose can only fall to the rock below it. Then the
    // rock has its own limit in the next increment.
    if (reach.loose[s] > kDryDepth) p.max_fall[s] = reach.loose[s];
  }
  if (sand > 0.0) p.porosity = 1.0 - grains / sand;
  else if (bedSand > 0.0) p.porosity = 1.0 - bedGrains / bedSand;
  else p.porosity = settings_.porosity[0];
  p.duration = time;
  p.load_in = sand * (1.0 - p.porosity) * area_ / time;

  const bool withMud = mud > 0.0 && settings_.mud_with_sand > 0.0;
  p.mud_factor.assign(count, withMud ? 1.0 + settings_.mud_with_sand : 1.0);
  std::vector<double> factor(count, 1.0);
  std::vector<double> leaves;
  for (int round = 1; round <= kMudRounds; ++round) {
    const bool solved =
      solveReach(p, reach.size.channel, reach.result, trial.text);
    if (trace_) trace_->solves += reach.result.solves;
    if (!solved) {
      trial.kind = Trial::unsolved;
      trial.part = 0.5;                // halved, as if it rose too high
      trial.node = reach.nodes[0];
      return trial;
    }
    leaves = reach.load;
    passBed(reach, leaves, &factor);
    if (!withMud || factor == p.mud_factor || round == kMudRounds) break;
    p.mud_factor = factor;
  }
  reach.load = leaves;

  const double most = limits_.rise * reach.size.channel.depth();
  for (std::size_t s = 0; s < count; ++s) {
    const double rise = reach.result.bed[s] - p.bed[s];
    if (rise > most && most / rise < trial.part) {
      trial.kind = Trial::tooHigh;
      trial.part = most / rise;
      trial.node = reach.nodes[s];
      trial.text = "the river bed rises too fast";
    }
  }
  if (trial.kind == Trial::tooHigh) {
    trial.part = std::max(kShortest, kShorten * trial.part);
  }
  return trial;
}

/// Tries an increment
RiverRun::Trial RiverRun::plan(double time) {
  if (trace_) ++trace_->plans;
  for (Reach& reach : reaches_) reach.load.assign(types_, 0.0);
  for (Reach& reach : reaches_) {
    if (reach.segment == 0 && reach.first == 0) {
      const std::vector<double>& supply = sources_[reach.river].supply;
      for (int k = 0; k < types_; ++k) {
        reach.load[k] += supply[k] * time / area_;
      }
    }
    Trial trial = planReach(reach, time);
    if (trial.kind != Trial::good) return trial;
    if (reach.end == End::sea || reach.end == End::lake) {
      const StandingWater water = waterAt(reach);
      double sand = 0.0;
      for (int k = 0; k < types_; ++k) if (sand_[k]) sand += reach.load[k];
      const double room = roomOver(top_, water,
        barNodes(top_, water, reach.endNode, reach.size.reach2));
      // Cells of the half of a circle that lies before the mouth, at least 1
      const double cells = std::max(1.0, kHalfPi * reach.size.reach2);
      const double least = kBarLeast * cells;
      if (sand > std::max(kBarOver * room, least)) {
        trial.kind = Trial::tooMuch;
        trial.part = std::max(room, kShorten * least) / sand;
        trial.node = reach.endNode;
        trial.text = "the river fills its mouth too fast";
        return trial;
      }
      if (reach.end == End::lake) {
        mouths_.spread(top_, nullptr, water, reach.endNode,
                       reach.size.reach2, reach.size.share, reach.load,
                       nullptr);
      }
    }
    if (reach.next >= 0) {
      Reach& next = reaches_[reach.next];
      for (int k = 0; k < types_; ++k) next.load[k] += reach.load[k];
    }
  }
  return {};
}

/// Changes the height of a node by dz in exchange with the sand load. What
/// comes out joins the loads. Returns the change that was reached.
double RiverRun::exchange(long node, double dz, const Size& size) {
  work_ = sandLoad_;
  const bool falls = dz < 0.0;
  const BedChange change = strata_.exchangeTo(
    node, work_.data(), dz, falls ? size.all.data() : size.mobility.data(),
    falls);
  top_[node] += change.dz;
  for (int k = 0; k < types_; ++k) {
    ledger_.book(k, sandLoad_[k], work_[k]);
    if (sand_[k]) sandLoad_[k] = work_[k];
    else mudLoad_[k] += work_[k];
  }
  return change.dz;
}

/// Lays sand and mud on a node, each in the proportions of its load
void RiverRun::layGrains(long node, double sand, double mud) {
  const double allSand = sum(sandLoad_);
  const double allMud = sum(mudLoad_);
  const double sandPart = allSand > 0.0 ? std::min(1.0, sand / allSand) : 0.0;
  const double mudPart = allMud > 0.0 ? std::min(1.0, mud / allMud) : 0.0;
  if (!(sandPart > 0.0) && !(mudPart > 0.0)) return;
  work_.resize(types_);
  for (int k = 0; k < types_; ++k) {
    double& load = sand_[k] ? sandLoad_[k] : mudLoad_[k];
    work_[k] = load * (sand_[k] ? sandPart : mudPart);
    const double after = load - work_[k];
    ledger_.book(k, load, after);
    load = after;
  }
  top_[node] += strata_.settle(node, work_.data());
}

/// Exchanges the sediment of one solved reach with the strata
void RiverRun::commitReach(Reach& reach) {
  sandLoad_.assign(types_, 0.0);
  mudLoad_.assign(types_, 0.0);
  for (int k = 0; k < types_; ++k) {
    (sand_[k] ? sandLoad_ : mudLoad_)[k] = reach.load[k];
  }
  for (std::size_t s = 0; s < reach.nodes.size(); ++s) {
    const long node = reach.nodes[s];
    const double old = reach.problem.bed[s];
    const double dz = reach.result.bed[s] - old;
    if (dz < 0.0) {
      const double reached = exchange(node, dz, reach.size);
      for (long side : reach.falling[s]) exchange(side, reached, reach.size);
      continue;
    }
    // Of each volume laid, one part is sand and the rest mud
    const double sandPart = 1.0 / reach.problem.mud_factor[s];
    const double withSand = reach.problem.mud_factor[s] - 1.0;
    const double laid = exchange(node, dz * sandPart, reach.size);
    if (laid > 0.0) layGrains(node, 0.0, laid * withSand);
    const double height = top_[node];
    for (long side : reach.rising[s]) {
      const double rise = height - std::max(top_[side], old);
      if (!(rise > 0.0)) continue;
      const double sand = std::min(rise * sandPart, sum(sandLoad_));
      layGrains(side, sand, sand * withSand);
    }
  }
  for (int k = 0; k < types_; ++k) {
    reach.load[k] = sand_[k] ? sandLoad_[k] : mudLoad_[k];
  }
}

/// Carries out the increment that was planned
void RiverRun::commit(double time) {
  for (Reach& reach : reaches_) reach.load.assign(types_, 0.0);
  for (Reach& reach : reaches_) {
    if (reach.segment == 0 && reach.first == 0) {
      const std::vector<double>& supply = sources_[reach.river].supply;
      for (int k = 0; k < types_; ++k) {
        const double volume = supply[k] * time / area_;
        in_[k].add(volume);
        reach.load[k] += volume;
      }
    }
    // The level of a lake is that of the start of the increment: the river
    // below cuts its sill later
    commitReach(reach);
    if (reach.end == End::sea || reach.end == End::lake) {
      double& came = came_[reach.endNode];
      for (int k = 0; k < types_; ++k) if (sand_[k]) came += reach.load[k];
    }
    if (reach.end == End::sea) continue;
    if (reach.end == End::lake) {
      const auto addSand = [&](double& total) {
        for (int k = 0; k < types_; ++k) {
          if (sand_[k]) total += reach.load[k] * area_;
        }
      };
      if (trace_) addSand(trace_->sandIntoLakes);
      mouths_.spread(top_, &strata_, waterAt(reach), reach.endNode,
                     reach.size.reach2, reach.size.share, reach.load,
                     &ledger_);
      if (trace_) addSand(trace_->sandOverSills);
    }
    for (int k = 0; k < types_; ++k) {
      if (reach.next >= 0) reaches_[reach.next].load[k] += reach.load[k];
      else out_[k].add(reach.load[k]);
    }
  }
  // The sea is filled in the order of the rivers
  for (std::size_t r = 0; r < courses_.size(); ++r) {
    for (Reach& reach : reaches_) {
      if (reach.end != End::sea || reach.river != static_cast<int>(r)) {
        continue;
      }
      mouths_.spread(top_, &strata_, waterAt(reach), reach.endNode,
                     reach.size.reach2, reach.size.share, reach.load,
                     &ledger_);
      for (int k = 0; k < types_; ++k) out_[k].add(reach.load[k]);
    }
  }
  drained_ = false;
}

/// Finds the node where a reach leaves its ridge, and the low node beside it
bool RiverRun::findBreakout(const Reach& reach, int& place, long& low) const {
  const int count = static_cast<int>(reach.nodes.size());
  const long ring =
    static_cast<long>(std::ceil(std::sqrt(reach.size.reach2))) + 1;
  const double least =
    settings_.breakout_height * reach.size.channel.depth();
  const double level = levelBelow(reach);
  double best = 0.0;
  bool found = false;
  for (int s = 1; s < count; ++s) {
    const long node = reach.nodes[s];
    const double z = top_[node];
    const long ix = node % nx_;
    const long iy = node / nx_;
    double ground = std::numeric_limits<double>::infinity();
    double bottom = ground;
    long lowest = -1;
    for (long y = std::max(0L, iy - ring); y <= std::min(ny_ - 1, iy + ring);
         ++y) {
      const bool row = std::labs(y - iy) == ring;
      for (long x = ix - ring; x <= ix + ring; x += row ? 1 : 2 * ring) {
        if (x < 0 || x >= nx_) continue;
        const long i = x + y * nx_;
        if (owners_[i].reach >= 0) continue;   // on a ridge
        double height = std::max(top_[i], sea_);
        for (const Reach& other : reaches_) {
          if (other.end != End::lake) continue;
          const StandingWater water = waterAt(other);
          if (isUnder(top_, water, i)) height = std::max(height, water.level);
        }
        // Of nodes under the same water the deepest one is taken
        if (height < ground || (height == ground && top_[i] < bottom)) {
          ground = height;
          bottom = top_[i];
          lowest = i;
        }
      }
    }
    if (lowest < 0 || z - ground < least) continue;
    const double dx = static_cast<double>(lowest % nx_ - ix);
    const double dy = static_cast<double>(lowest / nx_ - iy);
    const double side =
      (z - ground) / (settings_.cellside * std::sqrt(dx * dx + dy * dy));
    double length = 0.0;
    int end = s;
    while (end < count && end < s + ring) {
      length += reach.problem.distance[end];
      ++end;
    }
    const double below = end < count ? top_[reach.nodes[end]] : level;
    const double along = (z - below) / length;
    if (!(side > along)) continue;
    const double ratio = side / std::max(along, kLeastSlope);
    if (!found || ratio > best) {
      found = true;
      best = ratio;
      place = s;
      low = lowest;
    }
  }
  return found;
}

/// Mouths whose bar is full step forward, and rivers leave their ridges
void RiverRun::moveOn() {
  struct Leaving { int river, segment, place; long low; };
  std::vector<Leaving> leaving;
  std::vector<const Reach*> full;
  for (const Reach& reach : reaches_) {
    int place = 0;
    long low = -1;
    if (findBreakout(reach, place, low)) {
      leaving.push_back({reach.river, reach.segment, reach.first + place, low});
    }
    if (reach.end != End::sea && reach.end != End::lake) continue;
    const StandingWater water = waterAt(reach);
    if (isUnder(top_, water, reach.endNode)) continue;
    const std::vector<long> bar =
      barNodes(top_, water, reach.endNode, reach.size.reach2);
    if (bar.empty() || roomOver(top_, water, bar) < kBarRest * came_[reach.endNode]) {
      full.push_back(&reach);
    }
  }
  // Reaches come from the sources down. After a breakout the river has left
  // all below, so only its first one counts, and only the mouths above it.
  std::vector<int> last(courses_.size(), std::numeric_limits<int>::max());
  for (const Leaving& at : leaving) {
    if (last[at.river] <= at.segment) continue;
    last[at.river] = at.segment;
    Course& course = courses_[at.river];
    course.resize(static_cast<std::size_t>(at.segment) + 1);
    course.back().nodes.resize(static_cast<std::size_t>(at.place) + 1);
    course.back().sill = -1;
    course.back().water.reset();
    straightTo(at.river, at.low);
    followWater(at.river, {});
    ++breakouts_;
  }
  // From the last mouth up, so that a new way does not shift the segments
  // of the others
  for (auto at = full.rbegin(); at != full.rend(); ++at) {
    const Reach& reach = **at;
    if (reach.segment >= last[reach.river]) continue;
    if (!stepForward(reach)) leaveMouth(reach.river, reach.segment);
  }
}

bool RiverRun::run(double duration_ka, double sea_begin, double sea_end,
                   RiverState& state, RiverReport& report,
                   std::string& error) {
  report = RiverReport();
  report.in.assign(types_, 0.0);
  report.out = report.laid = report.taken = report.in;
  if (!check(duration_ka, sea_begin, sea_end, state, error)) return false;
  if (sources_.empty()) return true;
  ownDepth_.clear();
  for (std::size_t r = 0; r < sources_.size(); ++r) {
    Size size;
    bool limited = false;
    if (!makeSize({static_cast<int>(r)}, size, limited, error)) return false;
    ownDepth_.push_back(size.channel.depth());
  }
  if (state.courses.empty()) writeNotes(report);
  readState(state);
  // The lowest edge is chosen once: deposits must not turn the river round
  // within the step
  edge_ = openEdge(top_, settings_.open_edge);

  const double step = duration_ka * kSecondsPerKa;
  double done = 0.0;
  double next = step;
  while (done < step) {
    const double sea = sea_begin + (sea_end - sea_begin) * (done / step);
    if (sea != sea_) drained_ = false;
    sea_ = sea;
    if (!prepare(error)) return false;
    readBed();

    double time = std::min(next, step - done);
    if (sea_end != sea_begin) {
      double depth = std::numeric_limits<double>::infinity();
      for (const Reach& reach : reaches_) {
        depth = std::min(depth, reach.size.channel.depth());
      }
      time = std::min(time, limits_.sea * depth * step /
                              std::fabs(sea_end - sea_begin));
    }
    while (true) {
      const Trial trial = plan(time);
      if (trial.kind == Trial::good) break;
      time *= trial.part;
      // The room at the mouth says nothing about the next increment
      if (trial.kind != Trial::tooMuch) next = time;
      if (!(time >= kLeastIncrement * step)) {
        error = "the rivers need increments below 1e-12 of the step at " +
                place(trial.node) + ": " + trial.text;
        return false;
      }
    }
    commit(time);
    done = time >= step - done ? step : done + time;
    next = std::max(next, kGrowth * time);
    ++report.increments;

    moveOn();
  }
  sea_ = sea_end;
  drained_ = false;
  if (!prepare(error)) return false;

  for (const Course& course : courses_) {
    report.lakes += static_cast<long>(course.size()) - 1;
  }
  report.steps_forward = stepsForward_;
  report.breakouts = breakouts_;
  for (int k = 0; k < types_; ++k) {
    report.in[k] = in_[k].value() * area_;
    report.out[k] = out_[k].value() * area_;
    report.laid[k] = ledger_.laid[k].value() * area_;
    report.taken[k] = ledger_.taken[k].value() * area_;
  }
  writeState(state);
  return true;
}

bool moveRivers(Grid& top, Strata& strata, double duration_ka,
                double sea_begin, double sea_end,
                const std::vector<RiverSource>& sources,
                const RiverSettings& settings, RiverState& state,
                RiverReport& report, std::string& error) {
  RiverRun run(top, strata, sources, settings, RiverLimits(), nullptr);
  return run.run(duration_ka, sea_begin, sea_end, state, report, error);
}

} // namespace stdsa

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
    Sand that storm waves wash over thin bars

    One pass:
    - find the lines of the coast, and the part of the wave energy that
      reaches each of their points;
    - give the nodes to the points, and find what lies behind each point:
      land, and then water. A point with water behind it is a bar;
    - find the room on and behind each bar, and from it the volume;
    - find how far the shoreface moves landward to give this volume;
    - cut at all bars, then lay the sand down at all bars.

    All is planned on the bed as it is at the begin, before anything is
    changed. Every node belongs to one point at most in the cut, and to one
    at most in the deposit. So neither the order of the points nor the
    number of threads matters. Sums over the points are formed afterwards in
    their order.
\*---------------------------------------------------------------------------*/

#include "processes/overwash.h"

#include <algorithm>
#include <cmath>
#include <limits>
#include <utility>

#include "core/detmath.h"
#include "processes/coast_line.h"
#include "processes/coast_values.h"
#include "processes/drift_law.h"

namespace stdsa {

namespace {

// Waves whose direction has less than this part toward the coast run along
// it. Without this rounding would decide whether they reach it
const double kAlongCoast = 1.0e-9;

// The shoreface that is cut begins this far landward of the coast, and moves
// at most this far in a pass, cells
const double kBeachCells = 1.5;
const double kMostShift = 1.0;

// Nodes behind a bar: they lie farther from the coast than this (cells) and
// within the critical width. The nodes are looked for this many times as far
// around a point. The way to a node is looked at in this many steps
const double kBehindCells = 0.25;

// Land nearer to the coast, up to this far seaward of it (cells), is filled
// too if the bar has no other land
const double kFrontCells = 0.5;

const double kSearchWidths = 1.5;
const int kWaySteps = 16;

// The rate is the greatest one if the missing volume per metre of coast is
// this high (m) over the critical width
const double kMissingHeight = 2.0;

// Two distances (squared) that differ by less than this part are equal, and
// a place that is this near to the middle between two nodes (cells) lies in
// the middle
const double kEqual = 1.0e-12;
const double kMiddle = 1.0e-9;

// Most halvings in the search for a shift: enough for any number of 64 bits
const int kMostHalvings = 1100;

// Fewer points than this run on one thread
[[maybe_unused]] const int kParallelPoints = 64;

const double kYearsPerKa = 1000.0;

double clamp01(double v) { return std::min(1.0, std::max(0.0, v)); }

/// Sum that carries the rounding error of each addition along (Neumaier)
class Sum {
public:
  void add(double v) {
    const double next = total_ + v;
    lost_ += std::fabs(total_) >= std::fabs(v) ? (total_ - next) + v
                                               : (v - next) + total_;
    total_ = next;
  }
  double value() const { return total_ + lost_; }

private:
  double total_ = 0.0;
  double lost_ = 0.0;
};

/// Finds a place between low and high where a continuous function reaches
/// `target`, by halving down to two neighbouring numbers. Requires
/// f(low) < target. Gives `high` if the function is below the target there.
template <class F>
double reachValue(F&& f, double target, double low, double high) {
  if (!(f(high) > target)) return high;
  for (int i = 0; i < kMostHalvings; ++i) {
    const double middle = low + 0.5 * (high - low);
    if (!(middle > low) || !(middle < high)) break;
    if (f(middle) < target) low = middle; else high = middle;
  }
  return high;
}

/// The node nearest to a place on the way from a point to a node, in one
/// direction, in cells. `rest` is the part of the way that is left to the
/// node. In the middle between two nodes the one nearer to the end of the
/// way counts, so that a mirrored or turned grid gives the same way.
int nearestOnWay(int node, double point, double rest, int count) {
  const double away = (point - node) * rest;
  const int steps =
      std::max(0, static_cast<int>(std::ceil(std::fabs(away) - 0.5 -
                                             kMiddle)));
  return std::min(count - 1, std::max(0, away < 0.0 ? node - steps
                                                    : node + steps));
}

/// A place of the grid that takes part, with a thickness of its bed
struct Part {
  int node = 0;
  double away = 0;     // from the coast, landward, m
  double height = 0;   // room, or what is cut, m
};

/// A point of the coast
struct PointWork {
  Point place, normal;
  int line = 0;              // that it belongs to
  double length = 0;         // of the coast that its nodes cover, m
  int fromMiddle = 0;        // of its line, twice the number of points
  double exposure = 0;
  bool bar = false;
  double rate = 0;           // m³ per m and year
  double volume = 0;         // of the pass, m of a cell
  std::vector<Part> rooms;   // behind it
  std::vector<Part> cuts;    // on its shoreface
  std::vector<double> load;  // what was cut, m of a cell per type
  std::vector<double> laid;  // the same of the deposit
};

class BarWash {
public:
  BarWash(Grid& top, Strata& strata,
          const std::vector<WaveCondition>& conditions,
          const OverwashSettings& settings, const MovingShoreface& moving)
      : top_(top), strata_(strata), conditions_(conditions),
        settings_(settings), moving_(moving),
        nx_(static_cast<int>(top.n_rows)), ny_(static_cast<int>(top.n_cols)),
        dx_(settings.cellside), sea_(settings.sea_level),
        coastLevel_(sea_ - kCoastDepth), types_(strata.types()) {}

  void run(double years, WaitingSand& waiting, Grid& thickness,
           OverwashReport& report);

private:
  bool sand(int type) const {
    return !(settings_.diameter[type / strata_.sources()] < kFinestDrift);
  }
  bool land(int node) const { return top_[node] > coastLevel_; }
  /// Part of a node that lies within the critical width from the coast
  double withinWidth(double away) const {
    return clamp01((settings_.width - away) / dx_ + 0.5);
  }
  void findPoints();
  void findExposure();
  void shareNodes();
  bool behind(const PointWork& point, int node) const;
  void findRooms(PointWork& point) const;
  void findVolume(PointWork& point, double years) const;
  void findCuts(int p);
  void cut(PointWork& point);
  void lay(PointWork& point, Grid& thickness);

  Grid& top_;
  Strata& strata_;
  const std::vector<WaveCondition>& conditions_;
  const OverwashSettings& settings_;
  const MovingShoreface moving_;
  const int nx_, ny_;
  const double dx_, sea_;
  const double coastLevel_;           // land is higher, water is lower
  const int types_;

  std::vector<CoastLine> lines_;
  std::vector<PointWork> points_;     // of all lines
  CoastStrips strips_;
};

/// The points of the coast, found as the drift finds them
void BarWash::findPoints() {
  CoastSettings coast;
  coast.cellside = dx_;
  coast.level = coastLevel_;
  coast.sea_level = sea_;
  coast.spacing = std::max(dx_, moving_.width / kPointsPerWidth);
  coast.smoothing =
      std::max(kSmoothCells * dx_, kSmoothPart * moving_.width);
  coast.least_length = kLeastLine * dx_;
  for (bool& side : coast.open_side) side = false;
  for (const WaveCondition& c : conditions_) {
    Point travel;
    waveDirection(c.azimuth, travel.x, travel.y);
    if (travel.x > 0.0) coast.open_side[0] = true;
    if (travel.x < 0.0) coast.open_side[1] = true;
    if (travel.y > 0.0) coast.open_side[2] = true;
    if (travel.y < 0.0) coast.open_side[3] = true;
  }
  CoastFinder().find(top_, coast, lines_);
  for (std::size_t l = 0; l < lines_.size(); ++l) {
    const CoastLine& line = lines_[l];
    for (int i = 0; i < line.size(); ++i) {
      PointWork point;
      point.place = line.points[i];
      point.normal = line.normals[i];
      point.line = static_cast<int>(l);
      point.fromMiddle =
          line.closed ? 0 : std::abs(2 * i - (line.size() - 1));
      points_.push_back(std::move(point));
    }
  }
}

/// The part of the energy flux of all waves that reaches each point
void BarWash::findExposure() {
  LeeFinder lee;
  lee.set(top_, dx_, sea_ - kLeeDepth);
  const double farthest = std::min(kLeeFarthest, std::max(nx_, ny_) * dx_);
  std::vector<Point> travel(conditions_.size());
  std::vector<double> flux(conditions_.size());
  double all = 0.0;
  for (std::size_t c = 0; c < conditions_.size(); ++c) {
    const WaveCondition& wave = conditions_[c];
    waveDirection(wave.azimuth, travel[c].x, travel[c].y);
    flux[c] = wave.share * wave.height * wave.height * wave.period;
    all += flux[c];
  }
  const int count = static_cast<int>(points_.size());
#ifdef _OPENMP
#pragma omp parallel for schedule(static) if (count >= kParallelPoints)
#endif
  for (int p = 0; p < count; ++p) {
    PointWork& point = points_[p];
    const Point front = point.place + point.normal * (kLeeFront * dx_);
    double reaches = 0.0;
    for (std::size_t c = 0; c < flux.size(); ++c) {
      const double toward = -(travel[c].x * point.normal.x +
                              travel[c].y * point.normal.y);
      if (!(toward > kAlongCoast)) continue;
      if (lee.behindLand(front, -travel[c], kLeeNearest * dx_, farthest,
                         &lines_[point.line]))
        continue;
      reaches += flux[c];
    }
    point.exposure = reaches / all;
  }
}

/// Gives each node to the nearest point that waves reach. Of points that are
/// equally near the one nearer to the middle of its line has it, as in the
/// strips of the shoreface: then a mirrored grid gives the mirrored result.
/// After that the lower number has it. A point stands for the length of coast
/// that its nodes cover: their area up to the critical width from the coast,
/// over this width.
void BarWash::shareNodes() {
  const double reach = kSearchWidths * (settings_.width + dx_);
  const std::size_t nodes = static_cast<std::size_t>(nx_) * ny_;
  std::vector<int> owner(nodes, -1), touched;
  std::vector<double> distance(nodes, 0.0);
  const auto range = [&](double middle, double half, int count, int& first,
                         int& last) {
    first = static_cast<int>(
        std::max(0.0, std::ceil((middle - half) / dx_)));
    last = static_cast<int>(
        std::min(count - 1.0, std::floor((middle + half) / dx_)));
  };
  for (int p = 0; p < static_cast<int>(points_.size()); ++p) {
    const PointWork& point = points_[p];
    if (!(point.exposure > 0.0)) continue;
    int y0, y1, x0, x1;
    range(point.place.y, reach, ny_, y0, y1);
    range(point.place.x, reach, nx_, x0, x1);
    for (int iy = y0; iy <= y1; ++iy) {
      for (int ix = x0; ix <= x1; ++ix) {
        const double x = ix * dx_ - point.place.x;
        const double y = iy * dx_ - point.place.y;
        const double d2 = x * x + y * y;
        if (d2 > reach * reach) continue;
        const std::size_t i = ix + static_cast<std::size_t>(iy) * nx_;
        if (owner[i] < 0) {
          touched.push_back(static_cast<int>(i));
        } else if (d2 > distance[i] * (1.0 - kEqual)) {
          if (d2 > distance[i] * (1.0 + kEqual) ||
              point.fromMiddle >= points_[owner[i]].fromMiddle)
            continue;
        }
        owner[i] = p;
        distance[i] = d2;
      }
    }
  }
  std::sort(touched.begin(), touched.end());
  for (int i : touched) {
    PointWork& point = points_[owner[i]];
    const double x = (i % nx_) * dx_ - point.place.x;
    const double y = (i / nx_) * dx_ - point.place.y;
    const double away = -(x * point.normal.x + y * point.normal.y);
    if (away > -kFrontCells * dx_ && away < settings_.width + 0.5 * dx_) {
      point.rooms.push_back({i, away, 0.0});
      point.length += clamp01(away / dx_ + 0.5) * withinWidth(away) * dx_ *
                      dx_ / settings_.width;
    }
  }
}

/// True if the straight way from the point to the node meets land, and never
/// land again after water that follows land
bool BarWash::behind(const PointWork& point, int node) const {
  const int ix = node % nx_, iy = node / nx_;
  const double x = point.place.x / dx_, y = point.place.y / dx_;
  bool land = false, waterAfter = false;
  for (int k = 0; k <= kWaySteps; ++k) {
    const double rest = static_cast<double>(kWaySteps - k) / kWaySteps;
    const double bed = top_(nearestOnWay(ix, x, rest, nx_),
                            nearestOnWay(iy, y, rest, ny_));
    if (bed > coastLevel_) {
      if (waterAfter) return false;
      land = true;
    } else if (land && bed < coastLevel_) {
      waterAfter = true;
    }
  }
  return land;
}

/// Keeps the nodes behind the point, finds their rooms, and tells whether
/// one of them is water. A node close to the coast counts only if it is the
/// last land: then it is kept above the water until new land has risen
/// behind it. With other land behind the point it gets nothing, so that the
/// coast can move past it.
void BarWash::findRooms(PointWork& point) const {
  std::vector<Part>& rooms = point.rooms;
  rooms.erase(std::remove_if(rooms.begin(), rooms.end(),
                             [&](const Part& part) {
                               const bool front =
                                   !(part.away > kBehindCells * dx_);
                               return (front && !land(part.node)) ||
                                      !behind(point, part.node);
                             }),
              rooms.end());
  if (std::any_of(rooms.begin(), rooms.end(), [&](const Part& part) {
        return part.away > kBehindCells * dx_ && land(part.node);
      }))
    rooms.erase(std::remove_if(rooms.begin(), rooms.end(),
                               [&](const Part& part) {
                                 return !(part.away > kBehindCells * dx_);
                               }),
                rooms.end());
  for (Part& part : rooms) {
    const double bed = top_[part.node];
    point.bar = point.bar || bed < coastLevel_;
    const double crest =
        sea_ + settings_.crest * clamp01(part.away / dx_);
    part.height = std::max(0.0, crest - bed) *
                  withinWidth(part.away);
  }
}

/// The volume that is washed over, by the law of the missing volume
void BarWash::findVolume(PointWork& point, double years) const {
  const double area = dx_ * dx_;
  double room = 0.0;
  for (const Part& part : point.rooms) room += part.height * area;
  const double a = point.length;
  if (!(room > 0.0) || !(a > 0.0)) return;
  const double full = kMissingHeight * settings_.width;
  point.rate =
      settings_.rate * point.exposure * std::min(1.0, room / (a * full));
  point.volume = -room * dm::expm1(-point.rate * a * years / room) / area;
}

/// Finds the shift of the shoreface that gives the volume, and what it cuts
/// at each node
void BarWash::findCuts(int p) {
  PointWork& point = points_[p];
  if (!(point.volume > 0.0)) return;
  const double floor = sea_ - moving_.depth;
  std::vector<double> deposits;       // that can be cut at each node, m
  for (int at = strips_.start[p]; at < strips_.start[p + 1]; ++at) {
    const double s = strips_.sea[at];
    if (!(s > -kBeachCells * dx_) || !(s < moving_.width)) continue;
    const int node = strips_.node[at];
    const double most = top_[node] - floor;
    if (!(most > 0.0)) continue;
    point.cuts.push_back({node, -s, 0.0});
    deposits.push_back(strata_.holds(node, most) ? most
                                                 : strata_.deposits(node));
  }
  const auto shift = [&](double distance) {
    double sum = 0.0;
    for (std::size_t i = 0; i < point.cuts.size(); ++i) {
      Part& part = point.cuts[i];
      const Point place((part.node % nx_) * dx_, (part.node / nx_) * dx_);
      const double bed =
          bedAt(top_, dx_, place + point.normal * distance);
      const double fall = top_[part.node] - std::max(bed, floor);
      part.height = std::min(std::max(0.0, fall), deposits[i]);
      sum += part.height;
    }
    return sum;
  };
  const double distance =
      reachValue(shift, point.volume, 0.0, kMostShift * dx_);
  const double found = shift(distance);
  // Only rounding is left between the two
  if (found > point.volume)
    for (Part& part : point.cuts) part.height *= point.volume / found;
}

void BarWash::cut(PointWork& point) {
  point.load.assign(types_, 0.0);
  point.laid.assign(types_, 0.0);
  for (const Part& part : point.cuts)
    if (part.height > 0.0)
      top_[part.node] +=
          strata_.cut(part.node, part.height, false, point.load.data()).dz;
}

/// Lays the sand of the cut behind the point, the nearest nodes first, with
/// a front that is one cell wide
void BarWash::lay(PointWork& point, Grid& thickness) {
  double volume = 0.0;
  for (int t = 0; t < types_; ++t)
    if (sand(t)) volume += point.load[t];
  if (!(volume > 0.0)) return;
  std::vector<double> rise(point.rooms.size());
  const auto fill = [&](double front) {
    double sum = 0.0;
    for (std::size_t i = 0; i < rise.size(); ++i) {
      const Part& part = point.rooms[i];
      rise[i] = part.height * clamp01((front - part.away) / dx_ + 0.5);
      sum += rise[i];
    }
    return sum;
  };
  // At the first front no node gets anything, at the last one all are full
  const double front =
      reachValue(fill, volume, -dx_, settings_.width + 2.0 * dx_);
  const double found = fill(front);
  std::vector<double> gets(types_);
  for (std::size_t i = 0; i < rise.size(); ++i) {
    if (!(rise[i] > 0.0)) continue;
    const int node = point.rooms[i].node;
    double sum = 0.0;
    for (int t = 0; t < types_; ++t) {
      gets[t] = sand(t) ? point.load[t] * (rise[i] / found) : 0.0;
      point.laid[t] += gets[t];
      sum += gets[t];
    }
    strata_.layDown(node, gets.data());
    top_[node] += sum;
    thickness[node] = sum;
  }
}

void BarWash::run(double years, WaitingSand& waiting, Grid& thickness,
                  OverwashReport& report) {
  findPoints();
  if (points_.empty()) return;
  findExposure();
  shareNodes();
  const int count = static_cast<int>(points_.size());
#ifdef _OPENMP
#pragma omp parallel for schedule(static) if (count >= kParallelPoints)
#endif
  for (int p = 0; p < count; ++p) {
    findRooms(points_[p]);
    if (points_[p].bar) findVolume(points_[p], years);
  }
  if (std::none_of(points_.begin(), points_.end(),
                   [](const PointWork& point) { return point.bar; }))
    return;

  StripSettings strip;
  strip.cellside = dx_;
  strip.level = coastLevel_;
  strip.sea_level = sea_;
  strip.reach = std::max(kReachWidths * moving_.width, kReachCells * dx_);
  strip.seaward = moving_.width + kLargestShift * dx_;
  strip.landward = kLargestShift * dx_;
  StripFinder().find(top_, lines_, strip, strips_);

  // Each of the three loops ends before the next one begins: the plan needs
  // the bed as it was, and no node is cut after it was built up
#ifdef _OPENMP
#pragma omp parallel if (count >= kParallelPoints)
#endif
  {
#ifdef _OPENMP
#pragma omp for schedule(static)
#endif
    for (int p = 0; p < count; ++p) findCuts(p);
#ifdef _OPENMP
#pragma omp for schedule(static)
#endif
    for (int p = 0; p < count; ++p) cut(points_[p]);
#ifdef _OPENMP
#pragma omp for schedule(static)
#endif
    for (int p = 0; p < count; ++p) lay(points_[p], thickness);
  }

  const double area = dx_ * dx_;
  std::vector<Sum> taken(types_), laid(types_), freed(types_);
  Sum wanted, bars;
  for (const PointWork& point : points_) {
    if (!point.bar) continue;
    bars.add(point.length);
    wanted.add(point.volume * area);
    report.greatest = std::max(report.greatest, point.rate);
    bool mud = false;
    for (int t = 0; t < types_; ++t) {
      taken[t].add(point.load[t] * area);
      laid[t].add(point.laid[t] * area);
      if (sand(t)) continue;
      freed[t].add(point.load[t] * area);
      mud = mud || point.load[t] > 0.0;
    }
    if (!mud) continue;
    waiting.x.push_back(point.place.x);
    waiting.y.push_back(point.place.y);
    for (int t = 0; t < types_; ++t)
      waiting.volume.push_back(sand(t) ? 0.0 : point.load[t] * area);
  }
  report.wanted = wanted.value();
  report.bars = bars.value();
  for (int t = 0; t < types_; ++t) {
    report.taken[t] = taken[t].value();
    report.laid[t] = laid[t].value();
    report.freed[t] = freed[t].value();
  }
}

/// Says what is wrong with the input; empty if nothing is
std::string faultOf(const Grid& top, const Strata& strata, double begin,
                    double end, const std::vector<WaveCondition>& conditions,
                    const OverwashSettings& settings,
                    const WaitingSand& waiting) {
  if (top.n_rows != static_cast<arma::uword>(strata.nx()) ||
      top.n_cols != static_cast<arma::uword>(strata.ny()))
    return "the heights and the layers have different sizes";
  if (!top.is_finite()) return "the bed holds a value that is not a number";
  if (!(settings.cellside > 0.0) || !std::isfinite(settings.cellside) ||
      !std::isfinite(settings.sea_level))
    return "the overwash needs a cell side above 0 and a sea level";
  if (!(settings.width > 0.0) || !std::isfinite(settings.width) ||
      !(settings.rate > 0.0) || !std::isfinite(settings.rate))
    return "the overwash needs a critical width and a rate above 0";
  if (!(settings.crest >= 0.0) || !std::isfinite(settings.crest) ||
      !(settings.active_depth >= 0.0) ||
      !std::isfinite(settings.active_depth))
    return "the overwash needs a height of the bars and a depth of the "
           "shoreface of at least 0";
  if (settings.cellside > settings.width)
    return "the cells are wider than the critical width of the overwash: "
           "the bars cannot be seen";
  const std::size_t classes = strata.classes();
  if (settings.diameter.size() != classes ||
      settings.settling.size() != classes ||
      settings.porosity.size() != classes)
    return "one diameter, settling speed and porosity per grain class is "
           "needed";
  for (std::size_t c = 0; c < classes; ++c)
    if (!(settings.diameter[c] > 0.0) ||
        !std::isfinite(settings.diameter[c]) ||
        !std::isfinite(settings.settling[c]) ||
        !(settings.porosity[c] >= 0.0) || !(settings.porosity[c] < 1.0))
      return "a grain class needs a diameter above 0, a settling speed and a "
             "porosity from 0 to below 1";
  if (!std::isfinite(begin) || !std::isfinite(end) || end < begin)
    return "the end of the step lies before its begin";
  for (const WaveCondition& c : conditions) {
    if (!(c.height > 0.0) || !(c.share > 0.0)) continue;
    if (!std::isfinite(c.azimuth)) return "a wave condition needs an azimuth";
    if (!std::isfinite(c.height) || !(c.period > 0.0) ||
        !std::isfinite(c.period) || !(c.share <= 1.0))
      return "a wave condition needs a height of at least 0, a period above "
             "0 and a share of the time from 0 to 1";
    if (!(c.height < steepestHeight(c.period)))
      return "a wave condition is too steep: its waves would break in deep "
             "water";
  }
  if (waiting.x.size() != waiting.y.size() ||
      waiting.volume.size() !=
          waiting.x.size() * static_cast<std::size_t>(strata.types()))
    return "the waiting sand needs a place and one volume per grain type for "
           "each entry";
  if (strata.layers() == 0)
    return "the overwash needs a layer to lay sand in";
  return "";
}

}  // namespace

bool washOver(Grid& top, Strata& strata, double begin, double end,
              const std::vector<WaveCondition>& conditions,
              const OverwashSettings& settings, WaitingSand& waiting,
              Grid& thickness, OverwashReport& report, std::string& error) {
  report = OverwashReport();
  report.taken.assign(strata.types(), 0.0);
  report.laid = report.freed = report.taken;
  const std::string fault =
      faultOf(top, strata, begin, end, conditions, settings, waiting);
  if (!fault.empty()) {
    error = fault;
    return false;
  }
  std::vector<WaveCondition> waves;
  for (const WaveCondition& c : conditions)
    if (c.height > 0.0 && c.share > 0.0) waves.push_back(c);
  thickness.zeros(top.n_rows, top.n_cols);
  const MovingShoreface moving = movingShoreface(
      waves, settings.diameter, settings.settling, settings.active_depth);
  if (!(moving.width > 0.0)) return true;  // no waves, or neither sand nor
                                           // gravel
  BarWash(top, strata, waves, settings, moving)
      .run((end - begin) * kYearsPerKa, waiting, thickness, report);
  return true;
}

}  // namespace stdsa

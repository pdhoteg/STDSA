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
    Movement of sand and gravel along the coast by waves

    One increment:
    - find the lines of the coast and the strip of nodes of each point;
    - find the transport of each piece at the present bed, and how it falls
      if the coast turns toward the waves;
    - solve for the advance of all points together, and shorten the
      increment until none advances too far;
    - go along the lines downstream: no point gives more than it has and
      gets, and of a given loss no more than what it has then;
    - cut where the coast retreats, then share out the grain types, again
      downstream, then lay down where it grows.

    Volumes inside this file are divided by the area of a cell, so that they
    are the metres that Strata works with.

    Grain types: a point mixes what arrives with the active layers of its
    shoreface and with what its retreat sets free. What leaves is taken from
    this mixture as it is at the end of the increment, each type in
    proportion to its share and to its mobility. So no type can become
    negative, a short increment gives the mix of the active layers, and a
    long one the mix that arrives.

    Given balance: a gain arrives with the mix that the waves take from the
    active layers of its point. A loss is taken from the mixture that is left
    at the point when the drift has taken its part. Over both ends of an open
    line goes one and the same flux, so that for the amounts the line is
    joined to a ring; if one end cannot give it, the other gets less.

    Fine grains that a retreat sets free are kept in hand, each volume at the
    place of its point. At the end all of them settle together in the open
    sea.

    Threads: points own their nodes, so they are changed independently.
    Sums are formed afterwards in the order of the points.
\*---------------------------------------------------------------------------*/

#include "processes/longshore_drift.h"

#include <algorithm>
#include <cmath>
#include <limits>
#include <utility>

#include "core/detmath.h"
#include "processes/coast_line.h"
#include "processes/coast_values.h"
#include "processes/drift_law.h"
#include "processes/shoreface.h"
#include "processes/wave_physics.h"
#include "processes/wave_transport.h"

namespace stdsa {

namespace {

// The Gaussian that smooths the losses along the coast is cut at this many
// standard deviations
const double kLossReach = 4.0;

// Depth of the active shoreface in mean significant heights (Roelvink et
// al. 2020) and at least in breaker heights
const double kDepthPerMean = 9.0;
const double kDepthPerBreaker = 2.0;

// An increment that goes too far is made shorter by this factor
const double kShorten = 1.5;
const int kMostIncrements = 20000;

// Sweeps around a closed line end when the largest change is below this
// part of the largest flux; the largest number of them
const double kSweepTolerance = 1.0e-9;
const int kMostSweeps = 10000;

// Power of the distance in Dean's profile h = A s^(2/3), and its inverse
const double kDeanPower = 2.0 / 3.0;
const double kDeanInverse = 1.5;

// The search for the shift ends at this part of the largest one: the
// rounding of 64 bits
const double kShiftTolerance = 4.0 * std::numeric_limits<double>::epsilon();
const int kMostHalvings = 400;

// A quantity below this part of what the richest node holds is taken from
// this node alone. It saves time and changes no bed by more than that
const double kSmallPart = 1.0e-6;

// Volumes below the active layer that are less than this part of it are only
// the rounding of a difference
const double kNoLayer = 1.0e-12;

// Fewer points than this run on one thread
const int kParallelPoints = 256;

// Fine grains settle where the bed lies deeper than this part of the depth of
// the shoreface. If a round leaves some, the next one reaches farther by the
// factor; the largest number of rounds
const double kFinesDepth = 0.5;
const double kFinesFarther = 1.5;
const int kFinesRounds = 40;

// Fine grains farther from their place than its nearest node and this many
// lengths are left out where all of these are less than this part of the
// volume. It bounds the error of each deposit to twice this part of the
// volume of the place
const double kFinesReach = 40.0;
const double kFinesLeftOut = 1.0e-12;

// A node with less than this part of its room left is full: rounding
const double kFinesFull = 1.0e-12;

// The places of the fine grains are summed in this many blocks, whatever the
// number of threads
const int kFinesBlocks = 16;

const double kYearsPerKa = 1000.0;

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

/// Finds where a function that does not fall reaches a value, between low
/// and high, where f(low) < target < f(high). It may jump. The bracket
/// narrows to `tolerance`: by inverse quadratic steps where they are safe,
/// else by halves (Chandrupatla 1997).
template <class F>
void narrow(F&& f, double target, double tolerance, double& low,
            double& high, double fLow, double fHigh) {
  double a = high, fa = fHigh - target;
  double b = low, fb = fLow - target;
  double c = a, fc = fa;
  double t = 0.5;
  for (int i = 0; i < kMostHalvings; ++i) {
    const double x = a + t * (b - a);
    const double fx = f(x) - target;
    if ((fx > 0.0) == (fa > 0.0)) {
      c = a;
      fc = fa;
    } else {
      c = b;
      b = a;
      fc = fb;
      fb = fa;
    }
    a = x;
    fa = fx;
    const double width = std::fabs(b - a);
    if (width <= tolerance) break;
    const double xi = (a - b) / (c - b);
    const double phi = (fa - fb) / (fc - fb);
    if (phi * phi < xi && (1.0 - phi) * (1.0 - phi) < 1.0 - xi) {
      t = fa / (fb - fa) * fc / (fb - fc) +
          (c - a) / (b - a) * fa / (fc - fa) * fb / (fc - fb);
    } else {
      t = 0.5;
    }
    // Never closer to an end than the tolerance allows
    const double least = std::min(0.5, 0.5 * tolerance / width);
    t = std::min(1.0 - least, std::max(least, t));
  }
  low = std::min(a, b);
  high = std::max(a, b);
}

/// Shares out `amount` of a mixture: each type gives in proportion to what
/// is left of it at the end and to its mobility e. With what is left
/// proportional to out / e, out = T l e / (1 + l e) for one number l.
/// Requires amount <= sum of T but for rounding.
void shareOut(std::size_t types, const double* there, const double* mobility,
              double amount, double* out) {
  double all = 0.0;
  for (std::size_t k = 0; k < types; ++k) all += there[k];
  if (!(amount > 0.0) || !(all > 0.0)) {
    std::fill_n(out, types, 0.0);
    return;
  }
  if (types == 1 || amount >= all) {
    for (std::size_t k = 0; k < types; ++k) out[k] = there[k] * (amount / all);
    return;
  }
  // The smaller of the two parts is solved for: out with l, or what stays
  // with 1 / l. Each is a rising, concave function of its number, so
  // Newton's method from 0 rises to the root without passing it
  const bool less = amount <= 0.5 * all;
  const double wanted = less ? amount : all - amount;
  double l = 0.0;
  for (int i = 0; i < kMostHalvings; ++i) {
    double sum = 0.0, slope = 0.0;
    for (std::size_t k = 0; k < types; ++k) {
      const double e = less ? mobility[k] : 1.0 / mobility[k];
      const double d = 1.0 / (1.0 + l * e);
      sum += there[k] * l * e * d;
      slope += there[k] * e * d * d;
    }
    const double step = (wanted - sum) / slope;
    if (!(step > 0.0)) break;
    const double next = l + step;
    if (!(next > l)) break;
    l = next;
  }
  double sum = 0.0;
  for (std::size_t k = 0; k < types; ++k) {
    const double e = less ? mobility[k] : 1.0 / mobility[k];
    const double part = l * e / (1.0 + l * e);
    out[k] = there[k] * (less ? part : 1.0 - part);
    sum += out[k];
  }
  for (std::size_t k = 0; k < types; ++k) out[k] *= amount / sum;
}

/// Tridiagonal system with a dominant diagonal; the solution replaces
/// `right`. `work` is room to work in.
void solveRow(const std::vector<double>& lower,
              const std::vector<double>& diagonal,
              const std::vector<double>& upper, std::vector<double>& right,
              std::vector<double>& work) {
  const int n = static_cast<int>(right.size());
  work.resize(n);
  double pivot = diagonal[0];
  right[0] /= pivot;
  for (int i = 1; i < n; ++i) {
    work[i] = upper[i - 1] / pivot;
    pivot = diagonal[i] - lower[i] * work[i];
    right[i] = (right[i] - lower[i] * right[i - 1]) / pivot;
  }
  for (int i = n - 2; i >= 0; --i) right[i] -= work[i + 1] * right[i + 1];
}

/// One coast in one increment. Piece j lies between point j and the next
/// one. Positive fluxes go toward higher numbers.
struct LineWork {
  int first = 0;                  // number of its first point among all
  std::vector<double> rate;       // m³/ka at the present bed, per piece
  std::vector<double> stiffness;  // its fall per radian of turning
  // Per point, only with a given balance
  std::vector<double> width;      // length of coast that it stands for, m
  std::vector<double> exposed;    // part of it that the waves reach
  std::vector<double> advance;    // m, per point
  std::vector<double> wanted;     // volume of the increment, per piece
  std::vector<double> flux;       // the same after the limits of supply
  double passing = 0;             // wanted over both ends, given balance
  double before = 0, after = 0;   // over the edges, at the first and at the
                                  // last point
  std::vector<double> typeFlux;   // positive, per piece and moving type
  std::vector<double> typeBefore, typeAfter;
};

/// A deposit that waits for room, in metres of a cell
struct Waiting {
  Point place;
  std::vector<double> volume;
};

bool nothingLeft(const Waiting& one) {
  return std::all_of(one.volume.begin(), one.volume.end(),
                     [](double v) { return v == 0.0; });
}

/// What lies on one point of the coast in an increment
struct PointWork {
  double waiting = 0;               // sand and gravel, sum
  double given = 0;                 // by the given balance; negative: a loss
  double unmet = 0;                 // part of it that could not be done
  double balance = 0;               // what it gains, or loses if negative
  std::vector<double> held;         // waiting here before, per type
  std::vector<double> freed;        // taken out by the retreat, per type
  std::vector<double> stock;        // active layers, per moving type
  bool wide = false;                // the stock includes the beach
  std::vector<double> givenTypes;   // of the given gain or loss, positive,
                                    // per moving type
  std::vector<double> gain;         // per moving type
  std::vector<double> taken, laid;  // per type
  std::vector<double> left;         // found no room, per type
  std::vector<double> fines;        // set free and kept in hand, per type
};

/// How much of the top of a column can travel along the coast: pairs of
/// thickness and moving volume above it, from the surface down
struct ColumnTop {
  std::vector<double> thickness, moving;
  double movingAbove(double cut) const {
    if (!(cut > 0.0)) return 0.0;
    const std::size_t i =
        std::lower_bound(thickness.begin() + 1, thickness.end(), cut) -
        thickness.begin();
    if (i >= thickness.size()) return moving.back();
    const double part =
        (cut - thickness[i - 1]) / (thickness[i] - thickness[i - 1]);
    return moving[i - 1] + part * (moving[i] - moving[i - 1]);
  }
};

class CoastDrift {
public:
  CoastDrift(Grid& top, Strata& strata,
             const std::vector<WaveCondition>& conditions,
             const std::vector<WaveFieldResult>& fields,
             const DriftSettings& settings, DriftReport& report)
      : top_(top), strata_(strata), settings_(settings), report_(report),
        nx_(static_cast<int>(top.n_rows)), ny_(static_cast<int>(top.n_cols)),
        dx_(settings.cellside), sea_(settings.sea_level), area_(dx_ * dx_),
        types_(strata.types()) {
    for (std::size_t c = 0; c < conditions.size(); ++c) {
      if (!(conditions[c].height > 0.0) || !(conditions[c].share > 0.0))
        continue;
      Condition one;
      one.wave = conditions[c];
      one.field = &fields[c];
      conditions_.push_back(std::move(one));
    }
  }

  bool prepare(std::string& error);
  void run(double begin, double end, WaitingSand& waiting, Grid& drift);

private:
  struct Condition {
    WaveCondition wave;
    const WaveFieldResult* field = nullptr;
    DriftLaw law;
    Point travel;             // unit vector the waves travel in
    std::vector<double> loss;  // part of the height that is left, per node
    std::vector<double> held;  // the same for each piece at the begin
  };
  /// The waves of one condition at one piece
  struct Incidence {
    double angle = 0;   // positive if the sand goes to higher numbers
    double loss = 0;
    bool lit = false;
  };

  bool passesOn() const {
    return settings_.balance_given && !settings_.closed_edges;
  }
  double endWidth(const CoastLine& line, bool last) const;
  double givenVolume(const LineWork& work, int i, double span) const;
  bool moving(int type) const { return place_[type] >= 0; }
  int pointCount() const {
    return static_cast<int>(strips_.start.empty() ? 0
                                                  : strips_.start.size() - 1);
  }

  void findLosses();
  void holdLosses();
  double lossBetween(const Point& place, const Condition& condition) const;
  int nearestAtBegin(const Point& place) const;
  double lossAt(const Point& place, const Point& normal,
                const Condition& condition) const;
  void findCoast();
  void findMixes();
  void findRates();
  void lineRates(const CoastLine& line, LineWork& work) const;
  double solveAdvance(double span);
  void solveLine(const CoastLine& line, double span, LineWork& work) const;
  template <class Visit>
  void downstream(int n, bool closed, const std::vector<double>& flux,
                  double largest, Visit&& visit) const;
  void limitSupply(const CoastLine& line, LineWork& work);
  void shareTypes(const CoastLine& line, LineWork& work);
  void increment(double span);

  double profile(double distance) const {
    return distance > 0.0
               ? sea_ - deanFactor_ * dm::pow(distance, kDeanPower)
               : sea_;
  }
  double fillTo(int p, double shift, std::vector<double>* rise) const;
  double findGrowth(int p, double volume, std::vector<double>& rise) const;
  void columnTops(int p, std::vector<ColumnTop>& tops) const;
  double cutTo(int p, double shift, const std::vector<ColumnTop>& tops,
               std::vector<double>* depth) const;
  double mostRetreat(int p) const;
  void retreat(int p, PointWork& work);
  void readStock(int p, PointWork& work) const;
  bool onShoreface(int at, bool wide) const;
  double takeType(int p, int type, double amount, bool wide,
                  std::vector<double>* taken);
  void layDown(int p, PointWork& work);
  void settleFines();
  double nearestOf(const std::vector<int>& node,
                   const std::vector<std::size_t>& row, const Point& at) const;
  void put(int node, const double* volume);

  void collectWaiting(PointWork& work, const Point& place);
  void account(const PointWork& work);
  void placeWaiting();
  void mapDrift();
  void reportLines(double span);

  Grid& top_;
  Strata& strata_;
  const DriftSettings& settings_;
  DriftReport& report_;
  const int nx_, ny_;
  const double dx_, sea_, area_;
  const int types_;

  std::vector<Condition> conditions_;
  std::vector<Point> middles_;     // of the pieces of the coast at the begin
  double deanFactor_ = 0, depth_ = 0, width_ = 0;
  double shift_ = 0;               // largest shift of the profile, m
  std::vector<int> place_;         // of a type among the moving ones, or -1
  std::vector<int> type_;          // of a moving type among all
  std::vector<double> mobility_;   // per moving type
  int moved_ = 0;                  // number of moving types

  CoastFinder finder_;
  CoastSettings coast_;
  LeeFinder lee_;
  StripFinder stripFinder_;
  StripSettings strip_;
  std::vector<CoastLine> lines_;
  std::vector<LineWork> works_;
  CoastStrips strips_;
  std::vector<Point> points_;      // of all lines
  std::vector<PointWork> pointWork_;
  std::vector<double> mix_;        // shares of the moving types in the active
                                   // layers of each point
  std::vector<double> mean_;       // their mean mobility
  std::vector<Waiting> waiting_;   // sand and gravel
  std::vector<Waiting> fines_;     // in hand, where they were set free

  std::vector<Sum> taken_, laid_, in_, out_, gained_, lost_;
  Sum unmet_, exposed_;            // m of a cell; m of coast times ka
  std::vector<Sum> carriedX_, carriedY_;   // per node
  std::vector<double> nowX_, nowY_;
  std::vector<int> nowCount_, nowNodes_;
};

// Preparation ------------------------------------------------------------

bool CoastDrift::prepare(std::string& error) {
  const int classes = strata_.classes(), sources = strata_.sources();
  place_.assign(types_, -1);
  for (int c = 0; c < classes; ++c) {
    const double d = settings_.diameter[c];
    if (d < kFinestDrift) {
      continue;
    }
    for (int s = 0; s < sources; ++s) {
      place_[c * sources + s] = moved_++;
      type_.push_back(c * sources + s);
      mobility_.push_back(grainFactor(d, settings_.porosity[c]));
    }
  }
  taken_.assign(types_, Sum());
  laid_.assign(types_, Sum());
  in_.assign(types_, Sum());
  out_.assign(types_, Sum());
  gained_.assign(types_, Sum());
  lost_.assign(types_, Sum());
  if (moved_ == 0 || conditions_.empty()) return true;
  std::vector<WaveCondition> waves;
  for (const Condition& c : conditions_) waves.push_back(c.wave);
  const MovingShoreface moving =
      movingShoreface(waves, settings_.diameter, settings_.settling,
                      settings_.active_depth);
  deanFactor_ = moving.factor;
  depth_ = moving.depth;
  width_ = moving.width;
  shift_ = kLargestShift * dx_;
  report_.depth = depth_;
  report_.width = width_;

  coast_.cellside = dx_;
  coast_.level = sea_ - kCoastDepth;
  coast_.sea_level = sea_;
  coast_.spacing = std::max(dx_, width_ / kPointsPerWidth);
  coast_.smoothing = std::max(kSmoothCells * dx_, kSmoothPart * width_);
  coast_.least_length = kLeastLine * dx_;
  for (bool& side : coast_.open_side) side = false;
  for (Condition& c : conditions_) {
    waveDirection(c.wave.azimuth, c.travel.x, c.travel.y);
    if (c.travel.x > 0.0) coast_.open_side[0] = true;
    if (c.travel.x < 0.0) coast_.open_side[1] = true;
    if (c.travel.y > 0.0) coast_.open_side[2] = true;
    if (c.travel.y < 0.0) coast_.open_side[3] = true;
    if (!DriftLaw::make(c.wave.height, c.wave.period, c.wave.share,
                        deanFactor_, c.law, error))
      return false;
  }
  strip_.cellside = dx_;
  strip_.level = coast_.level;
  strip_.sea_level = sea_;
  strip_.reach = std::max(kReachWidths * width_, kReachCells * dx_);
  strip_.seaward = width_ + shift_;
  strip_.landward = shift_;
  return true;
}

/// The part of the wave height that is left at each node: the root of the
/// energy flux over that of deep water. The flux comes from the energy,
/// F = E c_g cos(angle) / cos(deep-water angle)
void CoastDrift::findLosses() {
  const long nodes = static_cast<long>(nx_) * ny_;
  for (Condition& c : conditions_) {
    const double T = c.wave.period;
    const double hrms = c.wave.height / std::sqrt(2.0);
    const double c0 = wave::kGravity * T / (2.0 * wave::kPi);
    const double deep = wave::kRho * wave::kGravity * hrms * hrms * c0 / 16.0;
    const DepthTable table(T, breakerIndex(c.wave.height, T));
    c.loss.assign(nodes, 0.0);
    const WaveFieldResult& f = *c.field;
#ifdef _OPENMP
#pragma omp parallel for schedule(static) if (nodes >= 4096)
#endif
    for (long i = 0; i < nodes; ++i) {
      const double depth = sea_ - top_[i];
      if (!(depth > 0.0) || !(f.energy[i] > 0.0)) continue;
      const double turned =
          f.dir_x[i] * f.normal_x[i] + f.dir_y[i] * f.normal_y[i];
      const double before =
          c.travel.x * f.normal_x[i] + c.travel.y * f.normal_y[i];
      if (!(before > 0.0) || !(turned > 0.0)) continue;
      const double flux =
          f.energy[i] / table.at(depth).per_cg * (turned / before);
      c.loss[i] = std::sqrt(std::min(1.0, flux / deep));
    }
  }
}

/// The loss factor between the four nodes around a place, linear in x and in
/// y. Nodes without waves do not count; 0 if there are only such nodes
double CoastDrift::lossBetween(const Point& place,
                               const Condition& condition) const {
  const double x = std::min(std::max(place.x / dx_, 0.0), nx_ - 1.0);
  const double y = std::min(std::max(place.y / dx_, 0.0), ny_ - 1.0);
  const int ix = std::max(0, std::min(static_cast<int>(x), nx_ - 2));
  const int iy = std::max(0, std::min(static_cast<int>(y), ny_ - 2));
  const double u = x - ix, v = y - iy;
  double sum = 0.0, weights = 0.0;
  for (int c = 0; c < 4; ++c) {
    const int jx = std::min(ix + c % 2, nx_ - 1);
    const int jy = std::min(iy + c / 2, ny_ - 1);
    const double weight = (c % 2 ? u : 1.0 - u) * (c / 2 ? v : 1.0 - v);
    const double loss = condition.loss[jx + static_cast<long>(jy) * nx_];
    if (!(loss > 0.0)) continue;
    sum += weight * loss;
    weights += weight;
  }
  return weights > 0.0 ? sum / weights : 0.0;
}

/// The loss factor at the foot of the shoreface: seaward from a piece, where
/// the depth first reaches that to which the shoreface moves. Nearer to the
/// coast the waves already break, and the transport law contains that loss.
/// If the way ends before, the deepest place on it counts.
double CoastDrift::lossAt(const Point& place, const Point& normal,
                          const Condition& condition) const {
  const double step = 0.5 * dx_;
  const int steps = static_cast<int>(std::floor(strip_.reach / step));
  double deepest = 0.0, loss = 0.0;
  double lastDepth = 0.0, lastLoss = 0.0;
  for (int k = 0; k <= steps; ++k) {
    const Point p = place + normal * (step * k);
    // The smoothed line can begin a little outside the grid
    if (k > 0 && (p.x < 0.0 || p.y < 0.0 || p.x > (nx_ - 1) * dx_ ||
                  p.y > (ny_ - 1) * dx_))
      break;
    const double depth = sea_ - bedAt(top_, dx_, p);
    const double here = lossBetween(p, condition);
    if (depth >= depth_) {
      if (k == 0 || !(lastLoss > 0.0)) return here;
      if (!(here > 0.0)) return lastLoss;
      const double part = (depth_ - lastDepth) / (depth - lastDepth);
      return lastLoss + part * (here - lastLoss);
    }
    if (depth > deepest) {
      deepest = depth;
      loss = here;
    } else if (!(depth > 0.0) && deepest > 0.0) {
      break;  // land behind water
    }
    lastDepth = depth;
    lastLoss = here;
  }
  return loss;
}

/// Finds the losses of the pieces of the coast at the begin and smooths them
/// along each line like its points: the coast does not follow changes that
/// are shorter than this. Pieces without waves take no part, and beyond the
/// ends of a line there are none.
void CoastDrift::holdLosses() {
  middles_.clear();
  for (Condition& c : conditions_) c.held.clear();
  for (const CoastLine& line : lines_) {
    const int n = line.size(), pieces = line.pieces();
    const std::vector<double> weights =
        gaussWeights(coast_.smoothing / line.spacing, kLossReach);
    const int reach = static_cast<int>(weights.size()) - 1;
    std::vector<Point> normals(pieces);
    std::vector<char> has(pieces, 0);
    for (int j = 0; j < pieces; ++j) {
      const Point& a = line.points[j];
      const Point way = line.points[(j + 1) % n] - a;
      const double size = dm::dotAbs(way);
      if (!(size > 0.0)) continue;
      has[j] = 1;
      normals[j] = Point(way.y / size, -way.x / size);
      middles_.push_back(a + way * 0.5);
    }
    for (Condition& c : conditions_) {
      std::vector<double> found(pieces, 0.0);
      for (int j = 0; j < pieces; ++j) {
        if (!has[j]) continue;
        const Point middle = (line.points[j] + line.points[(j + 1) % n]) * 0.5;
        found[j] = lossAt(middle, normals[j], c);
      }
      const auto at = [&](int j) {
        if (line.closed) return found[(j % pieces + pieces) % pieces];
        return j >= 0 && j < pieces ? found[j] : 0.0;
      };
      for (int j = 0; j < pieces; ++j) {
        if (!has[j]) continue;
        if (!(found[j] > 0.0)) {
          c.held.push_back(0.0);
          continue;
        }
        double sum = weights[0] * found[j], all = weights[0];
        for (int k = 1; k <= reach; ++k) {
          const double before = at(j - k), after = at(j + k);
          // Both sides together, so that a mirrored line gives the same sum
          sum += weights[k] * (before + after);
          all += weights[k] * ((before > 0.0) + (after > 0.0));
        }
        c.held.push_back(sum / all);
      }
    }
  }
}

/// The piece at the begin that lies nearest to a place, the first of equals
int CoastDrift::nearestAtBegin(const Point& place) const {
  int nearest = -1;
  double least = std::numeric_limits<double>::infinity();
  for (std::size_t i = 0; i < middles_.size(); ++i) {
    const Point way = middles_[i] - place;
    const double d2 = way.x * way.x + way.y * way.y;
    if (d2 < least) {
      least = d2;
      nearest = static_cast<int>(i);
    }
  }
  return nearest;
}

// Coast and transport ----------------------------------------------------

void CoastDrift::findCoast() {
  finder_.find(top_, coast_, lines_);
  stripFinder_.find(top_, lines_, strip_, strips_);
  points_.clear();
  works_.resize(lines_.size());
  for (std::size_t l = 0; l < lines_.size(); ++l) {
    works_[l].first = static_cast<int>(points_.size());
    points_.insert(points_.end(), lines_[l].points.begin(),
                   lines_[l].points.end());
  }
}

/// Nodes of the shoreface of a point, whose active layers mix with what is
/// carried; `wide`: also the beach that a retreat can reach
bool CoastDrift::onShoreface(int at, bool wide) const {
  const double s = strips_.sea[at];
  if (!(s < width_) || top_[strips_.node[at]] < sea_ - depth_) return false;
  return s > (wide ? -shift_ : 0.0);
}

/// Moving types in the active layers of a point. If its shoreface has none,
/// the beach counts too
void CoastDrift::readStock(int p, PointWork& work) const {
  std::vector<double> part(types_);
  for (const bool wide : {false, true}) {
    work.stock.assign(moved_, 0.0);
    work.wide = wide;
    double all = 0.0;
    for (int at = strips_.start[p]; at < strips_.start[p + 1]; ++at) {
      if (!onShoreface(at, wide)) continue;
      const long node = strips_.node[at];
      const double height =
          strata_.coverFractions(node, part.data()) * strata_.activeDepth();
      for (int m = 0; m < moved_; ++m) {
        const double v = part[type_[m]] * height;
        work.stock[m] += v;
        all += v;
      }
    }
    if (all > 0.0) return;
  }
}

/// The mix of the moving types at each point and its mean mobility
void CoastDrift::findMixes() {
  const int count = pointCount();
  mean_.assign(count, mobility_[0]);
  mix_.assign(static_cast<std::size_t>(count) * moved_, 1.0);
  if (moved_ == 1) return;
#ifdef _OPENMP
#pragma omp parallel for schedule(static) if (count >= kParallelPoints)
#endif
  for (int p = 0; p < count; ++p) {
    PointWork& work = pointWork_[p];
    readStock(p, work);
    double all = 0.0, mean = 0.0;
    for (int m = 0; m < moved_; ++m) all += work.stock[m];
    for (int m = 0; m < moved_; ++m) {
      const double share = all > 0.0 ? work.stock[m] / all : 0.0;
      mix_[static_cast<std::size_t>(p) * moved_ + m] = share;
      mean += share * mobility_[m];
    }
    mean_[p] = mean;
  }
  // A point without sand of its own passes on what comes from others: it
  // has the mix of the nearest point of its line that has some
  for (std::size_t l = 0; l < lines_.size(); ++l) {
    const int n = lines_[l].size(), first = works_[l].first;
    std::vector<int> from(n, -1);
    for (int i = 0; i < n; ++i) {
      if (mean_[first + i] > 0.0) continue;
      for (int r = 1; r < n && from[i] < 0; ++r) {
        for (int j : {i - r, i + r}) {
          if (lines_[l].closed) j = (j % n + n) % n;
          if (j >= 0 && j < n && mean_[first + j] > 0.0 && from[i] < 0)
            from[i] = j;
        }
      }
    }
    for (int i = 0; i < n; ++i) {
      if (from[i] < 0) continue;
      std::copy_n(&mix_[static_cast<std::size_t>(first + from[i]) * moved_],
                  moved_, &mix_[static_cast<std::size_t>(first + i) * moved_]);
    }
    for (int i = 0; i < n; ++i)
      if (from[i] >= 0) mean_[first + i] = mean_[first + from[i]];
  }
}

void CoastDrift::lineRates(const CoastLine& line, LineWork& work) const {
  const int n = line.size(), pieces = line.pieces();
  const int count = static_cast<int>(conditions_.size());
  const double farthest =
      std::min(kLeeFarthest, std::max(nx_, ny_) * dx_);
  std::vector<Incidence> all(static_cast<std::size_t>(pieces) * count);
#ifdef _OPENMP
#pragma omp parallel for schedule(static) if (pieces >= kParallelPoints)
#endif
  for (int j = 0; j < pieces; ++j) {
    const Point& a = line.points[j];
    const Point& b = line.points[(j + 1) % n];
    const double size = dm::dotAbs(b - a);
    if (!(size > 0.0)) continue;
    const Point along = (b - a) / size;
    const Point normal(along.y, -along.x);
    const Point middle = (a + b) * 0.5;
    const Point front = middle + normal * (kLeeFront * dx_);
    // The losses are held: a piece has those of the nearest piece at the
    // begin
    const int held = nearestAtBegin(middle);
    if (held < 0) continue;
    for (int c = 0; c < count; ++c) {
      const Condition& condition = conditions_[c];
      const Point& t = condition.travel;
      const double toward = -(t.x * normal.x + t.y * normal.y);
      if (!(toward > 0.0)) continue;
      if (lee_.behindLand(front, -t, kLeeNearest * dx_, farthest, &line))
        continue;
      Incidence& one = all[static_cast<std::size_t>(j) * count + c];
      one.angle = dm::atan2(t.x * along.x + t.y * along.y, toward);
      one.loss = condition.held[held];
      one.lit = true;
    }
  }

  if (settings_.balance_given) {
    // A piece takes part if any condition reaches it, a point with the mean
    // of the pieces beside it
    const auto reached = [&](int j) {
      const Incidence* one = &all[static_cast<std::size_t>(j) * count];
      return std::any_of(one, one + count,
                         [](const Incidence& w) { return w.lit; }) ? 0.5 : 0.0;
    };
    work.exposed.resize(n);
    for (int i = 0; i < n; ++i) {
      const int before = i > 0 ? i - 1 : line.closed ? pieces - 1 : 0;
      const int after = i < pieces ? i : pieces - 1;
      work.exposed[i] = reached(before) + reached(after);
    }
    work.width.assign(n, line.spacing);
    if (passesOn() && !line.closed) {
      work.width[0] = endWidth(line, false);
      work.width[n - 1] = endWidth(line, true);
    }
  }

  work.rate.assign(pieces, 0.0);
  work.stiffness.assign(pieces, 0.0);
  for (int j = 0; j < pieces; ++j) {
    for (int c = 0; c < count; ++c) {
      const Incidence& one = all[static_cast<std::size_t>(j) * count + c];
      if (!one.lit || !(one.loss > 0.0)) continue;
      const DriftLaw& law = conditions_[c].law;
      const double size = std::fabs(one.angle);
      const double most = law.steepest(one.loss);
      const bool up = one.angle >= 0.0;  // toward higher numbers
      // The sand comes from the point behind; the mobility is that of its
      // mix
      const double mobility = mean_[work.first + (up ? j : (j + 1) % n)];
      double used = size;
      bool steep = false;
      if (size > most) {
        steep = true;
        int behind = up ? j - 1 : j + 1;
        if (line.closed) behind = (behind + pieces) % pieces;
        // Beyond the end of an open line the coast goes on as it is
        if (behind >= 0 && behind < pieces) {
          const Incidence& other =
              all[static_cast<std::size_t>(behind) * count + c];
          if (other.lit)
            used = std::fabs(other.angle) <= most ? most
                                                  : std::fabs(other.angle);
        }
      }
      const DriftRate rate = law.at(used, one.loss);
      work.rate[j] += (up ? rate.value : -rate.value) * mobility;
      if (!steep)
        work.stiffness[j] += std::max(0.0, rate.slope) * mobility;
    }
  }
}

void CoastDrift::findRates() {
  lee_.set(top_, dx_, sea_ - kLeeDepth);
  for (std::size_t l = 0; l < lines_.size(); ++l)
    lineRates(lines_[l], works_[l]);
}

/// Length of coast that an end of an open line stands for, m: half the way to
/// the next point, and outward to the side of the cell in which the line ends
double CoastDrift::endWidth(const CoastLine& line, bool last) const {
  const int n = line.size();
  const Point way = last ? line.points[n - 1] - line.points[n - 2]
                         : line.points[1] - line.points[0];
  const double along = std::max(std::fabs(way.x), std::fabs(way.y));
  const double slant = along > 0.0 ? dm::dotAbs(way) / along : 1.0;
  return 0.5 * line.spacing + 0.5 * dx_ * slant;
}

/// Volume in m³ that point i of a line gains in `span` by the given balance,
/// negative if it loses. A gain has the mix of the sand at the coast; where
/// a whole line has none, nothing is gained.
double CoastDrift::givenVolume(const LineWork& work, int i,
                               double span) const {
  const double b = settings_.sand_balance;
  if (b > 0.0 && !(mean_[work.first + i] > 0.0)) return 0.0;
  return span * kYearsPerKa * b * work.width[i] * work.exposed[i];
}

/// Advance n of the points of a line over `span`, implicit in the turning of
/// the coast: D a n_i = -span (Q_i+1/2 - Q_i-1/2) with
/// Q = rate - stiffness * (n_i+1 - n_i) / a. With a given balance its volume
/// is added, the mean rate of the line goes over both of its ends, and in
/// place of the first a stands the length that belongs to the point.
void CoastDrift::solveLine(const CoastLine& line, double span,
                           LineWork& work) const {
  const int n = line.size(), pieces = line.pieces();
  const double a = line.spacing;
  std::vector<double>& right = work.advance;
  std::vector<double> lower(n, 0.0), diagonal(n), upper(n, 0.0), room;
  right.assign(n, 0.0);
  double mean = 0.0;
  if (passesOn() && !line.closed) {
    for (double q : work.rate) mean += q;
    mean /= pieces;
  }
  work.passing = span * mean / area_;
  for (int i = 0; i < n; ++i) {
    const bool end = !line.closed && (i == 0 || i == n - 1);
    // Without a balance an end has a whole length too: half of it lies beyond
    // the last node, where the cell of this node ends
    diagonal[i] = depth_ * (settings_.balance_given ? work.width[i] : a);
    if (end && passesOn()) {
      right[i] += i == 0 ? span * mean : -span * mean;
    } else if (end && !settings_.closed_edges) {
      // Over the edge goes as much as through the last piece: no change
      continue;
    }
    if (settings_.balance_given)
      right[i] += givenVolume(work, i, span);
    const int before = i > 0 ? i - 1 : line.closed ? pieces - 1 : -1;
    const int after = i < pieces ? i : -1;
    if (before >= 0) {
      right[i] += span * work.rate[before];
      lower[i] = -span * work.stiffness[before] / a;
      diagonal[i] -= lower[i];
    }
    if (after >= 0) {
      right[i] -= span * work.rate[after];
      upper[i] = -span * work.stiffness[after] / a;
      diagonal[i] -= upper[i];
    }
  }
  if (!line.closed) {
    solveRow(lower, diagonal, upper, right, room);
  } else {
    // The corners of the matrix as one product of two vectors (Sherman and
    // Morrison)
    const double top = lower[0], bottom = upper[n - 1];
    const double g = -diagonal[0];
    diagonal[0] -= g;
    diagonal[n - 1] -= top * bottom / g;
    std::vector<double> side(n, 0.0);
    side[0] = g;
    side[n - 1] = bottom;
    solveRow(lower, diagonal, upper, right, room);
    solveRow(lower, diagonal, upper, side, room);
    const double part = (right[0] + top * right[n - 1] / g) /
                        (1.0 + side[0] + top * side[n - 1] / g);
    for (int i = 0; i < n; ++i) right[i] -= part * side[i];
  }
  work.wanted.resize(pieces);
  for (int j = 0; j < pieces; ++j) {
    const double turn = (right[(j + 1) % n] - right[j]) / a;
    work.wanted[j] =
        span * (work.rate[j] - work.stiffness[j] * turn) / area_;
  }
}

/// Solves all lines and returns the largest advance
double CoastDrift::solveAdvance(double span) {
  double largest = 0.0;
  for (std::size_t l = 0; l < lines_.size(); ++l) {
    solveLine(lines_[l], span, works_[l]);
    for (double n : works_[l].advance)
      largest = std::max(largest, std::fabs(n));
  }
  return largest;
}

// Going downstream -------------------------------------------------------

/// Calls visit(i) for the n points of a line so that all that brings sand to
/// a point comes before it. `visit` sets what leaves the point and returns
/// the largest change of it. Around a closed line on which the sand goes in
/// a circle this is done again until the changes are small.
template <class Visit>
void CoastDrift::downstream(int n, bool closed,
                            const std::vector<double>& flux, double largest,
                            Visit&& visit) const {
  const int pieces = closed ? n : n - 1;
  const auto before = [&](int i) {
    return i > 0 ? flux[i - 1] : closed ? flux[pieces - 1] : 0.0;
  };
  const auto after = [&](int i) { return i < pieces ? flux[i] : 0.0; };
  // Starts: points that nothing reaches from the side behind
  int rising = 0, falling = n - 1;
  bool circle = false;
  if (closed) {
    rising = falling = -1;
    for (int i = 0; i < n; ++i) {
      if (rising < 0 && !(before(i) > 0.0)) rising = i;
      if (falling < 0 && !(after(i) < 0.0)) falling = i;
    }
    circle = rising < 0 || falling < 0;
    rising = std::max(rising, 0);
    falling = std::max(falling, 0);
  }
  for (int sweep = 0; sweep < kMostSweeps; ++sweep) {
    double change = 0.0;
    for (int k = 0; k < n; ++k) {
      const int i = (rising + k) % n;
      if (after(i) > 0.0) change = std::max(change, visit(i));
    }
    for (int k = 0; k < n; ++k) {
      const int i = (falling - k + n) % n;
      if (before(i) < 0.0 && !(after(i) > 0.0))
        change = std::max(change, visit(i));
    }
    if (!circle || !(change >= kSweepTolerance * largest)) break;
  }
}

/// Cuts the fluxes to what the points have and get
void CoastDrift::limitSupply(const CoastLine& line, LineWork& work) {
  const int n = line.size();
  // One flux over both ends: it is a piece from the last point to the first
  const bool joined = !line.closed && passesOn();
  const bool ring = line.closed || joined;
  const int pieces = ring ? n : n - 1;
  const bool open = !ring && !settings_.closed_edges;
  if (joined) work.wanted.push_back(work.passing);
  work.flux = work.wanted;
  work.before = work.after = 0.0;
  double largest = 0.0;
  for (double q : work.wanted) largest = std::max(largest, std::fabs(q));
  std::vector<double> stock(n, -1.0);  // found when it is needed
  downstream(n, ring, work.wanted, largest, [&](int i) {
    if (open && (i == 0 || i == n - 1)) return 0.0;  // gets what it gives
    const int before = i > 0 ? i - 1 : ring ? pieces - 1 : -1;
    const int after = i < pieces ? i : -1;
    const PointWork& point = pointWork_[work.first + i];
    double gets = point.waiting + std::max(0.0, point.given), gives = 0.0;
    if (before >= 0) {
      gets += std::max(0.0, work.flux[before]);
      gives += std::max(0.0, -work.wanted[before]);
    }
    if (after >= 0) {
      gets += std::max(0.0, -work.flux[after]);
      gives += std::max(0.0, work.wanted[after]);
    }
    double part = 1.0;
    if (gives > gets) {
      if (stock[i] < 0.0) stock[i] = mostRetreat(work.first + i);
      if (gives > gets + stock[i])
        part = std::max(0.0, gets + stock[i]) / gives;
    }
    double change = 0.0;
    const auto set = [&](int j) {
      const double q = part * work.wanted[j];
      change = std::max(change, std::fabs(q - work.flux[j]));
      work.flux[j] = q;
    };
    if (before >= 0 && work.wanted[before] < 0.0) set(before);
    if (after >= 0 && work.wanted[after] > 0.0) set(after);
    return change;
  });
  if (open) {
    work.before = work.flux[0];
    work.after = work.flux[pieces - 1];
  }
  if (joined) {
    work.before = work.after = work.flux.back();
    work.flux.pop_back();
    work.wanted.pop_back();
  }
  for (int i = 0; i < n; ++i) {
    const double from =
        i > 0 ? work.flux[i - 1] : line.closed ? work.flux[pieces - 1]
                                               : work.before;
    const double to = i < line.pieces() ? work.flux[i] : work.after;
    PointWork& point = pointWork_[work.first + i];
    point.balance = (from - to) + point.waiting;
    // How much of a loss there is sand for shows when the coast is cut
    if (settings_.balance_given) point.balance += point.given;
  }
}

/// Divides the fluxes among the moving types
void CoastDrift::shareTypes(const CoastLine& line, LineWork& work) {
  const int n = line.size(), pieces = line.pieces();
  const int m = moved_;
  work.typeFlux.assign(static_cast<std::size_t>(pieces) * m, 0.0);
  work.typeBefore.assign(m, 0.0);
  work.typeAfter.assign(m, 0.0);
  // What comes over an edge has the mix that the waves take from the end, and
  // a given gain that which they take from its point
  const auto enter = [&](int i, double amount, std::vector<double>& types) {
    const int p = work.first + i;
    if (!(mean_[p] > 0.0)) return;
    for (int k = 0; k < m; ++k)
      types[k] = amount * (mix_[static_cast<std::size_t>(p) * m + k] *
                           mobility_[k] / mean_[p]);
  };
  if (work.before > 0.0) enter(0, work.before, work.typeBefore);
  if (work.after < 0.0) enter(n - 1, -work.after, work.typeAfter);
  for (int i = 0; settings_.balance_given && i < n; ++i) {
    PointWork& point = pointWork_[work.first + i];
    point.givenTypes.assign(m, 0.0);
    if (point.given > 0.0) enter(i, point.given, point.givenTypes);
  }

  double largest = 0.0;
  for (double q : work.flux) largest = std::max(largest, std::fabs(q));
  std::vector<double> there(m), out(m);
  const auto visit = [&](int i) {
    const PointWork& point = pointWork_[work.first + i];
    // The two sides: flux away from the point and its types
    double away[2] = {0.0, 0.0};
    double* types[2] = {nullptr, nullptr};
    if (i > 0 || line.closed) {
      const int j = i > 0 ? i - 1 : pieces - 1;
      away[0] = -work.flux[j];
      types[0] = &work.typeFlux[static_cast<std::size_t>(j) * m];
    } else {
      away[0] = -work.before;
      types[0] = work.typeBefore.data();
    }
    if (i < pieces) {
      away[1] = work.flux[i];
      types[1] = &work.typeFlux[static_cast<std::size_t>(i) * m];
    } else {
      away[1] = work.after;
      types[1] = work.typeAfter.data();
    }
    double all = 0.0;
    for (int k = 0; k < m; ++k) {
      there[k] = std::max(0.0, point.stock[k] + point.freed[type_[k]] +
                                   point.held[type_[k]]);
      if (point.given > 0.0) there[k] += point.givenTypes[k];
      for (int side = 0; side < 2; ++side)
        if (away[side] < 0.0) there[k] += types[side][k];
    }
    for (double q : away) all += std::max(0.0, q);
    shareOut(m, there.data(), mobility_.data(), all, out.data());
    double change = 0.0;
    for (int side = 0; side < 2; ++side) {
      if (!(away[side] > 0.0)) continue;
      const double part = away[side] / all;
      for (int k = 0; k < m; ++k) {
        const double q = m == 1 ? away[side] : out[k] * part;
        change = std::max(change, std::fabs(q - types[side][k]));
        types[side][k] = q;
      }
    }
    return change;
  };
  downstream(n, line.closed, work.flux, largest, visit);
  // The ends that only pass sand on over the edge have not been visited
  if (!line.closed) {
    if (work.before < 0.0) visit(0);
    if (work.after > 0.0) visit(n - 1);
  }

  for (int i = 0; i < n; ++i) {
    PointWork& point = pointWork_[work.first + i];
    point.gain.resize(m);
    const int a = i > 0 ? i - 1 : line.closed ? pieces - 1 : -1;
    const double from = a >= 0 ? work.flux[a] : work.before;
    const double to = i < pieces ? work.flux[i] : work.after;
    const double* fromTypes =
        a >= 0 ? &work.typeFlux[static_cast<std::size_t>(a) * m]
               : work.typeBefore.data();
    const double* toTypes =
        i < pieces ? &work.typeFlux[static_cast<std::size_t>(i) * m]
                   : work.typeAfter.data();
    for (int k = 0; k < m; ++k) {
      const double q = (from > 0.0 ? fromTypes[k] : -fromTypes[k]) -
                       (to > 0.0 ? toTypes[k] : -toTypes[k]);
      point.gain[k] = q + (point.freed[type_[k]] + point.held[type_[k]]);
      if (point.given > 0.0) point.gain[k] += point.givenTypes[k];
    }
    const double loss = -point.given - point.unmet;
    if (!(loss > 0.0)) continue;
    // Taken from the mixture that the drift leaves at the point
    if (m == 1) {
      point.givenTypes[0] = loss;
    } else {
      for (int k = 0; k < m; ++k)
        there[k] = std::max(0.0, point.stock[k] + point.gain[k]);
      shareOut(m, there.data(), mobility_.data(), loss,
               point.givenTypes.data());
    }
    for (int k = 0; k < m; ++k) point.gain[k] -= point.givenTypes[k];
  }
  for (int k = 0; k < m; ++k) {
    (work.before > 0.0 ? in_ : out_)[type_[k]].add(work.typeBefore[k]);
    (work.after > 0.0 ? out_ : in_)[type_[k]].add(work.typeAfter[k]);
  }
}

// The profile in the grid ------------------------------------------------

/// Volume that fills the strip of point p up to the profile shifted seaward
/// by `shift`; `rise` receives the rise of each node
double CoastDrift::fillTo(int p, double shift,
                          std::vector<double>* rise) const {
  const int from = strips_.start[p], to = strips_.start[p + 1];
  double sum = 0.0;
  for (int at = from; at < to; ++at) {
    const double s = strips_.sea[at] - shift;
    const double bed = top_[strips_.node[at]];
    double dz = 0.0;
    // Where the profile is shallower than the depth of the shoreface
    if (s < width_ && bed < sea_) dz = std::max(0.0, profile(s) - bed);
    if (rise) (*rise)[at - from] = dz;
    sum += dz;
  }
  return sum;
}

/// Rise of the nodes for a growth by `volume`. Returns what finds room.
double CoastDrift::findGrowth(int p, double volume,
                              std::vector<double>& rise) const {
  const int count = strips_.start[p + 1] - strips_.start[p];
  rise.assign(count, 0.0);
  if (count == 0) return 0.0;
  double high = shift_, low = -shift_;
  const double most = fillTo(p, high, &rise);
  if (most <= volume) return most;
  const double least = fillTo(p, low, &rise);
  if (least >= volume) {
    for (double& dz : rise) dz *= volume / least;
    return volume;
  }
  narrow([&](double x) { return fillTo(p, x, nullptr); }, volume,
         kShiftTolerance * shift_, low, high, least, most);
  // Between the two ends of the bracket, for a step of the volume
  std::vector<double> more(count);
  const double a = fillTo(p, low, &rise), b = fillTo(p, high, &more);
  const double t =
      b > a ? std::min(1.0, std::max(0.0, (volume - a) / (b - a))) : 0.0;
  for (int j = 0; j < count; ++j) rise[j] += t * (more[j] - rise[j]);
  return volume;
}

/// Reads the columns of a strip as deep as the farthest retreat can cut
void CoastDrift::columnTops(int p, std::vector<ColumnTop>& tops) const {
  const int from = strips_.start[p], to = strips_.start[p + 1];
  tops.assign(to - from, ColumnTop());
  std::vector<double> part(types_), volume(types_);
  const auto travelling = [&](const std::vector<double>& v) {
    double sum = 0.0;
    for (int t : type_) sum += v[t];
    return sum;
  };
  for (int at = from; at < to; ++at) {
    ColumnTop& column = tops[at - from];
    column.thickness.assign(1, 0.0);
    column.moving.assign(1, 0.0);
    const double s = strips_.sea[at];
    const long node = strips_.node[at];
    if (!(s > -shift_) || !(s < width_)) continue;
    const double need =
        top_[node] - std::max(profile(s + shift_), sea_ - depth_);
    if (!(need > 0.0)) continue;
    const auto add = [&](double thickness, double moving) {
      if (!(thickness > 0.0)) return;
      column.thickness.push_back(column.thickness.back() + thickness);
      column.moving.push_back(column.moving.back() + moving);
    };
    if (moved_ == types_) {
      const double there =
          strata_.holds(node, need) ? need : strata_.deposits(node);
      add(there, there);
      continue;
    }
    const double active =
        strata_.coverFractions(node, part.data()) * strata_.activeDepth();
    if (!(active > 0.0)) continue;
    add(active, active * travelling(part));
    // The highest layers share the active layer; from the last of these
    // down there are volumes below it
    double shares = 0.0;
    for (int layer = strata_.layers();
         layer > 0 && column.thickness.back() < need; --layer) {
      const double all = strata_.thickness(node, layer);
      if (!(all > 0.0)) continue;
      const double share = std::min(all, std::max(0.0, active - shares));
      shares += share;
      const double below = all - share;
      if (!(below > kNoLayer * active)) continue;
      strata_.volumes(node, layer, volume.data());
      const double moving = travelling(volume) - share * travelling(part);
      add(below, std::min(below, std::max(0.0, moving)));
    }
  }
}

/// Moving volume that is cut if the profile shifts landward by `back`;
/// `depth` receives the cut of each node
double CoastDrift::cutTo(int p, double back,
                         const std::vector<ColumnTop>& tops,
                         std::vector<double>* depth) const {
  const int from = strips_.start[p], to = strips_.start[p + 1];
  double sum = 0.0;
  for (int at = from; at < to; ++at) {
    const ColumnTop& column = tops[at - from];
    double cut = 0.0;
    if (column.thickness.size() > 1) {
      const double s = strips_.sea[at] + back;
      if (s > 0.0) {
        const double bed = top_[strips_.node[at]];
        cut = bed - std::max(profile(s), sea_ - depth_);
        cut = std::min(std::max(0.0, cut), column.thickness.back());
      }
    }
    if (depth) (*depth)[at - from] = cut;
    sum += column.movingAbove(cut);
  }
  return sum;
}

/// The moving volume that the farthest retreat of a point sets free
double CoastDrift::mostRetreat(int p) const {
  std::vector<ColumnTop> tops;
  columnTops(p, tops);
  return cutTo(p, shift_, tops, nullptr);
}

/// Cuts the strip of a point that loses `-balance`. A given loss is made
/// smaller by what the strip does not hold.
void CoastDrift::retreat(int p, PointWork& work) {
  double volume = -work.balance;
  const int from = strips_.start[p];
  const int count = strips_.start[p + 1] - from;
  const auto limitLoss = [&](double most) {
    if (!(work.given < 0.0) || !(volume > most)) return;
    work.unmet = std::min(volume - most, -work.given);
    volume -= work.unmet;
    work.balance = -volume;
  };
  if (count == 0) limitLoss(0.0);
  if (!(volume > 0.0) || count == 0) return;
  std::vector<ColumnTop> tops;
  columnTops(p, tops);
  std::vector<double> depth(count), more(count);
  double low = -shift_, high = shift_;
  const double most = cutTo(p, high, tops, &depth);
  limitLoss(most);
  if (most > volume && !(work.unmet > 0.0)) {
    const double least = cutTo(p, low, tops, &depth);
    if (least >= volume) {
      for (double& cut : depth) cut *= volume / least;
    } else {
      narrow([&](double x) { return cutTo(p, x, tops, nullptr); }, volume,
             kShiftTolerance * shift_, low, high, least, most);
      const double a = cutTo(p, low, tops, &depth);
      const double b = cutTo(p, high, tops, &more);
      const double t =
          b > a ? std::min(1.0, std::max(0.0, (volume - a) / (b - a))) : 0.0;
      for (int j = 0; j < count; ++j) depth[j] += t * (more[j] - depth[j]);
    }
  }
  for (int j = 0; j < count; ++j) {
    if (!(depth[j] > 0.0)) continue;
    const long node = strips_.node[from + j];
    top_[node] += strata_.cut(node, depth[j], false, work.freed.data()).dz;
  }
  for (int t = 0; t < types_; ++t) work.taken[t] += work.freed[t];
}

/// Takes grains of one type out of the active layers of the shoreface, from
/// each node in proportion to what it has. Returns what was there.
double CoastDrift::takeType(int p, int type, double amount, bool wide,
                            std::vector<double>* taken) {
  const int from = strips_.start[p], to = strips_.start[p + 1];
  std::vector<double> part(types_), there(to - from, 0.0);
  double all = 0.0;
  int richest = -1;
  for (int at = from; at < to; ++at) {
    if (!onShoreface(at, wide)) continue;
    const double cover =
        strata_.coverFractions(strips_.node[at], part.data());
    const double v = part[type] * cover * strata_.activeDepth();
    there[at - from] = v;
    all += v;
    if (v > 0.0 && (richest < 0 || v > there[richest])) richest = at - from;
  }
  if (richest < 0) return 0.0;
  const bool one = amount <= kSmallPart * there[richest];
  double sum = 0.0;
  for (int j = 0; j < to - from; ++j) {
    if (one && j != richest) continue;
    double left = one ? amount : std::min(there[j], amount * (there[j] / all));
    const long node = strips_.node[from + j];
    double got = 0.0;
    for (int layer = strata_.layers(); layer > 0 && left > 0.0; --layer) {
      const double v = strata_.remove(node, layer, type, left);
      got += v;
      left -= v;
    }
    top_[node] -= got;
    if (taken) (*taken)[j] += got;
    sum += got;
  }
  return sum;
}

void CoastDrift::put(int node, const double* volume) {
  double sum = 0.0;
  for (int t = 0; t < types_; ++t) sum += volume[t];
  if (!(sum > 0.0)) return;
  strata_.layDown(node, volume);
  top_[node] += sum;
}

/// Brings the gains and losses of the types of a point into its strip
void CoastDrift::layDown(int p, PointWork& work) {
  const int from = strips_.start[p];
  const int count = strips_.start[p + 1] - from;
  std::vector<double> rise(count, 0.0);
  double gains = 0.0;
  for (double g : work.gain) gains += std::max(0.0, g);
  double room = 0.0;
  if (work.balance > 0.0) room = findGrowth(p, work.balance, rise);
  // Part of the gains that finds no room
  double waits =
      work.balance > 0.0 && gains > 0.0
          ? std::min(1.0, std::max(0.0, work.balance - room) / gains)
          : 0.0;
  if (work.balance > 0.0 && !(room > 0.0)) waits = 1.0;

  // Types that leave faster than they arrive come from the active layers,
  // and others take their place. Every type gives the same part at each
  // node, and all types of a node are taken together: then it does not
  // matter how a class is divided among sources
  std::vector<double> part(moved_, 0.0);
  double deepest = 0.0;
  for (int k = 0; k < moved_; ++k) {
    if (!(work.gain[k] < 0.0)) continue;
    const double wanted = -work.gain[k];
    if (moved_ == 1) {  // only rounding
      double got = takeType(p, type_[k], wanted, false, &rise);
      if (got < wanted)
        got += takeType(p, type_[k], wanted - got, true, &rise);
      work.taken[type_[k]] += got;
      work.left[type_[k]] -= wanted - got;  // owed
      continue;
    }
    if (work.stock[k] > 0.0)
      part[k] = std::min(1.0, wanted / work.stock[k]);
    work.left[type_[k]] -=
        std::max(0.0, wanted - part[k] * work.stock[k]);  // owed
    deepest = std::max(deepest, part[k]);
  }
  // The top of the active layers is taken, down to the largest of the parts;
  // what is not wanted of it goes back with the gains
  std::vector<double> back;
  if (deepest > 0.0) {
    back.assign(static_cast<std::size_t>(count) * types_, 0.0);
    for (int j = 0; j < count; ++j) {
      if (!onShoreface(from + j, work.wide)) continue;
      const int node = strips_.node[from + j];
      double* load = &back[static_cast<std::size_t>(j) * types_];
      const double height = strata_.cover(node) * strata_.activeDepth();
      if (!(height > 0.0)) continue;
      top_[node] += strata_.cut(node, deepest * height, false, load).dz;
      for (int k = 0; k < moved_; ++k) {
        const double gone = load[type_[k]] * (part[k] / deepest);
        load[type_[k]] -= gone;
        rise[j] += gone;
        work.taken[type_[k]] += gone;
      }
    }
  }
  if (gains > 0.0 || deepest > 0.0) {
    double sum = 0.0;
    for (double dz : rise) sum += dz;
    if (!(sum > 0.0) && count > 0 && waits < 1.0 && gains > 0.0) {
      // Only rounding is left over: the node nearest to the coast has it
      int nearest = 0;
      for (int j = 1; j < count; ++j)
        if (std::fabs(strips_.sea[from + j]) <
            std::fabs(strips_.sea[from + nearest]))
          nearest = j;
      rise[nearest] = sum = 1.0;
    }
    if (!(sum > 0.0)) waits = 1.0;
    std::vector<double> volume(types_);
    for (int j = 0; j < count; ++j) {
      const double share = sum > 0.0 ? rise[j] / sum * (1.0 - waits) : 0.0;
      if (!(share > 0.0) && back.empty()) continue;
      std::fill(volume.begin(), volume.end(), 0.0);
      for (int k = 0; k < moved_; ++k) {
        volume[type_[k]] = std::max(0.0, work.gain[k]) * share;
        work.laid[type_[k]] += volume[type_[k]];
      }
      if (!back.empty())
        for (int k = 0; k < types_; ++k)
          volume[k] += back[static_cast<std::size_t>(j) * types_ + k];
      put(strips_.node[from + j], volume.data());
    }
    for (int k = 0; k < moved_; ++k)
      work.left[type_[k]] += std::max(0.0, work.gain[k]) * waits;
  }
  // Fine grains do not come back to the shoreface
  for (int t = 0; t < types_; ++t)
    if (!moving(t)) work.fines[t] = work.freed[t];
}

// Fine grains ------------------------------------------------------------

/// Distance from a place to the nearest of the nodes, all in cells. The nodes
/// are in ascending order; `row` tells where each row of the grid begins.
double CoastDrift::nearestOf(const std::vector<int>& node,
                             const std::vector<std::size_t>& row,
                             const Point& at) const {
  double least = std::numeric_limits<double>::infinity();
  const auto look = [&](int iy) {
    const double y = iy - at.y;
    if (iy < 0 || iy >= ny_ || std::fabs(y) >= least) return;
    const auto first = node.begin() + row[iy], end = node.begin() + row[iy + 1];
    const auto next = std::lower_bound(
        first, end, at.x, [&](int i, double x) { return i % nx_ < x; });
    if (next != end) {
      const double x = *next % nx_ - at.x;
      least = std::min(least, std::sqrt(x * x + y * y));
    }
    if (next != first) {
      const double x = *(next - 1) % nx_ - at.x;
      least = std::min(least, std::sqrt(x * x + y * y));
    }
  };
  const int middle = std::min(
      ny_ - 1, std::max(0, static_cast<int>(std::floor(at.y))));
  for (int d = 0; d < ny_; ++d) {
    look(middle - d);
    look(middle + 1 + d);
    if (d - 1 > least) break;
  }
  return least;
}

/// Lays the fine grains in hand on the deep floor of the open sea. A node
/// gets of each place in proportion to its room and to exp(-distance /
/// length). No node gets more than its room: then all parts are made smaller
/// alike, and the rest is laid in further rounds that reach farther. What
/// finds no room stays in hand.
void CoastDrift::settleFines() {
  if (fines_.empty()) return;
  // The deep nodes with room, and their room
  std::vector<char> open;
  finder_.openSea(top_, coast_, open);
  const double ceiling = sea_ - kFinesDepth * depth_;
  std::vector<int> node;
  std::vector<double> room;
  for (int i = 0; i < nx_ * ny_; ++i) {
    if (!open[i] || !(top_[i] < ceiling)) continue;
    node.push_back(i);
    room.push_back(ceiling - top_[i]);
  }
  if (node.empty()) return;

  // In an order that depends only on the places and volumes themselves, so
  // that the sums do not depend on the order of the list
  std::sort(fines_.begin(), fines_.end(),
            [](const Waiting& a, const Waiting& b) {
              if (a.place.x != b.place.x) return a.place.x < b.place.x;
              if (a.place.y != b.place.y) return a.place.y < b.place.y;
              return a.volume < b.volume;
            });
  std::vector<int> fine;  // the types in hand
  for (int t = 0; t < types_; ++t)
    if (!moving(t) &&
        std::any_of(fines_.begin(), fines_.end(),
                    [&](const Waiting& w) { return w.volume[t] > 0.0; }))
      fine.push_back(t);
  if (fine.empty()) return;
  const std::size_t kinds = fine.size();
  const int places = static_cast<int>(fines_.size());

  std::vector<double> laid(static_cast<std::size_t>(nx_) * ny_ * kinds, 0.0);
  std::vector<std::vector<double>> given(kFinesBlocks);
  double length = width_;
  std::vector<std::size_t> row(ny_ + 1);  // first node of each row
  for (int round = 0; round < kFinesRounds && !node.empty(); ++round) {
    const std::size_t nodes = node.size();
    row.assign(ny_ + 1, 0);
    for (int i : node) ++row[i / nx_ + 1];
    for (int iy = 0; iy < ny_; ++iy) row[iy + 1] += row[iy];
    double allRoom = 0.0;
    for (double v : room) allRoom += v;
    // What each node would get, over its room. Every block of places has a
    // sum of its own, and the blocks are added in order
#ifdef _OPENMP
#pragma omp parallel for schedule(dynamic)
#endif
    for (int b = 0; b < kFinesBlocks; ++b) {
      std::vector<double>& sum = given[b];
      sum.assign(nodes * kinds, 0.0);
      std::vector<double> weight(nodes);
      const int from = static_cast<int>(1L * places * b / kFinesBlocks);
      const int to = static_cast<int>(1L * places * (b + 1) / kFinesBlocks);
      for (int j = from; j < to; ++j) {
        const Point at = fines_[j].place / dx_;
        const double least = nearestOf(node, row, at) * dx_;
        // Counted from the nearest node, the weights cannot all vanish.
        // Farther than the reach they are left out if they are less than a
        // small part of the sum, else all nodes count
        double all = 0.0;
        double reach = least + kFinesReach * length;
        std::vector<std::pair<std::size_t, std::size_t>> parts;
        for (const bool whole : {false, true}) {
          if (whole) {
            if (allRoom * dm::exp(-kFinesReach) <= kFinesLeftOut * all) break;
            reach = std::numeric_limits<double>::infinity();
          }
          all = 0.0;
          parts.clear();
          for (int iy = 0; iy < ny_; ++iy) {
            const double y = (iy - at.y) * dx_;
            if (row[iy] == row[iy + 1] || std::fabs(y) > reach) continue;
            std::size_t first = row[iy], end = row[iy + 1];
            if (!whole) {
              const double half = std::sqrt(reach * reach - y * y) / dx_;
              const auto column = [&](int i, double x) {
                return i % nx_ < x;
              };
              const auto begin = node.begin();
              first = std::lower_bound(begin + first, begin + end,
                                       at.x - half, column) - begin;
              end = std::lower_bound(begin + first, begin + end,
                                     at.x + half, column) - begin;
            }
            if (first == end) continue;
            parts.push_back({first, end});
            for (std::size_t i = first; i < end; ++i) {
              const double x = (node[i] - iy * nx_ - at.x) * dx_;
              weight[i] =
                  dm::exp((least - std::sqrt(x * x + y * y)) / length);
              all += room[i] * weight[i];
            }
          }
        }
        for (std::size_t k = 0; k < kinds; ++k) {
          const double part =
              std::max(0.0, fines_[j].volume[fine[k]]) / all;
          if (!(part > 0.0)) continue;
          double* gets = &sum[nodes * k];
          for (const auto& one : parts)
            for (std::size_t i = one.first; i < one.second; ++i)
              gets[i] += part * weight[i];
        }
      }
    }
    std::vector<double>& sum = given[0];
    for (int b = 1; b < kFinesBlocks; ++b)
      for (std::size_t i = 0; i < sum.size(); ++i) sum[i] += given[b][i];
    std::vector<double> filled(nodes, 0.0);
    double fullest = 0.0;
    for (std::size_t i = 0; i < nodes; ++i) {
      for (std::size_t k = 0; k < kinds; ++k) filled[i] += sum[nodes * k + i];
      fullest = std::max(fullest, filled[i]);
    }
    const bool all = fullest <= 1.0;
    const double part = all ? 1.0 : 1.0 / fullest;
    std::size_t left = 0;
    for (std::size_t i = 0; i < nodes; ++i) {
      for (std::size_t k = 0; k < kinds; ++k)
        laid[node[i] * kinds + k] += room[i] * (part * sum[nodes * k + i]);
      const double free = 1.0 - part * filled[i];
      if (!(free > kFinesFull)) continue;
      node[left] = node[i];
      room[left++] = room[i] * free;
    }
    node.resize(left);
    room.resize(left);
    for (Waiting& one : fines_)
      for (int t : fine)
        if (one.volume[t] > 0.0) one.volume[t] *= all ? 0.0 : 1.0 - part;
    if (all) break;
    length *= kFinesFarther;
  }

  std::vector<double> volume(types_, 0.0);
  for (int i = 0; i < nx_ * ny_; ++i) {
    for (std::size_t k = 0; k < kinds; ++k) {
      volume[fine[k]] = laid[i * kinds + k];
      laid_[fine[k]].add(volume[fine[k]]);
    }
    put(i, volume.data());
  }
  fines_.erase(std::remove_if(fines_.begin(), fines_.end(), nothingLeft),
               fines_.end());
}

// Increments -------------------------------------------------------------

/// Moves the volumes of an increment whose advance has been solved
void CoastDrift::increment(double span) {
  const int count = pointCount();
  if (settings_.balance_given) {
    for (std::size_t l = 0; l < lines_.size(); ++l) {
      const LineWork& work = works_[l];
      for (int i = 0; i < lines_[l].size(); ++i) {
        const double given = givenVolume(work, i, span);
        const double length = work.width[i] * work.exposed[i];
        pointWork_[work.first + i].given = given / area_;
        exposed_.add(span * length);
        if (given == 0.0)
          unmet_.add(span * kYearsPerKa *
                     std::fabs(settings_.sand_balance) * length / area_);
      }
    }
  }
  for (std::size_t l = 0; l < lines_.size(); ++l)
    limitSupply(lines_[l], works_[l]);
#ifdef _OPENMP
#pragma omp parallel for schedule(static) if (count >= kParallelPoints)
#endif
  for (int p = 0; p < count; ++p) {
    PointWork& work = pointWork_[p];
    retreat(p, work);
    if (moved_ > 1) {
      readStock(p, work);
    } else {
      work.stock.assign(1, 0.0);
    }
  }
  for (std::size_t l = 0; l < lines_.size(); ++l)
    shareTypes(lines_[l], works_[l]);
#ifdef _OPENMP
#pragma omp parallel for schedule(static) if (count >= kParallelPoints)
#endif
  for (int p = 0; p < count; ++p) layDown(p, pointWork_[p]);

  waiting_.clear();
  for (int p = 0; p < count; ++p) {
    account(pointWork_[p]);
    collectWaiting(pointWork_[p], points_[p]);
  }
  mapDrift();
  reportLines(span);
}

void CoastDrift::account(const PointWork& work) {
  for (int t = 0; t < types_; ++t) {
    taken_[t].add(work.taken[t]);
    laid_[t].add(work.laid[t]);
  }
  if (work.given == 0.0) return;
  for (int k = 0; k < moved_; ++k)
    (work.given > 0.0 ? gained_ : lost_)[type_[k]].add(work.givenTypes[k]);
  unmet_.add(work.unmet);
}

void CoastDrift::collectWaiting(PointWork& work, const Point& place) {
  const bool some = std::any_of(work.left.begin(), work.left.end(),
                                [](double v) { return v != 0.0; });
  if (some) waiting_.push_back({place, work.left});
  if (std::any_of(work.fines.begin(), work.fines.end(),
                  [](double v) { return v != 0.0; }))
    fines_.push_back({place, work.fines});
}

/// Lays what still waits on the nearest strips with room
void CoastDrift::placeWaiting() {
  if (waiting_.empty()) return;
  findCoast();
  const int count = pointCount();
  std::vector<std::pair<double, int>> order(count);
  PointWork work;
  std::vector<double> rise;
  for (Waiting& one : waiting_) {
    for (int p = 0; p < count; ++p) {
      const Point way = points_[p] - one.place;
      order[p] = {way.x * way.x + way.y * way.y, p};
    }
    std::sort(order.begin(), order.end());
    work.taken.assign(types_, 0.0);
    work.laid.assign(types_, 0.0);
    std::vector<double> volume(types_, 0.0);
    double sand = 0.0;
    for (int t : type_) sand += std::max(0.0, one.volume[t]);
    for (int j = 0; j < count && sand > 0.0; ++j) {
      const int p = order[j].second, from = strips_.start[p];
      const double room = findGrowth(p, sand, rise);
      if (!(room > 0.0)) continue;
      const double part = std::min(1.0, room / sand);
      double sum = 0.0;
      for (double dz : rise) sum += dz;
      std::vector<double> give(types_, 0.0);
      for (int t : type_) give[t] = std::max(0.0, one.volume[t]) * part;
      for (std::size_t i = 0; i < rise.size(); ++i) {
        if (!(rise[i] > 0.0)) continue;
        for (int t : type_) {
          volume[t] = give[t] * (rise[i] / sum);
          work.laid[t] += volume[t];
        }
        put(strips_.node[from + i], volume.data());
      }
      sand = 0.0;
      for (int t : type_) {
        one.volume[t] = part >= 1.0 && one.volume[t] > 0.0
                            ? 0.0 : one.volume[t] - give[t];
        sand += std::max(0.0, one.volume[t]);
      }
    }
    // What is owed
    for (int t : type_) {
      for (int j = 0; j < count && one.volume[t] < 0.0; ++j) {
        const double got =
            takeType(order[j].second, t, -one.volume[t], true, nullptr);
        one.volume[t] += got;
        work.taken[t] += got;
      }
    }
    account(work);
  }
  waiting_.erase(
      std::remove_if(waiting_.begin(), waiting_.end(), nothingLeft),
      waiting_.end());
}

/// Adds the drift of the increment at the nodes nearest to the coast
void CoastDrift::mapDrift() {
  nowNodes_.clear();
  for (std::size_t l = 0; l < lines_.size(); ++l) {
    const CoastLine& line = lines_[l];
    const int n = line.size();
    for (int j = 0; j < line.pieces(); ++j) {
      const Point& a = line.points[j];
      const Point way = line.points[(j + 1) % n] - a;
      const double size = dm::dotAbs(way);
      if (!(size > 0.0)) continue;
      const double q = works_[l].flux[j] * area_;
      const int parts = static_cast<int>(std::ceil(2.0 * size / dx_));
      for (int k = 0; k < parts; ++k) {
        const Point p = a + way * ((k + 0.5) / parts);  // middle of the part
        const long ix = std::min<long>(
            nx_ - 1, std::max<long>(0, std::lround(p.x / dx_)));
        const long iy = std::min<long>(
            ny_ - 1, std::max<long>(0, std::lround(p.y / dx_)));
        const int i = static_cast<int>(ix + iy * nx_);
        if (nowCount_[i] == 0) nowNodes_.push_back(i);
        ++nowCount_[i];
        nowX_[i] += q * way.x / size;
        nowY_[i] += q * way.y / size;
      }
    }
  }
  for (int i : nowNodes_) {
    carriedX_[i].add(nowX_[i] / nowCount_[i]);
    carriedY_[i].add(nowY_[i] / nowCount_[i]);
    nowX_[i] = nowY_[i] = 0.0;
    nowCount_[i] = 0;
  }
}

void CoastDrift::reportLines(double span) {
  report_.lines.clear();
  for (std::size_t l = 0; l < lines_.size(); ++l) {
    const CoastLine& line = lines_[l];
    LineDrift drift;
    drift.closed = line.closed;
    drift.length = line.spacing * line.pieces();
    for (double q : works_[l].flux) {
      const double perYear = std::fabs(q) * area_ / (span * kYearsPerKa);
      drift.greatest = std::max(drift.greatest, perYear);
      drift.mean += perYear / line.pieces();
    }
    report_.lines.push_back(drift);
  }
}

void CoastDrift::run(double begin, double end, WaitingSand& waiting,
                     Grid& drift) {
  drift.zeros(nx_, ny_);
  for (std::size_t i = 0; i < waiting.x.size(); ++i) {
    Waiting one, fine;
    one.place = fine.place = Point(waiting.x[i], waiting.y[i]);
    one.volume.assign(types_, 0.0);
    fine.volume.assign(types_, 0.0);
    for (int t = 0; t < types_; ++t)
      (moving(t) ? one : fine).volume[t] =
          waiting.volume[i * types_ + t] / area_;
    if (!nothingLeft(one)) waiting_.push_back(std::move(one));
    if (!nothingLeft(fine)) fines_.push_back(std::move(fine));
  }
  Sum start;  // sand and gravel that waited at the begin
  for (const Waiting& one : waiting_)
    for (int t : type_) start.add(one.volume[t]);

  const double span = end - begin;
  if (moved_ > 0 && !conditions_.empty() && span > 0.0) {
    const std::size_t nodes = static_cast<std::size_t>(nx_) * ny_;
    carriedX_.assign(nodes, Sum());
    carriedY_.assign(nodes, Sum());
    nowX_.assign(nodes, 0.0);
    nowY_.assign(nodes, 0.0);
    nowCount_.assign(nodes, 0);
    findLosses();
    double done = 0.0;
    while (done < span) {
      findCoast();
      if (lines_.empty()) break;
      if (report_.increments == 0) holdLosses();
      const int count = pointCount();
      pointWork_.resize(count);
      for (PointWork& work : pointWork_) {
        work.waiting = work.balance = work.given = work.unmet = 0.0;
        work.held.assign(types_, 0.0);
        work.freed.assign(types_, 0.0);
        work.taken.assign(types_, 0.0);
        work.laid.assign(types_, 0.0);
        work.left.assign(types_, 0.0);
        work.fines.assign(types_, 0.0);
      }
      for (const Waiting& one : waiting_) {
        int nearest = 0;
        double least = std::numeric_limits<double>::infinity();
        for (int p = 0; p < count; ++p) {
          const Point way = points_[p] - one.place;
          const double d2 = way.x * way.x + way.y * way.y;
          if (d2 < least) {
            least = d2;
            nearest = p;
          }
        }
        for (int t : type_) {
          pointWork_[nearest].held[t] += one.volume[t];
          pointWork_[nearest].waiting += one.volume[t];
        }
      }
      findMixes();
      findRates();
      double step = span - done;
      const bool last = report_.increments + 1 >= kMostIncrements;
      const double most = settings_.largest_advance * dx_;
      double advance = solveAdvance(step);
      bool whole = true;
      if (last) {
        report_.limit_reached = advance > most;
      } else {
        while (advance > most) {
          step /= kShorten;
          whole = false;
          advance = solveAdvance(step);
        }
      }
      increment(step);
      ++report_.increments;
      done = whole ? span : done + step;

      double waits = 0.0, moved = start.value();
      for (const Waiting& one : waiting_)
        for (int t : type_) waits += std::max(0.0, one.volume[t]);
      for (int t : type_)
        moved += taken_[t].value() + in_[t].value() + gained_[t].value();
      if (moved > 0.0)
        report_.most_waiting = std::max(report_.most_waiting, waits / moved);
    }
    placeWaiting();
    settleFines();
    const double years = span * kYearsPerKa;
    for (std::size_t i = 0; i < nodes; ++i)
      drift[i] = std::hypot(carriedX_[i].value(), carriedY_[i].value()) /
                 years;
  }

  waiting_.insert(waiting_.end(), fines_.begin(), fines_.end());
  waiting = WaitingSand();
  std::vector<Sum> waits(types_);
  for (const Waiting& one : waiting_) {
    waiting.x.push_back(one.place.x);
    waiting.y.push_back(one.place.y);
    for (int t = 0; t < types_; ++t) {
      waiting.volume.push_back(one.volume[t] * area_);
      waits[t].add(one.volume[t]);
    }
  }
  for (int t = 0; t < types_; ++t) {
    report_.taken[t] = taken_[t].value() * area_;
    report_.laid[t] = laid_[t].value() * area_;
    report_.in[t] = in_[t].value() * area_;
    report_.out[t] = out_[t].value() * area_;
    report_.gained[t] = gained_[t].value() * area_;
    report_.lost[t] = lost_[t].value() * area_;
    report_.waiting[t] = waits[t].value() * area_;
  }
  report_.unmet = unmet_.value() * area_;
  if (span > 0.0) report_.exposed = exposed_.value() / span;
}

bool allFinite(const std::vector<double>& values) {
  return std::all_of(values.begin(), values.end(),
                     [](double v) { return std::isfinite(v); });
}

}  // namespace

MovingShoreface movingShoreface(const std::vector<WaveCondition>& conditions,
                                const std::vector<double>& diameter,
                                const std::vector<double>& settling,
                                double active_depth) {
  MovingShoreface moving;
  double speed = 0.0;
  int count = 0;
  for (std::size_t c = 0; c < diameter.size(); ++c) {
    if (diameter[c] < kFinestDrift) continue;
    speed += settlingSpeed(diameter[c], settling[c]);
    ++count;
  }
  double mean = 0.0, shares = 0.0, breaker = 0.0;
  bool waves = false;
  for (const WaveCondition& c : conditions) {
    if (!(c.height > 0.0) || !(c.share > 0.0)) continue;
    waves = true;
    if (active_depth > 0.0) break;
    mean += c.share * c.height;
    shares += c.share;
    breaker =
        std::max(breaker, breakerLine(c.height, c.period, 0.0).height);
  }
  if (count == 0 || !waves) return moving;
  moving.factor = deanFactor(speed / count);
  moving.depth = active_depth > 0.0
                     ? active_depth
                     : std::max(kDepthPerMean * mean / shares,
                                kDepthPerBreaker * breaker);
  moving.width = dm::pow(moving.depth / moving.factor, kDeanInverse);
  return moving;
}

bool moveAlongCoast(Grid& top, Strata& strata, double begin, double end,
                    const std::vector<WaveCondition>& conditions,
                    const std::vector<WaveFieldResult>& fields,
                    const DriftSettings& settings, WaitingSand& waiting,
                    Grid& drift, DriftReport& report, std::string& error) {
  report = DriftReport();
  const int types = strata.types();
  report.taken.assign(types, 0.0);
  report.laid = report.in = report.out = report.waiting = report.taken;
  report.gained = report.lost = report.taken;
  const std::size_t classes = strata.classes();
  if (top.n_rows != static_cast<arma::uword>(strata.nx()) ||
      top.n_cols != static_cast<arma::uword>(strata.ny())) {
    error = "the heights and the layers have different sizes";
    return false;
  }
  if (!top.is_finite()) {
    error = "the bed holds a value that is not a number";
    return false;
  }
  if (!(settings.cellside > 0.0) || !std::isfinite(settings.cellside) ||
      !std::isfinite(settings.sea_level) ||
      !(settings.active_depth >= 0.0) ||
      !std::isfinite(settings.active_depth) ||
      !(settings.largest_advance > 0.0)) {
    error = "the drift along the coast needs a cell side above 0, a sea "
            "level, a depth of at least 0 and a largest advance above 0";
    return false;
  }
  if (settings.balance_given && !std::isfinite(settings.sand_balance)) {
    error = "the sand balance of the coast is not a number";
    return false;
  }
  if (settings.diameter.size() != classes ||
      settings.settling.size() != classes ||
      settings.porosity.size() != classes) {
    error = "one diameter, settling speed and porosity per grain class is "
            "needed";
    return false;
  }
  for (std::size_t c = 0; c < classes; ++c) {
    if (!(settings.diameter[c] > 0.0) || !std::isfinite(settings.diameter[c]) ||
        !std::isfinite(settings.settling[c]) ||
        !(settings.porosity[c] >= 0.0) || !(settings.porosity[c] < 1.0)) {
      error = "a grain class needs a diameter above 0, a settling speed and a "
              "porosity from 0 to below 1";
      return false;
    }
  }
  if (!std::isfinite(begin) || !std::isfinite(end) || end < begin) {
    error = "the end of the step lies before its begin";
    return false;
  }
  if (conditions.size() != fields.size()) {
    error = "one wave field per wave condition is needed";
    return false;
  }
  for (std::size_t c = 0; c < conditions.size(); ++c) {
    const WaveFieldResult& f = fields[c];
    if (!(conditions[c].height > 0.0)) continue;
    if (!std::isfinite(conditions[c].azimuth)) {
      error = "a wave condition needs an azimuth";
      return false;
    }
    for (const Grid* g : {&f.energy, &f.dir_x, &f.dir_y, &f.normal_x,
                          &f.normal_y}) {
      if (g->n_rows != top.n_rows || g->n_cols != top.n_cols) {
        error = "a wave field has another size than the bed";
        return false;
      }
    }
  }
  if (waiting.x.size() != waiting.y.size() ||
      waiting.volume.size() != waiting.x.size() * types ||
      !allFinite(waiting.x) || !allFinite(waiting.y) ||
      !allFinite(waiting.volume)) {
    error = "the waiting sand needs a place and one volume per grain type "
            "for each entry";
    return false;
  }
  if (strata.layers() == 0) {
    error = "the drift along the coast needs a layer to lay sand in";
    return false;
  }
  CoastDrift work(top, strata, conditions, fields, settings, report);
  if (!work.prepare(error)) return false;
  work.run(begin, end, waiting, drift);
  return true;
}

}  // namespace stdsa

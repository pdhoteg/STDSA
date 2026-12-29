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
    Events of turbidity currents in one step of the run
\*---------------------------------------------------------------------------*/

#include "processes/turbidity_currents.h"
#include "core/detmath.h"
#include "core/row_loop.h"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <limits>
#include <new>

namespace stdsa {

namespace {

// A source looks this far for the slope that its current has run down: some
// cells, so that single nodes do not decide, and about the length over which
// a current of some metres takes the speed of its slope.
const double kLookCells = 5.0;
const double kLookLength = 1000.0;

// Directions in which it looks, two for each degree. A direction that is
// wrong by a quarter of a degree changes the slope by 1e-5 of its value.
const int kDirections = 720;

// A long event is computed for this many times the time that the current
// needs from the source to the farthest corner of the grid. After that it
// hardly changes; a shorter time does not let the mud leave the grid.
const double kCrossings = 3.0;

// An event ends when this part of its grains is still in the current, or
// this long after the supply. By then the fall of the rest does not matter
// for the shape of the deposit.
const double kLastPart = 0.01;
const double kLongestTail = 48.0 * 3600.0;

// A concentration above this in the flow is told in the notes: half of the
// limit of the laws, where erosion is halved.
const double kDenseNote = kDenseLimit / 2.0;

// A class that settles within this many cells of the source is told: the
// grid cannot show how the current carries it.
const double kShortRun = 5.0;

#ifdef _OPENMP
// Below this number of cells the exchange runs on one thread: starting the
// threads takes about as long as the exchange of 100 cells.
const long kCellsForThreads = 500;
#endif

// Heights (m) closer than this are the same: far above the rounding of a
// height of some km, 1e-12, and far below the size of a grain.
const double kHeightRounding = 1.0e-9;

const double kPi = 3.14159265358979323846;

std::string number(double value) {
  char text[32];
  std::snprintf(text, sizeof text, "%.4g", value);
  return text;
}

bool isLand(double floor, double sea_level) { return floor >= sea_level; }

/// The node nearest to a source, which lies inside the grid
Node nodeOf(const Grid& top, double cellside, const TurbiditySource& source) {
  const int ix = static_cast<int>(source.x / cellside + 0.5);
  const int iy = static_cast<int>(source.y / cellside + 0.5);
  return Node(std::min(static_cast<int>(top.n_rows) - 1, ix),
              std::min(static_cast<int>(top.n_cols) - 1, iy));
}

/// Height of the floor between the nodes, in units of cells
double heightAt(const Grid& top, double x, double y) {
  const int nx = static_cast<int>(top.n_rows);
  const int ny = static_cast<int>(top.n_cols);
  const int i = std::max(0, std::min(nx - 2, static_cast<int>(x)));
  const int j = std::max(0, std::min(ny - 2, static_cast<int>(y)));
  const int i1 = std::min(nx - 1, i + 1);
  const int j1 = std::min(ny - 1, j + 1);
  const double a = x - i;
  const double b = y - j;
  return (1.0 - b) * ((1.0 - a) * top(i, j) + a * top(i1, j)) +
         b * ((1.0 - a) * top(i, j1) + a * top(i1, j1));
}

/// What a source does in one computed current
struct Opened {
  FloorFall fall;
  SourceState state;
  std::vector<Node> cells;
  std::string closed;       // why it gives no current, or empty
};

Opened openSource(const Grid& top, double sea_level,
                  const TurbiditySource& source,
                  const TurbiditySettings& settings) {
  Opened opened;
  const Node node = nodeOf(top, settings.cellside, source);
  const double floor = top(node.x, node.y);
  opened.fall = steepestFall(top, settings.cellside, source.x, source.y);
  const double concentration = sourceConcentration(source, settings);
  if (isLand(floor, sea_level)) {
    opened.closed = "it is on land";
    return opened;
  }
  if (!(concentration > 0.0)) {
    opened.closed = "its water carries no sediment and is not heavier than "
                    "the sea";
    return opened;
  }
  opened.state = sourceState(concentration, source.water / source.width,
                             opened.fall.slope, settings.drag);
  if (sea_level - floor < opened.state.thickness) {
    opened.closed = "the water is shallower than the current";
    return opened;
  }
  const int nx = static_cast<int>(top.n_rows);
  const int ny = static_cast<int>(top.n_cols);
  for (const Node& cell :
       sourceCells(nx, ny, settings.cellside, source, opened.fall)) {
    if (!isLand(top(cell.x, cell.y), sea_level)) opened.cells.push_back(cell);
  }
  return opened;
}

bool checkInput(const Grid& top, const Strata& strata, double begin_ka,
                double end_ka, const std::vector<TurbiditySource>& sources,
                const TurbiditySettings& settings,
                const TurbidityMethod& method, const Grid* erodible,
                std::string& error) {
  const auto refuse = [&](const std::string& text) {
    error = "turbidity currents: " + text;
    return false;
  };
  const std::size_t types = static_cast<std::size_t>(strata.types());
  if (static_cast<int>(top.n_rows) != strata.nx() ||
      static_cast<int>(top.n_cols) != strata.ny()) {
    return refuse("the floor and the strata have different sizes");
  }
  if (strata.layers() < 1) return refuse("the strata have no layer yet");
  if (settings.diameter.size() != types || settings.settling.size() != types ||
      settings.porosity.size() != types) {
    return refuse("the grain properties need one value for each type");
  }
  for (std::size_t k = 0; k < types; ++k) {
    if (!(settings.diameter[k] > 0.0) || !(settings.settling[k] > 0.0) ||
        !(settings.porosity[k] >= 0.0 && settings.porosity[k] < 1.0)) {
      return refuse("a diameter, settling speed or porosity is out of range");
    }
  }
  if (!(settings.cellside > 0.0)) return refuse("the cells have no size");
  if (!(settings.period > 0.0)) return refuse("event_period must be above 0");
  if (!(settings.duration > 0.0)) {
    return refuse("event_duration must be above 0");
  }
  // Below 0.001 eroding currents would need more energy than they get
  // (Hu et al. 2015)
  if (!(settings.drag >= 0.001)) return refuse("drag must be at least 0.001");
  if (!(settings.mud_strength > 0.0)) {
    return refuse("mud_strength must be above 0");
  }
  if (!(settings.mud_erosion >= 0.0)) {
    return refuse("mud_erosion must not be negative");
  }
  if (!(end_ka >= begin_ka)) return refuse("the step ends before it begins");
  if (method.together < 1 || method.exchange_every < 1) {
    return refuse("the numbers of the method must be at least 1");
  }
  if (erodible) {
    if (erodible->n_rows != top.n_rows || erodible->n_cols != top.n_cols) {
      return refuse("the limit of erosion and the floor have different sizes");
    }
    for (double depth : *erodible) {
      if (!(depth >= 0.0)) return refuse("a limit of erosion is negative");
    }
  }
  for (std::size_t i = 0; i < sources.size(); ++i) {
    const TurbiditySource& source = sources[i];
    const std::string name = "source " + std::to_string(i + 1) + ": ";
    const double side = settings.cellside;
    if (!(source.x >= 0.0 && source.x <= (top.n_rows - 1) * side &&
          source.y >= 0.0 && source.y <= (top.n_cols - 1) * side)) {
      return refuse(name + "it is outside the grid");
    }
    if (!(source.width > 0.0)) {
      return refuse(name + "the width must be above 0");
    }
    if (!(source.water > 0.0)) {
      return refuse(name + "the water must be above 0");
    }
    if (source.supply.size() != types) {
      return refuse(name + "the supply needs one value for each type");
    }
    for (double supply : source.supply) {
      if (!(supply >= 0.0)) return refuse(name + "the supply is negative");
    }
    if (sourceConcentration(source, settings) > kDenseLimit) {
      return refuse(name + "the concentration is above 0.1, but the laws are "
                           "for dilute currents");
    }
  }
  return true;
}

/// Smallest i with start + (i + 1/2) * period >= time
double firstEvent(double time, double start, double period) {
  double i = std::ceil((time - start) / period - 0.5);
  // The quotient is rounded; the time of the event decides
  while (start + (i - 0.5) * period >= time) i -= 1.0;
  while (start + (i + 0.5) * period < time) i += 1.0;
  return std::max(0.0, i);
}

} // namespace

long countEvents(double begin_ka, double end_ka, double start_ka,
                 double period) {
  return static_cast<long>(firstEvent(end_ka, start_ka, period) -
                           firstEvent(begin_ka, start_ka, period));
}

FloorFall steepestFall(const Grid& top, double cellside, double x, double y) {
  // In units of cells
  const double px = x / cellside;
  const double py = y / cellside;
  const double endX = static_cast<double>(top.n_rows) - 1.0;
  const double endY = static_cast<double>(top.n_cols) - 1.0;
  const double ring = std::max(kLookCells, kLookLength / cellside);
  const double here = heightAt(top, px, py);
  FloorFall best;
  bool found = false;
  for (int i = 0; i < kDirections; ++i) {
    const double angle = 2.0 * kPi * i / kDirections;
    // Exactly 0 along the axes, where the rounded angle gives 1e-16
    const double dx = i % (kDirections / 2) == kDirections / 4
                        ? 0.0 : std::cos(angle);
    const double dy = i % (kDirections / 2) == 0 ? 0.0 : std::sin(angle);
    double distance = ring;
    if (dx > 0.0) distance = std::min(distance, (endX - px) / dx);
    if (dx < 0.0) distance = std::min(distance, px / -dx);
    if (dy > 0.0) distance = std::min(distance, (endY - py) / dy);
    if (dy < 0.0) distance = std::min(distance, py / -dy);
    if (distance < 1.0) continue;  // no slope within a cell
    const double slope =
      (here - heightAt(top, px + distance * dx, py + distance * dy)) /
      (distance * cellside);
    if (!found || slope > best.slope) best = {slope, dx, dy};
    found = true;
  }
  best.slope = std::max(0.0, best.slope);
  return best;
}

std::vector<Node> sourceCells(int nx, int ny, double cellside,
                              const TurbiditySource& source,
                              const FloorFall& fall) {
  const double px = source.x / cellside;
  const double py = source.y / cellside;
  const double half = source.width / 2.0 / cellside;
  const int reach = static_cast<int>(std::ceil(half + 1.0));
  const int cx = std::min(nx - 1, static_cast<int>(px + 0.5));
  const int cy = std::min(ny - 1, static_cast<int>(py + 0.5));
  // Rounding must not decide about a centre that lies on the limit
  const double slack = 1.0e-9;
  std::vector<Node> cells;
  for (int iy = std::max(0, cy - reach); iy <= std::min(ny - 1, cy + reach);
       ++iy) {
    for (int ix = std::max(0, cx - reach); ix <= std::min(nx - 1, cx + reach);
         ++ix) {
      const double dx = ix - px;
      const double dy = iy - py;
      const double ahead = dx * fall.x + dy * fall.y;
      const bool near = std::sqrt(dx * dx + dy * dy) <= half + slack;
      // One of the two limits is open, so that a line midway between two
      // rows of nodes takes only one of them
      const bool line = ahead > -0.5 + slack && ahead <= 0.5 + slack;
      if ((near && line) || (ix == cx && iy == cy)) {
        cells.push_back(Node(ix, iy));
      }
    }
  }
  return cells;
}

double sourceConcentration(const TurbiditySource& source,
                           const TurbiditySettings& settings) {
  double grains = 0.0;
  for (std::size_t k = 0; k < source.supply.size(); ++k) {
    grains += (1.0 - settings.porosity[k]) * source.supply[k];
  }
  return grains / source.water;
}

// Exchange with the strata ---------------------------------------------------

/// Arrays for the work on one row, as long as the longest row so far
struct TurbidityExchange::Work {
  std::vector<double> values;
  std::vector<int> columns;
};

TurbidityExchange::TurbidityExchange(TurbidityFlow& flow, Strata& strata,
                                     const TurbiditySettings& settings,
                                     double sea_level, const Grid* lowest)
  : flow_(flow), strata_(strata), porosity_(settings.porosity),
    laws_({settings.drag, settings.mud_strength, settings.mud_erosion,
           settings.diameter, settings.settling, settings.porosity}),
    sea_(sea_level), lowest_(lowest),
    laid_(flow.ny() * static_cast<std::size_t>(flow.types())),
    taken_(laid_.size()) {}

double TurbidityExchange::sum(const std::vector<double>& values,
                              int type) const {
  double total = 0.0;
  for (std::size_t i = type; i < values.size(); i += flow_.types()) {
    total += values[i];
  }
  return total;
}

/// Adds to the net gain or the net loss of the bed
void TurbidityExchange::countGain(int iy, int type, double gain) {
  (gain > 0.0 ? laid_ : taken_)[
    iy * static_cast<std::size_t>(flow_.types()) + type] += std::fabs(gain);
}

void TurbidityExchange::run(double dt, double times) {
#ifdef _OPENMP
#pragma omp parallel if (flow_.activeCells() > kCellsForThreads)
#endif
  {
    Work work;  // each thread has its own
#ifdef _OPENMP
#pragma omp for schedule(dynamic, 4)
#endif
    for (int iy = 0; iy < flow_.ny(); ++iy) rowExchange(iy, dt, times, work);
  }
}

void TurbidityExchange::settleAll(double times) {
  std::vector<double> load(flow_.types());
  for (int iy = 0; iy < flow_.ny(); ++iy) {
    const Node cells = flow_.span(iy);
    for (int ix = cells.x; ix <= cells.y; ++ix) {
      settleCell(ix, iy, times, load.data());
    }
  }
}

/// All grains of a cell come to rest. `load` has room for one value of each
/// type.
void TurbidityExchange::settleCell(int ix, int iy, double times,
                                   double* load) {
  if (flow_.wall(ix, iy)) return;
  const int n = flow_.types();
  double moving = 0.0;
  for (int k = 0; k < n; ++k) {
    load[k] = flow_.grains(ix, iy, k) * (times / (1.0 - porosity_[k]));
    moving += load[k];
  }
  if (!(moving > 0.0)) return;
  const long node = static_cast<long>(iy) * flow_.nx() + ix;
  flow_.raiseFloor(ix, iy, strata_.settle(node, load));
  for (int k = 0; k < n; ++k) {
    flow_.grains(ix, iy, k) = 0.0;
    countGain(iy, k, load[k]);
  }
}

/// The exchange of one row of cells. The rates come from slow functions of
/// numbers that depend on each other, so they are computed for the whole row,
/// one step after the other. Then the bed of each cell takes and gives its
/// grains. Arrays with one value per type hold all cells of the first type,
/// then all of the second, and so on.
void TurbidityExchange::rowExchange(int iy, double dt, double times,
                                    Work& work) {
  const Node span = flow_.span(iy);
  if (span.x > span.y) return;
  const int n = flow_.types();
  const long most = span.y - span.x + 1;
  // One array per line below, first those with a value per type
  const std::size_t room = most * (5 * n + 7 + MixtureLaws::kRowWork) + 3 * n;
  if (work.values.size() < room) work.values.resize(room);
  if (work.columns.size() < static_cast<std::size_t>(2 * most)) {
    work.columns.resize(2 * most);
  }
  int* column = work.columns.data();  // of each cell with a current
  int* bare = column + most;          // cells in which rock can wear
  double* next = work.values.data();
  const auto take = [&next](long values) {
    double* array = next;
    next += values;
    return array;
  };
  double* share = take(most * n);     // of the bed
  double* erosion = take(most * n);   // rates, first of grains, then with
                                      // pores
  double* fall = take(most * n);
  double* stays = take(most * n);     // grains that stay in the current
  double* arrives = take(most * n);   // at the bed, with pores
  double* height = take(most);
  double* speed = take(most);
  double* dense = take(most);         // concentration
  double* cover = take(most);
  double* fastest = take(most);
  double* moving = take(most);        // above 0 if anything can move
  double* rockSpeed = take(most);
  double* laws = take(most * MixtureLaws::kRowWork);
  double* load = take(n);             // of one cell
  double* mobility = take(n);
  double* fractions = take(n);

  const long start = static_cast<long>(iy) * flow_.nx();
  int cells = 0;
  for (int ix = span.x; ix <= span.y; ++ix) {
    if (flow_.thickness(ix, iy) >= TurbidityFlow::kDry) {
      if (!flow_.wall(ix, iy)) column[cells++] = ix;
    } else {
      settleCell(ix, iy, times, load);
    }
  }

  // The current and the bed under it
  for (int i = 0; i < cells; ++i) {
    const int ix = column[i];
    double grains = 0.0;
    for (int k = 0; k < n; ++k) grains += flow_.grains(ix, iy, k);
    height[i] = flow_.thickness(ix, iy);
    speed[i] = flow_.speed(ix, iy);
    dense[i] = grains / height[i];
    // Deposits and the bare rock beside them are judged apart, each by its
    // own grains: a little sand does not loosen firm rock. Grains that come
    // to rest on wholly bare rock go by the rates of the rock.
    const long node = start + ix;
    cover[i] = strata_.coverFractions(node, fractions);
    const double* bed = cover[i] > 0.0 ? fractions : strata_.rock(node);
    for (int k = 0; k < n; ++k) {
      share[i + static_cast<long>(k) * cells] = bed[k];
    }
  }
  laws_.rates({cells, height, speed, dense}, share, dt, erosion, fall, laws);

  std::fill(fastest, fastest + cells, 0.0);
  std::fill(moving, moving + cells, 0.0);
  for (int k = 0; k < n; ++k) {
    const long first = static_cast<long>(k) * cells;
    const double solid = 1.0 - porosity_[k];
    const double swell = times / solid;
    double* rate = erosion + first;
    double* arrive = arrives + first;
    double* stay = stays + first;
    const double* settling = fall + first;
    // Part of the grains that settles: the exact solution of
    // ds/dt = -(fall speed / thickness) s over the increment
    for (int i = 0; i < cells; ++i) {
      arrive[i] = -dm::expm1(-dt * settling[i] / height[i]);
      stay[i] = flow_.grains(column[i], iy, k);
    }
    ROW_LOOP
    for (int i = 0; i < cells; ++i) {
      const double settles = stay[i] * arrive[i];
      stay[i] -= settles;
      arrive[i] = settles * swell;
      // The rate is for a bed of this type alone; `exchange` multiplies
      // it by the share. The mobility holds the pores of the type.
      rate[i] /= solid;
      moving[i] += arrive[i] + rate[i];
      fastest[i] = fastest[i] < rate[i] ? rate[i] : fastest[i];
    }
  }

  // The cells in which rock can wear beside the deposits, with its rates.
  // From here on the arrays of the row hold only these cells, one after the
  // other. None moves to a higher place, so no value is lost that is needed.
  const double capacity = dt * times;
  int rocks = 0;
  for (int i = 0; i < cells; ++i) {
    const long node = start + column[i];
    rockSpeed[i] = kRockByMobility;
    // What leaves is at most capacity * fastest. A column that is thicker
    // than the active layer by that much hides its rock.
    if (cover[i] > 0.0 && rockWears(column[i], iy) &&
        !strata_.holds(node,
                       strata_.activeDepth() + capacity * fastest[i])) {
      height[rocks] = height[i];
      speed[rocks] = speed[i];
      dense[rocks] = dense[i];
      bare[rocks++] = i;
    }
  }
  if (rocks > 0) {
    for (int i = 0; i < rocks; ++i) {
      const double* rock = strata_.rock(start + column[bare[i]]);
      for (int k = 0; k < n; ++k) {
        share[i + static_cast<long>(k) * rocks] = rock[k];
      }
    }
    double* rockErosion = fall;
    laws_.rates({rocks, height, speed, dense}, share, dt, rockErosion,
                nullptr, laws);
    for (int i = 0; i < rocks; ++i) {
      for (int k = 0; k < n; ++k) {
        mobility[k] = rockErosion[i + static_cast<long>(k) * rocks] /
                      (1.0 - porosity_[k]);
      }
      const int cell = bare[i];
      rockSpeed[cell] = rockMobility(
        n, strata_.rock(start + column[cell]), mobility);
      moving[cell] += rockSpeed[cell];
    }
  }

  for (int i = 0; i < cells; ++i) {
    if (!(moving[i] > 0.0)) continue;
    const int ix = column[i];
    const double floor = flow_.floor(ix, iy);
    for (int k = 0; k < n; ++k) {
      const long at = i + static_cast<long>(k) * cells;
      load[k] = arrives[at];
      mobility[k] = erosion[at];
    }
    // The floor cannot be built above the sea or cut below its limit
    const Strata::Limits limits{
      std::max(0.0, sea_ - floor),
      lowest_ ? std::max(0.0, floor - (*lowest_)(ix, iy))
              : std::numeric_limits<double>::infinity(),
      rockWears(ix, iy), rockSpeed[i]};
    const BedChange change =
      strata_.exchange(start + ix, load, capacity, mobility, limits);
    flow_.raiseFloor(ix, iy, change.dz);
    for (int k = 0; k < n; ++k) {
      const long at = i + static_cast<long>(k) * cells;
      const double back = load[k] * (1.0 - porosity_[k]) / times;
      flow_.grains(ix, iy, k) = stays[at] + back;
      countGain(iy, k, arrives[at] - load[k]);
    }
  }
}

/// The rock wears like a deposit and sheds its grains. Where its own surface
/// is at the limit it is kept, or it would wear under a thin new deposit
/// while the floor stays above the limit.
bool TurbidityExchange::rockWears(int ix, int iy) const {
  if (!lowest_) return true;
  const long node = static_cast<long>(iy) * flow_.nx() + ix;
  return flow_.floor(ix, iy) - strata_.deposits(node) >
         (*lowest_)(ix, iy) + kHeightRounding;
}

// Events ---------------------------------------------------------------------

bool runTurbidity(Grid& top, Strata& strata, double begin_ka, double end_ka,
                  double start_ka, double sea_level,
                  const std::vector<TurbiditySource>& sources,
                  const TurbiditySettings& settings, Grid& speed,
                  Grid& thickness, TurbidityReport& report,
                  std::string& error, const Grid* erodible) {
  return runTurbidityWith(TurbidityMethod(), top, strata, begin_ka, end_ka,
                          start_ka, sea_level, sources, settings, speed,
                          thickness, report, error, erodible);
}

bool runTurbidityWith(const TurbidityMethod& method, Grid& top,
                      Strata& strata, double begin_ka, double end_ka,
                      double start_ka, double sea_level,
                      const std::vector<TurbiditySource>& sources,
                      const TurbiditySettings& settings, Grid& speed,
                      Grid& thickness, TurbidityReport& report,
                      std::string& error, const Grid* erodible) {
  if (!checkInput(top, strata, begin_ka, end_ka, sources, settings, method,
                  erodible, error)) {
    return false;
  }
  const int nx = strata.nx();
  const int ny = strata.ny();
  const int types = strata.types();
  const double area = settings.cellside * settings.cellside;
  report = TurbidityReport();
  for (std::vector<double>* volumes :
       {&report.in, &report.out, &report.laid, &report.taken,
        &report.refused}) {
    volumes->assign(types, 0.0);
  }
  for (Grid* grid : {&speed, &thickness}) {
    if (static_cast<int>(grid->n_rows) != nx ||
        static_cast<int>(grid->n_cols) != ny) {
      grid->zeros(nx, ny);
    }
  }
  report.events =
    countEvents(begin_ka, end_ka, start_ka, settings.period);
  if (report.events == 0 || sources.empty()) return true;

  Grid lowest;  // the floor cannot fall below this
  if (erodible) lowest = top - *erodible;
  std::vector<long> closed(sources.size(), 0);     // events without current
  std::vector<std::string> reason(sources.size());
  Grid eventSpeed, eventThickness;  // largest values of one current
  bool filled = false;  // a current was as thick as the water

  try {
    TurbidityFlow flow(nx, ny, types, settings.cellside, settings.drag,
                       strata.sources());
    TurbidityExchange exchange(flow, strata, settings, sea_level,
                               erodible ? &lowest : nullptr);
    // Parts of equal size, as near as whole numbers allow
    const long parts =
      (report.events + method.together - 1) / method.together;
    for (long part = 0; part < parts; ++part) {
      const long events = report.events * (part + 1) / parts -
                          report.events * part / parts;
      // The sources on the present floor
      std::vector<FlowSource> feeds;
      std::vector<const TurbiditySource*> open;
      double crossing = 0.0;  // longest time from a source to a corner (s)
      for (std::size_t i = 0; i < sources.size(); ++i) {
        const TurbiditySource& source = sources[i];
        const Opened opened = openSource(top, sea_level, source, settings);
        if (!opened.closed.empty()) {
          closed[i] += events;
          reason[i] = opened.closed;
          for (int k = 0; k < types; ++k) {
            report.refused[k] +=
              source.supply[k] * settings.duration * events;
          }
          continue;
        }
        const double cellsArea = area * opened.cells.size();
        FlowSource feed;
        feed.cells = opened.cells;
        feed.water = source.water / cellsArea;
        for (int k = 0; k < types; ++k) {
          feed.sediment.push_back((1.0 - settings.porosity[k]) *
                                  source.supply[k] / cellsArea);
        }
        feed.u = opened.state.speed * opened.fall.x;
        feed.v = opened.state.speed * opened.fall.y;
        // Ri = (wave / speed)^2
        feed.wave = opened.state.speed * std::sqrt(opened.state.richardson);
        feeds.push_back(feed);
        open.push_back(&source);
        const double farX =
          std::max(source.x, (nx - 1) * settings.cellside - source.x);
        const double farY =
          std::max(source.y, (ny - 1) * settings.cellside - source.y);
        crossing = std::max(crossing, std::sqrt(farX * farX + farY * farY) /
                                        opened.state.speed);
      }
      if (feeds.empty()) continue;
      ++report.computed;

      double supplied = settings.duration;  // time that is computed (s)
      double times = static_cast<double>(events);
      if (!settings.full_duration &&
          settings.duration > kCrossings * crossing) {
        supplied = kCrossings * crossing;
        times *= settings.duration / supplied;
      }
      double grains = 0.0;  // supplied in the computed time (m)
      for (const FlowSource& feed : feeds) {
        for (double rate : feed.sediment) {
          grains += rate * supplied * feed.cells.size();
        }
      }

      flow.setFloor(top, sea_level);
      eventSpeed.zeros(nx, ny);
      eventThickness.zeros(nx, ny);
      flow.recordMaxima(&eventSpeed, &eventThickness);
      double pending = 0.0;  // time since the last exchange
      int waiting = 0;       // increments since then
      const auto follow = [&](double end,
                              const std::vector<FlowSource>& feeding,
                              bool untilEmpty) {
        double time = 0.0;
        while (time < end) {
          const double dt = flow.advance(end - time, feeding);
          // An increment too short to change the time cannot end either
          if (!(time + dt > time)) return false;
          time = dt >= end - time ? end : time + dt;
          pending += dt;
          ++report.increments;
          if (++waiting < method.exchange_every && time < end) continue;
          exchange.run(pending, times);
          pending = 0.0;
          waiting = 0;
          if (untilEmpty && flow.grainsInFlow() <= kLastPart * grains) break;
        }
        return true;
      };
      if (!follow(supplied, feeds, false) || !follow(kLongestTail, {}, true)) {
        error = "turbidity currents: the computed current became unstable";
        return false;
      }
      exchange.settleAll(times);

      for (int iy = 0; iy < ny; ++iy) {
        for (int ix = 0; ix < nx; ++ix) {
          const double water = sea_level - top(ix, iy);
          const double fast = eventSpeed(ix, iy);
          const double thick = eventThickness(ix, iy);
          if (thick >= water && water > 0.0) filled = true;
          speed(ix, iy) = std::max(speed(ix, iy), fast);
          thickness(ix, iy) = std::max(thickness(ix, iy), thick);
          report.fastest = std::max(report.fastest, fast);
          report.thickest = std::max(report.thickest, thick);
          top(ix, iy) = flow.floor(ix, iy);
        }
      }
      report.densest = std::max(report.densest, flow.densest());
      for (int k = 0; k < types; ++k) {
        const double swell = times * area / (1.0 - settings.porosity[k]);
        report.out[k] += flow.left(k) * swell;
        for (std::size_t i = 0; i < open.size(); ++i) {
          report.in[k] += open[i]->supply[k] * settings.duration *
                          static_cast<double>(events);
        }
      }
    }
    for (int k = 0; k < types; ++k) {
      report.laid[k] = exchange.laid(k) * area;
      report.taken[k] = exchange.taken(k) * area;
    }
  } catch (const std::bad_alloc&) {
    error = "turbidity currents: not enough memory";
    return false;
  }

  const auto note = [&](const std::string& text) {
    report.notes += text + "\n";
  };
  for (std::size_t i = 0; i < sources.size(); ++i) {
    if (closed[i] == 0) continue;
    note("source " + std::to_string(i + 1) + ": no current in " +
         std::to_string(closed[i]) + " events, because " + reason[i]);
  }
  if (report.densest > kDenseNote) {
    note("the concentration reached " + number(report.densest) +
         "; the laws are for dilute currents");
  }
  if (filled) note("a current was as thick as the water");
  return true;
}

std::string describeSources(const Grid& top, double sea_level,
                            const std::vector<TurbiditySource>& sources,
                            const TurbiditySettings& settings) {
  std::string text;
  for (std::size_t i = 0; i < sources.size(); ++i) {
    const TurbiditySource& source = sources[i];
    text += "turbidity source " + std::to_string(i + 1) + ": ";
    const Opened opened = openSource(top, sea_level, source, settings);
    if (!(opened.state.speed > 0.0)) {
      text += "no current, because " + opened.closed + "\n";
      continue;
    }
    const SourceState& state = opened.state;
    text += "concentration " + number(state.concentration) + ", speed " +
            number(state.speed) + " m/s, thickness " +
            number(state.thickness) + " m, Richardson number " +
            number(state.richardson) + "\n";
    if (!opened.closed.empty()) {
      text += "  note: no current, because " + opened.closed + "\n";
    }
    if (source.width < settings.cellside) {
      text += "  note: the source is narrower than a cell; its current is "
              "spread over the whole cell\n";
    }
    const double shear = std::sqrt(settings.drag) * state.speed;
    for (std::size_t k = 0; k < source.supply.size(); ++k) {
      if (!(source.supply[k] > 0.0)) continue;
      const double w = settings.settling[k];
      const double distance =
        state.speed * state.thickness / (w * floorRatio(shear, w));
      text += "  type " + std::to_string(k + 1) + " (" +
              number(settings.diameter[k] * 1000.0) +
              " mm) settles within " + number(distance / 1000.0) + " km\n";
      if (distance < kShortRun * settings.cellside) {
        text += "  note: the current cannot carry this class; it falls out "
                "at the source\n";
      }
    }
  }
  return text;
}

std::string describeStep(const TurbidityReport& report) {
  const auto sum = [](const std::vector<double>& volumes) {
    double total = 0.0;
    for (double volume : volumes) total += volume;
    return number(total);
  };
  return "turbidity currents: " + std::to_string(report.events) +
         " events, in " + sum(report.in) + ", laid " + sum(report.laid) +
         ", taken " + sum(report.taken) + ", out " + sum(report.out) +
         " m3\n" + report.notes;
}

} // namespace stdsa

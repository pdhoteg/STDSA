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
    A turbidity current over a given floor

    Scheme. The values at the two ends of a cell come from limited slopes.
    At a face the steps of the floor are treated by hydrostatic
    reconstruction (Audusse et al. 2004): both sides are cut down to the
    higher of the two floors, so a still layer with a level top has equal
    pressures and stays still. The flux between the two sides comes from the
    HLLC solver (Toro). The mean of two explicit stages (Heun) gives second
    order in time.

    Sources, mixing and drag act for half of the increment before the
    current moves and for half of it after that, in the opposite order. This
    symmetric splitting (Strang 1968) keeps the second order.

    The weight of a layer depends on its concentration, so the pressure is
    G h^2 / 2 with G = kGrainWeight * C, and G differs between the sides. The
    solver therefore takes the middle wave as a wave with equal pressure and
    equal velocity on both sides, but with its own h and C on each.

    Loops over a row have no branches, so that compilers can work on several
    cells at once. Both results of a choice are computed; divisors that can
    be 0 are replaced by 1 where their result is not used.
\*---------------------------------------------------------------------------*/

#include "processes/turbidity_flow.h"
#include "core/row_loop.h"
#include "processes/turbidity_laws.h"

#include <algorithm>
#include <cmath>
#include <limits>

#ifdef _OPENMP
#include <omp.h>
#endif

namespace stdsa {

namespace {

// Part of a cell that the waves cross in one increment, as the mean of the
// two directions. A cell with limited slopes gives through its two faces
// along x at most what lies in the part 2 dt (|u| + c) / dx of it, c being
// the speed of the waves in still water, and the same along y. So it keeps
// its thickness above 0 as long as the two parts are together at most 1,
// that is, up to a mean of 1/4. 0.225 leaves 10 % for waves that become
// faster within the increment.
const double kCourant = 0.225;
const double kCourantLimit = 0.25;

// Fewer cells than this are not shared between threads: starting the
// threads takes about as long as the work on some hundred cells.
const long kCellsForThreads = 1500;

// Values below 0 of this size (m) are rounding: thicknesses are below 1e4 m
// and have 16 digits.
const double kRounding = 1.0e-11;

// Halvings of an increment in which a cell would give more than it has. One
// is rare; 40 make an increment 1e-12 of its length, so more cannot help.
const int kMostAttempts = 40;

/// Slope limiter: the smaller change if both have the same sign, else 0
inline double minmod(double a, double b) {
  const double smaller = std::fabs(a) < std::fabs(b) ? a : b;
  return a * b > 0.0 ? smaller : 0.0;
}

/// Speed of the fastest wave in a cell, as the mean of x and y. `wave` is the
/// speed of the waves in still water.
inline double meanSpeed(double u, double v, double wave) {
  return 0.5 * (std::fabs(u) + std::fabs(v)) + wave;
}

/// The largest of `start` and the values first..last. Values that are not
/// numbers are passed over. Four values at once are compared, because the
/// compiler may not reorder the comparisons itself.
double largest(double start, const double* values, int first, int last) {
  const int kLanes = 4;
  double most[kLanes] = {start, start, start, start};
  int i = first;
  for (; i + kLanes <= last + 1; i += kLanes) {
    for (int lane = 0; lane < kLanes; ++lane) {
      const double value = values[i + lane];
      most[lane] = value > most[lane] ? value : most[lane];
    }
  }
  for (; i <= last; ++i) most[0] = values[i] > most[0] ? values[i] : most[0];
  return std::max(std::max(most[0], most[1]), std::max(most[2], most[3]));
}

} // namespace

/// Rows of values for one thread. A slot holds one row of rebuilt cells: the
/// values at the low and the high end of each cell in one direction.
struct TurbidityFlow::Work {
  // Order of the arrays at one end of the cells
  enum { H, Z, N, T, G, C };        // thickness, floor, velocity across and
                                    // along the face, weight, first class
  static const int kSlots = 3;      // two rows of cells, and one for x
  static const int ALONG_X = 2;     // the slot for x
  int stride, types, values;
  std::vector<double> ends;         // slot, end, value, cell
  std::vector<double> bed;          // slot, cell: push of the floor
  // Fluxes: mass, momentum for the cell below and above the face, along it,
  // and the types. Three rows: faces along x, y faces below and above.
  enum { MASS, LOW, HIGH, ALONG, GRAIN };
  std::vector<double> flux;
  std::vector<double> sums;         // three rows for totals of a class

  int index;                        // number of the block of rows
  bool overdrawn = false;           // a cell gave more than it had

  Work(int cells, int n, int i)
    : stride(cells), types(n), values(C + n),
      ends(static_cast<std::size_t>(kSlots) * 2 * values * cells),
      bed(static_cast<std::size_t>(kSlots) * cells),
      flux(static_cast<std::size_t>(kSlots) * (GRAIN + n) * cells),
      sums(3 * static_cast<std::size_t>(cells)),
      index(i) {}

  double* end(int slot, int side, int value) {
    return &ends[static_cast<std::size_t>(
      (slot * 2 + side) * values + value) * stride];
  }
  double* push(int slot) {
    return &bed[static_cast<std::size_t>(slot) * stride];
  }
  double* sum(int row) {
    return &sums[static_cast<std::size_t>(row) * stride];
  }
  double* flow(int row, int value) {
    return &flux[static_cast<std::size_t>(row * (GRAIN + types) + value) *
                 stride];
  }

  void solve(int first, int last, int low, int lowShift, int high,
             int highShift, int row);
  void copyFace(int slotFrom, int sideFrom, int from, int slotTo, int sideTo,
                int to, bool mirror);
};

/// Sets one side of a face to the state of the other side; with `mirror` the
/// velocity across the face is turned round, which makes the face a wall
void TurbidityFlow::Work::copyFace(int slotFrom, int sideFrom, int from,
                                   int slotTo, int sideTo, int to,
                                   bool mirror) {
  for (int value = 0; value < values; ++value) {
    end(slotTo, sideTo, value)[to] = end(slotFrom, sideFrom, value)[from];
  }
  if (mirror) end(slotTo, sideTo, N)[to] = -end(slotTo, sideTo, N)[to];
}

/// Fluxes through the faces first..last. The low side of face i is the high
/// end of cell i + lowShift in slot `low`; the high side is the low end of
/// cell i + highShift in slot `high`.
void TurbidityFlow::Work::solve(int first, int last, int low, int lowShift,
                                int high, int highShift, int row) {
  const double* __restrict hl = end(low, 1, H) + lowShift;
  const double* __restrict zl = end(low, 1, Z) + lowShift;
  const double* __restrict nl = end(low, 1, N) + lowShift;
  const double* __restrict tl = end(low, 1, T) + lowShift;
  const double* __restrict gl = end(low, 1, G) + lowShift;
  const double* __restrict hr = end(high, 0, H) + highShift;
  const double* __restrict zr = end(high, 0, Z) + highShift;
  const double* __restrict nr = end(high, 0, N) + highShift;
  const double* __restrict tr = end(high, 0, T) + highShift;
  const double* __restrict gr = end(high, 0, G) + highShift;
  double* __restrict mass = flow(row, MASS);
  double* __restrict forLow = flow(row, LOW);
  double* __restrict forHigh = flow(row, HIGH);
  double* __restrict along = flow(row, ALONG);

  ROW_LOOP
  for (int i = first; i <= last; ++i) {
    // Both sides above the higher floor
    const double z = zl[i] > zr[i] ? zl[i] : zr[i];
    const double cutL = hl[i] - (z - zl[i]);
    const double cutR = hr[i] - (z - zr[i]);
    const double hL = cutL > 0.0 ? cutL : 0.0;
    const double hR = cutR > 0.0 ? cutR : 0.0;
    const double uL = nl[i];
    const double uR = nr[i];
    const double squareL = gl[i] * hL;   // wave speed squared
    const double squareR = gr[i] * hR;
    const double waveL = std::sqrt(squareL);
    const double waveR = std::sqrt(squareR);
    const double pL = 0.5 * squareL * hL;
    const double pR = 0.5 * squareR * hR;

    // Slowest and fastest wave from the mean state of Einfeldt (1988),
    // which keeps the thickness in the middle above 0
    const double rootL = std::sqrt(hL);
    const double rootR = std::sqrt(hR);
    const double roots = rootL + rootR;
    const bool wet = roots > 0.0;
    const double part = rootL / (wet ? roots : 1.0);
    const double other = 1.0 - part;
    const double jump = uR - uL;
    const double meanU = part * uL + other * uR;
    const double meanWave = std::sqrt(part * squareL + other * squareR +
                                      0.5 * part * other * jump * jump);
    const double lowL = uL - waveL;
    const double lowM = meanU - meanWave;
    const double highR = uR + waveR;
    const double highM = meanU + meanWave;
    double slow = lowL < lowM ? lowL : lowM;
    double fast = highR > highM ? highR : highM;
    // Next to a dry side the tip of the layer runs with u + 2 c
    slow = hL > 0.0 ? (hR > 0.0 ? slow : lowL) : uR - 2.0 * waveR;
    fast = hR > 0.0 ? (hL > 0.0 ? fast : highR) : uL + 2.0 * waveL;

    // Middle wave: equal pressure and velocity on its two sides
    const double massL = hL * (slow - uL);   // <= 0
    const double massR = hR * (fast - uR);   // >= 0
    const double below = massL - massR;
    const double middle =
      (pR - pL + massL * uL - massR * uR) / (below < 0.0 ? below : -1.0);
    const bool fromLow = middle >= 0.0;
    const double uK = fromLow ? uL : uR;
    const double pK = fromLow ? pL : pR;
    const double massK = fromLow ? massL : massR;
    const double sK = fromLow ? slow : fast;
    const double gap = sK - middle;
    const double starMass = massK / (gap != 0.0 ? gap : 1.0) * middle;
    const double starPressure = pK + massK * (middle - uK);

    // All waves run to one side: the flux of the side they come from
    const bool allUp = slow >= 0.0;
    const bool allDown = fast <= 0.0;
    const double hS = allUp ? hL : hR;
    const double uS = allUp ? uL : uR;
    const double pS = allUp ? pL : pR;
    const bool sided = allUp || allDown;
    const double m = sided ? hS * uS : starMass;
    const double push = sided ? hS * uS * uS + pS
                              : starMass * middle + starPressure;
    mass[i] = wet ? m : 0.0;
    const double momentum = wet ? push : 0.0;
    // What the cut took off presses on the step of the floor
    forLow[i] = momentum + (0.5 * gl[i] * hl[i] * hl[i] - pL);
    forHigh[i] = momentum + (0.5 * gr[i] * hr[i] * hr[i] - pR);
    along[i] = mass[i] * (mass[i] >= 0.0 ? tl[i] : tr[i]);
  }
  for (int k = 0; k < types; ++k) {
    const double* __restrict cl = end(low, 1, C + k) + lowShift;
    const double* __restrict cr = end(high, 0, C + k) + highShift;
    double* __restrict out = flow(row, GRAIN + k);
    ROW_LOOP
    for (int i = first; i <= last; ++i) {
      out[i] = mass[i] * (mass[i] >= 0.0 ? cl[i] : cr[i]);
    }
  }
}

// Set up -----------------------------------------------------------------

TurbidityFlow::TurbidityFlow(int nx, int ny, int types, double cellside,
                             double drag, int origins)
  : nx_(nx), ny_(ny), types_(types), origins_(origins), stride_(nx + 2),
    size_(static_cast<long>(nx + 2) * (ny + 2)), cellside_(cellside),
    drag_(drag), floor_(size_), wall_(size_), rowHasWall_(ny + 2),
    u_(size_), v_(size_), c_(size_ * types), leftRow_((ny + 2) * types),
    leftNow_((ny + 2) * types), goalFirst_(ny + 2, 1), goalLast_(ny + 2, 0) {
  for (State* state : {&now_, &start_, &middle_, &next_}) {
    state->h.resize(size_);
    state->mx.resize(size_);
    state->my.resize(size_);
    state->s.resize(size_ * types);
    state->first.assign(ny + 2, 1);
    state->last.assign(ny + 2, 0);
  }
  int threads = 1;
#ifdef _OPENMP
  threads = omp_get_max_threads();
#endif
  for (int i = 0; i < threads; ++i) {
    work_.push_back(std::make_shared<Work>(stride_, types, i));
  }
}

/// Cells in the given spans of all rows
long TurbidityFlow::cellsIn(const std::vector<int>& first,
                            const std::vector<int>& last) const {
  long cells = 0;
  for (int row = 1; row <= ny_; ++row) cells += last[row] - first[row] + 1;
  return cells;
}

/// Runs task(begin, end, work) for blocks of rows with about equal numbers
/// of cells, one block per thread
template <class Task>
void TurbidityFlow::shareRows(const std::vector<int>& first,
                              const std::vector<int>& last,
                              const Task& task) {
  const long cells = cellsIn(first, last);
  const int most = static_cast<int>(work_.size());
  const int threads = cells < kCellsForThreads ? 1 : most;
  if (threads == 1) {
    task(1, ny_ + 1, *work_[0]);
    return;
  }
  std::vector<int> begin(threads + 1, ny_ + 1);
  begin[0] = 1;
  long passed = 0;
  int block = 1;
  for (int row = 1; row <= ny_ && block < threads; ++row) {
    passed += last[row] - first[row] + 1;
    while (block < threads && passed * threads >= cells * block) {
      begin[block++] = row + 1;
    }
  }
#ifdef _OPENMP
#pragma omp parallel for schedule(static, 1) num_threads(threads)
#endif
  for (int i = 0; i < threads; ++i) {
    if (begin[i] < begin[i + 1]) task(begin[i], begin[i + 1], *work_[i]);
  }
}

void TurbidityFlow::setFloor(const Grid& top, double sea_level) {
  sea_ = sea_level;
  for (State* state : {&now_, &start_, &middle_, &next_}) {
    for (int row = 0; row < ny_ + 2; ++row) clearOutside(*state, row, 1, 0);
  }
  std::fill(leftRow_.begin(), leftRow_.end(), 0.0);
  densest_ = 0.0;
  for (int iy = 0; iy < ny_; ++iy) {
    unsigned char any = 0;
    for (int ix = 0; ix < nx_; ++ix) {
      floor_[at(ix, iy)] = top(ix, iy);
      wall_[at(ix, iy)] = top(ix, iy) >= sea_level;
      any |= wall_[at(ix, iy)];
    }
    rowHasWall_[iy + 1] = any;
  }
}

// Spans --------------------------------------------------------------------

void TurbidityFlow::widen(State& state, int row, int first, int last) const {
  if (first > last) return;
  if (state.first[row] > state.last[row]) {
    state.first[row] = first;
    state.last[row] = last;
  } else {
    state.first[row] = std::min(state.first[row], first);
    state.last[row] = std::max(state.last[row], last);
  }
}

/// Takes empty cells off the ends of a span
void TurbidityFlow::trim(State& state, int row) const {
  const double* h = &state.h[static_cast<long>(row) * stride_];
  int first = state.first[row];
  int last = state.last[row];
  while (first <= last && !(h[first] > 0.0)) ++first;
  while (last >= first && !(h[last] > 0.0)) --last;
  clearOutside(state, row, first, last);
}

/// Sets the span, and to 0 all that lies in the old span but not in it
void TurbidityFlow::clearOutside(State& state, int row, int first,
                                 int last) const {
  const long start = static_cast<long>(row) * stride_;
  const auto clear = [&](int from, int to) {
    if (from > to) return;
    const auto zero = [&](std::vector<double>& values, long shift) {
      std::fill(&values[start + shift + from], &values[start + shift + to] + 1,
                0.0);
    };
    zero(state.h, 0);
    zero(state.mx, 0);
    zero(state.my, 0);
    for (int k = 0; k < types_; ++k) zero(state.s, k * size_);
  };
  if (first > last) {
    clear(state.first[row], state.last[row]);
  } else {
    clear(state.first[row], std::min(first - 1, state.last[row]));
    clear(std::max(last + 1, state.first[row]), state.last[row]);
  }
  state.first[row] = first;
  state.last[row] = last;
}

void TurbidityFlow::touch(int ix, int iy) {
  widen(now_, iy + 1, ix + 1, ix + 1);
}

long TurbidityFlow::activeCells() const {
  return cellsIn(now_.first, now_.last);
}

// Velocities ----------------------------------------------------------------

/// Velocities and concentrations of one row. Raises `fastest` to the largest
/// `meanSpeed` and `densest` to the largest concentration.
/// `work` gives two rows for work.
void TurbidityFlow::velocitiesOfRow(const State& state, int row, Work& work,
                                    double& fastest, double& densest,
                                    bool& broken) {
  const long start = static_cast<long>(row) * stride_;
  const int first = state.first[row];
  const int last = state.last[row];
  const double* __restrict h = &state.h[start];
  const double* __restrict mx = &state.mx[start];
  const double* __restrict my = &state.my[start];
  double* __restrict u = &u_[start];
  double* __restrict v = &v_[start];
  double* __restrict sum = work.push(0);
  double* __restrict speed = work.push(1);
  ROW_LOOP
  for (int i = first; i <= last; ++i) {
    const bool wet = h[i] >= kDry;
    const double divisor = wet ? h[i] : 1.0;
    u[i] = wet ? mx[i] / divisor : 0.0;
    v[i] = wet ? my[i] / divisor : 0.0;
    sum[i] = 0.0;
  }
  for (int k = 0; k < types_; ++k) {
    const double* __restrict s = &state.s[start + k * size_];
    double* __restrict c = &c_[start + k * size_];
    ROW_LOOP
    for (int i = first; i <= last; ++i) {
      const bool wet = h[i] >= kDry;
      c[i] = wet ? s[i] / (wet ? h[i] : 1.0) : 0.0;
      sum[i] += c[i];
    }
  }
  int bad = 0;
  for (int i = first; i <= last; ++i) {
    speed[i] = meanSpeed(u[i], v[i], std::sqrt(kGrainWeight * sum[i] * h[i]));
    // False for a value that is not a number, too
    bad |= !(speed[i] <= std::numeric_limits<double>::max());
  }
  fastest = largest(fastest, speed, first, last);
  densest = largest(densest, sum, first, last);
  broken = broken || bad != 0;
}

/// Velocities of all cells. Returns the largest `meanSpeed`, or a value that
/// is not a number if some cell has none.
double TurbidityFlow::findVelocities(State& state) {
  struct Result { double fastest = 0.0, densest = 0.0; bool broken = false; };
  std::vector<Result> results(work_.size());
  shareRows(state.first, state.last, [&](int begin, int end, Work& work) {
    Result result;
    for (int row = begin; row < end; ++row) {
      velocitiesOfRow(state, row, work, result.fastest, result.densest,
                      result.broken);
    }
    results[work.index] = result;
  });
  double fastest = 0.0;
  bool broken = false;
  for (const Result& result : results) {
    fastest = std::max(fastest, result.fastest);
    densest_ = std::max(densest_, result.densest);
    broken = broken || result.broken;
  }
  fillRing(state);
  return broken ? std::numeric_limits<double>::quiet_NaN() : fastest;
}

/// Gives a cell of the ring the state of the cell at the edge. The floor
/// goes on with the same slope, so the slope of the edge cell is right.
void TurbidityFlow::copyToRing(State& state, int to, int from, int beyond) {
  state.h[to] = state.h[from];
  u_[to] = u_[from];
  v_[to] = v_[from];
  for (int k = 0; k < types_; ++k) {
    c_[to + k * size_] = c_[from + k * size_];
  }
  // A step up to land is no slope of the floor
  floor_[to] =
    wall_[beyond] ? floor_[from] : 2.0 * floor_[from] - floor_[beyond];
}

void TurbidityFlow::fillRing(State& state) {
  const int stepX = nx_ > 1 ? 1 : 0;
  const int stepY = ny_ > 1 ? stride_ : 0;
  for (int iy = 0; iy < ny_; ++iy) {
    const int row = iy + 1;
    if (state.first[row] > state.last[row]) continue;
    const int west = at(0, iy);
    const int east = at(nx_ - 1, iy);
    copyToRing(state, west - 1, west, west + stepX);
    copyToRing(state, east + 1, east, east - stepX);
  }
  for (const int row : {1, ny_}) {
    for (int i = state.first[row]; i <= state.last[row]; ++i) {
      const int from = row * stride_ + i;
      if (row == 1) copyToRing(state, from - stride_, from, from + stepY);
      if (row == ny_) copyToRing(state, from + stride_, from, from - stepY);
    }
  }
}

// Transport -----------------------------------------------------------------

/// Values at the two ends of the cells first..last of a row, along x
/// (direction 0) or y (1), and the push of the floor within each cell
void TurbidityFlow::rebuild(const State& from, int row, int direction,
                            int first, int last, Work& work,
                            int slot) const {
  const long start = static_cast<long>(row) * stride_;
  const int step = direction == 0 ? 1 : stride_;
  const double* __restrict h = &from.h[start];
  const double* __restrict z = &floor_[start];
  const double* __restrict across = direction == 0 ? &u_[start] : &v_[start];
  const double* __restrict along = direction == 0 ? &v_[start] : &u_[start];
  double* __restrict h0 = work.end(slot, 0, Work::H);
  double* __restrict h1 = work.end(slot, 1, Work::H);
  double* __restrict z0 = work.end(slot, 0, Work::Z);
  double* __restrict z1 = work.end(slot, 1, Work::Z);
  double* __restrict n0 = work.end(slot, 0, Work::N);
  double* __restrict n1 = work.end(slot, 1, Work::N);
  double* __restrict t0 = work.end(slot, 0, Work::T);
  double* __restrict t1 = work.end(slot, 1, Work::T);
  double* __restrict g0 = work.end(slot, 0, Work::G);
  double* __restrict g1 = work.end(slot, 1, Work::G);
  double* __restrict push = work.push(slot);

  ROW_LOOP
  for (int i = first; i <= last; ++i) {
    const double hm = h[i - step], hc = h[i], hp = h[i + step];
    const bool wet = hc >= kDry;
    // No slopes next to a dry cell, where the change is a front
    const double use = (hm >= kDry && wet && hp >= kDry) ? 0.5 : 0.0;
    const double dh = use * minmod(hc - hm, hp - hc);
    const double top = hc + z[i];
    const double dt = use * minmod(top - (hm + z[i - step]),
                                   (hp + z[i + step]) - top);
    const double dz = dt - dh;
    const double here = wet ? hc : 0.0;
    h0[i] = here - dh;
    h1[i] = here + dh;
    z0[i] = z[i] - dz;
    z1[i] = z[i] + dz;
    // The velocities at the ends are weighted with the thickness of the
    // other end. So the mean momentum of the two halves is that of the cell.
    const double inverse = wet ? 1.0 / (wet ? hc : 1.0) : 0.0;
    const double w0 = use * h1[i] * inverse;
    const double w1 = use * h0[i] * inverse;
    const double dn = minmod(across[i] - across[i - step],
                             across[i + step] - across[i]);
    const double da =
      minmod(along[i] - along[i - step], along[i + step] - along[i]);
    n0[i] = across[i] - w0 * dn;
    n1[i] = across[i] + w1 * dn;
    t0[i] = along[i] - w0 * da;
    t1[i] = along[i] + w1 * da;
    g0[i] = 0.0;
    g1[i] = 0.0;
    push[i] = inverse * use;  // kept for the types
  }
  if (origins_ == 1) {
    for (int k = 0; k < types_; ++k) {
      const double* __restrict c = &c_[start + k * size_];
      double* __restrict c0 = work.end(slot, 0, Work::C + k);
      double* __restrict c1 = work.end(slot, 1, Work::C + k);
      ROW_LOOP
      for (int i = first; i <= last; ++i) {
        const double dc =
          push[i] * minmod(c[i] - c[i - step], c[i + step] - c[i]);
        c0[i] = c[i] - h1[i] * dc;
        c1[i] = c[i] + h0[i] * dc;
        g0[i] += c0[i];
        g1[i] += c1[i];
      }
    }
  } else {
    // The sum of limited slopes is not the limited slope of the sum. So the
    // slope is that of the whole class, and each origin has the same part of
    // the class at both ends as in the mean of the cell. That keeps the sum,
    // the mean of each origin, and all values above 0.
    for (int k = 0; k < types_; k += origins_) {
      double* __restrict below = work.sum(0);
      double* __restrict here = work.sum(1);
      double* __restrict above = work.sum(2);
      std::fill(below + first, below + last + 1, 0.0);
      std::fill(here + first, here + last + 1, 0.0);
      std::fill(above + first, above + last + 1, 0.0);
      for (int origin = k; origin < k + origins_; ++origin) {
        const double* __restrict c = &c_[start + origin * size_];
        ROW_LOOP
        for (int i = first; i <= last; ++i) {
          below[i] += c[i - step];
          here[i] += c[i];
          above[i] += c[i + step];
        }
      }
      // From here on `below` and `above` are the ends of the class, over its
      // mean
      ROW_LOOP
      for (int i = first; i <= last; ++i) {
        const double dc =
          push[i] * minmod(here[i] - below[i], above[i] - here[i]);
        const double low = here[i] - h1[i] * dc;
        const double high = here[i] + h0[i] * dc;
        g0[i] += low;
        g1[i] += high;
        const double divisor = here[i] > 0.0 ? here[i] : 1.0;
        below[i] = low / divisor;
        above[i] = high / divisor;
      }
      for (int origin = k; origin < k + origins_; ++origin) {
        const double* __restrict c = &c_[start + origin * size_];
        double* __restrict c0 = work.end(slot, 0, Work::C + origin);
        double* __restrict c1 = work.end(slot, 1, Work::C + origin);
        ROW_LOOP
        for (int i = first; i <= last; ++i) {
          c0[i] = c[i] * below[i];
          c1[i] = c[i] * above[i];
        }
      }
    }
  }
  ROW_LOOP
  for (int i = first; i <= last; ++i) {
    g0[i] *= kGrainWeight;
    g1[i] *= kGrainWeight;
    push[i] = -0.5 * (g0[i] * h0[i] + g1[i] * h1[i]) * (z1[i] - z0[i]);
  }
}

/// Fluxes through the faces of the cells first..last of a row along x. Face i
/// lies between the cells i and i + 1.
void TurbidityFlow::facesAlongX(const State& from, int row, int first,
                                int last, Work& work) const {
  const int slot = Work::ALONG_X;
  rebuild(from, row, 0, std::max(1, first - 1), std::min(nx_, last + 1),
          work, slot);
  // At the edges water can only leave: a current that runs inward finds a
  // wall there
  if (first == 1) {
    const bool leaves = work.end(slot, 0, Work::N)[1] < 0.0;
    work.copyFace(slot, 0, 1, slot, 1, 0, !leaves);
  }
  if (last == nx_) {
    const bool leaves = work.end(slot, 1, Work::N)[nx_] > 0.0;
    work.copyFace(slot, 1, nx_, slot, 0, nx_ + 1, !leaves);
  }
  if (rowHasWall_[row]) {
    const unsigned char* wall = &wall_[static_cast<long>(row) * stride_];
    for (int i = std::max(1, first - 1); i <= std::min(last, nx_ - 1); ++i) {
      if (wall[i] == wall[i + 1]) continue;
      if (wall[i]) {
        work.copyFace(slot, 0, i + 1, slot, 1, i, true);
      } else {
        work.copyFace(slot, 1, i, slot, 0, i + 1, true);
      }
    }
  }
  work.solve(first - 1, last, slot, 0, slot, 1, slot);
}

/// Fluxes through the faces between the rows `row` and `row` + 1, which are
/// rebuilt in the slots row % 2 and (row + 1) % 2
void TurbidityFlow::facesAlongY(int row, int first, int last,
                                Work& work) const {
  const int low = row % 2;
  const int high = 1 - low;
  if (row == 0 || row == ny_) {
    const int inside = row == 0 ? high : low;
    const int outside = 1 - inside;
    const int end = row == 0 ? 0 : 1;  // the end of the inner cells
    const double* velocity = work.end(inside, end, Work::N);
    for (int i = first; i <= last; ++i) {
      const bool leaves = row == 0 ? velocity[i] < 0.0 : velocity[i] > 0.0;
      work.copyFace(inside, end, i, outside, 1 - end, i, !leaves);
    }
  } else if (rowHasWall_[row] || rowHasWall_[row + 1]) {
    const unsigned char* wallLow = &wall_[static_cast<long>(row) * stride_];
    const unsigned char* wallHigh = wallLow + stride_;
    for (int i = first; i <= last; ++i) {
      if (wallLow[i] == wallHigh[i]) continue;
      if (wallLow[i]) {
        work.copyFace(high, 0, i, low, 1, i, true);
      } else {
        work.copyFace(low, 1, i, high, 0, i, true);
      }
    }
  }
  work.solve(first, last, low, 0, high, 0, low);
}

/// Computes one row of the new state from the fluxes: `from` plus its
/// change, or the mean of that and `base` if there is one. `ratio` is the
/// increment over the side of a cell.
void TurbidityFlow::moveRow(const State& from, const State* base, State& to,
                            int row, int first, int last, double ratio,
                            Work& work) {
  const long start = static_cast<long>(row) * stride_;
  const int x = Work::ALONG_X;
  const int south = 1 - row % 2;  // faces between row - 1 and row
  const int north = row % 2;      // faces between row and row + 1
  const double keep = base ? 0.5 : 0.0;
  const double take = base ? 0.5 : 1.0;
  const State& old = base ? *base : from;

  // `low` and `high` are the fluxes as the cell below and above a face gets
  // them; they differ only for the momentum across the face
  const auto update = [&](const std::vector<double>& before,
                          const std::vector<double>& kept,
                          std::vector<double>& after, long shift, int xLow,
                          int xHigh, int yLow, int yHigh) {
    const double* __restrict b = &before[start + shift];
    const double* __restrict o = &kept[start + shift];
    double* __restrict a = &after[start + shift];
    const double* __restrict e = work.flow(x, xLow);
    const double* __restrict w = work.flow(x, xHigh) - 1;
    const double* __restrict n = work.flow(north, yLow);
    const double* __restrict s = work.flow(south, yHigh);
    ROW_LOOP
    for (int i = first; i <= last; ++i) {
      const double change = (w[i] - e[i]) + (s[i] - n[i]);
      a[i] = keep * o[i] + take * (b[i] + ratio * change);
    }
  };
  update(from.h, old.h, to.h, 0, Work::MASS, Work::MASS, Work::MASS,
         Work::MASS);
  update(from.mx, old.mx, to.mx, 0, Work::LOW, Work::HIGH, Work::ALONG,
         Work::ALONG);
  update(from.my, old.my, to.my, 0, Work::ALONG, Work::ALONG, Work::LOW,
         Work::HIGH);
  for (int k = 0; k < types_; ++k) {
    const int grain = Work::GRAIN + k;
    update(from.s, old.s, to.s, k * size_, grain, grain, grain, grain);
  }

  // Push of the floor within the cells; nothing moves in a dry cell, and
  // rounding can leave values just below 0
  const double* __restrict pushX = work.push(x);
  const double* __restrict pushY = work.push(row % 2);
  double* __restrict h = &to.h[start];
  double* __restrict mx = &to.mx[start];
  double* __restrict my = &to.my[start];
  const double factor = take * ratio;
  int overdrawn = 0;
  for (int i = first; i <= last; ++i) {
    const bool wet = h[i] >= kDry;
    overdrawn |= h[i] < -kRounding;
    mx[i] = wet ? mx[i] + factor * pushX[i] : 0.0;
    my[i] = wet ? my[i] + factor * pushY[i] : 0.0;
    h[i] = h[i] > 0.0 ? h[i] : 0.0;
  }
  for (int k = 0; k < types_; ++k) {
    double* __restrict s = &to.s[start + k * size_];
    for (int i = first; i <= last; ++i) {
      overdrawn |= s[i] < -kRounding;
      s[i] = s[i] > 0.0 ? s[i] : 0.0;
    }
  }
  work.overdrawn = work.overdrawn || overdrawn != 0;

  // Grains over the edges, for the volumes
  double* left = &leftNow_[row * types_];
  for (int k = 0; k < types_; ++k) {
    const int grain = Work::GRAIN + k;
    double out = 0.0;
    if (first == 1) out -= work.flow(x, grain)[0];
    if (last == nx_) out += work.flow(x, grain)[nx_];
    if (row == 1) {
      const double* flux = work.flow(south, grain);
      for (int i = first; i <= last; ++i) out -= flux[i];
    }
    if (row == ny_) {
      const double* flux = work.flow(north, grain);
      for (int i = first; i <= last; ++i) out += flux[i];
    }
    left[k] = keep * left[k] + factor * out;
  }
}

/// One explicit stage. Returns false if a cell would give more than it has.
bool TurbidityFlow::stage(const State& from, const State* base, State& to,
                          double dt) {
  // The cells with a current, and those next to them
  std::fill(goalFirst_.begin(), goalFirst_.end(), 1);
  std::fill(goalLast_.begin(), goalLast_.end(), 0);
  const auto add = [&](int row, int first, int last) {
    if (first > last) return;
    const bool empty = goalFirst_[row] > goalLast_[row];
    goalFirst_[row] = empty ? first : std::min(goalFirst_[row], first);
    goalLast_[row] = empty ? last : std::max(goalLast_[row], last);
  };
  for (const State* state : {&from, base}) {
    if (!state) continue;
    for (int row = 1; row <= ny_; ++row) {
      const int first = state->first[row];
      const int last = state->last[row];
      if (first > last) continue;
      if (row > 1) add(row - 1, first, last);
      add(row, std::max(1, first - 1), std::min(nx_, last + 1));
      if (row < ny_) add(row + 1, first, last);
    }
  }

  const auto together = [&](int a, int b, int c, int& first, int& last) {
    first = nx_ + 1;
    last = 0;
    for (const int row : {a, b, c}) {
      if (goalFirst_[row] > goalLast_[row]) continue;
      first = std::min(first, goalFirst_[row]);
      last = std::max(last, goalLast_[row]);
    }
  };
  for (auto& work : work_) work->overdrawn = false;
  shareRows(goalFirst_, goalLast_, [&](int begin, int end, Work& work) {
    int faces = -1;  // the last faces that are ready
    const auto rebuildRow = [&](int row) {
      int first, last;
      together(std::max(0, row - 1), row, std::min(ny_ + 1, row + 1), first,
               last);
      rebuild(from, row, 1, first, last, work, row % 2);
    };
    const auto crossRow = [&](int row) {
      int first, last;
      together(row, row, row + 1, first, last);
      facesAlongY(row, first, last, work);
      faces = row;
    };
    for (int row = begin; row < end; ++row) {
      const int first = goalFirst_[row];
      const int last = goalLast_[row];
      clearOutside(to, row, first, last);
      if (first > last) continue;
      if (faces != row - 1) {
        if (row > 1) rebuildRow(row - 1);
        rebuildRow(row);
        crossRow(row - 1);
      }
      if (row < ny_) rebuildRow(row + 1);
      crossRow(row);
      facesAlongX(from, row, first, last, work);
      moveRow(from, base, to, row, first, last, dt / cellside_, work);
      trim(to, row);
    }
  });
  return std::none_of(work_.begin(), work_.end(),
                      [](const auto& work) { return work->overdrawn; });
}

// Sources, mixing and drag ---------------------------------------------------

/// Adds what the sources give during dt to a row
void TurbidityFlow::feedRow(State& state, int row, double dt,
                            const std::vector<FlowSource>& sources) const {
  for (const FlowSource& source : sources) {
    for (const Node& cell : source.cells) {
      if (cell.y + 1 != row) continue;
      const long i = at(cell.x, cell.y);
      const double water = dt * source.water;
      state.h[i] += water;
      state.mx[i] += water * source.u;
      state.my[i] += water * source.v;
      for (int k = 0; k < types_; ++k) {
        state.s[i + k * size_] += dt * source.sediment[k];
      }
      widen(state, row, cell.x + 1, cell.x + 1);
    }
  }
}

/// Mixes clear water into a row during dt
void TurbidityFlow::mixRow(State& state, int row, double dt) {
  if (!mixing_) return;
  const long start = static_cast<long>(row) * stride_;
  const int first = state.first[row];
  const int last = state.last[row];
  double* __restrict h = &state.h[start];
  const double* __restrict mx = &state.mx[start];
  const double* __restrict my = &state.my[start];
  const double* __restrict z = &floor_[start];
  double* __restrict sum = &u_[start];  // free until the next stage
  for (int i = first; i <= last; ++i) sum[i] = 0.0;
  for (int k = 0; k < types_; ++k) {
    const double* __restrict s = &state.s[start + k * size_];
    ROW_LOOP
    for (int i = first; i <= last; ++i) sum[i] += s[i];
  }
  ROW_LOOP
  for (int i = first; i <= last; ++i) {
    const double discharge = std::sqrt(mx[i] * mx[i] + my[i] * my[i]);
    const double mixed =
      mixedThickness(h[i], discharge, kGrainWeight * sum[i], dt);
    // The current cannot become thicker than the water by mixing
    const double water = sea_ - z[i];
    const double most = mixed < water ? mixed : water;
    h[i] = h[i] >= kDry && most > h[i] ? most : h[i];
  }
}

/// Slows a row by drag during dt. This solves dq/dt = -drag q^2 / h^2 for the
/// discharge q exactly.
void TurbidityFlow::slowRow(State& state, int row, double dt) const {
  const long start = static_cast<long>(row) * stride_;
  const double* __restrict h = &state.h[start];
  double* __restrict mx = &state.mx[start];
  double* __restrict my = &state.my[start];
  ROW_LOOP
  for (int i = state.first[row]; i <= state.last[row]; ++i) {
    const bool wet = h[i] >= kDry;
    const double thickness = wet ? h[i] : 1.0;
    const double discharge = std::sqrt(mx[i] * mx[i] + my[i] * my[i]);
    const double slowed =
      1.0 / (1.0 + dt * drag_ * discharge / (thickness * thickness));
    mx[i] = wet ? mx[i] * slowed : 0.0;
    my[i] = wet ? my[i] * slowed : 0.0;
  }
}

/// Raises the greatest speeds and thicknesses to those of a row
void TurbidityFlow::recordRow(const State& state, int row) {
  const int first = state.first[row];
  const int last = state.last[row];
  if (!fastest_ || !thickest_ || first > last) return;
  const long start = static_cast<long>(row) * stride_;
  const double* __restrict h = &state.h[start];
  const double* __restrict mx = &state.mx[start];
  const double* __restrict my = &state.my[start];
  double* __restrict fastest = fastest_->colptr(row - 1);
  double* __restrict thickest = thickest_->colptr(row - 1);
  ROW_LOOP
  for (int i = first; i <= last; ++i) {
    const bool wet = h[i] >= kDry;
    const double here =
      wet ? std::sqrt(mx[i] * mx[i] + my[i] * my[i]) / (wet ? h[i] : 1.0)
          : 0.0;
    fastest[i - 1] = here > fastest[i - 1] ? here : fastest[i - 1];
    thickest[i - 1] = h[i] > thickest[i - 1] ? h[i] : thickest[i - 1];
  }
}

/// Sets `start_` to the current after drag, mixing and sources during dt
void TurbidityFlow::beginIncrement(double dt,
                                   const std::vector<FlowSource>& sources) {
  shareRows(now_.first, now_.last, [&](int begin, int end, Work&) {
    for (int row = begin; row < end; ++row) {
      const int first = now_.first[row];
      const int last = now_.last[row];
      clearOutside(start_, row, first, last);
      const auto copy = [&](const std::vector<double>& from,
                            std::vector<double>& to, long shift) {
        if (first > last) return;
        const double* values = &from[row * static_cast<long>(stride_) + shift];
        std::copy(values + first, values + last + 1,
                  &to[row * static_cast<long>(stride_) + shift + first]);
      };
      copy(now_.h, start_.h, 0);
      copy(now_.mx, start_.mx, 0);
      copy(now_.my, start_.my, 0);
      for (int k = 0; k < types_; ++k) copy(now_.s, start_.s, k * size_);
      slowRow(start_, row, dt);
      mixRow(start_, row, dt);
      feedRow(start_, row, dt, sources);
    }
  });
}

/// Sources, mixing and drag during dt, after the current has moved
void TurbidityFlow::endIncrement(double dt,
                                 const std::vector<FlowSource>& sources) {
  // The rows of the sources may be empty so far
  shareRows(now_.first, now_.last, [&](int begin, int end, Work&) {
    for (int row = begin; row < end; ++row) {
      feedRow(now_, row, dt, sources);
      mixRow(now_, row, dt);
      slowRow(now_, row, dt);
      recordRow(now_, row);
    }
  });
}

double TurbidityFlow::advance(double longest,
                              const std::vector<FlowSource>& sources) {
  // Drag slows the waves and mixing leaves them as they are, so the speeds
  // before the first half of both give a safe increment
  double fastest = findVelocities(now_);
  for (const FlowSource& source : sources) {
    fastest = std::max(fastest, meanSpeed(source.u, source.v, source.wave));
  }
  if (!std::isfinite(fastest)) return -1.0;
  double dt = longest;
  if (fastest * longest > kCourant * cellside_) {
    dt = kCourant * cellside_ / fastest;
  }
  for (int attempt = 0;; ++attempt) {
    if (attempt == kMostAttempts) return -1.0;
    std::fill(leftNow_.begin(), leftNow_.end(), 0.0);
    beginIncrement(dt / 2.0, sources);
    if (!std::isfinite(findVelocities(start_))) return -1.0;
    if (stage(start_, nullptr, middle_, dt)) {
      const double later = findVelocities(middle_);
      if (!std::isfinite(later)) return -1.0;
      if (later * dt <= kCourantLimit * cellside_ &&
          stage(middle_, &start_, next_, dt)) {
        break;
      }
    }
    dt /= 2.0;
  }
  for (std::size_t i = 0; i < leftRow_.size(); ++i) {
    leftRow_[i] += leftNow_[i];
  }
  std::swap(now_, next_);
  endIncrement(dt / 2.0, sources);
  return dt;
}

// Results --------------------------------------------------------------------

double TurbidityFlow::speed(int ix, int iy) const {
  const int i = at(ix, iy);
  if (!(now_.h[i] >= kDry)) return 0.0;
  return std::sqrt(now_.mx[i] * now_.mx[i] + now_.my[i] * now_.my[i]) /
         now_.h[i];
}

double TurbidityFlow::grainsInFlow() const {
  double total = 0.0;
  for (int row = 1; row <= ny_; ++row) {
    const long start = static_cast<long>(row) * stride_;
    for (int k = 0; k < types_; ++k) {
      for (int i = now_.first[row]; i <= now_.last[row]; ++i) {
        total += now_.s[start + i + k * size_];
      }
    }
  }
  return total;
}

double TurbidityFlow::left(int type) const {
  double total = 0.0;
  for (int row = 1; row <= ny_; ++row) total += leftRow_[row * types_ + type];
  return total;
}

} // namespace stdsa

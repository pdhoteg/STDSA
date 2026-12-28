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
    Multi-class diffusion of the deposits over a time span

    Symbols in the comments: w_f = D_f / dx^2 on face f, A the matrix of
    the faces (A v)_i = sum_f w_f (v_j - v_i), rho = max_i 2 sum_f w_f, the
    Gershgorin bound of the spectrum of -A, beta = dt rho.

    One attempt:
    1. D of each node from the classes and the bed surface, D_f of each face
       from the giving node, rho (`evaluate`);
    2. Hbar = phi1(dt A) h0 by Clenshaw's recurrence in Y = I + (2 / rho) A,
       whose spectrum lies in [-1, 1] (`integrate`);
    3. the change of each node from the fluxes c_f (Hbar_j - Hbar_i),
       c_f = w_f dt (`predict`, `compare`).
    It runs as predictor and as corrector. An accepted corrector moves the
    grains (`move`).

    The recurrence works on u = h0 - m, m the middle of the lowest and the
    highest node, and keeps Hbar - m. Only differences of Hbar are used, so
    m never needs to be added back.

    Threads: every loop over nodes runs row by row, and every value of a
    node is computed by the same operations in the same order whatever the
    thread. Maxima are taken per row and then over the rows in order. The
    grains move in one sequence, from the highest Hbar down.
\*---------------------------------------------------------------------------*/

#include "core/bed_diffusion.h"

#include <algorithm>
#include <cmath>
#include <new>
#include <numeric>
#include <utility>
#include <vector>

#ifdef _OPENMP
#include <omp.h>
#endif

#include "core/phi_series.h"

namespace stdsa {

namespace {

// Largest beta of an increment
const double kMaxBeta = 2000.0;

// When beta would exceed kMaxBeta, dt is set 1% below the bound, so that
// rounding and a small change of D at the new mid time keep it below.
const double kBetaMargin = 0.99;

// Passes of the bound on beta before the first attempt. Each sets dt to the
// bound of the latest diffusivities; more than a few passes mean that D
// grows without end as dt shrinks.
const int kMaxShrinks = 50;

// Attempts of one call (section 5.3)
const int kMaxAttempts = 100000;

// Factors of the next dt (section 5.3): dt min(2, max(0.2, 0.9 sqrt(eps/e)))
const double kMostGrowth = 2.0;
const double kLeastGrowth = 0.2;
const double kSafety = 0.9;

// A shortfall of the exchange above this is cut from the bed (section 5.4)
const double kShortfall = 1.0e-12;

// Grids with fewer nodes run on one thread: a row of the work costs a few
// nanoseconds per node, so below about a thousand nodes the start of the
// threads costs more than it saves.
const long kParallelNodes = 1024;

/// Calls f(row) for all rows, in parallel if asked
template <class F>
void forRows(int rows, bool parallel, const F& f) {
#ifdef _OPENMP
#pragma omp parallel for schedule(static) if (parallel)
  for (int row = 0; row < rows; ++row) f(row);
#else
  (void)parallel;
  for (int row = 0; row < rows; ++row) f(row);
#endif
}

int threadId() {
#ifdef _OPENMP
  return omp_get_thread_num();
#else
  return 0;
#endif
}

int threadCount() {
#ifdef _OPENMP
  return std::max(1, omp_get_max_threads());
#else
  return 1;
#endif
}

std::string nodeName(long node, int nx) {
  return "(" + std::to_string(node % nx) + ", " + std::to_string(node / nx) +
         ")";
}

/// The arrays and steps of one call
class Solver {
public:
  Solver(Grid& top, Strata& strata, const DiffusivityAt& diffusivity,
         double cellside);

  /// D of the nodes and faces for the given time and heights, and rho
  bool evaluate(double time, const Grid& heights, std::string& error);
  double rho() const { return rho_; }

  /// Hbar - m for the faces of the last `evaluate`
  bool integrate(double beta, std::string& error);

  /// Keeps the change of the predictor; sets the heights of the corrector
  void predict(double dt);
  const Grid& middle() const { return middle_; }

  /// Largest difference between corrector and predictor, and its node.
  /// Keeps the change of the corrector.
  double compare(double dt, long& node);

  /// Moves the grains of an accepted corrector and changes `top`
  void move(double dt);

private:
  double nodeDiffusivity(long node, const double* d, double* surface) const;
  double giver(long low, long high, const double* heights) const;

  /// (A v)_i, faces in the order West, East, South, North
  double laplace(const double* v, long i, int ix, int iy) const {
    const double vi = v[i];
    double sum = 0.0;
    if (ix > 0) sum += east_[i - 1] * (v[i - 1] - vi);
    if (ix + 1 < nx_) sum += east_[i] * (v[i + 1] - vi);
    if (iy > 0) sum += north_[i - nx_] * (v[i - nx_] - vi);
    if (iy + 1 < ny_) sum += north_[i] * (v[i + nx_] - vi);
    return sum;
  }

  /// Sum of the fluxes into node i, (m), in the same order. The flux of a
  /// face is computed from the same numbers at both of its nodes, so it is
  /// the same number with opposite sign and the volume is kept.
  double change(const double* h, long i, int ix, int iy, double dt) const {
    const double hi = h[i];
    double sum = 0.0;
    if (ix > 0) sum += (east_[i - 1] * dt) * (h[i - 1] - hi);
    if (ix + 1 < nx_) sum += (east_[i] * dt) * (h[i + 1] - hi);
    if (iy > 0) sum += (north_[i - nx_] * dt) * (h[i - nx_] - hi);
    if (iy + 1 < ny_) sum += (north_[i] * dt) * (h[i + nx_] - hi);
    return sum;
  }

  double* surfaceScratch() { return &scratch_[threadId() * types_]; }

  Grid& top_;
  Strata& strata_;
  const DiffusivityAt& diffusivity_;
  const int nx_;
  const int ny_;
  const long nodes_;
  const int classes_;
  const int sources_;
  const int types_;
  const double area_;     // dx^2
  const bool parallel_;
  double rho_ = 0.0;
  double middleHeight_ = 0.0;

  std::vector<double> d_;         // classes * nodes, of the last evaluate
  std::vector<double> node_;      // D of each node
  std::vector<double> east_;      // w of the face to ix + 1, 0 at the edge
  std::vector<double> north_;     // w of the face to iy + 1, 0 at the edge
  std::vector<double> first_;     // recurrence, then Hbar - m or spare
  std::vector<double> second_;
  double* hbar_ = nullptr;        // the one of the two that holds Hbar - m
  double* spare_ = nullptr;
  std::vector<double> step_;      // change of the predictor, then corrector
  std::vector<double> middleMemory_;
  Grid middle_;                   // (h0 + h_p) / 2, in middleMemory_
  std::vector<int> order_;
  std::vector<double> load_;      // types * nodes: load that leaves a node
  std::vector<double> rowValue_;  // a maximum of each row
  std::vector<long> rowNode_;
  std::vector<double> scratch_;   // types for each thread
  std::vector<double> mobility_;  // types
  PhiSeries series_;
};

Solver::Solver(Grid& top, Strata& strata, const DiffusivityAt& diffusivity,
               double cellside)
  : top_(top), strata_(strata), diffusivity_(diffusivity),
    nx_(strata.nx()), ny_(strata.ny()),
    nodes_(static_cast<long>(strata.nx()) * strata.ny()),
    classes_(strata.classes()), sources_(strata.sources()),
    types_(strata.types()), area_(cellside * cellside),
    parallel_(nodes_ >= kParallelNodes && strata.ny() > 1),
    d_(nodes_ * classes_), node_(nodes_), east_(nodes_), north_(nodes_),
    first_(nodes_), second_(nodes_), step_(nodes_), middleMemory_(nodes_),
    middle_(middleMemory_.data(), nx_, ny_, false, true), order_(nodes_),
    load_(nodes_ * types_), rowValue_(ny_), rowNode_(ny_),
    scratch_(static_cast<long>(threadCount()) * types_), mobility_(types_) {
  hbar_ = first_.data();
  spare_ = second_.data();
}

/// D = sum_k D_k A_k / L + D_R (1 - H / L), 1 / D_R = sum_k b_k / D_k
/// (section 4.2). The surface fractions are grains * cover + rock * bare,
/// so the grain part of type t is A_t / L = fraction - rock * bare.
double Solver::nodeDiffusivity(long node, const double* d,
                               double* surface) const {
  strata_.surface(node, surface);
  const double* rock = strata_.rock(node);
  const double bare = 1.0 - strata_.cover(node);
  double total = 0.0;
  for (int t = 0; t < types_; ++t) {
    const double grains = surface[t] - rock[t] * bare;
    if (grains > 0.0) total += d[t / sources_] * grains;
  }
  if (!(bare > 0.0)) return total;
  double slowness = 0.0;  // 1 / D_R
  for (int t = 0; t < types_; ++t) {
    if (!(rock[t] > 0.0)) continue;
    const double dk = d[t / sources_];
    if (!(dk > 0.0)) return total;  // D_R = 0
    slowness += rock[t] / dk;
  }
  return slowness > 0.0 ? total + bare / slowness : total;
}

/// D_f of the face between nodes low < high: that of the higher node, or of
/// `low` if both are as high
double Solver::giver(long low, long high, const double* heights) const {
  return heights[low] >= heights[high] ? node_[low] : node_[high];
}

bool Solver::evaluate(double time, const Grid& heights, std::string& error) {
  diffusivity_(time, heights, d_.data());
  const long values = nodes_ * classes_;
  for (long v = 0; v < values; ++v) {
    if (!(d_[v] >= 0.0) || !std::isfinite(d_[v])) {
      error = "the diffusivity of class " + std::to_string(v % classes_) +
              " at node " + nodeName(v / classes_, nx_) +
              " is negative or not a number";
      return false;
    }
  }
  forRows(ny_, parallel_, [&](int iy) {
    double* surface = surfaceScratch();
    for (int ix = 0; ix < nx_; ++ix) {
      const long i = ix + static_cast<long>(iy) * nx_;
      node_[i] = nodeDiffusivity(i, &d_[i * classes_], surface);
    }
  });
  const double* h = heights.memptr();
  forRows(ny_, parallel_, [&](int iy) {
    for (int ix = 0; ix < nx_; ++ix) {
      const long i = ix + static_cast<long>(iy) * nx_;
      east_[i] = ix + 1 < nx_ ? giver(i, i + 1, h) / area_ : 0.0;
      north_[i] = iy + 1 < ny_ ? giver(i, i + nx_, h) / area_ : 0.0;
    }
  });
  forRows(ny_, parallel_, [&](int iy) {
    double most = 0.0;
    for (int ix = 0; ix < nx_; ++ix) {
      const long i = ix + static_cast<long>(iy) * nx_;
      double sum = 0.0;  // the same order as in `laplace`
      if (ix > 0) sum += east_[i - 1];
      if (ix + 1 < nx_) sum += east_[i];
      if (iy > 0) sum += north_[i - nx_];
      if (iy + 1 < ny_) sum += north_[i];
      most = std::max(most, 2.0 * sum);
    }
    rowValue_[iy] = most;
  });
  rho_ = 0.0;
  for (int iy = 0; iy < ny_; ++iy) rho_ = std::max(rho_, rowValue_[iy]);
  return true;
}

bool Solver::integrate(double beta, std::string& error) {
  if (!series_.fit(beta)) {
    error = "the series of the time integration does not converge for "
            "beta = " + std::to_string(beta);
    return false;
  }
  const double* a = series_.coefficients();
  const int last = series_.terms() - 1;
  const double* h = top_.memptr();
  const auto bounds = std::minmax_element(h, h + nodes_);
  middleHeight_ = *bounds.first + (*bounds.second - *bounds.first) / 2.0;
  const double m = middleHeight_;

  double* b1 = first_.data();   // b_(k+1)
  double* b2 = second_.data();  // b_(k+2), then b_k
  if (last == 0 || !(rho_ > 0.0)) {
    // No faces move anything, or phi1 is a constant
    forRows(ny_, parallel_, [&](int iy) {
      const long row = static_cast<long>(iy) * nx_;
      for (long i = row; i < row + nx_; ++i) b2[i] = a[0] * (h[i] - m);
    });
    hbar_ = b2;
    spare_ = b1;
    return true;
  }

  // Clenshaw: b_k = a_k u + 2 Y b_(k+1) - b_(k+2), b_(last+1) = b_(last+2)
  // = 0, and phi1(Y) u = a_0 u + Y b_1 - b_2. b_k replaces b_(k+2) in
  // place: node i reads only b_(k+1) of its neighbours.
  const double scale = 2.0 / rho_;        // Y = I + scale A
  const double twice = 2.0 * scale;
  std::fill(b1, b1 + nodes_, 0.0);
  std::fill(b2, b2 + nodes_, 0.0);
  for (int k = last; k >= 1; --k) {
    const double ak = a[k];
    forRows(ny_, parallel_, [&](int iy) {
      for (int ix = 0; ix < nx_; ++ix) {
        const long i = ix + static_cast<long>(iy) * nx_;
        b2[i] = ak * (h[i] - m) + 2.0 * b1[i] + twice * laplace(b1, i, ix, iy)
                - b2[i];
      }
    });
    std::swap(b1, b2);
  }
  forRows(ny_, parallel_, [&](int iy) {
    for (int ix = 0; ix < nx_; ++ix) {
      const long i = ix + static_cast<long>(iy) * nx_;
      b2[i] = a[0] * (h[i] - m) + b1[i] + scale * laplace(b1, i, ix, iy)
              - b2[i];
    }
  });
  hbar_ = b2;
  spare_ = b1;
  return true;
}

void Solver::predict(double dt) {
  const double* h = top_.memptr();
  double* mid = middle_.memptr();
  forRows(ny_, parallel_, [&](int iy) {
    for (int ix = 0; ix < nx_; ++ix) {
      const long i = ix + static_cast<long>(iy) * nx_;
      const double dh = change(hbar_, i, ix, iy, dt);
      step_[i] = dh;
      mid[i] = h[i] + dh / 2.0;
    }
  });
}

double Solver::compare(double dt, long& node) {
  const double* h = top_.memptr();
  forRows(ny_, parallel_, [&](int iy) {
    double most = 0.0;
    long where = static_cast<long>(iy) * nx_;
    for (int ix = 0; ix < nx_; ++ix) {
      const long i = ix + static_cast<long>(iy) * nx_;
      const double dh = change(hbar_, i, ix, iy, dt);
      double e = std::fabs((h[i] + dh) - (h[i] + step_[i]));
      if (std::isnan(e)) e = HUGE_VAL;  // reported as not finite
      if (e > most) {
        most = e;
        where = i;
      }
      step_[i] = dh;
    }
    rowValue_[iy] = most;
    rowNode_[iy] = where;
  });
  double most = rowValue_[0];
  node = rowNode_[0];
  for (int iy = 1; iy < ny_; ++iy) {
    if (rowValue_[iy] > most) {
      most = rowValue_[iy];
      node = rowNode_[iy];
    }
  }
  return most;
}

void Solver::move(double dt) {
  const double* hbar = hbar_;
  double* out = spare_;  // sum of the outflows of each node, (m)
  forRows(ny_, parallel_, [&](int iy) {
    for (int ix = 0; ix < nx_; ++ix) {
      const long i = ix + static_cast<long>(iy) * nx_;
      const double hi = hbar[i];
      double sum = 0.0;
      if (ix > 0) {
        const double f = (east_[i - 1] * dt) * (hi - hbar[i - 1]);
        if (f > 0.0) sum += f;
      }
      if (ix + 1 < nx_) {
        const double f = (east_[i] * dt) * (hi - hbar[i + 1]);
        if (f > 0.0) sum += f;
      }
      if (iy > 0) {
        const double f = (north_[i - nx_] * dt) * (hi - hbar[i - nx_]);
        if (f > 0.0) sum += f;
      }
      if (iy + 1 < ny_) {
        const double f = (north_[i] * dt) * (hi - hbar[i + nx_]);
        if (f > 0.0) sum += f;
      }
      out[i] = sum;
    }
  });

  // From the highest to the lowest Hbar, ties by node: a face carries from
  // the higher to the lower Hbar, so all feeders of a node come before it
  std::iota(order_.begin(), order_.end(), 0);
  std::sort(order_.begin(), order_.end(), [hbar](int a, int b) {
    return hbar[a] > hbar[b] || (hbar[a] == hbar[b] && a < b);
  });

  double* top = top_.memptr();
  double* mobility = mobility_.data();
  for (const int node : order_) {
    const long i = node;
    const int ix = static_cast<int>(i % nx_);
    const int iy = static_cast<int>(i / nx_);
    double* load = &load_[i * types_];
    std::fill(load, load + types_, 0.0);

    // The load that leaves a feeder is shared out in proportion to its
    // outflows. The flow of a face is the same expression as in `out`.
    const double hi = hbar[i];
    const auto take = [&](long j, double w) {
      const double flow = (w * dt) * (hbar[j] - hi);
      if (!(flow > 0.0)) return;
      const double share = flow / out[j];
      const double* from = &load_[j * types_];
      for (int t = 0; t < types_; ++t) load[t] += from[t] * share;
    };
    if (ix > 0) take(i - 1, east_[i - 1]);
    if (ix + 1 < nx_) take(i + 1, east_[i]);
    if (iy > 0) take(i - nx_, north_[i - nx_]);
    if (iy + 1 < ny_) take(i + nx_, north_[i]);

    // Mobility: D_k of the node over its largest D_k
    const double* d = &d_[i * classes_];
    const double fastest = *std::max_element(d, d + classes_);
    for (int t = 0; t < types_; ++t) {
      mobility[t] = fastest > 0.0 ? d[t / sources_] / fastest : 0.0;
    }

    const double dz = step_[i];
    const BedChange made = strata_.exchangeTo(i, load, dz, mobility, true);
    double moved = made.dz;
    if (made.dz - dz > kShortfall) {
      moved += strata_.cut(i, made.dz - dz, true, load).dz;
    }
    // A node without outflow keeps what the rounding of the exchange left
    // in the load, so that no volume is lost
    if (!(out[i] > 0.0)) {
      moved += strata_.settle(i, load);
      std::fill(load, load + types_, 0.0);
    }
    top[i] += moved;
  }
}

bool run(Grid& top, Strata& strata, double begin, double end,
         const DiffusivityAt& diffusivity, const DiffusionSettings& settings,
         DiffusionReport& report, std::string& error) {
  Solver solver(top, strata, diffusivity, settings.cellside);
  const double tolerance = settings.height_tolerance;
  double t = begin;
  double dt = end - begin;
  int attempts = 0;
  double lastError = 0.0;
  long lastNode = 0;
  while (t < end) {
    bool last = dt >= end - t;
    if (last) dt = end - t;

    // Predictor diffusivities, with dt inside the bound of beta
    for (int shrinks = 0;; ++shrinks) {
      if (!solver.evaluate(t + dt / 2.0, top, error)) return false;
      if (!(dt * solver.rho() > kMaxBeta)) break;
      if (shrinks == kMaxShrinks) {
        error = "the diffusivity rises without bound as the increment "
                "becomes shorter";
        return false;
      }
      dt = kBetaMargin * kMaxBeta / solver.rho();
      last = false;
    }
    if (attempts == kMaxAttempts) {
      error = "diffusion needs more than " + std::to_string(kMaxAttempts) +
              " attempts; the largest estimated error, " +
              std::to_string(lastError) + " m, is at node " +
              nodeName(lastNode, strata.nx());
      return false;
    }
    ++attempts;

    // Predictor
    const double betaP = dt * solver.rho();
    if (!solver.integrate(betaP, error)) return false;
    solver.predict(dt);

    // Corrector
    if (!solver.evaluate(t + dt / 2.0, solver.middle(), error)) return false;
    const double betaC = dt * solver.rho();
    if (betaC > kMaxBeta) {
      ++report.rejected;
      dt *= kBetaMargin * kMaxBeta / betaC;
      continue;
    }
    if (!solver.integrate(betaC, error)) return false;
    long node = 0;
    const double e = solver.compare(dt, node);
    lastError = e;
    lastNode = node;
    if (!std::isfinite(e)) {
      error = "the bed height at node " + nodeName(node, strata.nx()) +
              " is not a number after diffusion";
      return false;
    }
    const double growth =
      e > 0.0 ? std::min(kMostGrowth,
                         std::max(kLeastGrowth,
                                  kSafety * std::sqrt(tolerance / e)))
              : kMostGrowth;
    if (e > tolerance) {
      ++report.rejected;
      dt *= growth;
      continue;
    }
    solver.move(dt);
    ++report.increments;
    report.largest_beta = std::max(report.largest_beta, std::max(betaP, betaC));
    report.largest_error = std::max(report.largest_error, e);
    t = last ? end : t + dt;
    dt *= growth;
  }
  return true;
}

} // namespace

bool diffuse(Grid& top, Strata& strata, double begin, double end,
             const DiffusivityAt& diffusivity,
             const DiffusionSettings& settings, DiffusionReport& report,
             std::string& error) {
  report = DiffusionReport();
  if (!(settings.cellside > 0.0) || !std::isfinite(settings.cellside)) {
    error = "the cell side must be above 0";
    return false;
  }
  if (!(settings.height_tolerance > 0.0) ||
      !std::isfinite(settings.height_tolerance)) {
    error = "the height tolerance must be above 0";
    return false;
  }
  if (!std::isfinite(begin) || !std::isfinite(end) || end < begin) {
    error = "the time span of the diffusion is not valid";
    return false;
  }
  if (static_cast<long>(top.n_rows) != strata.nx() ||
      static_cast<long>(top.n_cols) != strata.ny()) {
    error = "the grid of bed heights does not match the layers";
    return false;
  }
  if (!diffusivity) {
    error = "no diffusivity is given";
    return false;
  }
  if (strata.layers() < 1) {
    error = "diffusion needs at least one layer to lay grains into";
    return false;
  }
  const long nodes = static_cast<long>(strata.nx()) * strata.ny();
  for (long i = 0; i < nodes; ++i) {
    if (!std::isfinite(top[i])) {
      error = "the bed height at node " + nodeName(i, strata.nx()) +
              " is not a number";
      return false;
    }
  }
  if (end == begin) return true;
  try {
    return run(top, strata, begin, end, diffusivity, settings, report, error);
  } catch (const std::bad_alloc&) {
    error = "not enough memory for the diffusion";
    return false;
  }
}

} // namespace stdsa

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
    Sediment that settles through the water where organisms grow

    The balance is written for finite volumes: a node exchanges
    (l / cellside)^2 times the difference in R with each of its four
    neighbours under water. The equations are solved by conjugate gradients.
    The first guess is the source itself. The error then has the sum 0, and
    each pass keeps it so: the sum of R is right however early the solver
    stops. A preconditioner would spoil this, and it would gain little,
    because all rows of the matrix are nearly alike.
\*---------------------------------------------------------------------------*/

#include "processes/water_clarity.h"

#include <algorithm>
#include <cmath>

#include "core/number_text.h"

namespace stdsa {

namespace {

// Residual at which the solver stops, relative to the source, both as sums of
// absolute values. The error of R has at most the size of the residual in
// this measure. A tenth of what is needed, as the residual is recomputed and
// negative rounding is cut off at the end.
constexpr double kResidual = 1e-11;
// Passes between two computations of the residual from its definition
constexpr int kLongestRun = 2000;
constexpr int kMostRuns = 20;
// Smaller grids run on one thread: to start the threads would take longer
// than one of the short loops
constexpr long kManyNodes = 40000;

/// Applies `f(ix, iy)` to all nodes and adds up the results. Each row has its
/// own sum, and the rows are added in their order, so the total does not
/// depend on the threads.
template <class F> double sumNodes(long nx, long ny, Vec& rows, const F& f) {
#ifdef _OPENMP
#pragma omp parallel for schedule(static) if (nx * ny >= kManyNodes)
#endif
  for (long iy = 0; iy < ny; ++iy) {
    double sum = 0;
    for (long ix = 0; ix < nx; ++ix) sum += f(ix, iy);
    rows[iy] = sum;
  }
  double total = 0;
  for (long iy = 0; iy < ny; ++iy) total += rows[iy];
  return total;
}

class Spreading {
public:
  Spreading(const ByteGrid& wet, double coupling)
    : wet_(wet), coupling_(coupling), nx_(wet.n_rows), ny_(wet.n_cols),
      rows_(wet.n_cols) {}

  /// Solves for `r`, which holds the source at first. False if the limit of
  /// passes is reached.
  bool solve(const Grid& source, Grid& r) {
    const double size = sumNodes(nx_, ny_, rows_, [&](long i, long j) {
      return std::abs(source(i, j));
    });
    if (!(size > 0)) return true;
    Grid residual(nx_, ny_), way, product(nx_, ny_);
    for (int run = 0; run < kMostRuns; ++run) {
      apply(r, product);
      double square = sumNodes(nx_, ny_, rows_, [&](long i, long j) {
        residual(i, j) = source(i, j) - product(i, j);
        return residual(i, j) * residual(i, j);
      });
      if (isSmall(residual, size)) return true;
      way = residual;
      for (int pass = 0; pass < kLongestRun; ++pass) {
        square = improve(r, residual, way, product, square);
        if (isSmall(residual, size)) break;
      }
    }
    return false;
  }

private:
  bool isSmall(const Grid& residual, double size) {
    return sumNodes(nx_, ny_, rows_, [&](long i, long j) {
      return std::abs(residual(i, j));
    }) <= kResidual * size;
  }

  /// One pass of the conjugate gradients. Returns the new square of the
  /// residual.
  double improve(Grid& r, Grid& residual, Grid& way, Grid& product,
                 double square) {
    const double steepness = apply(way, product);
    const double step = square / steepness;
    const double next = sumNodes(nx_, ny_, rows_, [&](long i, long j) {
      r(i, j) += step * way(i, j);
      residual(i, j) -= step * product(i, j);
      return residual(i, j) * residual(i, j);
    });
    const double keep = next / square;
    sumNodes(nx_, ny_, rows_, [&](long i, long j) {
      way(i, j) = residual(i, j) + keep * way(i, j);
      return 0.0;
    });
    return next;
  }

  /// out = matrix * in. Returns the product of in and out.
  double apply(const Grid& in, Grid& out) {
    return sumNodes(nx_, ny_, rows_, [&](long i, long j) {
      if (!wet_(i, j)) {
        out(i, j) = 0;
        return 0.0;
      }
      const double here = in(i, j);
      double loss = 0;
      if (i > 0 && wet_(i - 1, j)) loss += here - in(i - 1, j);
      if (i + 1 < nx_ && wet_(i + 1, j)) loss += here - in(i + 1, j);
      if (j > 0 && wet_(i, j - 1)) loss += here - in(i, j - 1);
      if (j + 1 < ny_ && wet_(i, j + 1)) loss += here - in(i, j + 1);
      out(i, j) = here + coupling_ * loss;
      return here * out(i, j);
    });
  }

  const ByteGrid& wet_;
  const double coupling_;
  const long nx_, ny_;
  Vec rows_;
};

/// Thickness at a node of all types whose class no growth group makes
Grid notGrown(const Strata& strata, const std::vector<int>& grown_types) {
  const int types = strata.types();
  std::vector<char> grown(types, 0);
  for (const int type : grown_types) {
    if (type < 0 || type >= types) continue;
    // All sources of one class lie next to each other
    const int first = type - type % strata.sources();
    std::fill_n(grown.begin() + first, strata.sources(), char(1));
  }
  const long nodes = static_cast<long>(strata.nx()) * strata.ny();
  Grid thickness(strata.nx(), strata.ny());
#ifdef _OPENMP
#pragma omp parallel
#endif
  {
    std::vector<double> volume(types);
#ifdef _OPENMP
#pragma omp for schedule(static)
#endif
    for (long node = 0; node < nodes; ++node) {
      double sum = 0;
      for (int layer = 1; layer <= strata.layers(); ++layer) {
        strata.volumes(node, layer, volume.data());
        for (int t = 0; t < types; ++t) {
          if (!grown[t]) sum += volume[t];
        }
      }
      thickness[node] = sum;
    }
  }
  return thickness;
}

} // namespace

SedimentRecord recordSediment(const Strata& strata,
                              const std::vector<int>& grown_types) {
  SedimentRecord record;
  record.not_grown = notGrown(strata, grown_types);
  record.rock_lost.set_size(strata.nx(), strata.ny());
  for (arma::uword node = 0; node < record.rock_lost.n_elem; ++node) {
    record.rock_lost[node] = strata.rockLost(static_cast<long>(node));
  }
  return record;
}

bool suspendedSource(const SedimentRecord& start, const Strata& strata,
                     const std::vector<int>& grown_types, const Grid& top,
                     double sea, double duration, Grid& source,
                     std::string& error) {
  if (!std::isfinite(duration) || duration <= 0) {
    error = "suspended sediment needs a duration above 0, not " +
            numberText(duration);
    return false;
  }
  const arma::uword nodes = start.not_grown.n_elem;
  if (nodes != static_cast<arma::uword>(strata.nx()) * strata.ny() ||
      start.rock_lost.n_elem != nodes || top.n_elem != nodes) {
    error = "suspended sediment needs grids of the size of the strata";
    return false;
  }
  const SedimentRecord now = recordSediment(strata, grown_types);
  Grid made(strata.nx(), strata.ny(), arma::fill::zeros);
  for (arma::uword i = 0; i < nodes; ++i) {
    if (!(top[i] < sea)) continue;
    const double gain = now.not_grown[i] - start.not_grown[i];
    const double rock = now.rock_lost[i] - start.rock_lost[i];
    made[i] = std::max(0.0, (gain - rock) / duration);
  }
  source = std::move(made);
  return true;
}

bool spreadSuspended(const Grid& source, const ByteGrid& wet, double distance,
                     double cellside, Grid& settling, std::string& error) {
  if (!std::isfinite(distance) || distance < 0) {
    error = "clarity_distance = " + numberText(distance) +
            " is refused: it must be a finite number, 0 or more";
    return false;
  }
  if (!std::isfinite(cellside) || cellside <= 0) {
    error = "suspended sediment needs a cell side above 0, not " +
            numberText(cellside);
    return false;
  }
  if (source.n_rows != wet.n_rows || source.n_cols != wet.n_cols) {
    error = "the source of suspended sediment and the map of the water have "
            "different sizes";
    return false;
  }
  if (!source.is_finite()) {
    error = "the source of suspended sediment has a value that is not finite";
    return false;
  }
  Grid water_source = source;
  for (arma::uword i = 0; i < wet.n_elem; ++i) {
    if (!wet[i]) water_source[i] = 0;
  }
  const double ratio = distance / cellside;
  Grid made = water_source;
  if (ratio > 0 && !Spreading(wet, ratio * ratio).solve(water_source, made)) {
    error = "the spread of suspended sediment over clarity_distance = " +
            numberText(distance) + " m was not solved";
    return false;
  }
  // The exact result is not negative; what is left below 0 is the residual
  for (double& value : made) value = std::max(value, 0.0);
  settling = std::move(made);
  return true;
}

} // namespace stdsa

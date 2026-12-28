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
    Tests of the spread of suspended sediment
\*---------------------------------------------------------------------------*/

#include <algorithm>

#include "growth_check.h"
#include "processes/water_clarity.h"

using namespace stdsa;

namespace {

double relativeSumError(const Grid& result, const Grid& source) {
  return std::abs(arma::accu(result) / arma::accu(source) - 1);
}

/// Source 1 on one half of a strip 16 km long. Returns the greatest error.
double stripError(double cell, bool along_x) {
  constexpr double kSpread = 350;
  const int n = static_cast<int>(16000 / cell);
  Grid source(n, 3, arma::fill::zeros);
  source.rows(0, n / 2 - 1).ones();
  ByteGrid wet(n, 3, arma::fill::ones);
  if (!along_x) {
    source = source.t();
    wet = wet.t();
  }
  Grid result;
  std::string error;
  check::isTrue("solved", spreadSuspended(source, wet, kSpread, cell, result,
                                          error));
  check::atMost("sum, relative", relativeSumError(result, source), 1e-10);
  if (!along_x) result = result.t();
  double worst = 0;
  for (int i = 0; i < n; ++i) {
    // The sediment ends at the border between two cells
    const double x = (i + 0.5 - n / 2) * cell;
    const double tail = std::exp(-std::abs(x) / kSpread) / 2;
    const double wanted = x < 0 ? 1 - tail : tail;
    worst = std::max(worst, std::abs(result(i, 1) - wanted));
  }
  return worst;
}

void strip() {
  for (const bool along_x : {true, false}) {
    double previous = 0;
    for (const double cell : {100.0, 50.0, 25.0}) {
      const double worst = stripError(cell, along_x);
      std::printf("        cells of %g m: greatest error %.3e\n", cell, worst);
      if (previous > 0) {
        check::between("order of the error", std::log2(previous / worst),
                       1.8, 2.2);
      }
      previous = worst;
    }
  }
}

/// Land, a lake that is cut off, and a random source
void coast(int n, ByteGrid& wet, Grid& source) {
  check::Random random(3);
  wet.ones(n, n);
  source.zeros(n, n);
  for (int j = 0; j < n; ++j) {
    for (int i = 0; i < n; ++i) {
      const double r = std::hypot(i - 0.7 * n, j - 0.6 * n) / n;
      if (r > 0.12 && r < 0.2) wet(i, j) = 0;
      if (i < n / 5 + 4 * std::sin(j * 0.3)) wet(i, j) = 0;
      if (wet(i, j)) source(i, j) = std::max(0.0, random.from(-1, 1));
    }
  }
}

void shore() {
  ByteGrid wet;
  Grid source;
  coast(120, wet, source);
  for (const double spread : {0.0, 350.0, 20000.0}) {
    const std::string at = ", distance " + std::to_string(spread);
    Grid result, with_land = source;
    // Source on land does not count
    for (arma::uword i = 0; i < wet.n_elem; ++i) {
      if (!wet[i]) with_land[i] = 5;
    }
    std::string error;
    check::isTrue("solved" + at, spreadSuspended(with_land, wet, spread, 100,
                                                 result, error));
    double on_land = 0, lowest = 1;
    double lake_source = 0, lake_result = 0;
    for (int j = 0; j < 120; ++j) {
      for (int i = 0; i < 120; ++i) {
        if (!wet(i, j)) {
          on_land += std::abs(result(i, j));
          continue;
        }
        lowest = std::min(lowest, result(i, j));
        if (std::hypot(i - 84, j - 72) < 0.16 * 120) {
          lake_source += source(i, j);
          lake_result += result(i, j);
        }
      }
    }
    check::atMost("sum, relative" + at, relativeSumError(result, source),
                  1e-10);
    check::atMost("sum in the lake, relative" + at,
                  std::abs(lake_result / lake_source - 1), 1e-10);
    check::isTrue("nothing on land" + at, on_land == 0);
    check::isTrue("nothing negative" + at, lowest >= 0);
  }
  Grid result;
  std::string error;
  check::isTrue("negative distance is refused",
                !spreadSuspended(source, wet, -1, 100, result, error));
  check::contains("message", error, "clarity_distance = -1");
}

/// The source from the strata: what is laid down, less rock, without growth
void source() {
  Strata strata;
  std::string error;
  // Two classes with two sources each: types 0, 1 and 2, 3
  check::isTrue("strata", Strata::make(4, 1, 2, 2, 0.5, strata, error));
  const double rock[] = {1, 0, 0, 0};
  for (long node = 0; node < 4; ++node) strata.setRock(node, rock, error);
  strata.beginLayer();
  const double first[] = {0.2, 0, 0.3, 0};
  strata.settle(3, first);
  const std::vector<int> grown{2};
  const SedimentRecord start = recordSediment(strata, grown);
  strata.beginLayer();
  const double laid[] = {0.4, 0.2, 0.7, 0.9};    // 0.6 is not grown
  strata.settle(0, laid);
  strata.settle(1, laid);                        // above the sea
  strata.settle(2, laid);
  double load[4] = {};
  strata.cut(3, 0.1, false, load);               // loses sediment
  Grid top(4, 1);
  top.fill(-5);
  top(1, 0) = 0;                                 // at the sea
  Grid rate;
  check::isTrue("source", suspendedSource(start, strata, grown, top, 0, 2,
                                          rate, error));
  check::near("copies of the grown sediment do not count", rate(0, 0), 0.3,
              1e-15);
  check::near("nothing at the sea", rate(1, 0), 0, 0);
  check::near("under water", rate(2, 0), 0.3, 1e-15);
  check::near("nothing where sediment is lost", rate(3, 0), 0, 0);

  // Rock that is worn and stays at the node is no sediment from the water
  Strata bare;
  check::isTrue("strata", Strata::make(1, 1, 2, 2, 0.5, bare, error));
  bare.setRock(0, rock, error);
  bare.beginLayer();
  const SedimentRecord before = recordSediment(bare, grown);
  double grains[4] = {};
  bare.cut(0, 0.25, true, grains);
  bare.settle(0, grains);
  Grid low(1, 1);
  low.fill(-5);
  check::isTrue("source", suspendedSource(before, bare, grown, low, 0, 1,
                                          rate, error));
  check::near("rock lost at the node", bare.rockLost(0), 0.25, 1e-15);
  check::near("is taken off", rate(0, 0), 0, 1e-15);
}

void threads() {
  ByteGrid wet;
  Grid source;
  coast(250, wet, source);    // enough nodes to use several threads
  std::uint64_t first = 0;
  for (const int count : {1, 4, 18}) {
    check::setThreads(count);
    Grid result;
    std::string error;
    spreadSuspended(source, wet, 350, 100, result, error);
    check::Hash hash;
    hash.add(result);
    std::printf("        %d threads: %016llx\n", count,
                static_cast<unsigned long long>(hash.value()));
    if (count == 1) first = hash.value();
    check::isTrue("same bytes", hash.value() == first);
  }
}

} // namespace

int main(int count, char** arguments) {
  return check::runCase(count, arguments,
                        {{"strip", strip},
                         {"shore", shore},
                         {"source", source},
                         {"threads", threads}});
}

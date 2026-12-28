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

\*---------------------------------------------------------------------------*/

#include <cmath>
#include <map>

#include "model/crust_motion.h"
#include "tests/unit/small_model.h"
#include "tests/unit/small_run.h"

using namespace stdsa;

namespace {

constexpr int kNx = 40, kNy = 5;

/// What is left after a thrust has moved the columns
struct Thrust {
  Grid number;                 // of the node where each column stood
  Grid top, tectonics, deposits;
  std::vector<int> most;       // cells, the longest way in each part
  std::string log;
};

/// A thrust with a heave of 680 m in 1 ka. Each side takes half of it, so
/// the columns west of it go 3.4 cells to the east, and the others as far to
/// the west
Thrust runThrust(const test::Folder& folder, int steps) {
  test::SmallModel model(
      folder,
      "[grid]\ncellside = 100\nnx = 40\nny = 5\n"
      "[bathymetry]\nplane = {z0 = -10, slope_x = 0.001, slope_y = 0}\n"
      "[time]\nstep_duration = 1\nstep_count = 1\nsealevel = 0\n"
      "[[fault]]\nfactor = " + std::to_string(680 / std::cos(M_PI / 18)) +
      "\ntype = \"reverse\"\ndip = 10\nhw_side = 1\ntaper = \"none\"\n"
      "lateral = true\ntrace = [[2550, 900], [2550, -500]]\n");
  ModelState& state = model.state;
  // Each column has a thickness of its own
  state.strata.beginLayer();
  for (long n = 0; n < kNx * kNy; ++n) {
    const double laid[] = {1 + 0.01 * n};
    state.strata.layDown(n, laid);
    state.top[n] += laid[0];
  }
  state.tectonics.zeros(kNx, kNy);
  std::ostringstream messages;
  Structure structure;
  CHECK_THAT(structure.setup(model.in, state, false, messages),
             messages.str());
  Horizons horizons;
  horizons.start({state.top}, false, structure.lateral(),
                 structure.foldLayers(), state.top, state.strata);
  structure.weigh(state, horizons);
  ResultFile none;
  CHECK(none.create(folder.file("maps.gridb"), ValueSize::bits64));
  CrustMotion crust(structure, horizons, none, 100);

  Thrust out;
  out.number.set_size(kNx, kNy);
  for (long n = 0; n < kNx * kNy; ++n) out.number[n] = n;
  const auto moved = [&](const std::vector<int>& source, const Grid& told) {
    int most = 0;
    for (int n = 0; n < kNx * kNy; ++n) {
      most = std::max(most, std::abs(n % kNx - source[n] % kNx));
      CHECK(n / kNx == source[n] / kNx);
    }
    out.most.push_back(most);
    moveWithColumns(out.number, source, told, false);
  };
  for (int j = 0; j < steps; ++j) {
    Pass span;
    span.step = j;
    span.begin = 1.0 * j / steps;
    span.end = 1.0 * (j + 1) / steps;
    Volumes volumes(1);
    std::string error;
    crust.beginStep();
    CHECK_THAT(crust.move(span, state, moved, volumes, out.log, error), error);
  }
  out.top = state.top;
  out.tectonics = state.tectonics;
  out.deposits.set_size(kNx, kNy);
  for (long n = 0; n < kNx * kNy; ++n)
    out.deposits[n] = state.strata.deposits(n);
  return out;
}

} // namespace

int main() {
  test::Folder folder;
  const Thrust once = runThrust(folder, 1), four = runThrust(folder, 4);

  // The way of a part, and the number of parts in the log
  int most = 0;
  for (const int way : once.most) most = std::max(most, way);
  test::atMost("longest way of a column in a part, cells", most, 1);
  CHECK(once.most.size() >= 3);
  CHECK_THAT(once.log.find("in 4 parts") != std::string::npos, once.log);
  CHECK(four.log.empty());

  // Columns and surface go together
  double worst = 0;
  for (long n = 0; n < kNx * kNy; ++n)
    worst = std::max(worst, std::fabs(once.deposits[n] -
                                      (1 + 0.01 * once.number[n])));
  test::atMost("deposits against those of the column moved, m", worst, 1e-12);

  // No column stands twice where nothing is stretched. The gaps open at the
  // two edges that the blocks leave, where the edge column is repeated
  int moved = 0, twice = 0;
  for (int iy = 0; iy < kNy; ++iy) {
    std::map<int, int> seen;
    std::string row;
    for (int ix = 0; ix < kNx; ++ix) {
      const int from = static_cast<int>(once.number(ix, iy)) - iy * kNx;
      row += " " + std::to_string(from);
      ++seen[from];
      moved += std::abs(from - ix) == 3;
    }
    if (iy == 2) std::printf("columns of a row:%s\n", row.c_str());
    for (const auto& column : seen)
      if (column.first != 0 && column.first != kNx - 1 && column.second > 1)
        ++twice;
  }
  CHECK(moved > 20 * kNy);
  CHECK_THAT(twice == 0, std::to_string(twice) + " columns stand twice");

  // The same end from one step and from four
  CHECK(test::greatestDifference(once.number, four.number) == 0);
  test::atMost("surface of 1 step against 4 steps, m",
               test::greatestDifference(once.top, four.top), 1e-9);
  test::atMost("motion of 1 step against 4 steps, m",
               test::greatestDifference(once.tectonics, four.tectonics), 1e-9);
  return test::result();
}

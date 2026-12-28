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
    Random operations of all kinds on 100 columns

    Usage: test_random <types 1 to 6> <operations>

    After every operation the volume of each type in the column is compared
    with what the operation says it did, and the thickness of every layer with
    a plain calculation. At intervals all arrays are read and checked.
\*---------------------------------------------------------------------------*/

#include <algorithm>
#include <cstdlib>
#include <limits>

#include "bed_check.h"

using stdsa::BedChange;
using stdsa::Strata;

namespace {

const double kDepth = 0.1;
const int kNodes = 100;

/// Thickness of each layer after the bed surface went up or down by dz
std::vector<double> movedSurface(std::vector<double> thickness, double dz) {
  if (dz >= 0.0) {
    thickness.back() += dz;
    return thickness;
  }
  double fall = -dz;
  for (size_t l = thickness.size(); l-- > 0 && fall > 0.0;) {
    const double taken = std::min(fall, thickness[l]);
    thickness[l] -= taken;
    fall -= taken;
  }
  return thickness;
}

struct Worst {
  double balance = 0.0;   // error of one operation, part of what took part
  double layers = 0.0;    // error of the thickness of a layer, same measure
  double depth = 0.0;     // |H - min(L, deposits)| / L
  double shares = 0.0;    // |sum of shares - H| / L
  double lowest = 0.0;    // most negative value
};

void checkArrays(const Strata& strata, Worst& worst) {
  test::State state(strata);
  const int types = strata.types();
  for (const auto& array : state.arrays) {
    for (double v : array) {
      if (!std::isfinite(v)) worst.lowest = 1.0;
      worst.lowest = std::max(worst.lowest, -v);
    }
  }
  for (int node = 0; node < kNodes; ++node) {
    double height = 0.0;
    double below = 0.0;
    double shares = 0.0;
    for (int k = 0; k < types; ++k) height += state.active()[node * types + k];
    for (int l = 1; l <= strata.layers(); ++l) {
      shares += state.share(l)[node];
      for (int k = 0; k < types; ++k) {
        below += state.volume(l)[node * types + k];
      }
    }
    const double expected = std::min(kDepth, height + below);
    worst.depth = std::max(worst.depth, std::fabs(height - expected) / kDepth);
    worst.shares = std::max(worst.shares, std::fabs(shares - height) / kDepth);
  }
}

} // namespace

int main(int argc, char** argv) {
  if (argc < 3) return 2;
  const int types = std::atoi(argv[1]);
  const long operations = std::atol(argv[2]);
  const int sources = types == 6 ? 2 : 1;  // one case with sources
  Strata strata =
    test::makeStrata(10, 10, types / sources, sources, kDepth);
  test::Random random(types);
  Worst worst;
  std::string error;
  strata.beginLayer();

  std::vector<double> start(types);                    // totals wanted
  std::vector<double> carried(types);                  // and their error
  std::vector<double> moved(types);                    // sum of all changes
  const auto count = [&](int k, double change) {
    const double y = change - carried[k];
    const double t = start[k] + y;
    carried[k] = (t - start[k]) - y;
    start[k] = t;
    moved[k] += std::fabs(change);
  };
  long done[12] = {};

  std::vector<double> load(types), given(types), mobility(types), factor;
  std::vector<double> before, after, wanted, layer(types), rockPart(types);
  for (long i = 0; i < operations; ++i) {
    const long node = random.below(kNodes);
    const int pick = random.below(1000);
    if (pick < 1) {  // on average one operation in 1000
      if (strata.layers() < 60) strata.beginLayer();
      ++done[0];
      continue;
    }
    if (pick < 2) {
      std::vector<int> source(kNodes);
      for (int& s : source) s = random.below(kNodes);
      // Follow only the net change of each type
      for (int n = 0; n < kNodes; ++n) {
        const auto a = test::column(strata, n);
        const auto b = test::column(strata, source[n]);
        for (int k = 0; k < types; ++k) count(k, b[k] - a[k]);
      }
      strata.moveColumns(source);
      ++done[1];
      continue;
    }
    for (int k = 0; k < types; ++k) {
      load[k] = random.below(4) == 0 ? 0.0 : random.decades(-6.0, -1.0);
      mobility[k] = random.below(12) == 0 ? 0.0 : random.decades(-3.0, 3.0);
    }
    given = load;
    before = test::column(strata, node);
    std::vector<double> thickness(strata.layers());
    for (int l = 1; l <= strata.layers(); ++l) {
      thickness[l - 1] = strata.thickness(node, l);
    }
    const double lostBefore = strata.rockLost(node);
    const double deposits = strata.deposits(node);
    wanted = before;
    std::vector<double> expected = thickness;
    double scale = deposits + kDepth;
    const double* rock = strata.rock(node);

    if (pick < 700) {
      BedChange change{0.0, 0.0};
      const bool wear = random.below(2) == 0;
      if (pick < 400) {
        const double infinite = std::numeric_limits<double>::infinity();
        Strata::Limits limits{infinite, infinite, wear};
        if (random.below(3) == 0) limits.rise = random.decades(-5.0, -1.0);
        if (random.below(3) == 0) limits.fall = random.decades(-5.0, 0.0);
        const double capacity =
          random.below(20) == 0 ? 0.0 : random.decades(-6.0, 1.0);
        change = strata.exchange(node, load.data(), capacity,
                                 mobility.data(), limits);
        ++done[2];
      } else if (pick < 550) {
        const double dz = random.below(2) == 0 ? random.decades(-6.0, -1.0)
                                               : -random.decades(-6.0, 1.0);
        change = strata.exchangeTo(node, load.data(), dz, mobility.data(),
                                   wear);
        ++done[3];
      } else if (pick < 640) {
        change.dz = strata.settle(node, load.data());
        std::fill(load.begin(), load.end(), 0.0);
        ++done[4];
      } else {
        // Thick columns are cut deeper, so that the thickness stays bounded
        const double t = deposits > 20.0 ? deposits * random.unit()
                                         : random.decades(-6.0, 0.0);
        std::fill(given.begin(), given.end(), 0.0);
        std::fill(load.begin(), load.end(), 0.0);
        change = strata.cut(node, t, wear, load.data());
        ++done[5];
      }
      for (int k = 0; k < types; ++k) {
        const double net = given[k] - load[k] + rock[k] * change.rock;
        wanted[k] += net;
        count(k, net);
        scale += given[k] + load[k];
        worst.lowest = std::max(worst.lowest, -load[k]);
      }
      expected = movedSurface(thickness, change.dz + change.rock);
      worst.balance = std::max(worst.balance,
        std::fabs(strata.rockLost(node) - lostBefore - change.rock) /
        (scale + lostBefore));
      if (!wear && change.rock != 0.0) worst.lowest = 1.0;
    } else if (pick < 780) {
      const int l = 1 + random.below(strata.layers());
      const int k = random.below(types);
      const double taken =
        strata.remove(node, l, k, random.decades(-6.0, 0.0));
      wanted[k] -= taken;
      count(k, -taken);
      expected[l - 1] -= taken;
      ++done[6];
    } else if (pick < 860) {
      const int l = 1 + random.below(strata.layers());
      const int from = random.below(types);
      const int to = random.below(types);
      const double turned =
        strata.convert(node, l, from, to, random.decades(-6.0, 0.0));
      wanted[from] -= turned;
      wanted[to] += turned;
      count(from, -turned);
      count(to, turned);
      ++done[7];
    } else if (pick < 920) {
      factor.assign(strata.layers(), 1.0);
      std::vector<double> now(types);
      for (int l = 1; l <= strata.layers(); ++l) {
        double& f = factor[l - 1];
        f = random.below(10) == 0 ? 0.0 : random.between(0.5, 1.4);
        strata.volumes(node, l, layer.data());
        for (int k = 0; k < types; ++k) now[k] += layer[k] * f;
        expected[l - 1] *= f;
      }
      strata.stretch(node, factor.data());
      for (int k = 0; k < types; ++k) {
        count(k, now[k] - before[k]);
        scale += now[k];
      }
      wanted = now;
      ++done[8];
    } else if (pick < 990) {
      if (random.below(5) == 0) load[0] = random.between(0.0, 2.0);
      strata.layDown(node, load.data());
      for (int k = 0; k < types; ++k) {
        wanted[k] += load[k];
        count(k, load[k]);
        scale += load[k];
      }
      expected.back() += test::sum(load);
      ++done[9];
    } else {
      double total = 0.0;
      for (double& r : rockPart) total += (r = random.unit());
      for (double& r : rockPart) r /= total;
      if (!strata.setRock(node, rockPart.data(), error)) worst.lowest = 1.0;
      ++done[10];
    }

    after = test::column(strata, node);
    for (int k = 0; k < types; ++k) {
      worst.balance =
        std::max(worst.balance, std::fabs(after[k] - wanted[k]) / scale);
    }
    for (int l = 1; l <= strata.layers(); ++l) {
      const double error_l =
        std::fabs(strata.thickness(node, l) - expected[l - 1]);
      worst.layers = std::max(worst.layers, error_l / scale);
    }
    worst.balance = std::max(worst.balance,
      std::fabs(strata.deposits(node) - test::sum(wanted)) / scale);
    if (i % 200 == 0) checkArrays(strata, worst);
  }
  checkArrays(strata, worst);

  double closure = 0.0;
  const std::vector<double> totals = strata.totals();
  for (int k = 0; k < types; ++k) {
    closure = std::max(closure, std::fabs(totals[k] - start[k]) / moved[k]);
  }
  std::printf("%d types, %ld operations, %.3g m moved\n", types, operations,
              test::sum(moved));
  std::printf("layers %ld, columns moved %ld, exchange %ld, exchangeTo %ld, "
              "settle %ld, cut %ld,\nremove %ld, convert %ld, stretch %ld, "
              "layDown %ld, rock %ld\n", done[0], done[1], done[2], done[3],
              done[4], done[5], done[6], done[7], done[8], done[9], done[10]);
  test::check("volume of each type, part of the total moved", closure,
              1.0e-12);
  // Not asked for in this form, but stricter: a few hundred roundings
  test::check("one operation, part of what took part", worst.balance,
              1.0e-13);
  test::check("thickness of the layers, one operation", worst.layers,
              1.0e-13);
  test::check("active layer is min(L, deposits), part of L", worst.depth,
              1.0e-12);
  test::check("sum of the shares, part of L", worst.shares, 1.0e-12);
  test::check("most negative value", worst.lowest, 0.0);
  return test::finish();
}

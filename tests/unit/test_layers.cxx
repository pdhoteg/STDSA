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
    Layers and their shares of the active layer: settling, order of layers,
    changes inside a column, and moving of columns
\*---------------------------------------------------------------------------*/

#include <algorithm>
#include <limits>

#include "bed_check.h"

using stdsa::BedChange;
using stdsa::Strata;

namespace {

const double kInfinite = std::numeric_limits<double>::infinity();
const Strata::Limits kFree{kInfinite, kInfinite, false};

double difference(const std::vector<double>& a, const std::vector<double>& b) {
  double worst = 0.0;
  for (size_t i = 0; i < a.size(); ++i) {
    worst = std::max(worst, std::fabs(a[i] - b[i]));
  }
  return worst;
}

void settling() {
  const double L = 0.1;
  const std::vector<double> old = {0.7, 0.1, 0.2};   // fractions F
  const std::vector<double> g = {0.1, 0.6, 0.3};     // fractions that settle
  for (int parts : {1, 100}) {
    double worst = 0.0;
    for (double D : {1.0e-6, 0.001, 0.03, 0.0999, 0.1, 0.25, 1.0, 100.0}) {
      Strata s = test::makeStrata(1, 1, 3, 1, L);
      s.beginLayer();
      std::vector<double> volume(3), load(3), f(3), below(3);
      for (int k = 0; k < 3; ++k) {
        volume[k] = old[k];
        load[k] = g[k] * D / parts;
      }
      s.layDown(0, volume.data());  // 1 m
      for (int i = 0; i < parts; ++i) s.settle(0, load.data());
      s.surface(0, f.data());
      // The volumes below are the whole column less the active layer
      below = test::column(s, 0);
      for (int k = 0; k < 3; ++k) {
        const double exact = g[k] + (old[k] - g[k]) * std::exp(-D / L);
        worst = std::max(worst, std::fabs(f[k] - exact));
        const double down = g[k] * D - L * (exact - old[k]);
        const double wanted = old[k] * (1.0 - L) + down;
        worst = std::max(worst, std::fabs(below[k] - L * f[k] - wanted) /
                                  (1.0 + D));
      }
    }
    test::check("settling in " + std::to_string(parts) + " parts", worst,
                1.0e-13);
  }

  // The same volumes reach each old layer in 1 and in 100 parts
  Strata once = test::makeStrata(1, 1, 3, 1, L);
  for (int l = 0; l < 6; ++l) {
    once.beginLayer();
    const double v[3] = {0.03 * (l % 3 == 0), 0.03 * (l % 3 == 1),
                         0.03 * (l % 3 == 2)};
    once.layDown(0, v);
  }
  once.beginLayer();
  Strata often = once;
  const double all[3] = {0.01, 0.06, 0.05};
  const double part[3] = {0.0001, 0.0006, 0.0005};
  once.settle(0, all);
  for (int i = 0; i < 100; ++i) often.settle(0, part);
  double worst = 0.0;
  for (int l = 1; l <= once.layers(); ++l) {
    std::vector<double> a(3), b(3);
    once.volumes(0, l, a.data());
    often.volumes(0, l, b.data());
    worst = std::max(worst, difference(a, b));
  }
  test::check("settling over thin layers in 1 and in 100 parts", worst,
              1.0e-13);

  // A thin active layer is filled first, nothing goes below it
  Strata thin = test::makeStrata(1, 1, 3, 1, L);
  thin.beginLayer();
  const double first[3] = {0.02, 0.01, 0.0};
  const double second[3] = {0.0, 0.03, 0.04};
  thin.settle(0, first);
  thin.settle(0, second);
  test::State state(thin);
  test::check("settling on a thin active layer",
              difference(state.active(), {0.02, 0.04, 0.04}) +
              test::sum(state.volume(1)), 1.0e-16);
}

/// 120 layers of 0.05 m with changing composition
Strata thinLayers() {
  Strata s = test::makeStrata(1, 1, 2, 1, 0.1);
  for (int l = 0; l < 120; ++l) {
    s.beginLayer();
    const double f = 0.2 + 0.6 * ((l * 37) % 100) / 100.0;
    const double v[2] = {0.05 * f, 0.05 * (1.0 - f)};
    s.layDown(0, v);
  }
  return s;
}

void deepErosion() {
  // Once with the capacity that is found for a fall of 5 m, once with a
  // capacity so large that nearly all layers go
  for (int way = 0; way < 3; ++way) {
    Strata s = thinLayers();
    const auto before = test::column(s, 0);
    const double m[2] = {1.0, 0.7};
    double load[2] = {0.02, 0.01};
    BedChange change;
    if (way == 0) change = s.exchangeTo(0, load, -5.0, m, false);
    if (way == 1) change = s.exchange(0, load, 100.0, m, {1.0, 5.0, false});
    if (way == 2) change = s.exchange(0, load, 6.1, m, kFree);
    const auto after = test::column(s, 0);
    double balance = std::fabs(before[0] + 0.02 - after[0] - load[0]) +
                     std::fabs(before[1] + 0.01 - after[1] - load[1]);
    double order = 0.0;
    double left = 6.0 + change.dz;
    for (int l = 1; l <= 120; ++l) {
      const double wanted = std::max(0.0, std::min(0.05, left));
      order = std::max(order, std::fabs(s.thickness(0, l) - wanted));
      left -= wanted;
    }
    const std::string name = "erosion of " + std::to_string(-change.dz) + " m";
    test::check(name + ": volumes close, part of 6 m", balance / 6.0,
                1.0e-14);
    test::check(name + ": layers go from the top", order, 1.0e-13);
    if (way < 2) test::near(name + ": as asked", change.dz, -5.0, 0.0);
  }
}

void sharpBoundary() {
  const double L = 0.1;
  Strata s = test::makeStrata(1, 1, 2, 1, L);
  for (int l = 0; l < 10; ++l) {
    s.beginLayer();
    const double v[2] = {0.13, 0.07};
    s.layDown(0, v);
  }
  const double m[2] = {1.0, 0.3};
  double load[2] = {0.0, 0.0};
  double fall = 0.0;
  while (fall < 1.0) {
    std::fill(load, load + 2, 0.0);
    const double step = std::min(0.0101, 1.0 - fall);
    fall -= s.exchangeTo(0, load, -step, m, false).dz;
  }
  s.beginLayer();
  double in[2] = {0.03, 0.02};
  const double stop[2] = {1.0e-9, 1.0e-9};
  const BedChange rise = s.exchange(0, in, 0.0, stop, kFree);
  double error = std::fabs(rise.dz - 0.05);
  error = std::max(error, std::fabs(s.thickness(0, 11) - 0.05));
  for (int l = 1; l <= 10; ++l) {
    const double wanted = l <= 5 ? 0.2 : 0.0;
    error = std::max(error, std::fabs(s.thickness(0, l) - wanted));
  }
  test::check("old layers keep their boundary 0.05 m below the surface",
              error, 1.0e-14);
  test::State state(s);
  test::check("the active layer lies half in the old layer",
              std::fabs(state.share(5)[0] - 0.05) +
              std::fabs(state.share(11)[0] - 0.05), 1.0e-15);
}

void coarseCover() {
  Strata s = test::makeStrata(1, 1, 2, 1, 0.1);
  s.beginLayer();
  const double v[2] = {2.0, 8.0};
  s.layDown(0, v);
  const double m[2] = {0.01, 1.0};
  for (int i = 0; i < 50; ++i) {
    double load[2] = {0.0, 0.0};
    s.exchange(0, load, 0.02, m, kFree);
  }
  test::State before(s);
  double f[2], g[2];
  s.surface(0, f);
  for (int l = 0; l < 100; ++l) {
    s.beginLayer();
    double none[2] = {0.0, 0.0};
    s.exchange(0, none, 0.0, m, kFree);  // a flow that does nothing
    s.settle(0, none);
  }
  s.surface(0, g);
  test::State after(s);
  double added = 0.0;
  for (int l = 2; l <= 101; ++l) {
    added += test::sum(after.volume(l)) + test::sum(after.share(l));
  }
  after.arrays.resize(before.arrays.size());
  // Exact: balance 0.2 / 0.208 = 0.962, reached to a part 1 - exp(-2.08)
  test::check("coarse cover is there", f[0] > 0.8);
  test::check("coarse cover: same bytes after 100 empty layers",
              after == before && added == 0.0 && f[0] == g[0] &&
              f[1] == g[1]);
}

/// L = 1 m, two types, three layers. All numbers can be followed by hand.
/// Layer 1: 2 m of type 0 below the active layer, share 0.25.
/// Layer 2: share 0.5. Layer 3: share 0.25. Active layer: 0.4 and 0.6.
Strata byHand() {
  Strata s = test::makeStrata(1, 1, 2, 1, 1.0);
  for (int l = 0; l < 3; ++l) s.beginLayer();
  test::State state(s);
  state.active() = {0.4, 0.6};
  state.volume(1) = {2.0, 0.0};
  state.share(1) = {0.25};
  state.share(2) = {0.5};
  state.share(3) = {0.25};
  std::string error;
  test::check("column for the calculation by hand", state.putInto(s, error));
  return s;
}

void compare(const std::string& name, const Strata& s,
             const std::vector<double>& active,
             const std::vector<double>& below1,
             const std::vector<double>& shares) {
  test::State state(s);
  double worst = difference(state.active(), active);
  worst = std::max(worst, difference(state.volume(1), below1));
  for (int l = 1; l <= 3; ++l) {
    worst = std::max(worst, std::fabs(state.share(l)[0] - shares[l - 1]));
  }
  worst = std::max(worst, test::sum(state.volume(2)));
  worst = std::max(worst, test::sum(state.volume(3)));
  test::check(name, worst, 1.0e-15);
}

void handCalculations() {
  {
    Strata s = byHand();
    double load[2] = {1.0, 0.0};  // what is there stays
    const BedChange c = s.cut(0, 0.5, false, load);
    compare("cut inside the active layer", s, {0.7, 0.3}, {1.5, 0.0},
            {0.75, 0.25, 0.0});
    test::check("cut inside the active layer: load",
                std::fabs(load[0] - 1.2) + std::fabs(load[1] - 0.3) +
                std::fabs(c.dz + 0.5) + c.rock, 1.0e-15);
  }
  {
    Strata s = byHand();
    double load[2] = {0.0, 0.0};
    s.cut(0, 1.5, false, load);
    compare("cut below the active layer", s, {1.0, 0.0}, {0.5, 0.0},
            {1.0, 0.0, 0.0});
    test::check("cut below the active layer: load",
                std::fabs(load[0] - 0.9) + std::fabs(load[1] - 0.6), 1.0e-15);
  }
  {
    Strata s = byHand();
    std::string error;
    const double b[2] = {0.25, 0.75};
    s.setRock(0, b, error);
    double load[2] = {0.0, 0.0};
    const BedChange c = s.cut(0, 4.0, true, load);
    compare("cut into the rock", s, {0.0, 0.0}, {0.0, 0.0}, {0.0, 0.0, 0.0});
    test::check("cut into the rock: load",
                std::fabs(load[0] - 2.65) + std::fabs(load[1] - 1.35) +
                std::fabs(c.dz + 4.0) + std::fabs(c.rock - 1.0) +
                std::fabs(s.rockLost(0) - 1.0), 1.0e-15);
    Strata t = byHand();
    load[0] = load[1] = 0.0;
    const BedChange d = t.cut(0, 4.0, false, load);
    test::check("cut down to protected rock",
                std::fabs(load[0] - 2.4) + std::fabs(load[1] - 0.6) +
                std::fabs(d.dz + 3.0) + d.rock, 1.0e-15);
  }
  {
    // Layer 1 holds 2 + 0.25 * 0.4 = 2.1 of type 0. Of the 1 taken, 0.1/2.1
    // comes from the share and is replaced from below: 2 - 1 = 1 is left.
    Strata s = byHand();
    test::near("remove: amount", s.remove(0, 1, 0, 1.0), 1.0, 0.0);
    compare("remove from below and from the share", s, {0.4, 0.6},
            {1.0, 0.0}, {0.25, 0.5, 0.25});
    // All 0.5 * 0.6 = 0.3 of type 1 in layer 2
    Strata t = byHand();
    test::near("remove: no more than there is", t.remove(0, 2, 1, 9.0), 0.3,
               1.0e-15);
    compare("remove from a layer with a share", t, {0.7, 0.3}, {1.7, 0.0},
            {0.55, 0.2, 0.25});
    test::near("remove: nothing there", t.remove(0, 1, 1, 0.0), 0.0, 0.0);
  }
  {
    Strata s = byHand();
    s.convert(0, 1, 0, 1, 1.05);  // half of the 2.1
    compare("convert below and in the share", s, {0.35, 0.65}, {1.0, 1.0},
            {0.25, 0.5, 0.25});
    Strata t = byHand();
    test::near("convert: amount", t.convert(0, 3, 0, 1, 7.0), 0.1, 1.0e-16);
    compare("convert in a layer with a share", t, {0.3, 0.7}, {2.0, 0.0},
            {0.25, 0.5, 0.25});
  }
  {
    // The new shares 0.5 and 0.5 fill the active layer. The 0.125 of layer
    // 1 go below it with the fractions 0.4 and 0.6.
    Strata s = byHand();
    const double f[3] = {0.5, 1.0, 2.0};
    s.stretch(0, f);
    compare("stretch: active layer grows above L", s, {0.4, 0.6},
            {1.05, 0.075}, {0.0, 0.5, 0.5});
    Strata t = byHand();
    const double g[3] = {2.0, 0.0, 2.0};
    t.stretch(0, g);
    compare("stretch with 0 and 2", t, {0.4, 0.6}, {4.0, 0.0},
            {0.5, 0.0, 0.5});
    Strata u = byHand();
    const double h[3] = {1.0, 0.0, 0.0};
    u.stretch(0, h);
    compare("stretch: refilled from below", u, {0.85, 0.15}, {1.25, 0.0},
            {1.0, 0.0, 0.0});
    Strata v = byHand();
    const double none[3] = {0.0, 0.0, 0.0};
    v.stretch(0, none);
    compare("stretch: all layers with 0", v, {0.0, 0.0}, {0.0, 0.0},
            {0.0, 0.0, 0.0});
  }
}

/// Every layer in turn, in a column where the active layer has a share in
/// three of the eight layers
void everyLayer() {
  const auto build = []() {
    Strata s = test::makeStrata(1, 1, 3, 1, 0.1);
    for (int l = 0; l < 8; ++l) {
      s.beginLayer();
      const double v[3] = {0.01 * (l + 1), 0.02, 0.005 * (8 - l)};
      if (l != 5) s.layDown(0, v);  // one layer is empty
      if (l == 6) {                 // the newest layers are thin
        double load[3] = {0.0, 0.0, 0.0};
        s.cut(0, 0.09, false, load);
      }
    }
    double load[3] = {0.0, 0.0, 0.0};
    s.cut(0, 0.05, false, load);
    return s;
  };
  double worst = 0.0;
  int withShare = 0;
  for (int l = 1; l <= 8; ++l) {
    {
      Strata s = build();
      test::State state(s);
      if (state.share(l)[0] > 0.0) ++withShare;
    }
    for (int k = 0; k < 3; ++k) {
      for (double amount : {0.004, 5.0}) {
        for (int kind = 0; kind < 3; ++kind) {
          Strata s = build();
          const auto column = test::column(s, 0);
          std::vector<double> thickness(9), layer(3);
          for (int i = 1; i <= 8; ++i) thickness[i] = s.thickness(0, i);
          s.volumes(0, l, layer.data());
          std::vector<double> wanted = column;
          const double done = std::min(amount, layer[k]);
          double returned = done;
          if (kind == 0) {
            returned = s.remove(0, l, k, amount);
            wanted[k] -= done;
            thickness[l] -= done;
          } else if (kind == 1) {
            returned = s.convert(0, l, k, (k + 1) % 3, amount);
            wanted[k] -= done;
            wanted[(k + 1) % 3] += done;
          } else {
            const double f = amount > 1.0 ? 0.0 : 2.0;
            std::vector<double> factor(8, 1.0);
            factor[l - 1] = f;
            for (int i = 0; i < 3; ++i) wanted[i] += layer[i] * (f - 1.0);
            thickness[l] *= f;
            s.stretch(0, factor.data());
          }
          worst = std::max(worst, std::fabs(returned - done));
          worst = std::max(worst, difference(test::column(s, 0), wanted));
          for (int i = 1; i <= 8; ++i) {
            worst = std::max(worst,
                             std::fabs(s.thickness(0, i) - thickness[i]));
          }
          test::State state(s);
          const double H = test::sum(state.active());
          worst = std::max(worst,
                           std::fabs(H - std::min(0.1, test::sum(wanted))));
        }
      }
    }
  }
  test::check("layers with a share in the test column", withShare > 1 &&
              withShare < 7);
  test::check("remove, convert, stretch on every layer", worst, 1.0e-15);
}

void moving() {
  const int nx = 7;
  const int ny = 5;
  Strata s = test::makeStrata(nx, ny, 2, 2, 0.1);
  test::Random random(9);
  std::string error;
  for (int l = 0; l < 12; ++l) {
    s.beginLayer();
    for (long i = 0; i < nx * ny; ++i) {
      double v[4], m[4], b[4];
      for (int k = 0; k < 4; ++k) {
        v[k] = random.below(3) ? random.decades(-3.0, -1.0) : 0.0;
        m[k] = random.decades(-1.0, 1.0);
        b[k] = 0.1 * (1 + (k + i) % 4);  // 0.1 to 0.4, the sum is 1
      }
      if (l == 0) s.setRock(i, b, error);
      s.exchange(i, v, random.decades(-3.0, -1.0), m,
                 {kInfinite, kInfinite, true});
    }
  }
  std::vector<std::vector<int>> maps(3, std::vector<int>(nx * ny));
  for (int i = 0; i < nx * ny; ++i) {
    maps[0][i] = i % nx > 0 ? i - 1 : i;     // shift; the first one doubled
    maps[1][i] = nx * ny - 1 - i;            // turned around
    maps[2][i] = (i / 4) * 4;                // many used often, many lost
  }
  bool same = true;
  for (const auto& map : maps) {
    Strata moved = s;
    test::State wanted(s);
    const test::State old(s);
    for (size_t a = 0; a < old.arrays.size(); ++a) {
      const int n = static_cast<int>(old.arrays[a].size()) / (nx * ny);
      for (int i = 0; i < nx * ny; ++i) {
        for (int k = 0; k < n; ++k) {
          wanted.arrays[a][i * n + k] = old.arrays[a][map[i] * n + k];
        }
      }
    }
    moved.moveColumns(map);
    same = same && test::State(moved) == wanted;
    // The next operations on a moved column act as on the old one
    for (int i = 0; i < nx * ny; ++i) {
      Strata one = s;
      double a[4] = {0.01, 0.0, 0.02, 0.0};
      double b[4] = {0.01, 0.0, 0.02, 0.0};
      const double m[4] = {1.0, 1.0, 0.2, 0.2};
      const auto x = moved.exchange(i, a, 0.3, m, kFree);
      const auto y = one.exchange(map[i], b, 0.3, m, kFree);
      same = same && x.dz == y.dz && std::equal(a, a + 4, b);
    }
  }
  test::check("moveColumns equals a copy column by column", same);
}

/// The sum of the sources against the class without sources
void sources() {
  double worst = 0.0;
  // 12 sources give 36 types, more than fit into the arrays on the stack
  for (int parts : {1, 2, 5, 12}) {
    Strata whole = test::makeStrata(1, 1, 3, 1, 0.1);
    Strata split = test::makeStrata(1, 1, 3, parts, 0.1);
    test::Random random(17);
    const int n = 3 * parts;
    std::vector<double> weight(n), many(n), manyMobility(n), v(3), m(3);
    const auto spread = [&]() {
      // Other parts from each source in every operation
      for (int c = 0; c < 3; ++c) {
        double total = 0.0;
        for (int g = 0; g < parts; ++g) {
          total += (weight[c * parts + g] = random.unit());
        }
        for (int g = 0; g < parts; ++g) {
          many[c * parts + g] = v[c] * weight[c * parts + g] / total;
          manyMobility[c * parts + g] = m[c];
        }
      }
    };
    const auto classes = [&](const std::vector<double>& a) {
      std::vector<double> total(3);
      for (int i = 0; i < n; ++i) total[i / parts] += a[i];
      return total;
    };
    for (int i = 0; i < 2000; ++i) {
      if (i % 40 == 0) {
        whole.beginLayer();
        split.beginLayer();
      }
      for (int c = 0; c < 3; ++c) {
        v[c] = random.decades(-4.0, -1.0);
        m[c] = random.decades(-1.0, 1.0);
      }
      spread();
      const int kind = random.below(4);
      const double amount = random.decades(-4.0, -1.0);
      BedChange a{0.0, 0.0};
      BedChange b{0.0, 0.0};
      const Strata::Limits limits{0.05, 0.2, true};
      if (kind == 0) {
        a = whole.exchange(0, v.data(), amount, m.data(), limits);
        b = split.exchange(0, many.data(), amount, manyMobility.data(),
                           limits);
      } else if (kind == 1) {
        a = whole.exchangeTo(0, v.data(), -amount, m.data(), true);
        b = split.exchangeTo(0, many.data(), -amount, manyMobility.data(),
                             true);
      } else if (kind == 2) {
        a.dz = whole.settle(0, v.data());
        b.dz = split.settle(0, many.data());
      } else {
        a = whole.cut(0, 2.0 * amount, true, v.data());
        b = split.cut(0, 2.0 * amount, true, many.data());
      }
      worst = std::max(worst, std::fabs(a.dz - b.dz));
      worst = std::max(worst, std::fabs(a.rock - b.rock));
      worst = std::max(worst, difference(v, classes(many)));
    }
    for (int l = 1; l <= whole.layers(); ++l) {
      whole.volumes(0, l, v.data());
      split.volumes(0, l, many.data());
      worst = std::max(worst, difference(v, classes(many)));
    }
  }
  test::check("sum of 1, 2, 5 or 12 sources equals the class", worst, 1.0e-13);
}

} // namespace

int main() {
  settling();
  deepErosion();
  sharpBoundary();
  coarseCover();
  handCalculations();
  everyLayer();
  moving();
  sources();
  return test::finish();
}

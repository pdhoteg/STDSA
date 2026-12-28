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
    A long fixed sequence of operations on a grid, the same for every
    compiler and any number of threads
\*---------------------------------------------------------------------------*/

#pragma once

#include <limits>
#include <thread>

#include "bed_check.h"

namespace test {

/// Operations on one node. They depend on the node and the round only.
inline void work(stdsa::Strata& s, long node, int round, int operations) {
  const int n = s.types();
  Random random(1000003ULL * static_cast<unsigned>(round) + node);  // a prime
  std::vector<double> load(n), m(n), factor(s.layers());
  const double infinite = std::numeric_limits<double>::infinity();
  for (int i = 0; i < operations; ++i) {
    for (int k = 0; k < n; ++k) {
      load[k] = random.below(3) == 0 ? 0.0 : random.between(0.0, 0.02);
      m[k] = random.below(15) == 0 ? 0.0 : random.between(0.05, 3.0);
    }
    const int layer = 1 + random.below(s.layers());
    const bool rock = random.below(2) == 0;
    switch (random.below(10)) {
      case 0: s.settle(node, load.data()); break;
      case 1: s.cut(node, random.between(0.0, 0.2), rock, load.data()); break;
      case 2: s.remove(node, layer, random.below(n), 0.01); break;
      case 3:
        s.convert(node, layer, random.below(n), random.below(n), 0.01);
        break;
      case 4:
        for (double& f : factor) f = random.between(0.9, 1.1);
        s.stretch(node, factor.data());
        break;
      case 5: s.layDown(node, load.data()); break;
      case 6:
        s.exchangeTo(node, load.data(), random.between(-0.05, 0.05),
                     m.data(), rock);
        break;
      case 7:
        s.exchange(node, load.data(), random.between(0.0, 0.2), m.data(),
                   {0.01, 0.02, rock});
        break;
      default:
        s.exchange(node, load.data(), random.between(0.0, 0.05), m.data(),
                   {infinite, infinite, rock});
    }
  }
}

inline stdsa::Strata runSequence(int threads) {
  const int nx = 24;
  const int ny = 15;
  stdsa::Strata s = makeStrata(nx, ny, 2, 2, 0.1);
  for (int round = 0; round < 30; ++round) {
    s.beginLayer();
    std::vector<std::thread> team;
    for (int t = 0; t < threads; ++t) {
      // Neighbouring nodes belong to different threads, the hardest case
      team.emplace_back([&s, t, threads, round]() {
        for (long node = t; node < nx * ny; node += threads) {
          work(s, node, round, 60);
        }
      });
    }
    for (std::thread& member : team) member.join();
    if (round % 10 == 9) {
      std::vector<int> source(nx * ny);
      for (int i = 0; i < nx * ny; ++i) source[i] = i % nx > 0 ? i - 1 : i;
      s.moveColumns(source);
    }
  }
  return s;
}

} // namespace test

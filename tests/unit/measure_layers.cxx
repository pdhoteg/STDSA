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
    Time and memory of the sediment columns, first three rows of section 8

    Usage: measure exchange | begin | memory
\*---------------------------------------------------------------------------*/

#include <sys/resource.h>

#include <algorithm>
#include <chrono>
#include <cstdio>
#include <limits>
#include <string>
#include <vector>

#include "core/strata.h"

using stdsa::Strata;

namespace {

using Clock = std::chrono::steady_clock;

double seconds(Clock::time_point start) {
  return std::chrono::duration<double>(Clock::now() - start).count();
}

/// Largest memory of this process so far, in bytes
double memory() {
  rusage usage;
  getrusage(RUSAGE_SELF, &usage);
#ifdef __APPLE__
  return static_cast<double>(usage.ru_maxrss);
#else
  return 1024.0 * static_cast<double>(usage.ru_maxrss);  // given in KiB
#endif
}

Strata make(int nx, int ny) {
  Strata s;
  std::string error;
  if (!Strata::make(nx, ny, 3, 1, 0.1, s, error)) std::puts(error.c_str());
  return s;
}

/// Exchange with 3 types where the active layer stays in one layer
void exchange(int nx, int ny, double capacity, int empty,
              const char* name) {
  Strata s = make(nx, ny);
  const long nodes = static_cast<long>(nx) * ny;
  const double base[3] = {300.0, 300.0, 400.0};  // m, enough for all calls
  s.beginLayer();
  for (long i = 0; i < nodes; ++i) s.layDown(i, base);
  for (int l = 0; l < empty; ++l) s.beginLayer();
  const double m[3] = {2.0, 1.0, 0.3};
  const double infinite = std::numeric_limits<double>::infinity();
  const Strata::Limits limits{infinite, infinite, true};
  const long calls = 40000000;  // about 2 seconds
  const long rounds = std::max(1L, calls / nodes);
  double load[3] = {0.0, 0.0, 0.0};
  double height = 0.0;
  const Clock::time_point start = Clock::now();
  for (long r = 0; r < rounds; ++r) {
    for (long i = 0; i < nodes; ++i) {
      // The load changes a little from call to call, as in a river
      const double in = 0.001 * static_cast<double>(1 + (i + r) % 4);
      load[0] = in; load[1] = in; load[2] = in;
      height += s.exchange(i, load, capacity, m, limits).dz;
    }
  }
  const double time = seconds(start);
  std::printf("exchange, %s, %d x %d nodes: %.4f us per call "
              "(mean change %.2g m)\n", name, nx, ny,
              1.0e6 * time / static_cast<double>(rounds * nodes),
              height / static_cast<double>(rounds * nodes));
}

void begin() {
  Strata s = make(400, 400);
  const double v[3] = {0.01, 0.01, 0.01};
  for (int block = 0; block < 4; ++block) {
    double time = 0.0;
    double worst = 0.0;
    for (int l = 0; l < 50; ++l) {
      const Clock::time_point start = Clock::now();
      s.beginLayer();
      const double one = seconds(start);
      time += one;
      worst = std::max(worst, one);
      for (long i = 0; i < 160000; ++i) s.layDown(i, v);
    }
    std::printf("beginLayer, layers %3d to %3d: mean %.2f us, largest %.2f "
                "us\n", 50 * block + 1, 50 * block + 50, 1.0e6 * time / 50.0,
                1.0e6 * worst);
  }
}

void storage() {
  const double before = memory();
  Strata s = make(400, 400);
  const double v[3] = {0.05, 0.05, 0.05};
  for (int l = 0; l < 200; ++l) {
    s.beginLayer();
    // All arrays are written: each layer is thicker than the active layer
    for (long i = 0; i < 160000; ++i) s.layDown(i, v);
  }
  size_t arrays = 0;
  s.visit([&](const void*, size_t size) { arrays += size; });
  const double used = memory() - before;
  // Bytes of a number, nodes, layers, types and shares
  const double bare = 8.0 * 160000.0 * 200.0 * 4.0;
  std::printf("400 x 400 nodes, 200 layers, 3 types: %.4f GB resident, "
              "%.4f GB in arrays, %.2f %% above 8 nodes layers (types + 1)\n",
              used / 1.0e9, static_cast<double>(arrays) / 1.0e9,
              100.0 * (used / bare - 1.0));
}

} // namespace

int main(int argc, char** argv) {
  const std::string what = argc > 1 ? argv[1] : "";
  if (what == "exchange") {
    // The load is 0.0075 m per call on average. The two capacities let the
    // bed rise and sink. The last two rows show the cost of empty layers.
    exchange(30, 30, 0.004, 0, "bed rises");
    exchange(30, 30, 0.012, 0, "bed sinks");
    exchange(400, 400, 0.004, 0, "bed rises");
    exchange(400, 400, 0.012, 0, "bed sinks");
    exchange(30, 30, 0.004, 1000, "bed rises, 1000 empty layers");
    exchange(30, 30, 0.012, 1000, "bed sinks, 1000 empty layers");
  } else if (what == "begin") {
    begin();
  } else if (what == "memory") {
    storage();
  } else {
    std::puts("Usage: measure exchange | begin | memory");
    return 2;
  }
  return 0;
}

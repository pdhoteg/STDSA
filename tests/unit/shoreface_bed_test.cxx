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
    The balanced shoreface on the start beds of six examples (bare rock,
    islands, ponds and cliffs; tests/unit/shoreface_beds.h), one case each:

      bed_05, bed_07, bed_20, bed_22, bed_57, bed_49
                one step of 2 ka: it finishes, no solve fails on a singular
                pivot, each class closes within 1e-12 of the volume moved,
                and the commit does what was solved. The heights are
                compared with a finer run, stored in tests/data/fine_*.txt:
                its limits were 0.01 m of height and 0.005 of a share, 10
                and 20 times finer than those of the program. Every measure
                of the difference is printed; its mean must be within 5 %
                of the mean bed change
      bed_sources
                bed 22 with two sources per class: each type closes, and
                the heights are those of one source
      bed_layers
                bed 22 with 50 empty layers below: the same heights, bit by
                bit, and no more than twice the time
      bed_threads
                bed 57 on 1 and 18 threads gives the same bytes; the hash
                is printed to compare compilers
\*---------------------------------------------------------------------------*/

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <fstream>
#include <string>
#include <vector>

#ifdef _OPENMP
#include <omp.h>
#endif

#include "shoreface_beds.h"
#include "wave_test_support.h"

using namespace stdsa;
using namespace stdsa::test;

namespace {

// The step of the examples, ka
const double kStep = 2.0;

// Part of the volume moved within which a class closes
const double kClosure = 1.0e-12;

// Largest difference of the commit from the solve, m: ten times the Newton
// change, as several faces add up at a node
const double kCommit = 1.0e-5;

// Largest difference of the heights with two sources per class from those
// with one, m. The solver accepts a balance open by 1e-7 m, and two sources
// round their sums otherwise, so each solve may stop at a slightly other
// point and the increments add that up. A hundredth of the height limit of
// the solver (0.1 m), far below what its increments may be wrong by
const double kSources = 1.0e-3;

// Mean difference from the finer run as a part of the mean bed change: the
// 5 % of the reference test, there for the largest
const double kMeanPart = 0.05;

// A node counts as changed above this, m: a hundredth of the height limit
const double kChanged = 1.0e-3;

const RealBed& bedOf(const std::string& name) {
  for (const RealBed& b : kRealBeds)
    if (name == b.name) return b;
  return kRealBeds[0];
}

int oneStep(const std::string& name) {
  Checks check;
  RealRun run;
  std::string error;
#ifdef _OPENMP
  omp_set_num_threads(1);  // the cases run side by side
#endif
  if (!check(run.make(bedOf(name), STDSA_TEST_DATA, error), error)) return 1;
  const Grid start = run.top;
  if (!check(run.step(kStep, 1.0, error), error)) return 1;
  const ShorefaceReport& r = run.report;
  std::printf("bed %s: %.1f s, %d increments, %d rejected, %ld Newton; "
              "failed solves: %d pivot, %d Newton, %d linear\n",
              name.c_str(), run.seconds, r.increments, r.rejected, r.newton,
              r.failed_pivot, r.failed_newton, r.failed_linear);
  check(r.failed_pivot == 0, "no solve fails on a singular pivot");

  double moved = 0.0;  // m, summed over the nodes; the report has m³
  const double cellArea = 100.0 * 100.0;  // m², cells of the files
  for (double m : r.moved) moved += m / cellArea;
  const double open = run.unbalanced();
  std::printf("volume closes to %.2e of %.4e m moved; commit against solve "
              "%.1e m\n", open / moved, moved, r.mismatch);
  check(open <= kClosure * moved, "each class closes within 1e-12");
  check(r.mismatch <= kCommit, "the commit does what was solved");
  double above = -HUGE_VAL;
  for (arma::uword i = 0; i < start.n_elem; ++i)
    if (start[i] < 0.0) above = std::max(above, run.top[i]);
  check(above <= kCommit, "no wet node rises above the sea");

  std::ifstream in(std::string(STDSA_TEST_DATA) + "/fine_" + name + ".txt");
  std::vector<double> apart;
  double change = 0.0, mostChange = 0.0, sum = 0.0;
  long changed = 0;
  for (arma::uword i = 0; i < start.n_elem; ++i) {
    double z;
    if (!check(static_cast<bool>(in >> z), "the finer run can be read"))
      return 1;
    apart.push_back(std::fabs(run.top[i] - z));
    const double c = std::fabs(z - start[i]);
    if (c <= kChanged) continue;
    ++changed;
    change += c;
    mostChange = std::max(mostChange, c);
    sum += apart.back();
  }
  const double mean = sum / changed;
  std::sort(apart.begin(), apart.end());
  const std::size_t n = apart.size();
  std::printf("against the finer run: mean %.4f m of %.3f m (%.1f "
              "%%), 99 %% of the nodes within %.3f m, largest %.3f m of %.2f "
              "m\n", mean, change / changed, 100.0 * mean * changed / change,
              apart[n - 1 - n / 100], apart.back(), mostChange);
  check(mean <= kMeanPart * change / changed,
        "mean difference within 5 % of the mean bed change");
  return check.result();
}

int bedSources() {
  Checks check;
  RealRun one, two;
  std::string error;
#ifdef _OPENMP
  omp_set_num_threads(1);
#endif
  if (!check(one.make(bedOf("22"), STDSA_TEST_DATA, error) &&
                 two.make(bedOf("22"), STDSA_TEST_DATA, error, 2) &&
                 one.step(kStep, 1.0, error) && two.step(kStep, 1.0, error),
             error))
    return 1;
  double moved = 0.0, apart = 0.0;
  for (double m : two.report.moved) moved += m / (100.0 * 100.0);  // m³ to m
  for (arma::uword i = 0; i < one.top.n_elem; ++i)
    apart = std::max(apart, std::fabs(one.top[i] - two.top[i]));
  std::printf("two sources: closes to %.2e of %.4e m moved; commit against "
              "solve %.1e m; heights %.1e m from one source\n",
              two.unbalanced() / moved, moved, two.report.mismatch, apart);
  check(two.unbalanced() <= kClosure * moved, "each type closes");
  check(two.report.mismatch <= kCommit, "the commit does what was solved");
  check(apart <= kSources, "the heights do not depend on the sources");
  return check.result();
}

int bedLayers() {
  Checks check;
  RealRun one, two;
  std::string error;
#ifdef _OPENMP
  omp_set_num_threads(1);
#endif
  if (!check(one.make(bedOf("22"), STDSA_TEST_DATA, error) &&
                 two.make(bedOf("22"), STDSA_TEST_DATA, error),
             error))
    return 1;
  for (int layer = 0; layer < 50; ++layer) two.strata.beginLayer();
  if (!check(one.step(kStep, 1.0, error) && two.step(kStep, 1.0, error),
             error))
    return 1;
  std::printf("50 empty layers: %.2f s, without them %.2f s\n", two.seconds,
              one.seconds);
  check(std::equal(one.top.begin(), one.top.end(), two.top.begin()),
        "empty layers do not change the heights");
  check(two.seconds <= 2.0 * one.seconds, "empty layers cost little");
  return check.result();
}

int bedThreads() {
  Checks check;
  std::vector<unsigned char> first;
  for (int count : {1, 18}) {
#ifdef _OPENMP
    omp_set_num_threads(count);
#endif
    RealRun run;
    std::string error;
    if (!check(run.make(bedOf("57"), STDSA_TEST_DATA, error) &&
                   run.step(kStep, 1.0, error),
               error))
      return 1;
    std::vector<unsigned char> b;
    const auto add = [&](const void* data, std::size_t size) {
      const unsigned char* p = static_cast<const unsigned char*>(data);
      b.insert(b.end(), p, p + size);
    };
    add(run.top.memptr(), run.top.n_elem * sizeof(double));
    run.strata.visit(add);
    unsigned long long hash = 14695981039346656037ULL;  // FNV-1a, 64 bits
    for (unsigned char c : b) hash = (hash ^ c) * 1099511628211ULL;
    std::printf("%2d threads: %016llx (%.2f s)\n", count, hash, run.seconds);
    if (first.empty()) first = b;
    else check(b == first, "the same bytes on 18 threads");
  }
  return check.result();
}

}  // namespace

int main(int argc, char** argv) {
  const std::string name = argc > 1 ? argv[1] : "";
  if (name == "bed_threads") return bedThreads();
  if (name == "bed_sources") return bedSources();
  if (name == "bed_layers") return bedLayers();
  for (const RealBed& b : kRealBeds)
    if (name == std::string("bed_") + b.name) return oneStep(b.name);
  std::printf("unknown case '%s'\n", name.c_str());
  return 2;
}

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
    Tests of the diffusion solver

    Usage: test_bed_diffusion <case> [part]. The cases are cosine, step,
    shelf (part: still or falling), volume (part: 0 to 3, a hundred random
    grids each), extremes, passive, sorting, rock, timespace, bound, carried,
    guess and threads (part: the largest number of threads, 18 if missing).
    Expected values come from the equations: the decay of an eigenvector of
    the discrete operator, the erfc solution of a step, the budget of each
    type, the maximum principle and the fractions that cannot change.
\*---------------------------------------------------------------------------*/

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <functional>
#include <string>
#include <vector>

#ifdef _OPENMP
#include <omp.h>
#endif

#include "core/bed_diffusion.h"
#include "processes/slope_dispersion.h"
#include "diffusion_test_support.h"

using namespace stdsa;
using test::Checks;
using test::num;

namespace {

const double kPi = 3.14159265358979323846;

/// The same diffusivities for every node
DiffusivityAt constantDiffusivity(const std::vector<double>& d) {
  return [d](double, const Grid& top, double* out) {
    const std::size_t k = d.size();
    for (std::size_t i = 0; i < top.n_elem; ++i) {
      for (std::size_t c = 0; c < k; ++c) out[i * k + c] = d[c];
    }
  };
}

/// Layers on rock: `fill(node, volumes)` gives the deposit of each layer
bool makeLayers(int nx, int ny, int classes, double depth, int layers,
                const std::function<void(long, int, double*)>& fill,
                Strata& strata) {
  std::string error;
  if (!Strata::make(nx, ny, classes, 1, depth, strata, error)) {
    std::printf("%s\n", error.c_str());
    return false;
  }
  std::vector<double> v(classes);
  for (int l = 0; l < layers; ++l) {
    strata.beginLayer();
    for (long i = 0; i < static_cast<long>(nx) * ny; ++i) {
      std::fill(v.begin(), v.end(), 0.0);
      fill(i, l, v.data());
      strata.layDown(i, v.data());
    }
  }
  strata.beginLayer();  // receives the new deposits
  return true;
}

/// Runs diffuse and checks that it succeeds
bool run(Checks& check, const std::string& name, Grid& top, Strata& strata,
         double begin, double end, const DiffusivityAt& d, double cellside,
         double tolerance, DiffusionReport& report) {
  DiffusionSettings settings;
  settings.cellside = cellside;
  settings.height_tolerance = tolerance;
  std::string error;
  const bool ok =
    diffuse(top, strata, begin, end, d, settings, report, error);
  check(ok, name + ": diffuse fails: " + error);
  return ok;
}

// Cosine -------------------------------------------------------------------

/// The cosine case; returns the final heights and layers
void cosineRun(int calls, Grid& top, Strata& strata, int& increments) {
  const int n = 40;           // cells per side
  const double dx = 500.0;    // m
  const double kappa = kPi / 10000.0;  // 1 / m
  makeLayers(n, n, 1, 1.0, 1,
             [](long, int, double* v) { v[0] = 10.0; }, strata);
  top.set_size(n, n);
  for (int iy = 0; iy < n; ++iy) {
    for (int ix = 0; ix < n; ++ix) {
      top(ix, iy) = std::cos(kappa * (ix + 0.5) * dx) *
                    std::cos(kappa * (iy + 0.5) * dx);
    }
  }
  Checks quiet;
  increments = 0;
  for (int c = 0; c < calls; ++c) {
    DiffusionReport report;
    run(quiet, "cosine", top, strata, 100.0 * c / calls,
        100.0 * (c + 1) / calls, constantDiffusivity({1.0e5}), dx, 0.01,
        report);
    increments += report.increments;
  }
}

int testCosine() {
  Checks check;
  const int n = 40;
  const double dx = 500.0, d = 1.0e5, t = 100.0;
  const double kappa = kPi / 10000.0;
  const double s = std::sin(kappa * dx / 2.0);
  const double lambda = d * (4.0 * s * s + 4.0 * s * s) / (dx * dx);
  const double expected = std::exp(-lambda * t);
  for (int calls : {1, 7, 50}) {
    // The budget of the layers that cosineRun lays down
    Strata strata;
    Grid top;
    int increments = 0;
    makeLayers(n, n, 1, 1.0, 1,
               [](long, int, double* v) { v[0] = 10.0; }, strata);
    const std::vector<double> before = test::budget(strata);
    const std::vector<double> lost0 = test::rockLost(strata);
    Strata layers;
    cosineRun(calls, top, layers, increments);
    Grid start(n, n);
    double num2 = 0.0, den = 0.0, worst = 0.0;
    for (int iy = 0; iy < n; ++iy) {
      for (int ix = 0; ix < n; ++ix) {
        const double phi = std::cos(kappa * (ix + 0.5) * dx) *
                           std::cos(kappa * (iy + 0.5) * dx);
        start(ix, iy) = phi;
        num2 += top(ix, iy) * phi;
        den += phi * phi;
        worst = std::max(worst, std::fabs(top(ix, iy) - expected * phi));
      }
    }
    const double amplitude = num2 / den;
    const double rel = std::fabs(amplitude / expected - 1.0);
    const double relNode = worst / expected;
    std::printf("cosine, %d calls: amplitude %.15f, expected %.15f, "
                "relative error %.2e, largest node error %.2e of the "
                "amplitude, %d increments\n",
                calls, amplitude, expected, rel, relNode, increments);
    check(rel <= 1.0e-10, "cosine amplitude, " + std::to_string(calls) +
                              " calls: " + num(rel));
    check(relNode <= 1.0e-10, "cosine shape, " + std::to_string(calls) +
                                  " calls: " + num(relNode));
    test::checkVolume(check, "cosine", before, layers, start, top, lost0);
  }
  return check.result();
}

// Step ---------------------------------------------------------------------

int testStep() {
  Checks check;
  const double d = 1.0e5, t = 100.0;
  const double length = 60000.0;  // m
  const double limits[] = {4.1e-3, 1.03e-3, 2.6e-4};
  const double sides[] = {500.0, 250.0, 125.0};
  double errors[3];
  for (int r = 0; r < 3; ++r) {
    const double dx = sides[r];
    const int nx = static_cast<int>(length / dx);
    Strata strata;
    makeLayers(nx, 1, 1, 1.0, 1,
               [](long, int, double* v) { v[0] = 20.0; }, strata);
    Grid top(nx, 1);
    for (int ix = 0; ix < nx; ++ix) {
      top(ix, 0) = (ix + 0.5) * dx < 30000.0 ? 10.0 : 0.0;
    }
    const Grid start = top;
    const std::vector<double> before = test::budget(strata);
    const std::vector<double> lost0 = test::rockLost(strata);
    DiffusionReport report;
    run(check, "step", top, strata, 0.0, t, constantDiffusivity({d}), dx,
        0.01, report);
    double worst = 0.0;
    double low = 0.0, high = 0.0;
    for (int ix = 0; ix < nx; ++ix) {
      const double x = (ix + 0.5) * dx;
      const double exact =
        5.0 * std::erfc((x - 30000.0) / (2.0 * std::sqrt(d * t)));
      worst = std::max(worst, std::fabs(top(ix, 0) - exact));
      low = std::min(low, top(ix, 0));
      high = std::max(high, top(ix, 0));
    }
    errors[r] = worst;
    std::printf("step, dx = %.0f m: largest error %.4e m (limit %.2e), "
                "%d increments, beta %.1f, heights %.3e to %.12f\n",
                dx, worst, limits[r], report.increments, report.largest_beta,
                low, high);
    check(worst <= limits[r], "step error at dx " + num(dx) + ": " +
                                  num(worst));
    check(low >= -1.0e-9 && high <= 10.0 + 1.0e-9,
          "step makes no new extremes");
    test::checkVolume(check, "step", before, strata, start, top, lost0);
  }
  std::printf("step: order %.3f (500 to 250 m), %.3f (250 to 125 m)\n",
              std::log2(errors[0] / errors[1]),
              std::log2(errors[1] / errors[2]));
  return check.result();
}

// Shelf --------------------------------------------------------------------

Curve shelfCurve() {
  return {{-200, 0.5}, {-60, 1}, {-30, 2}, {-15, 4}, {-5, 8},
          {0, 10},     {5, 2},   {20, 1},  {100, 1.5}, {400, 3}};
}

/// The shelf case on `rows` equal rows
void shelfRun(double tolerance, bool falling, int rows, Grid& top,
              Strata& strata, DiffusionReport& report, Checks& check) {
  const int nx = 80;          // cells
  const double dx = 250.0;    // m
  makeLayers(nx, rows, 1, 1.0, 1,
             [](long, int, double* v) { v[0] = 300.0; }, strata);
  top.set_size(nx, rows);
  for (int iy = 0; iy < rows; ++iy) {
    for (int ix = 0; ix < nx; ++ix) {
      top(ix, iy) = 50.0 - 0.01 * ((ix + 0.5) * dx);
    }
  }
  std::vector<SlopeDispersionGroup> groups(1);
  groups[0].diffusivity = {2.0e4};
  groups[0].level_curve = shelfCurve();
  Curve sea;
  if (falling) sea = {{0.0, 0.0}, {10.0, -20.0}};
  const DiffusivityAt d = [groups, sea](double time, const Grid& h,
                                        double* out) {
    slopeDiffusivity(groups, sea, time, h, 1, out);
  };
  run(check, "shelf", top, strata, 0.0, 10.0, d, dx, tolerance, report);
}

int testShelf(bool falling) {
  Checks check;
  const char* name = falling ? "shelf, falling sea" : "shelf, sea level 0";
  Grid reference;
  Strata refStrata;
  DiffusionReport refReport;
  shelfRun(1.0e-6, falling, 1, reference, refStrata, refReport, check);
  std::printf("%s: reference with eps 1e-6: %d increments, %d rejected\n",
              name, refReport.increments, refReport.rejected);
  for (double eps : {0.1, 0.01, 0.001}) {
    Grid top;
    Strata strata;
    makeLayers(80, 1, 1, 1.0, 1,
               [](long, int, double* v) { v[0] = 300.0; }, strata);
    const std::vector<double> before = test::budget(strata);
    const std::vector<double> lost0 = test::rockLost(strata);
    DiffusionReport report;
    shelfRun(eps, falling, 1, top, strata, report, check);
    Grid start(80, 1);
    for (int ix = 0; ix < 80; ++ix) {
      start(ix, 0) = 50.0 - 0.01 * ((ix + 0.5) * 250.0);
    }
    const double error = arma::abs(top - reference).max();
    std::printf("%s: eps %.0e m: error %.3e m, %d increments, %d rejected, "
                "largest e %.3e m, largest beta %.1f\n",
                name, eps, error, report.increments, report.rejected,
                report.largest_error, report.largest_beta);
    check(error <= eps, std::string(name) + ": error " + num(error) +
                            " above eps " + num(eps));
    test::checkVolume(check, name, before, strata, start, top, lost0);
  }
  return check.result();
}

// Random grids for the volume ----------------------------------------------

/// splitmix64: the same numbers with every compiler and library
class Random {
public:
  explicit Random(std::uint64_t seed) : state_(seed) {}
  std::uint64_t next() {
    std::uint64_t z = (state_ += 0x9E3779B97F4A7C15ull);
    z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ull;
    z = (z ^ (z >> 27)) * 0x94D049BB133111EBull;
    return z ^ (z >> 31);
  }
  /// In [0, 1)
  double uniform() { return (next() >> 11) * (1.0 / 9007199254740992.0); }
  int below(int n) { return static_cast<int>(uniform() * n); }
  bool chance(double p) { return uniform() < p; }

private:
  std::uint64_t state_;
};

bool randomCase(int seed, Checks& check, double& worst, int& increments,
                std::vector<unsigned char>* result = nullptr) {
  Random r(1000003ull * seed + 17);
  int nx = 1 + r.below(12), ny = 1 + r.below(12);
  if (nx * ny < 2) nx = 2;
  const int classes = 1 + r.below(6);
  const int sources = 1 + r.below(2);
  const int types = classes * sources;
  const double depth = 0.05 + 1.95 * r.uniform();
  const std::string name = "random grid " + std::to_string(seed);
  Strata strata;
  std::string error;
  if (!Strata::make(nx, ny, classes, sources, depth, strata, error)) {
    check(false, name + ": " + error);
    return false;
  }
  const long nodes = static_cast<long>(nx) * ny;
  std::vector<double> v(types);
  for (long i = 0; i < nodes; ++i) {
    double sum = 0.0;
    for (int t = 0; t < types; ++t) {
      v[t] = r.chance(0.3) ? 0.0 : r.uniform();
      sum += v[t];
    }
    if (!(sum > 0.0)) v[r.below(types)] = 1.0, sum = 1.0;
    for (int t = 0; t < types; ++t) v[t] /= sum;
    strata.setRock(i, v.data(), error);
  }
  const int layers = 1 + r.below(4);
  for (int l = 0; l < layers; ++l) {
    strata.beginLayer();
    for (long i = 0; i < nodes; ++i) {
      if (r.chance(0.3)) continue;  // bare or thin columns
      const double thickness = depth * 3.0 * r.uniform();
      double sum = 0.0;
      for (int t = 0; t < types; ++t) {
        v[t] = r.chance(0.3) ? 0.0 : r.uniform();
        sum += v[t];
      }
      if (!(sum > 0.0)) continue;
      for (int t = 0; t < types; ++t) v[t] *= thickness / sum;
      strata.layDown(i, v.data());
    }
  }
  strata.beginLayer();

  const double dx = 100.0 + 900.0 * r.uniform();
  Grid top(nx, ny);
  const double slope = 0.02 * r.uniform();
  for (int iy = 0; iy < ny; ++iy) {
    for (int ix = 0; ix < nx; ++ix) {
      top(ix, iy) = 20.0 * r.uniform() - slope * dx * ix - 10.0;
    }
  }
  std::vector<SlopeDispersionGroup> groups(1 + r.below(3));
  for (SlopeDispersionGroup& g : groups) {
    const int count = r.chance(0.3) ? 1 : classes;
    for (int k = 0; k < count; ++k) {
      g.diffusivity.push_back(r.chance(0.2) ? 0.0 : 3.0e4 * r.uniform());
    }
    const int points = r.below(5);
    double x = -60.0;
    for (int p = 0; p < points; ++p) {
      x += 30.0 * r.uniform();
      g.level_curve.push_back(
        Point(x, r.chance(0.2) ? 0.0 : 3.0 * r.uniform()));
    }
    if (r.chance(0.3)) {
      g.time_curve = {{0.0, r.uniform()}, {40.0, 2.0 * r.uniform()}};
    }
    if (r.chance(0.5)) {
      g.map.set_size(nx, ny);
      for (double& m : g.map) m = r.chance(0.2) ? 0.0 : 2.0 * r.uniform();
    }
  }
  Curve sea;
  if (r.chance(0.5)) sea = {{0.0, 0.0}, {40.0, -30.0 * r.uniform()}};
  if (!checkSlopeDispersion(groups, classes, nx, ny, error)) {
    check(false, name + ": " + error);
    return false;
  }
  const DiffusivityAt d = [groups, sea, classes](double time, const Grid& h,
                                                 double* out) {
    slopeDiffusivity(groups, sea, time, h, classes, out);
  };
  const double begin = 40.0 * r.uniform() / 2.0;
  const double end = begin + 1.0 + 19.0 * r.uniform();
  const double tolerance = 0.005 + 0.1 * r.uniform();

  const Grid start = top;
  const std::vector<double> before = test::budget(strata);
  const std::vector<double> lost0 = test::rockLost(strata);
  DiffusionReport report;
  if (!run(check, name, top, strata, begin, end, d, dx, tolerance, report)) {
    return false;
  }
  increments += report.increments;
  worst = std::max(worst, test::checkVolume(check, name, before, strata,
                                            start, top, lost0, true));
  check(top.min() >= start.min() - 1.0e-9 &&
          top.max() <= start.max() + 1.0e-9,
        name + ": no new extremes");
  if (result) *result = test::bytes(top, strata);
  return true;
}

int testVolume(int part) {
  Checks check;
  double worst = 0.0;
  int increments = 0;
  const int perPart = 100;  // 400 grids in four parts
  for (int seed = part * perPart; seed < (part + 1) * perPart; ++seed) {
    randomCase(seed, check, worst, increments);
  }
  std::printf("volume, grids %d to %d: worst closure %.2e of the volume "
              "moved, %d increments\n",
              part * perPart, (part + 1) * perPart - 1, worst, increments);
  return check.result();
}

// No new extremes ----------------------------------------------------------

int testExtremes() {
  Checks check;
  const int n = 21;            // a centre node and 10 on each side
  const double dx = 500.0;
  const char* names[] = {"pit", "peak", "step"};
  for (int c = 0; c < 3; ++c) {
    Strata strata;
    makeLayers(n, n, 1, 1.0, 1,
               [](long, int, double* v) { v[0] = 10.0; }, strata);
    Grid top(n, n, arma::fill::zeros);
    if (c == 0) top(n / 2, n / 2) = -1.0;
    if (c == 1) top(n / 2, n / 2) = 1.0;
    if (c == 2) {
      for (int iy = 0; iy < n; ++iy) {
        for (int ix = 0; ix < n / 2; ++ix) top(ix, iy) = 10.0;
      }
    }
    const Grid start = top;
    const std::vector<double> before = test::budget(strata);
    const std::vector<double> lost0 = test::rockLost(strata);
    double low = start.min(), high = start.max();
    // Short and long spans: many and few increments
    for (double span : {0.01, 1.0, 100.0}) {
      DiffusionReport report;
      Grid t = start;
      Strata s = strata;
      run(check, names[c], t, s, 0.0, span, constantDiffusivity({1.0e5}),
          dx, 0.01, report);
      const double below = low - t.min(), above = t.max() - high;
      std::printf("%s, %g ka: lowest %.3e below the start, highest %.3e "
                  "above, %d increments\n",
                  names[c], span, below, above, report.increments);
      check(below <= 1.0e-9 && above <= 1.0e-9,
            std::string(names[c]) + ": new extreme");
      test::checkVolume(check, names[c], before, s, start, t, lost0);
    }
  }
  return check.result();
}

// Passive classes and sorting ----------------------------------------------

const int kSlopeNx = 30, kSlopeNy = 4;  // a slope of 15 km, four rows
const double kSlopeDx = 500.0;

Grid slopeTop() {
  Grid top(kSlopeNx, kSlopeNy);
  for (int iy = 0; iy < kSlopeNy; ++iy) {
    for (int ix = 0; ix < kSlopeNx; ++ix) {
      top(ix, iy) = 100.0 - 0.004 * ((ix + 0.5) * kSlopeDx);
    }
  }
  return top;
}

/// Three layers of 10 m with fractions 0.3 and 0.7
void slopeLayers(Strata& strata) {
  makeLayers(kSlopeNx, kSlopeNy, 2, 1.0, 3,
             [](long, int, double* v) {
               v[0] = 3.0;
               v[1] = 7.0;
             },
             strata);
}

int testPassive() {
  Checks check;
  Strata strata;
  slopeLayers(strata);
  Grid top = slopeTop();
  const Grid start = top;
  const std::vector<double> before = test::budget(strata);
  const std::vector<double> lost0 = test::rockLost(strata);
  DiffusionReport report;
  run(check, "passive", top, strata, 0.0, 200.0,
      constantDiffusivity({1.0e5, 1.0e5}), kSlopeDx, 0.01, report);
  double worst = 0.0;
  std::vector<double> v(2);
  for (long i = 0; i < kSlopeNx * kSlopeNy; ++i) {
    for (int l = 1; l <= strata.layers(); ++l) {
      strata.volumes(i, l, v.data());
      const double sum = v[0] + v[1];
      if (!(sum > 0.0)) continue;
      worst = std::max(worst, std::fabs(v[0] / sum - 0.3));
    }
    strata.surface(i, v.data());
    worst = std::max(worst, std::fabs(v[0] - 0.3));
  }
  std::printf("passive: largest change of a fraction %.2e, %d increments, "
              "foot rose %.3f m\n",
              worst, report.increments,
              top(kSlopeNx - 1, 0) - start(kSlopeNx - 1, 0));
  check(worst <= 1.0e-12, "passive fractions change by " + num(worst));
  test::checkVolume(check, "passive", before, strata, start, top, lost0);
  return check.result();
}

int testSorting() {
  Checks check;
  Strata strata;
  slopeLayers(strata);
  Grid top = slopeTop();
  const Grid start = top;
  const long nodes = kSlopeNx * kSlopeNy;
  // Centre of the volume of each class along x, before and after
  const auto centres = [&](const Strata& s, double* c) {
    double moment[2] = {0, 0}, total[2] = {0, 0};
    for (long i = 0; i < nodes; ++i) {
      const std::vector<double> col = test::column(s, i);
      const double x = (i % kSlopeNx + 0.5) * kSlopeDx;
      for (int k = 0; k < 2; ++k) {
        moment[k] += x * col[k];
        total[k] += col[k];
      }
    }
    for (int k = 0; k < 2; ++k) c[k] = moment[k] / total[k];
  };
  double c0[2], c1[2];
  centres(strata, c0);
  const std::vector<double> before = test::budget(strata);
  const std::vector<double> lost0 = test::rockLost(strata);
  DiffusionReport report;
  // Class 0 coarse, class 1 fine
  run(check, "sorting", top, strata, 0.0, 200.0,
      constantDiffusivity({1.0e5, 3.0e5}), kSlopeDx, 0.01, report);
  centres(strata, c1);
  std::vector<double> v(2);
  bool richer = true;
  double lowest = 1.0;
  for (int iy = 0; iy < kSlopeNy; ++iy) {
    const long foot = kSlopeNx - 1 + static_cast<long>(iy) * kSlopeNx;
    strata.volumes(foot, strata.layers(), v.data());  // the new deposit
    const double fine = v[1] / (v[0] + v[1]);
    lowest = std::min(lowest, fine);
    richer = richer && fine > 0.7;
  }
  std::printf("sorting: fine fraction of the deposit at the foot %.4f "
              "(start 0.7); centre moved %.1f m (fine), %.1f m (coarse); "
              "%d increments\n",
              lowest, c1[1] - c0[1], c1[0] - c0[0], report.increments);
  check(richer, "sorting: the foot deposit is not richer in fine grains");
  check(c1[1] - c0[1] > c1[0] - c0[0] && c1[0] - c0[0] > 0.0,
        "sorting: the fine class did not move farther");
  test::checkVolume(check, "sorting", before, strata, start, top, lost0);
  return check.result();
}

// Rock ---------------------------------------------------------------------

int testRock() {
  Checks check;
  Strata strata;
  std::string error;
  Strata::make(kSlopeNx, kSlopeNy, 2, 1, 1.0, strata, error);
  const double b[2] = {0.2, 0.8};
  const long nodes = kSlopeNx * kSlopeNy;
  for (long i = 0; i < nodes; ++i) strata.setRock(i, b, error);
  strata.beginLayer();
  Grid top = slopeTop();
  const Grid start = top;
  const std::vector<double> before = test::budget(strata);
  const std::vector<double> lost0 = test::rockLost(strata);
  DiffusionReport report;
  run(check, "rock", top, strata, 0.0, 100.0,
      constantDiffusivity({1.0e5, 1.0e5}), kSlopeDx, 0.01, report);
  double worst = 0.0, lost = 0.0, laid = 0.0;
  for (long i = 0; i < nodes; ++i) {
    lost += strata.rockLost(i);
    const std::vector<double> col = test::column(strata, i);
    const double sum = col[0] + col[1];
    laid += sum;
    if (sum > 0.0) worst = std::max(worst, std::fabs(col[0] / sum - 0.2));
  }
  std::printf("rock: %.3f m of rock lost, %.3f m laid down, largest "
              "difference of a fraction %.2e, %d increments\n",
              lost, laid, worst, report.increments);
  check(lost > 0.0 && laid > 0.0, "rock: nothing was eroded");
  check(worst <= 1.0e-12, "rock: fractions differ by " + num(worst));
  test::checkVolume(check, "rock", before, strata, start, top, lost0);
  return check.result();
}

// Time and space -----------------------------------------------------------

int testTimeSpace() {
  Checks check;
  // Doubled time against doubled D
  {
    const int nx = 15, ny = 12;
    const double dx = 400.0;
    Grid top0(nx, ny);
    for (int iy = 0; iy < ny; ++iy) {
      for (int ix = 0; ix < nx; ++ix) {
        top0(ix, iy) = 3.0 * std::sin(0.7 * ix) + 2.0 * std::cos(0.45 * iy) +
                       0.1 * ix * iy;
      }
    }
    Grid a = top0, b = top0;
    Strata sa, sb;
    const auto fill = [](long, int, double* v) { v[0] = 50.0; };
    makeLayers(nx, ny, 1, 1.0, 1, fill, sa);
    makeLayers(nx, ny, 1, 1.0, 1, fill, sb);
    DiffusionReport ra, rb;
    run(check, "time", a, sa, 0.0, 40.0, constantDiffusivity({5.0e4}), dx,
        0.01, ra);
    run(check, "time", b, sb, 0.0, 20.0, constantDiffusivity({1.0e5}), dx,
        0.01, rb);
    const double diff = arma::abs(a - b).max();
    std::printf("time: 2t against 2D differ by %.2e m (%d and %d "
                "increments)\n",
                diff, ra.increments, rb.increments);
    check(diff <= 1.0e-10, "time: 2t and 2D differ by " + num(diff));
  }
  // A grid turned by 90 degrees
  {
    const int nx = 9, ny = 6;
    const double dx = 500.0;
    Grid h(nx, ny);
    for (int iy = 0; iy < ny; ++iy) {
      for (int ix = 0; ix < nx; ++ix) {
        h(ix, iy) = 0.5 * ix * ix - 1.3 * iy + std::sin(1.7 * ix * iy + 0.3);
      }
    }
    // (ix, iy) goes to (ny - 1 - iy, ix)
    Grid g(ny, nx);
    for (int iy = 0; iy < ny; ++iy) {
      for (int ix = 0; ix < nx; ++ix) g(ny - 1 - iy, ix) = h(ix, iy);
    }
    Strata sh, sg;
    const auto fill = [](long, int, double* v) { v[0] = 50.0; };
    makeLayers(nx, ny, 1, 1.0, 1, fill, sh);
    makeLayers(ny, nx, 1, 1.0, 1, fill, sg);
    DiffusionReport rh, rg;
    run(check, "space", h, sh, 0.0, 30.0, constantDiffusivity({1.0e5}), dx,
        0.01, rh);
    run(check, "space", g, sg, 0.0, 30.0, constantDiffusivity({1.0e5}), dx,
        0.01, rg);
    double diff = 0.0;
    for (int iy = 0; iy < ny; ++iy) {
      for (int ix = 0; ix < nx; ++ix) {
        diff = std::max(diff, std::fabs(g(ny - 1 - iy, ix) - h(ix, iy)));
      }
    }
    std::printf("space: turned grid differs by %.2e m (%d increments)\n",
                diff, rh.increments);
    check(diff <= 1.0e-10, "space: the turned grid differs by " + num(diff));
  }
  return check.result();
}

// Increments carried from call to call -------------------------------------

/// Sums over the calls of a run
struct RunTotals {
  int increments = 0;
  int rejected = 0;
  double seconds = 0.0;
};

const int kReliefNx = 60, kReliefNy = 30;  // enough nodes for threads

/// 50 calls of 1 ka on a shelf with a relief, a swinging sea level and
/// uplift between the calls
RunTotals carriedRun(Checks& check, bool carried, double tolerance, Grid& top,
                     Strata& strata, double& closure) {
  makeLayers(kReliefNx, kReliefNy, 2, 0.5, 1,
             [](long, int, double* v) { v[0] = 60.0, v[1] = 40.0; }, strata);
  top.set_size(kReliefNx, kReliefNy);
  for (int iy = 0; iy < kReliefNy; ++iy) {
    for (int ix = 0; ix < kReliefNx; ++ix) {
      top(ix, iy) = 40.0 - 1.5 * ix + 3.0 * std::sin(0.5 * ix) +
                    3.0 * std::cos(0.4 * iy + 0.1 * ix);
    }
  }
  std::vector<SlopeDispersionGroup> groups(1);
  groups[0].diffusivity = {3.0e5, 2.0e6};
  groups[0].level_curve = {{-60, 0.2}, {-15, 0.6}, {-5, 1}, {0, 1}, {20, 0.5}};
  Curve sea;
  const int calls = 50;
  for (int t = 0; t <= calls; ++t) {
    sea.push_back(Point(t, 10.0 * std::sin(0.3 * t)));
  }
  const DiffusivityAt d = [groups, sea](double time, const Grid& h,
                                        double* out) {
    slopeDiffusivity(groups, sea, time, h, 2, out);
  };
  const Grid start = top;
  const std::vector<double> before = test::budget(strata);
  const std::vector<double> lost0 = test::rockLost(strata);
  RunTotals totals;
  DiffusionSettings settings;
  settings.cellside = 500.0;
  settings.height_tolerance = tolerance;
  for (int c = 0; c < calls; ++c) {
    for (int iy = 0; iy < kReliefNy; ++iy) {
      for (int ix = 0; ix < kReliefNx; ++ix) {
        top(ix, iy) += 0.3 * std::sin(0.5 * ix + 0.1 * c);  // uplift, m
      }
    }
    DiffusionReport report;
    std::string error;
    const auto from = std::chrono::steady_clock::now();
    const bool ok = diffuse(top, strata, c, c + 1.0, d, settings, report,
                            error);
    totals.seconds += std::chrono::duration<double>(
                        std::chrono::steady_clock::now() - from).count();
    if (!check(ok, "carried: diffuse fails: " + error)) break;
    totals.increments += report.increments;
    totals.rejected += report.rejected;
    if (carried) settings.first_increment = report.next_increment;
  }
  closure = test::checkVolume(check, "carried", before, strata, start, top,
                              lost0, true);
  return totals;
}

int testCarried() {
  Checks check;
  Grid finest;
  Strata strata;
  double closure = 0.0;
  carriedRun(check, false, 1.0e-5, finest, strata, closure);  // reference
  for (double eps : {0.1, 0.01, 0.001}) {
    Grid whole, carry;
    const RunTotals a = carriedRun(check, false, eps, whole, strata, closure);
    const RunTotals b = carriedRun(check, true, eps, carry, strata, closure);
    const double diff = arma::abs(whole - carry).max();
    std::printf("carried: eps %.0e m: whole span first %d increments and %d "
                "rejected (%.3f s), carried %d and %d (%.3f s); beds differ "
                "by %.2e m; errors %.2e and %.2e m; closure %.1e\n",
                eps, a.increments, a.rejected, a.seconds, b.increments,
                b.rejected, b.seconds, diff, arma::abs(whole - finest).max(),
                arma::abs(carry - finest).max(), closure);
    // The error of 50 calls is far above 0.001 m with either start, as eps
    // holds for one increment. So at that eps the beds are compared with
    // the error itself.
    const double error = arma::abs(whole - finest).max();
    check(diff < std::max(eps, error / 2.0),
          "carried: beds differ by " + num(diff));
    if (a.rejected <= 5) continue;  // hardly anything to save
    check(b.rejected < a.rejected, "carried: no rejected attempt is saved");
    check(b.increments + b.rejected < a.increments + a.rejected,
          "carried: no attempt is saved");
  }
  return check.result();
}

/// Lengths of the first attempt that do not fit: too long after a sudden
/// rise of D, too short, longer than the span, not valid
int testGuess() {
  Checks check;
  // One run up to the time of the rise, then a call with D 100 times larger
  const auto scaled = [](double factor) -> DiffusivityAt {
    std::vector<SlopeDispersionGroup> groups(1);
    groups[0].diffusivity = {2.0e4 * factor};
    groups[0].level_curve = shelfCurve();
    return [groups](double time, const Grid& h, double* out) {
      slopeDiffusivity(groups, {}, time, h, 1, out);
    };
  };
  Checks quiet;
  Strata strata;
  Grid top;
  DiffusionReport report;
  shelfRun(0.01, false, 1, top, strata, report, quiet);
  DiffusionSettings settings;
  settings.cellside = 250.0;
  std::string error;
  const double carried = report.next_increment;
  check(carried > 0.0, "guess: no next increment");
  Grid reference, whole;
  int rejected = 0;  // of the whole span first
  for (int c = 0; c < 3; ++c) {
    Grid t = top;
    Strata s = strata;
    settings.height_tolerance = c == 0 ? 1.0e-5 : 0.01;
    settings.first_increment = c == 2 ? carried : 0.0;
    const std::vector<double> before = test::budget(s);
    const std::vector<double> lost0 = test::rockLost(s);
    check(diffuse(t, s, 10.0, 11.0, scaled(100.0), settings, report, error),
          "guess: diffuse fails after the rise: " + error);
    check(report.largest_beta <= 2000.0, "guess: beta above 2000");
    test::checkVolume(check, "guess", before, s, top, t, lost0, true);
    if (c == 0) {
      reference = t;
      continue;
    }
    const double off = arma::abs(t - reference).max();
    std::printf("guess: D times 100, first attempt %s: %d increments, %d "
                "rejected, error %.2e m, next increment %.2e ka\n",
                c == 2 ? "carried" : "whole span", report.increments,
                report.rejected, off, report.next_increment);
    check(off <= 0.01, "guess: error after the rise " + num(off));
    if (c == 1) {
      whole = t;
      rejected = report.rejected;
    }
    if (c == 2) {
      check(report.next_increment < carried, "guess: length did not adapt");
      check(report.rejected <= rejected, "guess: more attempts rejected");
      check(arma::abs(t - whole).max() < 0.01, "guess: beds differ");
    }
  }

  // Constant D: e = 0, so an increment doubles. From 2^-10 of the span the
  // sum 1 + 2 + 4 ... passes 2^10 with the 11th increment at the latest.
  const auto plain = [&](double first, double span, Grid& t, Strata& s) {
    settings.height_tolerance = 0.01;
    settings.first_increment = first;
    check(diffuse(t, s, 0.0, span, constantDiffusivity({2.0e4}), settings,
                  report, error),
          "guess: " + error);
  };
  Grid a = top, b = top;
  Strata sa = strata, sb = strata;
  plain(0.0, 1.0, a, sa);
  check(report.increments == 1 && report.next_increment == 2.0,
        "guess: the next increment is not twice the span");
  plain(1.0 / 1024.0, 1.0, b, sb);
  std::printf("guess: first attempt 2^-10 of the span: %d increments, next "
              "%.4f ka, beds differ by %.1e m\n",
              report.increments, report.next_increment,
              arma::abs(a - b).max());
  check(report.increments <= 11, "guess: slow growth");
  check(report.next_increment >= 0.5, "guess: the length does not recover");
  check(arma::abs(a - b).max() <= 1.0e-10, "guess: beds differ");
  // Longer than the span: the same bytes as the whole span, and the length
  // is kept for the next call
  Grid c = top;
  Strata sc = strata;
  plain(30.0, 1.0, c, sc);
  check(test::bytes(c, sc) == test::bytes(a, sa),
        "guess: a longer first attempt differs from the whole span");
  check(report.next_increment == 30.0, "guess: the end shortened the length");
  // An empty span keeps it as well
  plain(3.0, 0.0, c, sc);
  check(report.next_increment == 3.0, "guess: lost in an empty span");
  for (double bad : {-1.0, static_cast<double>(NAN), HUGE_VAL}) {
    settings.first_increment = bad;
    check(!diffuse(c, sc, 0.0, 1.0, constantDiffusivity({2.0e4}), settings,
                   report, error),
          "guess: a first increment that is not valid is not refused");
  }
  std::printf("refused (first increment): %s\n", error.c_str());
  return check.result();
}

// Threads ------------------------------------------------------------------

int testThreads(int largest) {
  Checks check;
#ifdef _OPENMP
  const int counts[] = {1, 4, largest};
  std::vector<unsigned char> first[3];
  for (int c = 0; c < 3; ++c) {
    omp_set_num_threads(counts[c]);
    std::vector<unsigned char> all;
    {
      Grid top;
      Strata strata;
      int increments = 0;
      cosineRun(1, top, strata, increments);
      const std::vector<unsigned char> b = test::bytes(top, strata);
      all.insert(all.end(), b.begin(), b.end());
    }
    for (int rows : {1, 24}) {  // the case itself, and wide enough to share
      Grid top;
      Strata strata;
      DiffusionReport report;
      shelfRun(0.01, true, rows, top, strata, report, check);
      const std::vector<unsigned char> b = test::bytes(top, strata);
      all.insert(all.end(), b.begin(), b.end());
    }
    {
      Grid top;
      Strata strata;
      double closure = 0.0;
      carriedRun(check, true, 0.01, top, strata, closure);
      const std::vector<unsigned char> b = test::bytes(top, strata);
      all.insert(all.end(), b.begin(), b.end());
    }
    first[c] = all;
    std::printf("threads: %d threads, %zu bytes of heights and layers\n",
                counts[c], all.size());
  }
  check(first[1] == first[0], "threads: 4 threads differ from 1");
  check(first[2] == first[0], "threads: " + std::to_string(largest) +
                                  " threads differ from 1");
#else
  (void)largest;
  std::printf("threads: built without OpenMP, nothing runs in parallel\n");
#endif
  return check.result();
}

// Bound of beta and errors --------------------------------------------------

/// D rises steeply as a peak comes down, so the corrector of a long first
/// increment has a beta above 2000 and the attempt is done again. Also the
/// refusal of settings that are not valid.
int testBound() {
  Checks check;
  const int n = 11;
  const double dx = 100.0;
  Strata strata;
  makeLayers(n, n, 1, 1.0, 1,
             [](long, int, double* v) { v[0] = 20.0; }, strata);
  Grid top(n, n, arma::fill::zeros);
  top(n / 2, n / 2) = 10.0;
  std::vector<SlopeDispersionGroup> groups(1);
  groups[0].diffusivity = {1.0e4};
  // 3 times stronger half way down the peak than at its top and foot
  groups[0].level_curve = {{0.0, 1.0}, {5.0, 3.0}, {10.0, 1.0}};
  const DiffusivityAt d = [groups](double time, const Grid& h, double* out) {
    slopeDiffusivity(groups, {}, time, h, 1, out);
  };
  const Grid start = top;
  const std::vector<double> before = test::budget(strata);
  const std::vector<double> lost0 = test::rockLost(strata);
  DiffusionReport report;
  run(check, "bound", top, strata, 0.0, 100.0, d, dx, 0.01, report);
  std::printf("bound: %d increments, %d rejected, largest beta %.1f, "
              "largest e %.2e m\n",
              report.increments, report.rejected, report.largest_beta,
              report.largest_error);
  check(report.rejected >= 1, "bound: no attempt was done again");
  check(report.largest_beta <= 2000.0, "bound: beta above 2000");
  check(top.min() >= -1.0e-9 && top.max() <= 10.0 + 1.0e-9,
        "bound: new extremes");
  test::checkVolume(check, "bound", before, strata, start, top, lost0);

  // Settings that are refused, with the bed left as it was
  const auto refused = [&](double cellside, double tolerance, double begin,
                           double end, const char* what) {
    DiffusionSettings settings;
    settings.cellside = cellside;
    settings.height_tolerance = tolerance;
    Grid t = start;
    Strata s = strata;
    std::string error;
    const bool ok = diffuse(t, s, begin, end, constantDiffusivity({1.0e5}),
                            settings, report, error);
    std::printf("refused (%s): %s\n", what, error.c_str());
    check(!ok && !error.empty() && arma::approx_equal(t, start, "absdiff",
                                                      0.0),
          std::string("not refused: ") + what);
  };
  refused(0.0, 0.01, 0.0, 1.0, "cell side 0");
  refused(dx, -1.0, 0.0, 1.0, "negative tolerance");
  refused(dx, 0.01, 2.0, 1.0, "end before begin");
  const DiffusivityAt negative = [](double, const Grid& h, double* out) {
    for (std::size_t i = 0; i < h.n_elem; ++i) out[i] = -1.0;
  };
  DiffusionSettings settings;
  settings.cellside = dx;
  std::string error;
  Grid t = start;
  check(!diffuse(t, strata, 0.0, 1.0, negative, settings, report, error),
        "negative diffusivity not refused");
  std::printf("refused (negative diffusivity): %s\n", error.c_str());
  return check.result();
}

/// Writes the bytes of the final heights and layers of the cosine and shelf
/// cases and the random grids, for a comparison between compilers, thread
/// counts and versions
int dump(const std::string& file) {
  Checks check;
  std::vector<unsigned char> all;
  {
    Grid top;
    Strata strata;
    int increments = 0;
    cosineRun(1, top, strata, increments);
    const std::vector<unsigned char> b = test::bytes(top, strata);
    all.insert(all.end(), b.begin(), b.end());
  }
  for (bool falling : {false, true}) {
    for (double eps : {0.1, 0.01, 0.001}) {
      Grid top;
      Strata strata;
      DiffusionReport report;
      shelfRun(eps, falling, 1, top, strata, report, check);
      const std::vector<unsigned char> b = test::bytes(top, strata);
      all.insert(all.end(), b.begin(), b.end());
    }
  }
  for (int seed = 0; seed < 400; ++seed) {  // all random grids
    double worst = 0.0;
    int increments = 0;
    std::vector<unsigned char> b;
    randomCase(seed, check, worst, increments, &b);
    all.insert(all.end(), b.begin(), b.end());
  }
  std::FILE* out = std::fopen(file.c_str(), "wb");
  if (!out) return 2;
  std::fwrite(all.data(), 1, all.size(), out);
  std::fclose(out);
  std::printf("%zu bytes written to %s\n", all.size(), file.c_str());
  return check.result();
}

} // namespace

int main(int argc, char** argv) {
  if (argc < 2) {
    std::printf("usage: test_bed_diffusion <case> [part]\n");
    return 2;
  }
  const std::string name = argv[1];
  const std::string part = argc > 2 ? argv[2] : "";
  if (name == "cosine") return testCosine();
  if (name == "step") return testStep();
  if (name == "shelf") return testShelf(part == "falling");
  if (name == "volume") return testVolume(std::atoi(part.c_str()));
  if (name == "extremes") return testExtremes();
  if (name == "passive") return testPassive();
  if (name == "sorting") return testSorting();
  if (name == "rock") return testRock();
  if (name == "timespace") return testTimeSpace();
  if (name == "carried") return testCarried();
  if (name == "guess") return testGuess();
  if (name == "threads") {
    return testThreads(part.empty() ? 18 : std::atoi(part.c_str()));
  }
  if (name == "bound") return testBound();
  if (name == "dump") return dump(part);
  std::printf("unknown case %s\n", name.c_str());
  return 2;
}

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
    The tests of the balanced shoreface, one case each:

      natural_beach  plane 1:200, 0.25 mm, Hs 1.5 m, T 9 s, 100 ka: every
                     face between 4 and 10 m deep within 10 % of Dean's
                     slope at its depth; the slope at 2 m is printed
      grain_size     the same with 2 mm, and steeper than 0.25 mm
      sorting        half 0.25 mm, half 0.02 mm: slopes as above, and the
                     share of sand above 0.9 between 2 and 5 m deep
      at_rest        a Dean beach as the start: no node between 1 and 15 m
                     deep moves by more than 0.1 m in 10 ka
      reference      sections 07 and 57 against a fine explicit 1-D run
                     written here: heights within 5 % of the largest change
      direction      the beach turned by 90 and 180 degrees (the same
                     profile to 1e-6 m, the precision of the solver)
                     and at 30 degrees to the grid (slopes within 10 %)
      volume         each type closes within 1e-12 of the volume moved
      threads        the same bytes on 1, 4 and 18 threads; the hash is
                     printed to compare compilers
      speed          one step of 2 ka on the bed of example 05 (its section
                     repeated over 100 rows: 160 x 100) within 2 s

    Beds are the sections of tests/data/sections: one height per line (m,
    land first), cells of 100 m. Every run lays 100 m of its mix on rock of
    the same mix, with an active layer of 0.1 m (as the reference
    runs), and works in steps of 2 ka, each with its own
    wave field.
\*---------------------------------------------------------------------------*/

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <fstream>
#include <functional>
#include <string>
#include <vector>

#ifdef _OPENMP
#include <omp.h>
#endif

#include "processes/shoreface.h"
#include "processes/wave_field.h"
#include "processes/wave_transport.h"
#include "wave_test_support.h"

using namespace stdsa;
using namespace stdsa::test;

namespace {

// Cells of the sections, m
const double kCell = 100.0;

// Active layer of the reference runs, m
const double kActive = 0.1;

// Deposit laid on the rock at the start, m: far more than any run takes
const double kDeposit = 100.0;

// Span of one wave field, ka: the step of the speed test
const double kStep = 2.0;

// Porosity of every class
const double kPorosity = 0.4;

// Grain sizes of the tests, m
const double kSand = 0.25e-3;
const double kCoarse = 2.0e-3;
const double kMud = 0.02e-3;

// Depths over which the slope is checked, m
const double kSlopeTop = 4.0;
const double kSlopeBottom = 10.0;

// Depth at which the slope is printed, m
const double kSlopeShown = 2.0;

// Largest part of Dean's slope a slope may differ by
const double kSlopeTolerance = 0.1;

// Waves from the east: the sections have their land to the west
const double kFromEast = 90.0;

/// One section of tests/data/sections
std::vector<double> section(const std::string& name) {
  std::vector<double> z;
  std::ifstream in(std::string(STDSA_TEST_DATA) + "/sections/" + name +
                   ".txt");
  double v;
  while (in >> v) z.push_back(v);
  return z;
}

/// A section repeated over ny rows: turn 0 has the land to the west, 90
/// to the south (the section along y), 180 to the east
Grid strip(const std::vector<double>& z, int ny, int turn) {
  const int n = static_cast<int>(z.size());
  Grid g(turn == 90 ? ny : n, turn == 90 ? n : ny);
  for (int r = 0; r < ny; ++r)
    for (int c = 0; c < n; ++c) {
      if (turn == 90) g(r, c) = z[c];
      else if (turn == 180) g(n - 1 - c, r) = z[c];
      else g(c, r) = z[c];
    }
  return g;
}

/// A shoreface run: the bed, its layers and its waves
class Run {
public:
  Grid top;
  Strata strata;
  std::vector<double> diameter, settle, porosity, rough;
  std::vector<WaveCondition> conditions;
  ShorefaceReport total;
  double waveSeconds = 0.0, solveSeconds = 0.0;

  /// The bed, laid with `fractions` of the classes (one source each)
  bool make(const Grid& bed, const std::vector<double>& diameters,
            const std::vector<double>& fractions, double hs, double period,
            double azimuth, std::string& error) {
    top = bed;
    setGrains(diameters, hs, period, azimuth);
    const int classes = static_cast<int>(diameters.size());
    if (!Strata::make(static_cast<int>(bed.n_rows),
                      static_cast<int>(bed.n_cols), classes, 1, kActive,
                      strata, error))
      return false;
    strata.beginLayer();
    std::vector<double> deposit(classes);
    for (int k = 0; k < classes; ++k) deposit[k] = kDeposit * fractions[k];
    for (arma::uword i = 0; i < bed.n_elem; ++i) {
      if (!strata.setRock(i, fractions.data(), error)) return false;
      strata.layDown(i, deposit.data());
    }
    strata.beginLayer();
    return true;
  }

  void setGrains(const std::vector<double>& diameters, double hs,
                 double period, double azimuth) {
    diameter = diameters;
    settle.clear();
    for (double d : diameter) settle.push_back(settlingSpeed(d, 0.0));
    porosity.assign(diameter.size(), kPorosity);
    rough.assign(diameter.size(), 0.0);
    conditions.assign(1, WaveCondition());
    conditions[0].azimuth = azimuth;
    conditions[0].height = hs;
    conditions[0].period = period;
  }

  /// Runs over `span` ka in steps of kStep
  bool run(double span, std::string& error) {
    const int classes = static_cast<int>(diameter.size());
    const auto tables = depthTables(conditions);
    WaveFieldSettings ws;
    ws.cellside = kCell;
    ShorefaceSettings ss;
    ss.cellside = kCell;
    ss.settling = settle;
    total = ShorefaceReport();
    total.moved.assign(strata.types(), 0.0);
    for (double t = 0.0; t < span; t += kStep) {
      const auto t0 = std::chrono::steady_clock::now();
      Grid ks;
      bedRoughness(strata, diameter, rough, ks);
      std::vector<WaveFieldResult> fields(1);
      if (!waveField(top, ks, conditions[0], ws, fields[0], error))
        return false;
      ShoreDirection direction;
      shoreDirection(conditions, tables, fields, settle, porosity, ks, 0.0,
                     top, classes, direction);
      const DiffusivityAt k = [&](double, const Grid& z, double* d) {
        waveDiffusivity(conditions, tables, fields, settle, porosity, ks, 0.0,
                        z, classes, d);
      };
      const auto t1 = std::chrono::steady_clock::now();
      ShorefaceReport report;
      if (!shoreface(top, strata, t, std::min(span, t + kStep), k, direction,
                     ss, report, error))
        return false;
      const auto t2 = std::chrono::steady_clock::now();
      waveSeconds += std::chrono::duration<double>(t1 - t0).count();
      solveSeconds += std::chrono::duration<double>(t2 - t1).count();
      total.increments += report.increments;
      total.rejected += report.rejected;
      total.newton += report.newton;
      total.linear += report.linear;
      total.mismatch = std::max(total.mismatch, report.mismatch);
      for (int q = 0; q < strata.types(); ++q)
        total.moved[q] += report.moved[q];
    }
    return true;
  }

  void print(const char* name) const {
    std::printf("%s: %d increments, %d rejected, %ld Newton, %ld linear, "
                "waves %.2f s, shoreface %.2f s\n",
                name, total.increments, total.rejected, total.newton,
                total.linear, waveSeconds, solveSeconds);
  }
};

/// Heights along row `row` of a grid whose section runs along x
std::vector<double> profile(const Grid& top, int row) {
  std::vector<double> z(top.n_rows);
  for (arma::uword i = 0; i < top.n_rows; ++i) z[i] = top(i, row);
  return z;
}

/// Slopes of the faces of a profile: depth at the middle and slope
struct Face {
  double depth, slope;
};
std::vector<Face> faces(const std::vector<double>& z) {
  std::vector<Face> f;
  for (std::size_t i = 0; i + 1 < z.size(); ++i) {
    if (!(z[i] < 0.0) || !(z[i + 1] < 0.0)) continue;
    f.push_back({-0.5 * (z[i] + z[i + 1]), (z[i] - z[i + 1]) / kCell});
  }
  return f;
}

/// Dean's slope at depth h for settling speed w, written apart from the
/// code: A = 0.067 w^0.44 (w in cm/s), slope (2/3) A^1.5 h^-0.5
double dean(double w, double h) {
  const double a = 0.067 * std::pow(100.0 * w, 0.44);
  return 2.0 / 3.0 * std::pow(a, 1.5) / std::sqrt(std::max(h, 0.25));
}

/// Checks the slopes between kSlopeTop and kSlopeBottom against Dean's for
/// settling speed w; returns the worst relative difference
double checkSlopes(Checks& check, const std::string& name,
                   const std::vector<double>& z, double w) {
  double worst = 0.0, at = 0.0, shown = 0.0, shownDepth = 1e300;
  int count = 0;
  for (const Face& f : faces(z)) {
    if (std::fabs(f.depth - kSlopeShown) <
        std::fabs(shownDepth - kSlopeShown)) {
      shown = f.slope;
      shownDepth = f.depth;
    }
    if (f.depth < kSlopeTop || f.depth > kSlopeBottom) continue;
    ++count;
    const double d = std::fabs(f.slope - dean(w, f.depth)) / dean(w, f.depth);
    if (d > worst) {
      worst = d;
      at = f.depth;
    }
  }
  std::printf("%s: %d faces between %.0f and %.0f m; worst %.1f %% at %.2f "
              "m; slope %.5f at %.2f m (Dean %.5f)\n",
              name.c_str(), count, kSlopeTop, kSlopeBottom, 100.0 * worst, at,
              shown, shownDepth, dean(w, shownDepth));
  for (double h : {5.0, 10.0})
    for (const Face& f : faces(z))
      if (std::fabs(f.depth - h) < 0.5 * f.slope * kCell + 1e-12) {
        std::printf("  slope %.5f at %.2f m (Dean %.5f)\n", f.slope, f.depth,
                    dean(w, f.depth));
        break;
      }
  check(count > 0, name + ": faces between 4 and 10 m");
  check(worst <= kSlopeTolerance,
        name + ": slope within 10 % of Dean's, worst " + num(worst));
  return worst;
}

/// The plane beach on one row
bool planeBeach(Run& run, const std::vector<double>& diameters,
                const std::vector<double>& fractions, double span,
                std::string& error) {
  return run.make(strip(section("sec_plane"), 1, 0), diameters, fractions,
                  1.5, 9.0, kFromEast, error) &&
         run.run(span, error);
}

int naturalBeach() {
  Checks check;
  Run run;
  std::string error;
  if (!check(planeBeach(run, {kSand}, {1.0}, 100.0, error), error))
    return 1;
  run.print("0.25 mm, 100 ka");
  checkSlopes(check, "0.25 mm", profile(run.top, 0), run.settle[0]);
  return check.result();
}

int grainSize() {
  Checks check;
  Run coarse, sand;
  std::string error;
  if (!check(planeBeach(coarse, {kCoarse}, {1.0}, 100.0, error) &&
                 planeBeach(sand, {kSand}, {1.0}, 100.0, error),
             error))
    return 1;
  coarse.print("2 mm, 100 ka");
  const std::vector<double> z = profile(coarse.top, 0);
  checkSlopes(check, "2 mm", z, coarse.settle[0]);
  // Steeper: each face between 4 and 10 m against the face of the sand
  // run that spans its depth
  const std::vector<Face> fine = faces(profile(sand.top, 0));
  int steeper = 0, count = 0;
  for (const Face& f : faces(z)) {
    if (f.depth < kSlopeTop || f.depth > kSlopeBottom) continue;
    for (const Face& g : fine)
      if (std::fabs(g.depth - f.depth) <= 0.5 * g.slope * kCell) {
        ++count;
        if (f.slope > g.slope) ++steeper;
        break;
      }
  }
  std::printf("2 mm: %d of %d faces steeper than 0.25 mm at their depth\n",
              steeper, count);
  check(count > 0 && steeper == count, "2 mm steeper than 0.25 mm");
  return check.result();
}

int sorting() {
  Checks check;
  Run run;
  std::string error;
  if (!check(planeBeach(run, {kSand, kMud}, {0.5, 0.5}, 100.0, error),
             error))
    return 1;
  run.print("mix, 100 ka");
  checkSlopes(check, "mix", profile(run.top, 0), run.settle[0]);
  double least = 1.0;
  int count = 0;
  for (arma::uword i = 0; i < run.top.n_rows; ++i) {
    const double h = -run.top(i, 0);
    if (h < 2.0 || h > 5.0) continue;
    double share[2];
    run.strata.surface(i, share);
    least = std::min(least, share[0]);
    ++count;
  }
  std::printf("mix: %d nodes between 2 and 5 m, least share of sand %.4f\n",
              count, least);
  check(count > 0 && least > 0.9, "share of sand above 0.9 at 2 to 5 m");
  return check.result();
}

int atRest() {
  Checks check;
  Run run;
  std::string error;
  run.setGrains({kSand}, 1.5, 9.0, kFromEast);
  const double a = 0.067 * std::pow(100.0 * run.settle[0], 0.44);
  // Land at 1:200 up to node 20, then Dean's h = A y^(2/3)
  const int n = 160, shore = 20;
  const double landSlope = 1.0 / 200.0;  // the plane beach
  std::vector<double> z(n);
  for (int i = 0; i < n; ++i)
    z[i] = i <= shore ? (shore - i) * kCell * landSlope
                      : -a * std::pow((i - shore) * kCell, 2.0 / 3.0);
  if (!check(run.make(strip(z, 1, 0), {kSand}, {1.0}, 1.5, 9.0, kFromEast,
                      error) &&
                 run.run(10.0, error),
             error))
    return 1;
  run.print("Dean beach, 10 ka");
  double most = 0.0, at = 0.0, anywhere = 0.0;
  for (int i = 0; i < n; ++i) {
    const double d = std::fabs(run.top(i, 0) - z[i]);
    anywhere = std::max(anywhere, d);
    if (-z[i] < 1.0 || -z[i] > 15.0) continue;
    if (d > most) {
      most = d;
      at = -z[i];
    }
  }
  std::printf("Dean beach: largest move between 1 and 15 m %.4f m (at %.2f "
              "m); anywhere %.4f m\n",
              most, at, anywhere);
  check(most <= 0.1, "no node between 1 and 15 m moves by more than 0.1 m");
  return check.result();
}

/*---------------------------------------------------------------------------*\
    The fine explicit 1-D reference: the same physics written
    with explicit steps. Every step: K from the waves at the current bed;
    on every face G = (z_i - z_j)/dx + s_k(h) e.n and a flux K G p of the
    node it leaves; a node that would rise above the sea takes only the
    part of its inflows that fills it, its feeders keep the rest; then the
    heights, and the active layers by Hirano's balance with burial into
    the new layer and erosion of the layers below, top first. The step is
    `courant` of the smallest of: dx^2 / (2 sum K p), L dx / (sum of K |G|
    out of a node), and L over the change of height per ka.
\*---------------------------------------------------------------------------*/
class Explicit {
public:
  Explicit(const Run& like, const std::vector<double>& z, double courant)
      : run_(like), courant_(courant), n_(static_cast<int>(z.size())),
        k_(static_cast<int>(like.diameter.size())), z_(z) {
    const std::vector<double> f = fractions();
    a_.resize(n_ * k_);
    fresh_.assign(n_ * k_, 0.0);
    deposit_.resize(n_ * k_);
    for (int i = 0; i < n_; ++i)
      for (int k = 0; k < k_; ++k) {
        a_[i * k_ + k] = f[k] * kActive;
        deposit_[i * k_ + k] = f[k] * kDeposit;
      }
  }

  /// Runs over `span` ka with a wave field every kStep
  bool run(double span, std::string& error) {
    std::vector<WaveCondition> conditions = run_.conditions;
    const auto tables = depthTables(conditions);
    WaveFieldSettings ws;
    ws.cellside = kCell;
    for (double t = 0.0; t < span; t += kStep) {
      // Roughness from layers holding the active layers of this run
      Strata surface;
      if (!Strata::make(n_, 1, k_, 1, kActive, surface, error)) return false;
      surface.beginLayer();
      for (int i = 0; i < n_; ++i) {
        if (!surface.setRock(i, fractions().data(), error)) return false;
        surface.layDown(i, &a_[i * k_]);
      }
      Grid ks;
      bedRoughness(surface, run_.diameter, run_.rough, ks);
      Grid top(n_, 1);
      for (int i = 0; i < n_; ++i) top[i] = z_[i];
      std::vector<WaveFieldResult> fields(1);
      if (!waveField(top, ks, conditions[0], ws, fields[0], error))
        return false;
      ShoreDirection direction;
      shoreDirection(conditions, tables, fields, run_.settle, run_.porosity,
                     ks, 0.0, top, k_, direction);
      const double end = std::min(span, t + kStep);
      double now = t;
      while (now < end) {
        for (int i = 0; i < n_; ++i) top[i] = z_[i];
        std::vector<double> d(n_ * k_);
        waveDiffusivity(conditions, tables, fields, run_.settle,
                        run_.porosity, ks, 0.0, top, k_, d.data());
        now += step(d, direction, end - now);
        ++steps_;
      }
    }
    return true;
  }

  const std::vector<double>& heights() const { return z_; }
  long steps() const { return steps_; }

private:
  std::vector<double> fractions() const {
    const double share = 1.0 / k_;
    return std::vector<double>(k_, share);
  }

  bool land(int i) const { return !(z_[i] < 0.0); }

  /// One explicit step of at most `most` ka; returns its length
  double step(const std::vector<double>& d, const ShoreDirection& dir,
              double most) {
    const int faces = n_ - 1;
    std::vector<double> q(faces * k_, 0.0);  // m2/ka, + toward i + 1
    std::vector<double> rateOut(n_, 0.0), kp(n_, 0.0);
    for (int f = 0; f < faces; ++f) {
      const int i = f, j = f + 1;
      if (land(i) || land(j)) continue;
      const double h = -0.5 * (z_[i] + z_[j]);
      for (int k = 0; k < k_; ++k) {
        const double ei = dir.x[i * k_ + k], ej = dir.x[j * k_ + k];
        const bool hi = ei != 0.0 || dir.y[i * k_ + k] != 0.0;
        const bool hj = ej != 0.0 || dir.y[j * k_ + k] != 0.0;
        const double e = hi && hj ? 0.5 * (ei + ej) : hi ? ei : hj ? ej : 0.0;
        const double g =
            (z_[i] - z_[j]) / kCell + dean(run_.settle[k], h) * e;
        const int giver = g > 0.0 ? i : j;
        const double kg = d[giver * k_ + k];
        q[f * k_ + k] = kg * g * a_[giver * k_ + k] / kActive;
        rateOut[giver] += kg * std::fabs(g);
      }
    }
    for (int i = 0; i < n_; ++i)
      for (int k = 0; k < k_; ++k)
        kp[i] += d[i * k_ + k] * a_[i * k_ + k] / kActive;
    // Length of the step
    double dt = most;
    for (int i = 0; i < n_; ++i) {
      if (land(i)) continue;
      if (kp[i] > 0.0)
        dt = std::min(dt, courant_ * kCell * kCell / (2.0 * kp[i]));
      if (rateOut[i] > 0.0)
        dt = std::min(dt, courant_ * kActive * kCell / rateOut[i]);
      double net = 0.0;
      for (int k = 0; k < k_; ++k) {
        if (i > 0) net += q[(i - 1) * k_ + k];
        if (i + 1 < n_) net -= q[i * k_ + k];
      }
      if (net != 0.0)
        dt = std::min(dt, courant_ * kActive * kCell / std::fabs(net));
    }
    // Volumes over the step, m over a cell
    std::vector<double> v(faces * k_);
    for (std::size_t c = 0; c < v.size(); ++c) v[c] = q[c] * dt / kCell;
    // Nodes that would rise above the sea take only what fills them
    std::vector<double> lambda(n_, 1.0);
    const int kRounds = 4;  // a feeder that keeps more may fill in turn
    for (int round = 0; round < kRounds; ++round) {
      bool changed = false;
      for (int i = 0; i < n_; ++i) {
        if (land(i)) continue;
        double in = 0.0, out = 0.0;
        for (int k = 0; k < k_; ++k) {
          if (i > 0) {
            const double w = v[(i - 1) * k_ + k];
            if (w > 0.0) in += w * lambda[i];
            else out -= w * lambda[i - 1];
          }
          if (i + 1 < n_) {
            const double w = v[i * k_ + k];
            if (w < 0.0) in -= w * lambda[i];
            else out += w * lambda[i + 1];
          }
        }
        if (z_[i] + in - out > 0.0 && in > 0.0) {
          const double l =
              std::max(0.0, std::min(1.0, (out - z_[i]) / (in / lambda[i])));
          if (l < lambda[i]) {
            lambda[i] = l;
            changed = true;
          }
        }
      }
      if (!changed) break;
    }
    // Heights and active layers
    std::vector<double> dz(n_, 0.0), change(n_ * k_, 0.0);
    for (int f = 0; f < faces; ++f)
      for (int k = 0; k < k_; ++k) {
        double w = v[f * k_ + k];
        w *= w > 0.0 ? lambda[f + 1] : lambda[f];
        change[f * k_ + k] -= w;
        change[(f + 1) * k_ + k] += w;
        dz[f] -= w;
        dz[f + 1] += w;
      }
    for (int i = 0; i < n_; ++i) {
      if (land(i)) continue;
      double* a = &a_[i * k_];
      if (dz[i] > 0.0) {
        for (int k = 0; k < k_; ++k) {
          const double buried = a[k] / kActive * dz[i];
          fresh_[i * k_ + k] += buried;
          a[k] += change[i * k_ + k] - buried;
        }
      } else {
        std::vector<double> taken(k_);
        takeFromBelow(i, -dz[i], taken);
        for (int k = 0; k < k_; ++k) a[k] += change[i * k_ + k] + taken[k];
      }
      for (int k = 0; k < k_; ++k) a[k] = std::max(0.0, a[k]);
      z_[i] += dz[i];
      if (lambda[i] < 1.0 && std::fabs(z_[i]) <= 1e-9) z_[i] = 0.0;
    }
    return dt;
  }

  /// Takes `e` metres from the layers under the active layer of node i,
  /// the new layer first, then the deposit, then the rock
  void takeFromBelow(int i, double e, std::vector<double>& taken) {
    std::fill(taken.begin(), taken.end(), 0.0);
    for (std::vector<double>* layer : {&fresh_, &deposit_}) {
      double* v = &(*layer)[i * k_];
      double sum = 0.0;
      for (int k = 0; k < k_; ++k) sum += v[k];
      if (!(sum > 0.0) || !(e > 0.0)) continue;
      const double part = std::min(1.0, e / sum);
      for (int k = 0; k < k_; ++k) {
        taken[k] += v[k] * part;
        v[k] -= v[k] * part;
      }
      e -= std::min(e, sum);
    }
    if (e > 0.0) {
      const std::vector<double> f = fractions();
      for (int k = 0; k < k_; ++k) taken[k] += f[k] * e;
    }
  }

  const Run& run_;
  double courant_;
  int n_, k_;
  std::vector<double> z_, a_, fresh_, deposit_;
  long steps_ = 0;
};

// Span of the reference runs, ka: one wave field, over which the beds
// change by metres; the explicit runs then take 7.7 million steps in all
// (80 s), 10 ka would take five times that
const double kReferenceSpan = 2.0;

// Part of the stable explicit step the reference takes, and the finer one
// that shows it has converged
const double kCourant = 0.25;
const double kCourantFine = 0.125;

int reference() {
  Checks check;
  struct Section {
    const char* name;
    double hs, period;
  };
  for (const Section& s : {Section{"sec_07", 1.5, 9.0},
                           Section{"sec_57", 1.0, 8.0}}) {
    const std::vector<double> z0 = section(s.name);
    Run run;
    std::string error;
    if (!check(run.make(strip(z0, 1, 0), {kSand, kMud}, {0.5, 0.5}, s.hs,
                        s.period, kFromEast, error) &&
                   run.run(kReferenceSpan, error),
               error))
      return 1;
    run.print(s.name);
    Explicit coarse(run, z0, kCourant), fine(run, z0, kCourantFine);
    if (!check(coarse.run(kReferenceSpan, error) &&
                   fine.run(kReferenceSpan, error),
               error))
      return 1;
    double change = 0.0, apart = 0.0, refine = 0.0;
    for (std::size_t i = 0; i < z0.size(); ++i) {
      change = std::max(change, std::fabs(fine.heights()[i] - z0[i]));
      apart = std::max(apart, std::fabs(run.top(i, 0) - fine.heights()[i]));
      refine = std::max(refine,
                        std::fabs(coarse.heights()[i] - fine.heights()[i]));
    }
    std::printf("%s, %.0f ka: largest change %.4f m; implicit against the "
                "explicit %.4f m (%.2f %%); explicit at %.3f against %.3f: "
                "%.4f m; %ld and %ld explicit steps\n",
                s.name, kReferenceSpan, change, apart, 100.0 * apart / change,
                kCourant, kCourantFine, refine, coarse.steps(), fine.steps());
    check(apart <= 0.05 * change,
          std::string(s.name) + ": within 5 % of the largest change");
  }
  return check.result();
}

// Span of the direction runs, ka: enough for the slopes to form
const double kDirectionSpan = 20.0;

// Rows of the turned strips: more than one, so that the faces along the
// coast work
const int kStripRows = 4;

// The turned beaches give the same profile to this, m: the precision
// the solver works to
const double kSameProfile = 1.0e-6;

int direction() {
  Checks check;
  std::string error;
  const std::vector<double> z0 = section("sec_plane");
  const int n = static_cast<int>(z0.size());
  Run base, turned, mirrored;
  if (!check(base.make(strip(z0, kStripRows, 0), {kSand}, {1.0}, 1.5, 9.0,
                       kFromEast, error) &&
                 base.run(kDirectionSpan, error),
             error))
    return 1;
  // Land to the south, waves from the north; land to the east, waves from
  // the west
  if (!check(turned.make(strip(z0, kStripRows, 90), {kSand}, {1.0}, 1.5, 9.0,
                         0.0, error) &&
                 turned.run(kDirectionSpan, error) &&
                 mirrored.make(strip(z0, kStripRows, 180), {kSand}, {1.0},
                               1.5, 9.0, 270.0, error) &&
                 mirrored.run(kDirectionSpan, error),
             error))
    return 1;
  base.print("0 degrees");
  turned.print("90 degrees");
  mirrored.print("180 degrees");
  double d90 = 0.0, d180 = 0.0, rows = 0.0;
  for (int r = 0; r < kStripRows; ++r)
    for (int c = 0; c < n; ++c) {
      d90 = std::max(d90, std::fabs(turned.top(r, c) - base.top(c, r)));
      d180 = std::max(d180,
                      std::fabs(mirrored.top(n - 1 - c, r) - base.top(c, r)));
      rows = std::max(rows, std::fabs(base.top(c, r) - base.top(c, 0)));
    }
  std::printf("turned by 90: %.3e m; by 180: %.3e m; rows apart %.3e m\n", d90,
              d180, rows);
  check(d90 <= kSameProfile, "90 degrees: the same profile");
  check(d180 <= kSameProfile, "180 degrees: the same profile");

  // At 30 degrees: the plane beach with its contours turned, waves from
  // 30 degrees south of east
  const double angle = 30.0 * kPi / 180.0;
  const double ex = std::cos(angle), ey = -std::sin(angle);  // seaward
  const int nx = 180, ny = 60;
  const double slope = 1.0 / 200.0, top0 = z0[0];
  Grid bed(nx, ny);
  for (int iy = 0; iy < ny; ++iy)
    for (int ix = 0; ix < nx; ++ix) {
      const double s = (ix * ex + iy * ey) * kCell;
      bed(ix, iy) = top0 - slope * s;
    }
  Run oblique;
  if (!check(oblique.make(bed, {kSand}, {1.0}, 1.5, 9.0, 120.0, error) &&
                 oblique.run(kDirectionSpan, error),
             error))
    return 1;
  oblique.print("30 degrees");
  // Slope by central differences in the middle third of the rows, against
  // the face of the base run that spans the same depth
  const std::vector<Face> straight = faces(profile(base.top, 0));
  double worst = 0.0, at = 0.0;
  int count = 0;
  for (int iy = ny / 3; iy < 2 * ny / 3; ++iy)
    for (int ix = 1; ix + 1 < nx; ++ix) {
      if (iy < 1 || iy + 1 >= ny) continue;
      const double h = -oblique.top(ix, iy);
      if (h < kSlopeTop || h > kSlopeBottom) continue;
      const double gx =
          (oblique.top(ix + 1, iy) - oblique.top(ix - 1, iy)) / (2.0 * kCell);
      const double gy =
          (oblique.top(ix, iy + 1) - oblique.top(ix, iy - 1)) / (2.0 * kCell);
      const double g = std::sqrt(gx * gx + gy * gy);
      for (const Face& f : straight)
        if (std::fabs(f.depth - h) <= 0.5 * f.slope * kCell) {
          ++count;
          const double d = std::fabs(g - f.slope) / f.slope;
          if (d > worst) {
            worst = d;
            at = h;
          }
          break;
        }
    }
  std::printf("30 degrees: %d nodes between 4 and 10 m, worst %.1f %% at "
              "%.2f m\n",
              count, 100.0 * worst, at);
  check(count > 0 && worst <= kSlopeTolerance,
        "30 degrees: slopes within 10 %");
  return check.result();
}

/// A bed and layers with two sources per class and bumps along the coast
bool mixedBed(Run& run, int ny, std::string& error) {
  const std::vector<double> z0 = section("sec_07");
  Random random(7);
  Grid bed = strip(z0, ny, 0);
  for (arma::uword i = 0; i < bed.n_elem; ++i)
    if (bed[i] < 0.0) bed[i] += random.range(-0.3, 0.3);  // bumps, m
  run.top = bed;
  run.setGrains({kSand, kMud}, 1.5, 9.0, kFromEast);
  Grid deposit(bed.n_rows, bed.n_cols);
  deposit.fill(kDeposit);
  return makeLayers(static_cast<int>(bed.n_rows), static_cast<int>(bed.n_cols),
                    2, 2, kActive, deposit, run.strata, random, error);
}

// Rows and span (ka) of the volume run
const int kVolumeRows = 8;
const double kVolumeSpan = 4.0;

// Rows and span (ka) of the thread runs: enough nodes (160 x 40) for the
// loops of the solver to run in parallel
const int kThreadRows = 40;
const double kThreadSpan = 0.1;

int volume() {
  Checks check;
  Run run;
  std::string error;
  if (!check(mixedBed(run, kVolumeRows, error), error)) return 1;
  const std::vector<double> before = budget(run.strata);
  const std::vector<double> lost = rockLost(run.strata);
  const Grid top0 = run.top;
  if (!check(run.run(kVolumeSpan, error), error)) return 1;
  run.print("two sources per class");
  checkVolume(check, "shoreface", before, run.strata, top0, run.top, lost);
  std::printf("largest difference of the commit from the solve %.3e m\n",
              run.total.mismatch);
  return check.result();
}

/// FNV-1a hash of bytes, to compare builds by other compilers
unsigned long long fnv(const std::vector<unsigned char>& b) {
  unsigned long long hash = 14695981039346656037ULL;  // FNV offset basis
  for (unsigned char c : b) {
    hash ^= c;
    hash *= 1099511628211ULL;  // FNV prime of 64 bits
  }
  return hash;
}

int threads() {
  Checks check;
  std::vector<unsigned char> first;
  for (int count : {1, 4, 18}) {
#ifdef _OPENMP
    omp_set_num_threads(count);
#endif
    Run run;
    std::string error;
    if (!check(mixedBed(run, kThreadRows, error) &&
                   run.run(kThreadSpan, error),
               error))
      return 1;
    const std::vector<unsigned char> b = bytes(run.top, run.strata);
    std::printf("%2d threads: %016llx (%.2f s)\n", count, fnv(b),
                run.solveSeconds);
    if (first.empty()) first = b;
    else check(b == first, "the same bytes on " + std::to_string(count) +
                               " threads");
  }
  return check.result();
}

// Rows of the bed of example 05 (tools/wave_routing_speed: 160 x 100)
const int kExampleRows = 100;

// Time one step may take, s
const double kStepSeconds = 2.0;

int speed() {
  Checks check;
  Run run;
  std::string error;
  if (!check(run.make(strip(section("sec_05"), kExampleRows, 0),
                      {kSand, kMud}, {0.5, 0.5}, 2.0, 10.0, kFromEast,
                      error) &&
                 run.run(kStep, error),
             error))
    return 1;
  run.print("example 05, 160 x 100, one step of 2 ka");
  const double seconds = run.waveSeconds + run.solveSeconds;
  std::printf("one step: %.2f s (waves %.2f s, shoreface %.2f s)\n", seconds,
              run.waveSeconds, run.solveSeconds);
  check(seconds <= kStepSeconds, "one step within 2 s, took " + num(seconds));
  return check.result();
}

}  // namespace

int main(int argc, char** argv) {
  const std::string name = argc > 1 ? argv[1] : "";
  const struct {
    const char* name;
    std::function<int()> run;
  } cases[] = {{"natural_beach", naturalBeach}, {"grain_size", grainSize},
               {"sorting", sorting},            {"at_rest", atRest},
               {"reference", reference},        {"direction", direction},
               {"volume", volume},              {"threads", threads},
               {"speed", speed}};
  for (const auto& c : cases)
    if (name == c.name) return c.run();
  std::printf("unknown case '%s'\n", name.c_str());
  return 2;
}

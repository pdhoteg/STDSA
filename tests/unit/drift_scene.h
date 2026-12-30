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
    A coast for the test programs: a bed on layers, waves, and passes of
    waves and drift along the coast; and measures of the result
\*---------------------------------------------------------------------------*/

#pragma once

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <fstream>
#include <functional>
#include <sstream>
#include <string>
#include <vector>

#include "check.h"
#include "core/strata.h"
#include "core/types.h"
#include "processes/coast_line.h"
#include "processes/longshore_drift.h"
#include "processes/shoreface.h"
#include "processes/wave_field.h"
#include "processes/wave_physics.h"
#include "processes/wave_transport.h"

namespace scene {

using namespace stdsa;

/// Grain of the tests unless they say otherwise, m
constexpr double kSand = 0.25e-3;
/// Deposits below the bed, m, and thickness of the active layer, m
constexpr double kDeposits = 60.0;
constexpr double kActive = 0.1;

struct Scene {
  Grid top;
  Strata strata;
  DriftSettings settings;
  std::vector<WaveCondition> conditions;
  WaitingSand waiting;
  Grid drift;
  DriftReport report;                 // of the last pass
  int increments = 0;                 // of all passes
  double most_waiting = 0;            // of all passes
  std::vector<double> before;         // totals at the begin, m³ per type
  std::vector<double> in, out, taken, laid;
  bool good = true;
};

/// Deposits of the given thickness with the given shares of the types on
/// rock, under the bed `top`
inline Scene make(const Grid& top, double cellside,
                  const std::vector<double>& diameter,
                  const std::vector<double>& share, int sources = 1,
                  const Grid* deposits = nullptr) {
  Scene s;
  s.top = top;
  const int nx = static_cast<int>(top.n_rows);
  const int ny = static_cast<int>(top.n_cols);
  std::string error;
  s.good = Strata::make(nx, ny, static_cast<int>(diameter.size()), sources,
                        kActive, s.strata, error);
  s.strata.beginLayer();
  std::vector<double> volume(share.size());
  for (long i = 0; i < static_cast<long>(nx) * ny; ++i) {
    const double thickness = deposits ? (*deposits)[i] : kDeposits;
    for (std::size_t t = 0; t < share.size(); ++t)
      volume[t] = share[t] * thickness;
    s.strata.layDown(i, volume.data());
  }
  s.strata.beginLayer();
  s.settings.cellside = cellside;
  s.settings.diameter = diameter;
  for (double d : diameter) {
    s.settings.settling.push_back(settlingSpeed(d, 0.0));
    s.settings.porosity.push_back(wave::kDefaultPorosity);
  }
  s.before = s.strata.totals();
  for (double& v : s.before) v *= cellside * cellside;
  s.in = s.out = s.taken = s.laid = std::vector<double>(share.size(), 0.0);
  return s;
}

inline Scene sand(const Grid& top, double cellside) {
  return make(top, cellside, {kSand}, {1.0});
}

/// One pass: the waves on the bed as it is, then the drift. Several scenes can
/// be run at the same time; `error` says why a pass failed.
inline bool runPass(Scene& s, double years, std::string& error) {
  WaveFieldSettings field;
  field.cellside = s.settings.cellside;
  field.sea_level = s.settings.sea_level;
  Grid rough;
  bedRoughness(s.strata, s.settings.diameter,
               std::vector<double>(s.settings.diameter.size(), 0.0), rough);
  BedGradient toShore;
  std::vector<WaveFieldResult> fields(s.conditions.size());
  bool good =
      shoreGradient(s.top, s.conditions, field, toShore, error);
  for (std::size_t c = 0; good && c < fields.size(); ++c)
    good = waveField(s.top, rough, s.conditions[c], field, toShore,
                     fields[c], error);
  good = good && moveAlongCoast(s.top, s.strata, 0.0, years / 1000.0,
                                s.conditions, fields, s.settings, s.waiting,
                                s.drift, s.report, error);
  s.good = s.good && good;
  if (!good) return false;
  s.increments += s.report.increments;
  s.most_waiting = std::max(s.most_waiting, s.report.most_waiting);
  for (std::size_t t = 0; t < s.in.size(); ++t) {
    s.in[t] += s.report.in[t];
    s.out[t] += s.report.out[t];
    s.taken[t] += s.report.taken[t];
    s.laid[t] += s.report.laid[t];
  }
  return true;
}

/// The same with a check that it ends well
inline bool pass(Scene& s, double years) {
  std::string error;
  const bool good = runPass(s, years, error);
  if (!good) std::printf("error: %s\n", error.c_str());
  CHECK_THAT(good, "a pass ends without an error");
  return good;
}

inline double sum(const std::vector<double>& v) {
  double all = 0.0;
  for (double x : v) all += x;
  return all;
}

/// Largest error of the balance of a type, as a part of what was moved
inline double balanceError(const Scene& s) {
  const double area = s.settings.cellside * s.settings.cellside;
  const std::vector<double> now = s.strata.totals();
  const double moved = sum(s.taken) + sum(s.in);
  double worst = 0.0;
  for (std::size_t t = 0; t < now.size(); ++t) {
    double waits = 0.0;
    for (std::size_t i = t; i < s.waiting.volume.size(); i += now.size())
      waits += s.waiting.volume[i];
    const double error = now[t] * area - s.before[t] - s.in[t] + s.out[t] +
                         waits;
    worst = std::max(worst, std::fabs(error));
  }
  return moved > 0.0 ? worst / moved : worst;
}

/// All bytes of the state after a run
inline std::string bytes(const Scene& s) {
  std::string all;
  const auto add = [&](const void* data, std::size_t size) {
    all.append(static_cast<const char*>(data), size);
  };
  add(s.top.memptr(), s.top.n_elem * sizeof(double));
  add(s.drift.memptr(), s.drift.n_elem * sizeof(double));
  s.strata.visit(add);
  for (const auto* v : {&s.waiting.x, &s.waiting.y, &s.waiting.volume})
    if (!v->empty()) add(v->data(), v->size() * sizeof(double));
  return all;
}

/// FNV-1a over the bytes, to compare runs of different programs
inline unsigned long long hashOf(const std::string& data) {
  unsigned long long h = 14695981039346656037ull;
  for (unsigned char c : data) h = (h ^ c) * 1099511628211ull;
  return h;
}

/// Dean's profile of the test sand: height of the bed at a distance seaward
/// of the shore; the land rises by 2 m in 100 m, the sea floor falls by 0.2
/// m in 100 m beyond the shoreface
inline double beach(double seaward, double depth) {
  const double a = deanFactor(settlingSpeed(kSand, 0.0));
  if (seaward <= 0.0) return std::min(20.0, -0.02 * seaward);
  const double width = std::pow(depth / a, 1.5);
  if (seaward < width) return -a * std::pow(seaward, 2.0 / 3.0);
  return -depth - 0.002 * (seaward - width);
}

/// Condition from an azimuth, clockwise from north
inline WaveCondition wavesFrom(double azimuth, double height, double period,
                               double share) {
  WaveCondition c;
  c.azimuth = azimuth;
  c.height = height;
  c.period = period;
  c.share = share;
  return c;
}

/// Reads a grid of the test data: rows of x values, from the south
inline Grid readGrid(const std::string& path, double& cellside) {
  std::ifstream file(path);
  std::string word;
  int nx = 0, ny = 0;
  char sign;
  while (file >> word && word != "BATHYMETRY") {
    file >> sign;
    if (word == "NX") file >> nx;
    if (word == "NY") file >> ny;
    if (word == "CELLSIDE") file >> cellside;
  }
  file >> sign;
  Grid top(nx, ny);
  for (int iy = 0; iy < ny; ++iy)
    for (int ix = 0; ix < nx; ++ix) file >> top(ix, iy);
  CHECK_THAT(static_cast<bool>(file) && nx > 0, "the test bed is read");
  return top;
}

/// The same bed on cells of half the side
inline Grid halfCells(const Grid& top, double cellside) {
  Grid fine(2 * top.n_rows - 1, 2 * top.n_cols - 1);
  for (arma::uword iy = 0; iy < fine.n_cols; ++iy)
    for (arma::uword ix = 0; ix < fine.n_rows; ++ix)
      fine(ix, iy) = bedAt(top, cellside,
                           Point(0.5 * cellside * ix, 0.5 * cellside * iy));
  return fine;
}

}  // namespace scene

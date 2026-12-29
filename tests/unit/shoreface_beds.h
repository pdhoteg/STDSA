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
    The start beds of six examples for the tests and tools of the balanced
    shoreface: bare rock of the given fractions, with their waves. Files
    tests/data/bed_*.txt: a comment, "nx ny", then the heights (m), x
    fastest, cells of 100 m, the sea at 0.
\*---------------------------------------------------------------------------*/

#pragma once

#include <algorithm>
#include <chrono>
#include <fstream>
#include <string>
#include <vector>

#include "processes/shoreface.h"
#include "processes/wave_field.h"
#include "processes/wave_transport.h"

namespace stdsa {
namespace test {

/// One start bed. Grains of 2, 0.25 and 0.02 mm; the waves come from
/// `azimuth` (degrees from north), with Hs in m and T in s
struct RealBed {
  const char* name;
  double fractions[3];
  double azimuth, height, period;
};

// Fractions and waves of the examples 05, 07, 22, 57 and 49, from their run
// files; 20 has the waves of 07, which is a choice for the tests
const RealBed kRealBeds[] = {{"05", {0.0, 0.5, 0.5}, 90.0, 2.0, 10.0},
                             {"07", {0.0, 0.5, 0.5}, 135.0, 1.5, 9.0},
                             {"20", {0.0, 0.5, 0.5}, 135.0, 1.5, 9.0},
                             {"22", {0.0, 0.8, 0.2}, 120.0, 1.5, 9.0},
                             {"57", {0.0, 0.4, 0.6}, 90.0, 1.0, 8.0},
                             {"49", {0.0, 0.3, 0.7}, 90.0, 1.5, 8.0}};

/// A run on one of the beds
class RealRun {
public:
  Grid top;
  Strata strata;
  ShorefaceReport report;  // of the last step
  double seconds = 0.0;    // of the last step, waves and shoreface
  double sea = 0.0;        // sea level, m; may change between steps

  /// The bed; with several sources, the rock sheds each class in even
  /// parts from them
  bool make(const RealBed& bed, const std::string& data, std::string& error,
            int sources = 1) {
    return make(bed, data, {2.0e-3, 0.25e-3, 0.02e-3},
                {bed.fractions, bed.fractions + 3}, error, sources);
  }

  /// The same with other grains: diameters (m) and fractions of the rock
  bool make(const RealBed& bed, const std::string& data,
            const std::vector<double>& diameter,
            const std::vector<double>& fractions, std::string& error,
            int sources = 1) {
    classes_ = static_cast<int>(diameter.size());
    std::ifstream in(data + "/bed_" + bed.name + ".txt");
    std::string comment;
    std::getline(in, comment);
    int nx = 0, ny = 0;
    if (!(in >> nx >> ny) || nx < 1 || ny < 1) {
      error = std::string("cannot read the bed ") + bed.name;
      return false;
    }
    top.set_size(nx, ny);
    for (arma::uword i = 0; i < top.n_elem; ++i)
      if (!(in >> top[i])) {
        error = std::string("heights are missing in the bed ") + bed.name;
        return false;
      }
    // Active layer of 0.1 m; porosity 0.4
    rock_.clear();
    for (double f : fractions)
      rock_.insert(rock_.end(), sources, f / sources);
    if (!Strata::make(nx, ny, classes_, sources, 0.1, strata, error))
      return false;
    for (arma::uword i = 0; i < top.n_elem; ++i)
      if (!strata.setRock(i, rock_.data(), error)) return false;
    strata.beginLayer();
    diameter_ = diameter;
    settling_.clear();
    for (double d : diameter_) settling_.push_back(settlingSpeed(d, 0.0));
    porosity_.assign(classes_, 0.4);
    roughness_.assign(classes_, 0.0);
    conditions_ = {{bed.azimuth, bed.height, bed.period, 1.0}};
    time_ = 0.0;
    return true;
  }

  /// One step of `span` ka with its own waves. The two limits of the
  /// shoreface are multiplied by `limits`
  bool step(double span, double limits, std::string& error) {
    const auto begin = std::chrono::steady_clock::now();
    const double cell = 100.0;  // m, of the files
    const auto tables = depthTables(conditions_);
    WaveFieldSettings ws;
    ws.cellside = cell;
    ws.sea_level = sea;
    Grid ks;
    bedRoughness(strata, diameter_, roughness_, ks);
    std::vector<WaveFieldResult> fields(1);
    if (!waveField(top, ks, conditions_[0], ws, fields[0], error))
      return false;
    ShoreDirection direction;
    shoreDirection(conditions_, tables, fields, settling_, porosity_, ks, sea,
                   top, classes_, direction);
    const DiffusivityAt k = [&](double, const Grid& z, double* d) {
      waveDiffusivity(conditions_, tables, fields, settling_, porosity_, ks,
                      sea, z, classes_, d);
    };
    ShorefaceSettings ss;
    ss.cellside = cell;
    ss.sea_level = sea;
    ss.settling = settling_;
    ss.height_tolerance *= limits;
    ss.share_tolerance *= limits;
    ss.first_increment = report.next_increment;
    if (!shoreface(top, strata, time_, time_ + span, k, direction, ss, report,
                   error))
      return false;
    time_ += span;
    seconds = std::chrono::duration<double>(std::chrono::steady_clock::now() -
                                            begin).count();
    return true;
  }

  /// Drops `thickness` (m) of the mix of the rock on 10 x 10 nodes at the
  /// shoreline, as a river mouth would: around the most seaward dry node of
  /// the middle row, the sea being at large ix. Returns the volume of each
  /// type that was added (m, summed over the nodes)
  std::vector<double> drop(double thickness) {
    const int nx = static_cast<int>(top.n_rows);
    const int ny = static_cast<int>(top.n_cols);
    int shore = nx - 1;
    while (shore > 0 && top(shore, ny / 2) < sea) --shore;
    std::vector<double> load(rock_), sum(rock_.size(), 0.0);
    for (double& v : load) v *= thickness;
    for (int iy = ny / 2 - 5; iy < ny / 2 + 5; ++iy)
      for (int ix = std::max(0, shore - 5); ix < std::min(nx, shore + 5);
           ++ix) {
        std::vector<double> grains(load);
        const long i = ix + static_cast<long>(iy) * nx;
        top[i] += strata.settle(i, grains.data());
        for (std::size_t t = 0; t < sum.size(); ++t) sum[t] += load[t];
      }
    return sum;
  }

  /// Begins a layer and lays grains of 1 mm on the shallow bed, as growing
  /// carbonate would: `thickness` (m) where the water is up to 10 m deep,
  /// but at most half of the depth. Adds their volume (m, summed over the
  /// nodes) to `sum`, one value per type. The run must have this class
  void grow(double thickness, std::vector<double>& sum) {
    const double grain = 1.0e-3;  // m
    const int k = static_cast<int>(
        std::find(diameter_.begin(), diameter_.end(), grain) -
        diameter_.begin());
    sum.resize(strata.types(), 0.0);
    strata.beginLayer();
    std::vector<double> load(strata.types());
    for (arma::uword i = 0; i < top.n_elem; ++i) {
      const double depth = sea - top[i];
      if (!(depth > 0.0) || depth > 10.0) continue;
      std::fill(load.begin(), load.end(), 0.0);
      const int t = k * strata.sources();
      load[t] = std::min(thickness, 0.5 * depth);
      sum[t] += load[t];
      top[i] += strata.settle(i, load.data());
    }
  }

  /// Largest volume (m, summed over the nodes) of a type that the deposits
  /// have more or less than the rock lost and what was `added`. The grid
  /// is closed
  double unbalanced(const std::vector<double>& added = {}) const {
    std::vector<double> sum = strata.totals();
    for (std::size_t t = 0; t < added.size(); ++t) sum[t] -= added[t];
    for (arma::uword i = 0; i < top.n_elem; ++i)
      for (int k = 0; k < strata.types(); ++k)
        sum[k] -= strata.rockLost(i) * strata.rock(i)[k];
    double most = 0.0;
    for (double s : sum) most = std::max(most, s < 0.0 ? -s : s);
    return most;
  }

private:
  int classes_ = 0;
  std::vector<double> rock_;  // fractions per type
  std::vector<double> diameter_, settling_, porosity_, roughness_;
  std::vector<WaveCondition> conditions_;
  double time_ = 0.0;
};

}  // namespace test
}  // namespace stdsa

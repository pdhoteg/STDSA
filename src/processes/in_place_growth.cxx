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
    Growth in place on the grid: all nodes and all groups
\*---------------------------------------------------------------------------*/

#include "processes/in_place_growth.h"

#include <algorithm>
#include <cmath>

#include "core/number_text.h"

namespace stdsa {

namespace {

bool hasSize(const Grid& grid, int nx, int ny) {
  return static_cast<int>(grid.n_rows) == nx &&
         static_cast<int>(grid.n_cols) == ny;
}

/// Whether all values are finite and not negative
bool canGrow(const Grid& values) {
  return std::all_of(values.begin(), values.end(), [](double v) {
    return std::isfinite(v) && v >= 0;
  });
}

bool checkGroup(const GrowthGroup& group, const Grid& share, int nx, int ny,
                int types, std::string& error) {
  if (!std::isfinite(group.rate) || group.rate < 0) {
    error = "factor = " + numberText(group.rate) + " of growth must be "
            "finite and not negative; use [karst] to dissolve sediment";
    return false;
  }
  if (group.type < 0 || group.type >= types) {
    error = "growth makes sediment " + std::to_string(group.type) +
            ", but the strata have " + std::to_string(types) + " types";
    return false;
  }
  if (!hasSize(share, nx, ny)) {
    error = "the factors of growth have another size than the grid";
    return false;
  }
  if (!canGrow(share)) {
    error = "the factors of growth must be finite and not negative; use "
            "[karst] to dissolve sediment";
    return false;
  }
  return checkGrowthCurve("level_curve", group.depth, error) &&
         checkGrowthCurve("time_curve", group.time, error);
}

bool checkInput(const Grid& top, const Strata& strata, double begin,
                double end, const std::vector<GrowthGroup>& groups,
                const std::vector<Grid>& share, const VerticalMotion* motion,
                double cell_area, std::string& error) {
  const int nx = strata.nx(), ny = strata.ny();
  if (!std::isfinite(begin) || !std::isfinite(end) || !(begin < end)) {
    error = "growth needs a step that ends after it begins, not " +
            numberText(begin) + " to " + numberText(end);
    return false;
  }
  if (!hasSize(top, nx, ny) || !top.is_finite()) {
    error = "growth needs a surface with one finite height per node";
    return false;
  }
  if (motion && (motion->nx() != nx || motion->ny() != ny)) {
    error = "the motion of the crust has another size than the grid";
    return false;
  }
  if (strata.layers() < 1) {
    error = "growth needs a layer in the strata";
    return false;
  }
  if (!std::isfinite(cell_area) || cell_area <= 0) {
    error = "growth needs an area of the cell above 0";
    return false;
  }
  if (groups.size() != share.size()) {
    error = "growth needs one grid of factors per group";
    return false;
  }
  for (std::size_t g = 0; g < groups.size(); ++g) {
    if (!checkGroup(groups[g], share[g], nx, ny, strata.types(), error)) {
      return false;
    }
  }
  return true;
}

/// What grew in one row of nodes. The rows are added up in their order, so
/// that the sums do not depend on the threads.
struct RowReport {
  std::vector<double> thickness;     // per type, summed over the nodes
  double thickest = 0;
  int divisions = 0;
  long unresolved = 0;
};

/// Computes rows of nodes; one object per thread
class RowGrowth {
public:
  RowGrowth(const GrowthStep& step, const std::vector<GrowthGroup>& groups,
            const std::vector<Grid>& share, const VerticalMotion* motion,
            Grid& top, Strata& strata)
    : column_(step), groups_(groups), share_(share), motion_(motion),
      top_(top), strata_(strata), rate_(groups.size()), laid_(groups.size()),
      weight_(motion ? motion->movements() : 0), load_(strata.types()) {}

  RowReport row(long iy) {
    RowReport report;
    report.thickness.assign(load_.size(), 0.0);
    const long nx = strata_.nx();
    for (long node = iy * nx; node < (iy + 1) * nx; ++node) {
      if (setRates(node)) growNode(node, report);
    }
    return report;
  }

private:
  /// False if nothing can grow at the node
  bool setRates(long node) {
    bool any = false;
    for (std::size_t g = 0; g < groups_.size(); ++g) {
      rate_[g] = groups_[g].rate * share_[g][node];
      any = any || rate_[g] > 0;
    }
    return any;
  }

  void growNode(long node, RowReport& report) {
    for (std::size_t k = 0; k < weight_.size(); ++k) {
      weight_[k] = motion_->weight(static_cast<int>(k), node);
    }
    const double even = motion_ ? motion_->evenRate(node) : 0;
    const ColumnResult result = column_.grow(
      top_[node], rate_.data(), weight_.data(), even, laid_.data());
    report.divisions = std::max(report.divisions, result.divisions);
    if (!result.resolved) ++report.unresolved;
    if (!(result.thickness > 0)) return;

    std::fill(load_.begin(), load_.end(), 0.0);
    for (std::size_t g = 0; g < groups_.size(); ++g) {
      load_[groups_[g].type] += laid_[g];
    }
    top_[node] += strata_.settle(node, load_.data());
    for (std::size_t t = 0; t < load_.size(); ++t) {
      report.thickness[t] += load_[t];
    }
    report.thickest = std::max(report.thickest, result.thickness);
  }

  ColumnGrowth column_;
  const std::vector<GrowthGroup>& groups_;
  const std::vector<Grid>& share_;
  const VerticalMotion* motion_;
  Grid& top_;
  Strata& strata_;
  std::vector<double> rate_, laid_, weight_, load_;
};

/// Factor of all things that depend on one wave condition
double waveFactor(const GrowthFactors& factors, const GrowthWaves& waves,
                  arma::uword node) {
  const double orbital = waves.orbital[node];
  double factor = factors.orbital.value(orbital, 1);
  if (factors.water_motion) {
    factor *= waterMotionFactor(orbital, waves.period, *factors.water_motion);
  }
  if (!factors.energy.empty()) factor *= factors.energy.value(
    waves.power[node]);
  return factor;
}

bool checkWaves(const GrowthFactors& factors, const GrowthWaves& waves,
                int nx, int ny, std::string& error) {
  if (!std::isfinite(waves.time_share) || waves.time_share < 0) {
    error = "growth needs a share of the time of 0 or more for the waves";
    return false;
  }
  if (!hasSize(waves.orbital, nx, ny) || !waves.orbital.is_finite()) {
    error = "growth needs one finite velocity of the waves per node";
    return false;
  }
  if (!factors.energy.empty() &&
      (!hasSize(waves.power, nx, ny) || !waves.power.is_finite())) {
    error = "energy_curve needs one finite power of the waves per node";
    return false;
  }
  return true;
}

} // namespace

bool growInPlace(Grid& top, Strata& strata, double begin, double end,
                 const PiecewiseCurve& sea,
                 const std::vector<GrowthGroup>& groups,
                 const std::vector<Grid>& share, const VerticalMotion* motion,
                 bool motion_done, double cell_area, GrowthReport& report,
                 std::string& error) {
  if (!checkInput(top, strata, begin, end, groups, share, motion, cell_area,
                  error)) {
    return false;
  }
  const GrowthStep step =
    GrowthStep::make(begin, end, sea, groups, motion, motion_done);
  const long ny = strata.ny();
  std::vector<RowReport> rows(static_cast<std::size_t>(ny));

#ifdef _OPENMP
#pragma omp parallel
#endif
  {
    RowGrowth worker(step, groups, share, motion, top, strata);
#ifdef _OPENMP
#pragma omp for schedule(dynamic, 4)
#endif
    for (long iy = 0; iy < ny; ++iy) rows[iy] = worker.row(iy);
  }

  report = GrowthReport();
  report.volume.assign(strata.types(), 0.0);
  for (const RowReport& row : rows) {
    for (std::size_t t = 0; t < report.volume.size(); ++t) {
      report.volume[t] += row.thickness[t] * cell_area;
    }
    report.thickest = std::max(report.thickest, row.thickest);
    report.divisions = std::max<long>(report.divisions, row.divisions);
    report.unresolved += row.unresolved;
  }
  return true;
}

bool growthShare(int nx, int ny, const GrowthFactors& factors,
                 const std::vector<GrowthWaves>& waves, const Grid& suspended,
                 Grid& share, std::string& error) {
  if (!factors.map.is_empty() && !hasSize(factors.map, nx, ny)) {
    error = "map of growth has another size than the grid";
    return false;
  }
  if (!suspended.is_empty() &&
      (!hasSize(suspended, nx, ny) || !suspended.is_finite())) {
    error = "growth needs one finite rate of suspended sediment per node";
    return false;
  }
  const bool by_waves = factors.water_motion || !factors.orbital.empty() ||
                        !factors.energy.empty();
  double all_time = 0;
  if (by_waves) {
    for (const GrowthWaves& w : waves) {
      if (!checkWaves(factors, w, nx, ny, error)) return false;
      all_time += w.time_share;
    }
    if (!(all_time > 0)) {
      error = "water_motion, orbital_curve and energy_curve need waves: add "
              "a [[wave]] or remove them";
      return false;
    }
  }

  Grid made(nx, ny, arma::fill::ones);
  for (arma::uword node = 0; node < made.n_elem; ++node) {
    double factor = factors.map.is_empty() ? 1 : factors.map[node];
    factor *= factors.clarity.value(
      suspended.is_empty() ? 0 : suspended[node], 1);
    if (by_waves) {
      double mean = 0;
      for (const GrowthWaves& w : waves) {
        mean += w.time_share * waveFactor(factors, w, node);
      }
      factor *= mean / all_time;
    }
    made[node] = factor;
  }
  share = std::move(made);
  return true;
}

} // namespace stdsa

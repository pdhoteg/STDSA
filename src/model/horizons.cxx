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
    Horizons
\*---------------------------------------------------------------------------*/

#include "horizons.h"

using namespace std;

namespace stdsa {

void moveWithColumns(Grid& g, const vector<int>& src, const Grid& told,
  bool frame) {
  Grid old = g;
  for (size_t i = 0; i < g.n_elem; i++)
    g[i] = frame ? (double)((double)old[src[i]] + told[src[i]] - told[i]) :
      old[src[i]];
}

void Horizons::start(const vector<Grid>& written, bool compaction,
  bool lateral, bool fold, const Grid& top, const Strata& strata) {
  compaction_ = compaction;
  lateral_ = lateral;
  fold_ = fold;
  if (!on())
    return;
  if (compaction_)
    reached_ = layerBases(strata);
  surfaces_ = written;
  shifts_.assign(surfaces_.size(), Grid(size(top), arma::fill::zeros));
  cut_.assign(surfaces_.size(), ByteGrid(size(top), arma::fill::zeros));
  if (lateral_) {
    written_ = written;
    offx_.assign(surfaces_.size(), Grid(size(top), arma::fill::zeros));
    offy_ = offx_;
  }
}

void Horizons::beginStep(const Grid& top) {
  if (compaction_)
    lowest_ = top;
}

void Horizons::afterProcess(const Grid& top) {
  if (compaction_)
    lowest_ = arma::min(lowest_, top);
}

void Horizons::raise(const Grid& dz) {
  if (compaction_)
    lowest_ += dz; // Same frame as the surface
}

void Horizons::compact(Grid& top, Strata& strata,
  const CompactionInput& in, const Grid& tectonics) {
  compactColumns(top, strata, reached_, lowest_, in, surfaces_,
    tectonics, shifts_, cut_);
}

void Horizons::move(const vector<int>& src, const Grid& told,
  double cellside, int nx) {
  for (Grid& g : reached_)
    moveWithColumns(g, src, told, false);
  if (lowest_.n_elem == told.n_elem)
    moveWithColumns(lowest_, src, told, false);
  for (size_t k = 0; k < surfaces_.size(); k++) {
    moveWithColumns(surfaces_[k], src, told, true);
    moveWithColumns(shifts_[k], src, told, false);
    ByteGrid c = cut_[k];
    for (size_t i = 0; i < c.n_elem; i++)
      cut_[k][i] = c[src[i]];
    moveWithColumns(offx_[k], src, told, false);
    moveWithColumns(offy_[k], src, told, false);
    for (size_t i = 0; i < c.n_elem; i++) {
      int dx = (int)i % nx - src[i] % nx;
      int dy = (int)i / nx - src[i] / nx;
      offx_[k][i] = (double)((double)offx_[k][i] + dx * cellside);
      offy_[k][i] = (double)((double)offy_[k][i] + dy * cellside);
    }
  }
}

void Horizons::stretched(long node, const double* factor,
  const Strata& strata) {
  for (size_t k = 0; k < reached_.size(); k++)
    if (reached_[k][node] > 0)
      reached_[k][node] += strata.thickness(node, (int)k + 1) *
        (factor[k] - 1.0);
}

void Horizons::fold(const Grid& top,
  const std::function<double(int, int, double)>& down) {
  int nx = (int)top.n_rows, ny = (int)top.n_cols;
  for (size_t k = 0; k < surfaces_.size(); k++)
    for (int iy = 0; iy < ny; iy++)
      for (int ix = 0; ix < nx; ix++) {
        if (cut_[k](ix, iy))
          continue;
        double depth = (double)top(ix, iy) - surfaces_[k](ix, iy) +
          shifts_[k](ix, iy);
        if (depth <= 0)
          continue;
        shifts_[k](ix, iy) = (double)((double)shifts_[k](ix, iy) +
          down(ix, iy, depth));
      }
}

void Horizons::add(const Grid& surface) {
  if (!on())
    return;
  surfaces_.push_back(surface);
  shifts_.emplace_back(size(surface), arma::fill::zeros);
  cut_.emplace_back(size(surface), arma::fill::zeros);
  if (lateral_) {
    written_.push_back(surface);
    offx_.emplace_back(size(surface), arma::fill::zeros);
    offy_.emplace_back(size(surface), arma::fill::zeros);
  }
}

void Horizons::write(ResultFile& out) const {
  if (!on() || shifts_.empty())
    return;
  // With lateral motion: the surface as written less the horizon now at
  // that node (moved with the columns)
  Volume shift(shifts_[0].n_rows, shifts_[0].n_cols, shifts_.size());
  for (size_t k = 0; k < shifts_.size(); k++)
    shift.slice(k) = lateral_ ?
      Grid(written_[k] - surfaces_[k] + shifts_[k]) : shifts_[k];
  out.put("HORIZON_SHIFT", shift);
  if (!lateral_)
    return;
  for (size_t k = 0; k < offx_.size(); k++)
    shift.slice(k) = offx_[k];
  out.put("HORIZON_DX", shift);
  for (size_t k = 0; k < offy_.size(); k++)
    shift.slice(k) = offy_[k];
  out.put("HORIZON_DY", shift);
}

void Horizons::save(StateWriter& w) const {
  w.put(reached_);
  w.put(lowest_);
  w.put(surfaces_);
  w.put(shifts_);
  w.put(cut_);
  w.put(written_);
  w.put(offx_);
  w.put(offy_);
}

void Horizons::load(StateReader& r) {
  r.get(reached_);
  r.get(lowest_);
  r.get(surfaces_);
  r.get(shifts_);
  r.get(cut_);
  r.get(written_);
  r.get(offx_);
  r.get(offy_);
}

} // namespace stdsa

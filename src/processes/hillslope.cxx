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
    Hillslope diffusion of the land
\*---------------------------------------------------------------------------*/

#include "hillslope.h"
#include "../model/stability.h"

#include <algorithm>
#include <cmath>
#include <vector>

namespace stdsa {

namespace {

const double kMaxRatio = 0.95; // Highest (S / Sc)^2 of non-linear creep
const int kMaxSubsteps = 2000;

/// Flux per m of width and per unit of slope (m2/ka) at slope s
double diffusivityAt(double s, const HillslopeInput& in) {
  if (in.critical_slope <= 0)
    return in.diffusivity;
  double r = s / in.critical_slope;
  return in.diffusivity / (1.0 - std::min(r * r, kMaxRatio));
}

} // namespace

void diffuseHillslopes(Grid& top, ColumnGrid& columns, float cellside,
  float duration, float sealevel, const HillslopeInput& in, double& moved,
  double& to_sea, Stability* st) {
  int nx = (int)top.n_rows, ny = (int)top.n_cols;
  if (duration <= 0 || nx < 1 || ny < 1)
    return;
  const int dx[4] = {1, -1, 0, 0};
  const int dy[4] = {0, 0, 1, -1};
  double cs = cellside, area = cs * cs;

  // Sub-steps: diffusivity * dt / cs^2 at most 1/4 for the steepest slope
  // at the start of the step (rechecked in every sub-step below)
  double kmax = in.diffusivity;
  for (int iy = 0; iy < ny; iy++)
    for (int ix = 0; ix < nx; ix++) {
      if (top(ix, iy) < sealevel)
        continue;
      for (int d = 0; d < 4; d++) {
        int jx = ix + dx[d], jy = iy + dy[d];
        if (jx < 0 || jx >= nx || jy < 0 || jy >= ny)
          continue;
        double s = ((double)top(ix, iy) - top(jx, jy)) / cs;
        if (s > 0)
          kmax = std::max(kmax, diffusivityAt(s, in));
      }
    }
  double number = kmax * duration / area; // Over the whole step
  double need = std::ceil(4.0 * number);
  if (st != nullptr && st->diffusionNumber() > 0)
    need = std::max(need, std::ceil(number / st->diffusionNumber()));
  int most = st != nullptr ? st->cap(kMaxSubsteps) : kMaxSubsteps;
  int nsub = need > most ? most : (int)need;
  nsub = std::max(nsub, 1);
  double dt = (double)duration / nsub;
  if (st != nullptr)
    st->record(Scheme::Hillslope, nsub, number / nsub, 0.25, need);
  long long limited = 0;

  int nsed = SedColumn::numSediments();
  int n = nx * ny;
  std::vector<double> out(n), share(4 * n);
  std::vector<float> load(nsed), inload((size_t)n * nsed);
  for (int sub = 0; sub < nsub; sub++) {
    // Volume each land node gives to each lower neighbour
    std::fill(out.begin(), out.end(), 0.0);
    std::fill(share.begin(), share.end(), 0.0);
    for (int iy = 0; iy < ny; iy++)
      for (int ix = 0; ix < nx; ix++) {
        if (top(ix, iy) < sealevel)
          continue;
        int i = iy * nx + ix;
        for (int d = 0; d < 4; d++) {
          int jx = ix + dx[d], jy = iy + dy[d];
          if (jx < 0 || jx >= nx || jy < 0 || jy >= ny)
            continue;
          double s = ((double)top(ix, iy) - top(jx, jy)) / cs;
          if (s <= 0)
            continue;
          double v = diffusivityAt(s, in) * s * cs * dt; // m3
          share[4 * i + d] = v;
          out[i] += v;
        }
        // Never more than a quarter of the drop to the lowest neighbour
        // per neighbour (keeps the scheme stable if the slopes steepened)
        double lim = 0;
        for (int d = 0; d < 4; d++) {
          int jx = ix + dx[d], jy = iy + dy[d];
          if (jx < 0 || jx >= nx || jy < 0 || jy >= ny)
            continue;
          lim = std::max(lim, ((double)top(ix, iy) - top(jx, jy)) / 4.0);
        }
        double cap = lim * area;
        if (out[i] > cap && out[i] > 0) {
          limited++;
          double f = cap / out[i];
          for (int d = 0; d < 4; d++)
            share[4 * i + d] *= f;
          out[i] = cap;
        }
      }
    // Erode the givers, then lay the ground down where it arrives
    std::fill(inload.begin(), inload.end(), 0.0F);
    for (int i = 0; i < n; i++) {
      if (out[i] <= 0)
        continue;
      int ix = i % nx, iy = i / nx;
      std::fill(load.begin(), load.end(), 0.0F);
      float thick = (float)(out[i] / area);
      columns(ix, iy).erodeThickness(load.data(), thick);
      top(ix, iy) -= thick;
      float total = SedColumn::sum(load.data());
      if (total <= 0)
        continue;
      for (int d = 0; d < 4; d++) {
        double v = share[4 * i + d];
        if (v <= 0)
          continue;
        int j = (iy + dy[d]) * nx + ix + dx[d];
        float f = (float)(v / out[i]);
        SedColumn::addMult(&inload[(size_t)j * nsed], load.data(), f);
      }
    }
    for (int j = 0; j < n; j++) {
      float* l = &inload[(size_t)j * nsed];
      float t = SedColumn::sum(l);
      if (t <= 0)
        continue;
      int jx = j % nx, jy = j / nx;
      bool sea = top(jx, jy) < sealevel;
      columns(jx, jy).depositAll(l);
      top(jx, jy) += t;
      moved += (double)t * area;
      if (sea)
        to_sea += (double)t * area;
    }
  }
  if (st != nullptr && limited > 0)
    st->limited(Scheme::Hillslope, limited);
}

} // namespace stdsa

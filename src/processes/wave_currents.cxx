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
    Wave-induced longshore currents and the sediment they carry
\*---------------------------------------------------------------------------*/

#include "wave_currents.h"
#include "../core/grid_ops.h"

#include <algorithm>
#include <cmath>
#include <vector>

using namespace std;

namespace stdsa {

namespace {

constexpr int kEnergyPasses = 10; // Smoothing passes for the wave energy
constexpr int kContourPasses = 4; // Smoothing passes for the contours
constexpr int kDrivePasses = 2; // Smoothing passes for the drive
constexpr float kMaxSpeed = 2.0F; // m/s
constexpr float kMaxThickIncrement = 0.1F; // m moved per increment, at most
constexpr int kMaxIncrements = 5000;

} // namespace

void waveCurrentDrive(const Grid& top, float sealevel, float factor,
  const Grid& energy_x, const Grid& energy_y, Grid& drivex, Grid& drivey) {
  int nx = (int)top.n_rows;
  int ny = (int)top.n_cols;
  drivex.zeros(nx, ny);
  drivey.zeros(nx, ny);
  if (factor <= 0 || energy_x.n_rows != (unsigned)nx ||
    energy_x.n_cols != (unsigned)ny)
    return;

  // Depth contours from a smoothed surface; the wave energy smoothed too,
  // as refraction gathers it into narrow rays
  Grid ztop = top;
  for (int i = 0; i < kContourPasses; i++)
    ztop = smooth5(ztop);
  Grid sex = energy_x;
  Grid sey = energy_y;
  for (int i = 0; i < kEnergyPasses; i++) {
    sex = smooth5(sex);
    sey = smooth5(sey);
  }

  for (int iy = 0; iy < ny; iy++) {
    int iys = iy > 0 ? iy - 1 : iy;
    int iyn = iy < ny - 1 ? iy + 1 : iy;
    for (int ix = 0; ix < nx; ix++) {
      if (top(ix, iy) >= sealevel)
        continue;
      float ex = sex(ix, iy);
      float ey = sey(ix, iy);
      float emod = sqrt(ex * ex + ey * ey);
      if (emod <= 0)
        continue;
      int ixw = ix > 0 ? ix - 1 : ix;
      int ixe = ix < nx - 1 ? ix + 1 : ix;
      // Shore normal: up the slope
      float gx = (ztop(ixe, iy) - ztop(ixw, iy)) / (float)(ixe - ixw);
      float gy = (ztop(ix, iyn) - ztop(ix, iys)) / (float)(iyn - iys);
      float gmod = sqrt(gx * gx + gy * gy);
      if (gmod <= 1.0E-6F) // Flat: no shore direction
        continue;
      float nxu = gx / gmod;
      float nyu = gy / gmod;
      float en = ex * nxu + ey * nyu; // Onshore part of the energy
      float tx = ex - en * nxu; // Alongshore part
      float ty = ey - en * nyu;
      float cosang = fabs(en) / emod;
      drivex(ix, iy) = factor * tx * cosang;
      drivey(ix, iy) = factor * ty * cosang;
    }
  }

  for (int i = 0; i < kDrivePasses; i++) {
    drivex = smooth5(drivex);
    drivey = smooth5(drivey);
  }
  for (int iy = 0; iy < ny; iy++) {
    for (int ix = 0; ix < nx; ix++) {
      if (top(ix, iy) >= sealevel) {
        drivex(ix, iy) = 0;
        drivey(ix, iy) = 0;
      }
    }
  }
}

void surfZoneCurrent(float depth, float max_depth, float drivex,
  float drivey, float& vx, float& vy) {
  if (depth <= 0 || depth >= max_depth) {
    vx = 0;
    vy = 0;
    return;
  }
  float taper = 1.0F - depth / max_depth;
  vx = drivex * taper;
  vy = drivey * taper;
  float speed = sqrt(vx * vx + vy * vy);
  if (speed > kMaxSpeed) {
    vx *= kMaxSpeed / speed;
    vy *= kMaxSpeed / speed;
  }
}

void waveCurrentMap(const Grid& top, float sealevel, float max_depth,
  const Grid& drivex, const Grid& drivey, Grid& curvx, Grid& curvy) {
  curvx.zeros(size(top));
  curvy.zeros(size(top));
  if (drivex.n_elem != top.n_elem)
    return;
  for (size_t i = 0; i < top.n_elem; i++)
    surfZoneCurrent(sealevel - top[i], max_depth, drivex[i], drivey[i],
      curvx[i], curvy[i]);
}

void moveByWaveCurrents(Grid& top, ColumnGrid& columns, float cellside,
  float timebeg, float timeend, float sealevel, float max_depth,
  float sed_factor, const Grid& drivex, const Grid& drivey, double& lost,
  double& gained) {
  int nx = (int)top.n_rows;
  int ny = (int)top.n_cols;
  float duration = timeend - timebeg;
  if (sed_factor <= 0 || max_depth <= 0 || duration <= 0 ||
    drivex.n_rows != (unsigned)nx || drivex.n_cols != (unsigned)ny)
    return;

  // Nodes with a drive that are in the surf zone or may get into it in the
  // step (less than twice max_depth deep), and the fastest current now
  vector<int> active;
  float vmax = 0;
  for (int iy = 0; iy < ny; iy++) {
    for (int ix = 0; ix < nx; ix++) {
      float dx = drivex(ix, iy), dy = drivey(ix, iy);
      float depth = sealevel - top(ix, iy);
      if (fabs(dx) + fabs(dy) <= 0 || depth >= 2.0F * max_depth)
        continue;
      active.push_back(iy * nx + ix);
      float vx = 0, vy = 0;
      surfZoneCurrent(depth, max_depth, dx, dy, vx, vy);
      vmax = max(vmax, fabs(vx) + fabs(vy));
    }
  }
  float thickmax = sed_factor * vmax * duration / cellside;
  if (thickmax <= 0)
    return;
  int nsteps = (int)ceil(thickmax / kMaxThickIncrement);
  nsteps = min(max(nsteps, 5), kMaxIncrements);
  float coeff = sed_factor * duration / (cellside * (float)nsteps);
  // erode() takes an equivalent thickness (thickness / transportability):
  // the most transportable sediment moves the full thickness, the others less
  float equiv_per_thick = 1.0F / SedColumn::maxTrans();

  int nsed = SedColumn::numSediments();
  size_t nact = active.size();
  vector<float> loads(nact * nsed);
  vector<float> vel(2 * nact); // Current of each active node
  vector<float> part(nsed);
  double cellarea = (double)cellside * cellside;

  // A layer of its own for the moved sediment, and a working top layer
  columns.addEmptyLayer();
  columns.addEmptyLayer();

  for (int inct = 0; inct < nsteps; inct++) {
    fill(loads.begin(), loads.end(), 0.0F);
    // Current at the present depth, then erode
    for (size_t ia = 0; ia < nact; ia++) {
      int ix = active[ia] % nx;
      int iy = active[ia] / nx;
      float& vx = vel[2 * ia];
      float& vy = vel[2 * ia + 1];
      surfZoneCurrent(sealevel - top(ix, iy), max_depth, drivex(ix, iy),
        drivey(ix, iy), vx, vy);
      float thick = (fabs(vx) + fabs(vy)) * coeff;
      if (thick <= 0)
        continue;
      float* load = &loads[ia * nsed];
      top(ix, iy) += columns(ix, iy).erode(load, thick * equiv_per_thick,
        true, thick);
    }
    // Pass on to the downstream neighbours
    for (size_t ia = 0; ia < nact; ia++) {
      int ix = active[ia] % nx;
      int iy = active[ia] / nx;
      float vx = vel[2 * ia];
      float vy = vel[2 * ia + 1];
      float speed = fabs(vx) + fabs(vy);
      if (speed <= 0)
        continue;
      float* load = &loads[ia * nsed];
      const int ixto[2] = {vx > 0 ? ix + 1 : ix - 1, ix};
      const int iyto[2] = {iy, vy > 0 ? iy + 1 : iy - 1};
      const int ixfm[2] = {vx > 0 ? ix - 1 : ix + 1, ix};
      const int iyfm[2] = {iy, vy > 0 ? iy - 1 : iy + 1};
      const float frac[2] = {fabs(vx) / speed, fabs(vy) / speed};
      for (int k = 0; k < 2; k++) {
        if (frac[k] <= 0)
          continue;
        SedColumn::copy(part.data(), load);
        SedColumn::mult(part.data(), frac[k]);
        if (ixfm[k] < 0 || ixfm[k] >= nx || iyfm[k] < 0 || iyfm[k] >= ny) {
          // Coming in over the edge: the same load from outside
          vector<float> inflow(part);
          for (int is = 0; is < nsed; is++)
            gained += (double)inflow[is] * cellarea;
          top(ix, iy) += columns(ix, iy).depositAll(inflow.data());
        }
        int ixd = ixto[k], iyd = iyto[k];
        if (ixd < 0 || ixd >= nx || iyd < 0 || iyd >= ny) { // Over the edge
          for (int is = 0; is < nsed; is++)
            lost += (double)part[is] * cellarea;
          continue;
        }
        if (top(ixd, iyd) >= sealevel) { // Dry: stays here
          ixd = ix;
          iyd = iy;
        }
        top(ixd, iyd) += columns(ixd, iyd).depositAll(part.data());
      }
    }
  }
  // The moved sediment, in the working top layer (eroded first within the
  // step), goes into the layer below
  columns.mergeTopLayer();
  columns.removeTopLayer(); // Remove the working top layer
}

} // namespace stdsa

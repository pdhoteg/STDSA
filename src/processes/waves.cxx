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
    Wave energy (refraction, dissipation) and its vectors
\*---------------------------------------------------------------------------*/

#include "waves.h"
#include "../core/grid_ops.h"
#include "../core/detmath.h"

#include <algorithm>
#include <cassert>
#include <cmath>
#include <iostream>

using namespace std;

namespace stdsa {

////////////////////////////////////////////////////////////////////////////////

// GEOLOGIC PROCESSES

/// Waves
bool simulateWaves(Grid& top, // top (updated)
  ColumnGrid& columns, // sediments (updated)
  float cellside, // cell side in m
  float timebeg, float timeend, // times in ka
  const Curve& time_sealevel_curve, // sea level curve
  const WaveInput& in, // wave settings
  Grid& energy_w, // wave energy (updated)
  Grid& energy_x, // wave energy vector (updated)
  Grid& energy_y) {

  // Check
  size_t numgroups = in.factor.size();
  if (in.time_curve.size() != numgroups) {
    cerr << "ERROR: waves: settings do not match the number of groups" << endl;
    return false;
  }

  float duration = timeend - timebeg;
  float time = (timebeg + timeend) / 2.0F;
  float sealevel_start = interpolateValue(time_sealevel_curve, timebeg, 0.0F);
  float sealevel_end = interpolateValue(time_sealevel_curve, timeend, 0.0F);

  float sea_level = (sealevel_start + sealevel_end) / 2.0F;

  for (int igroup = 0; igroup < numgroups; igroup++) {
    bool ok = waveGroup(top, // top (updated)
      cellside, // cell side in m
      sea_level,
      time,
      in.factor(igroup), // Dimensionless wave process intensity
      in.sources[igroup], // sources (3+nsed_-col: x, y, water, sedn)
      in.time_curve[igroup], // time-wave curve
      energy_w, // energy to add to (updated)
      energy_x, energy_y); // Energy vector averaged
    if (!ok) {
      cerr << "ERROR: waves failed in group " << igroup + 1 << endl;
      return false;
    }
  }

  return true;
}

bool waveGroup(Grid& top, // top (updated)
  float cellside, // cell side in m
  float sea_level, // sea level
  float time, // time [ka]
  float wave_factor, // factor
  const Grid& wave_sources, // sources (3-col: azim, amplit, period)
  const Curve& time_wave_curve,
  Grid& energy_w, // energy (updated)
  Grid& energy_x, // wave energy vector accumulated (updated)
  Grid& energy_y) {

  float wave_factor_time = interpolateValue(time_wave_curve, time, 1.0F) * wave_factor;

  int numsrcs = (int)wave_sources.n_cols;
  if (numsrcs <= 0) {
    cerr << "ERROR: waves: a group has no sources" << endl;
    return false;
  }
  for (int isrc = 0; isrc < numsrcs; isrc++) {
    waveSource(top, // top (updated)
      cellside, // cell side in m
      sea_level, // sea level
      wave_factor_time, // factor
      wave_sources.col(isrc), // time-wave curve
      energy_w,
      energy_x, energy_y);
  }

  return true;
}

bool waveSource(Grid& top, // top (updated)
  float cellside, // cell side in m
  float sea_level, // sea level
  float wave_factor_time, // factor
  const Vec& wave_source, // source (3-col: azim, amplit, period)
  Grid& energy_w, // energy (updated)
  Grid& energy_x, // wave energy vector accumulated (updated)
  Grid& energy_y) {

  float azim = wave_source[0] - 180.0F; // Relative to south
  float height = wave_source[1] * wave_factor_time;
  float period = wave_source[2];

  // Grid conversion (rotate counterclockwise azim degrees)
  Grid rotgrid;
  // Waves come from South in new grid
  bool ok = rotateGrid(top, azim, rotgrid);

  Grid orthoerg; // Allocated in wavePowerOrtho(...)
  Grid orthoaz; // Allocated in wavePowerOrtho(...)
  wavePowerOrtho(rotgrid, // top [m]
    cellside, sea_level, // cell side [m], sea level [m]
    height, period, // wave height [m], wave period [s]
    orthoerg, orthoaz);

  // Restore rotation to energy grid of this source and accumulate
  // The vectors below use the energy of this source only (srcerg)
  Grid srcerg(size(top), arma::fill::zeros);
  ok = unRotateGridAccum(srcerg, azim, orthoerg);
  energy_w += srcerg;

  // Restore rotation to energy vector grid and accumulate
  Grid ergaz;
  // Allocate energy azimuth grid
  ergaz.set_size(size(top));
  // Unrotate azimuth values (add azim)
  ok = unRotateAngleGrid(ergaz, azim, orthoaz);
  // Note: Wave azimuth is opposite to wave source direction
  addRadialToCartesian(energy_x, energy_y, ergaz, srcerg);

  return true;
}

/// Find power dissipation in orthogonal grid
void wavePowerOrtho(const Grid& orthotop, // top [m]
  float cellside, float sea_level, // cell side [m], sea level [m]
  float wheight, float wperiod, // wave height [m], wave period [s]
  Grid& orthoerg, // power dissipated (W/m^2) (result)
  Grid& orthoaz) { // wave azimuth [deg] (result)

  // Allocate result energy grid
  orthoerg.set_size(size(orthotop));
  orthoaz.set_size(size(orthotop));

  // Allocate matrix of wave velocities and populate
  Grid wavevel;
  wavevel.set_size(size(orthotop));
  bool ok = waveVelField(orthotop, sea_level, wperiod, wavevel);

  int nx = orthotop.n_rows;
  int ny = orthotop.n_cols;
  vector<float> ergline(nx, 1.0F); // Initial power per unit length
  vector<float> xtemp(nx, 1.0F); // Temporary x position for shifting
  cumSum(xtemp);

  float k = 0.01F; // 0.0001F; // Attenuation constant (high => more attenuation)
  float rad2deg = 180.0F / 3.1415926F;

  // Deep celerity [m/s]
  float cel_deep = 9.81F * wperiod * wperiod / 6.28F;
  // Wave length in deep water [m]
  float wlen_deep = cel_deep * wperiod;
  // Deep-water limit of movement (wave base)

  // Assign 0 to emerged cells
  for (int ix = 0; ix < nx; ix++) { // Loop per each element of ergline
    if (orthotop(ix, 0) - sea_level > 0)
      ergline[ix] = 0;
  } // for (int ix = 0; ix < nx; ix++)

  for (int iy = 0; iy < ny; iy++) { // Loop as ergline advances
    // Refract (move energy sideways)
    for (int ix = 0; ix < nx; ix++) { // Loop per each element of ergline
      //   Find longitudinal velocity vy and transverse velocity change dvx
      //   Direction relative to north is atan2(dvx, vy) * rad2deg
      //   vy is wavevel[iy][ix]
      float vleft  = ix <= 0      ? wavevel(ix, iy) : wavevel(ix - 1, iy);
      float vright = ix >= nx - 1 ? wavevel(ix, iy) : wavevel(ix + 1, iy);
      float dvx = vleft - vright;
      if (ix > 0 && ix < nx - 1)
        dvx /= 2.0f; // If not first or last, we are using 2 cells

      // Set wave azimuth
      orthoaz(ix, iy) = dm::atan2(dvx, wavevel(ix, iy)) * rad2deg;

      float dx = wavevel(ix, iy) > 0 ? dx = dvx / wavevel(ix, iy) : 0;
      // Limit movement if a node in the way is dry
      if (dx > 1.0F) {
        for (int i = 1; i <= min((int)floor(dx), nx-ix-1); i++) {
          if (orthotop(ix + i, iy) > sea_level) {
            dx = (float)i;
            break;
          }
        }
      }
      else if (dx < -1.0F) {
        for (int i = -1; i >= max((int)ceil(dx), -ix); i--) {
          if (orthotop(ix + i, iy) > sea_level) {
            dx = (float)i;
            break;
          }
        }
      }
      xtemp[ix] += dx; // Set new position of point

    }
    // Shift energy
    shiftWaveEnergy(xtemp, ergline);
    // Dissipate
    for (int ix = 0; ix < nx; ix++) { // Loop per each element of ergline

      float depnew = sea_level - orthotop(ix, iy);
      float depold = iy > 0 ? sea_level - orthotop(ix, iy - 1) : depnew;
      float depmean = (depold + depnew) / 2.0F;
      float energy_new = 0; // New transported energy (power per unit crest length)
      if (depnew > 0 && depmean > 0) {
        // Wave length corrected for depth
        float wlen = wlen_deep * waveVel(wperiod, depmean) / cel_deep;
        float r = (float)dm::exp(-6.28f * depmean / wlen); // Relative amplitude method
        energy_new = ergline[ix] * (float)dm::exp(-cellside * r * k); // Transmitted
        orthoerg(ix, iy) = ergline[ix] - energy_new; // Dissipated
        ergline[ix] = energy_new;
      }
      else { // Dry
        orthoerg(ix, iy) = ergline[ix];
        ergline[ix] = 0;
      }

    } // for (int ix = 0; ix < nx; ix++)
  } // for (int iy = 0; iy < ny; iy++)

  // Multiply by original power (power per length [W/m])
  float ppd = 480.0F * wheight * wheight * wperiod;
  orthoerg *= ppd;
}

///  Find wave velocity as a function of period and depth
float waveVel(float wperiod, float depth) {
  if (depth <= 0)
    return 0;
  float deepc = 9.81f / 6.28f * wperiod; // Deep celerity
  float wlen = deepc * wperiod; // Wave length
  float wnum = 6.28f / wlen; // Wave number
  return sqrt(9.81f / wnum * dm::tanh(wnum * depth));
}

///  Find wave velocity field as a function of period and depth
bool waveVelField(const Grid& top, float sealevel,
  float wperiod, Grid& wavevel) {
  // Check dimensions
  int nx = top.n_rows;
  int ny = top.n_cols;
  if (nx <= 0 || ny <= 0)
    return false;
  int nxv = wavevel.n_rows;
  int nyv = wavevel.n_cols;
  if (nxv != nx || nyv != ny)
    return false;

  float deepc = 9.81f / 6.28f * wperiod; // Deep celerity
  float wlen = deepc * wperiod; // Wave length
  float wnum = 6.28f / wlen; // Wave number

  for (int iy = 0; iy < ny; iy++) {
    for (int ix = 0; ix < nx; ix++) {
      float depth = sealevel - top(ix, iy);
      wavevel(ix, iy) = depth <= 0 ? 0 :
        wavevel(ix, iy) = sqrt(9.81f / wnum * dm::tanh(wnum * depth));
    }
  }

  return true;
}

/// Interpolate shifted entire vector of float (used for wave energy)
/// Add one linear segment of wave energy, from value va at xa to vb at xb,
/// to the nodes it overlaps (node i covers i - 0.5 to i + 0.5). The segment
/// holds (va + vb) / 2, shared in proportion to the linear profile; parts
/// outside -0.5 to n - 0.5 leave the grid
static void addWaveSegment(float xa, float va, float xb, float vb,
  vector<float>& vals) {
  int nx = (int)vals.size();
  if (xa > xb) {
    swap(xa, xb);
    swap(va, vb);
  }
  float length = xb - xa;
  if (length <= 0) { // Point
    int i = (int)floor(xa + 0.5F);
    if (i >= 0 && i < nx)
      vals[i] += (va + vb) / 2.0F;
    return;
  }
  float ca = max(xa, -0.5F); // Clipped to grid
  float cb = min(xb, (float)nx - 0.5F);
  if (ca >= cb)
    return; // Outside
  int ibeg = max((int)floor(ca + 0.5F), 0);
  int iend = min((int)floor(cb + 0.5F), nx - 1);
  for (int i = ibeg; i <= iend; i++) {
    float s0 = max(ca, (float)i - 0.5F);
    float s1 = min(cb, (float)i + 0.5F);
    if (s1 <= s0)
      continue;
    float z0 = va + (vb - va) * (s0 - xa) / length;
    float z1 = va + (vb - va) * (s1 - xa) / length;
    vals[i] += (z0 + z1) / 2.0F * (s1 - s0) / length;
  }
}

/// Shift wave energy to new ray positions and resample at the nodes
/// Each end ray has a half segment beyond it, so energy is conserved except
/// what leaves the grid
void shiftWaveEnergy(vector<float>& xpos, vector<float>& vals) {
  // xpos: new position of each value point, not necessarily ordered
  //       (original is 0, 1, ...n-1)
  // vals: on entry the values at the shifted positions, on return the
  //       values at the original regular positions

  assert(xpos.size() == vals.size());
  int nx = (int)vals.size();
  if (nx == 0)
    return;
  if (nx == 1) {
    xpos[0] = 0;
    return;
  }

  vector<float> valsnew(vals.size(), 0); // New values, initialized to 0

  // Segments between consecutive rays
  for (int ix = 1; ix < nx; ix++)
    addWaveSegment(xpos[ix - 1], vals[ix - 1], xpos[ix], vals[ix], valsnew);
  // Half segments beyond the end rays (half of their value)
  addWaveSegment(xpos[0] - 0.5F, vals[0] / 2.0F, xpos[0], vals[0] / 2.0F,
    valsnew);
  addWaveSegment(xpos[nx - 1], vals[nx - 1] / 2.0F, xpos[nx - 1] + 0.5F,
    vals[nx - 1] / 2.0F, valsnew);

  // Assign vals and reassign xpos to regular increasing values
  for (int ix = 0; ix < nx; ix++) {
    vals[ix] = valsnew[ix];
    xpos[ix] = (float)ix;
  }
}

} // namespace stdsa

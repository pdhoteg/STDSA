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
    Tides
\*---------------------------------------------------------------------------*/

#include "tides.h"
#include "../model/stability.h"
#include "../core/five_point.h"
#include "../core/loads.h"

#include <algorithm>

#include <cmath>
#include <vector>

namespace stdsa {

namespace {

const int kMaxPasses = 2000; // Spreading passes of the load, at most
const double kTinyLoad = 1.0E-7; // Load (m) below which it is laid down
const double kMinDepth = 0.1; // Smallest mean water depth (m)
const double kPi = 3.14159265358979323846;
const double kGravity = 9.81; // m/s2
const int kDx[4] = {1, -1, 0, 0};
const int kDy[4] = {0, 0, 1, -1};

} // namespace

bool tidalCurrents(const Grid& top, double cellside, double sealevel,
  double range, double period, double open_depth, TidalCurrents& out) {
  int nx = (int)top.n_rows, ny = (int)top.n_cols, n = nx * ny;
  double hw = sealevel + 0.5 * range, lw = sealevel - 0.5 * range;
  double open = sealevel - open_depth;
  double area = cellside * cellside;
  double half = period * 3600.0 / 2.0; // Half period (s)
  out.nodes.clear();
  out.depth.assign(n, 0.0);
  out.flow.assign(n, 0.0);
  out.velocity.zeros(nx, ny);

  // The open sea: deep nodes, or else the wet nodes on the edges
  std::vector<char> sea(n, 0), joined(n, 0);
  std::vector<int> reached;
  for (int i = 0; i < n; i++)
    if (top[i] < hw && top[i] < open)
      sea[i] = 1;
  if (std::find(sea.begin(), sea.end(), 1) == sea.end())
    for (int i = 0; i < n; i++) {
      int ix = i % nx, iy = i / nx;
      if (top[i] < hw && (ix == 0 || iy == 0 || ix == nx - 1 ||
          iy == ny - 1))
        sea[i] = 1;
    }
  // Water that high water joins with it: ponds have no tide
  for (int i = 0; i < n; i++)
    if (sea[i]) {
      joined[i] = 1;
      reached.push_back(i);
    }
  for (size_t k = 0; k < reached.size(); k++) {
    int ix = reached[k] % nx, iy = reached[k] / nx;
    for (int d = 0; d < 4; d++) {
      int jx = ix + kDx[d], jy = iy + kDy[d];
      if (jx < 0 || jx >= nx || jy < 0 || jy >= ny)
        continue;
      int j = jy * nx + jx;
      if (joined[j] || top[j] >= hw)
        continue;
      joined[j] = 1;
      reached.push_back(j);
    }
  }
  for (int i = 0; i < n; i++)
    if (joined[i]) {
      out.nodes.push_back(i);
      // Mean water depth over the tide
      double z = top[i];
      double h = 0.5 * (hw - (z > lw ? z : lw)) + (z < lw ? lw - z : 0.0);
      out.depth[i] = h < kMinDepth ? kMinDepth : h;
    }

  // Surface e of the water from the balance of each node: what flows out
  // over its sides is the water it stores between low and high water, over
  // half a period. The flow over a side is h^2 times the fall of e (linear
  // friction), up to a factor that is the same everywhere and drops out;
  // h^2 of a side is the harmonic mean of its two nodes. e = 0 in the open
  // sea.
  std::vector<double> east(n, 0.0), north(n, 0.0), stored(n, 0.0), e;
  FivePoint m(nx, ny);
  auto side = [&](int i, int j) {
    if (!joined[i] || !joined[j] || (sea[i] && sea[j]))
      return 0.0;
    double a = out.depth[i] * out.depth[i], b = out.depth[j] * out.depth[j];
    return 2.0 * a * b / (a + b);
  };
  for (int i = 0; i < n; i++) {
    int ix = i % nx;
    if (ix + 1 < nx) {
      east[i] = side(i, i + 1);
      m.diag[i] += east[i];
      m.diag[i + 1] += east[i];
      if (!sea[i] && !sea[i + 1])
        m.east[i] = east[i];
    }
    if (i + nx < n) {
      north[i] = side(i, i + nx);
      m.diag[i] += north[i];
      m.diag[i + nx] += north[i];
      if (!sea[i] && !sea[i + nx])
        m.north[i] = north[i];
    }
  }
  for (int i = 0; i < n; i++) {
    if (!joined[i] || sea[i]) {
      m.diag[i] = 1.0;
      continue;
    }
    double z = top[i];
    stored[i] = area * (hw - (z > lw ? z : lw)) / half;
  }
  m.factor();
  if (!m.solve(stored, e))
    return false;

  // Flow through a node: the mean of its two sides in x and in y. Peak
  // velocity over the mean depth, at most the critical velocity sqrt(g h)
  // (tidal flow is subcritical); no currents are modelled in the open sea
  for (int i : out.nodes) {
    if (sea[i])
      continue;
    int ix = i % nx;
    double w = ix > 0 ? east[i - 1] * (e[i - 1] - e[i]) : 0.0;
    double o = ix + 1 < nx ? east[i] * (e[i] - e[i + 1]) : 0.0;
    double s = i >= nx ? north[i - nx] * (e[i - nx] - e[i]) : 0.0;
    double t = i + nx < n ? north[i] * (e[i] - e[i + nx]) : 0.0;
    double qx = 0.5 * (w + o), qy = 0.5 * (s + t);
    out.flow[i] = kPi / 2 * std::sqrt(qx * qx + qy * qy) / cellside;
    double u = out.flow[i] / out.depth[i];
    out.velocity[i] = std::min(u, std::sqrt(kGravity * out.depth[i]));
  }
  return true;
}

bool moveByTides(Grid& top, Strata& strata, double cellside,
  double timebeg, double timeend, double sealevel, const Vec& settling,
  const TideInput& in, Grid& velocity, TideTotals& totals,
  std::string& error, Stability* st) {
  int nx = (int)top.n_rows, ny = (int)top.n_cols, n = nx * ny;
  velocity.zeros(nx, ny);
  int nsed = strata.types();
  double duration = timeend - timebeg;
  if (n == 0 || !(duration > 0) || (int)in.critical_velocity.n_elem != nsed)
    return true;
  double range = in.range;
  if (!in.time_curve.empty())
    range *= (double)in.time_curve.stepMean(timebeg, timeend,
      1.0);
  if (!(range > 0))
    return true;
  double hw = sealevel + 0.5 * range;
  double cs = cellside, area = cs * cs;
  double half = in.period * 3600.0 / 2.0; // Half period (s)
  TidalCurrents tide;
  if (!tidalCurrents(top, cs, sealevel, range, in.period, in.open_depth, tide)) {
    error = "the water surface of the tides did not converge";
    return false;
  }
  velocity = tide.velocity;
  const std::vector<int>& nodes = tide.nodes;
  const std::vector<double>& depth = tide.depth;
  std::vector<char> joined(n, 0);
  for (int i : nodes)
    joined[i] = 1;

  // Erosion where the current is above the critical velocity, down to the
  // depth at which the flow would just reach it (the channel cross-section
  // comes to fit the prism it carries)
  std::vector<std::vector<double>> load(nsed, std::vector<double>(n, 0.0));
  std::vector<double> taken(nsed), excess(nsed);
  bool any = false;
  for (int i : nodes) {
    double u = velocity[i];
    if (!(u > 0))
      continue;
    double qpeak = tide.flow[i]; // Peak flow per metre
    double room = 0; // To the deepest equilibrium depth
    for (int is = 0; is < nsed; is++) {
      double uc = in.critical_velocity(is);
      excess[is] = u > uc ? u * u / (uc * uc) - 1.0 : 0.0;
      if (excess[is] > 0)
        room = std::max(room, qpeak / uc - depth[i]);
    }
    if (!(room > 0))
      continue;
    std::fill(taken.begin(), taken.end(), 0.0);
    double fall = -strata.exchange(i, taken.data(), in.factor * duration,
      excess.data(), {0.0, room, true}).dz;
    if (!(fall > 0))
      continue;
    for (int is = 0; is < nsed; is++)
      load[is][i] = taken[is];
    top[i] -= fall;
    totals.eroded += fall * area;
    any = true;
  }
  if (!any)
    return true;

  // Spread the load over the wet nodes; it settles where the water is
  // quiet, a part each pass (passes stand for the excursion)
  double step = (double)(cs / in.excursion); // Part of a half period per pass
  if (step > 1)
    step = 1;
  std::vector<double> next(n), laid((size_t)n * nsed, 0.0);
  int passes_used = 0;
  bool unsettled = false;
  for (int is = 0; is < nsed; is++) {
    std::vector<double>& c = load[is];
    double uc = in.critical_velocity(is);
    double ws = settling(is);
    std::vector<double> settle(n, 1.0); // Part laid down per pass
    for (int i : nodes) {
      double u = velocity[i];
      double quiet = u < uc ? 1.0 - u * u / (uc * uc) : 0.0;
      double reach = ws * half / depth[i]; // Part settling in a half period
      settle[i] = quiet * (double)(reach < 1 ? reach : 1.0) * step;
    }
    int most = st != nullptr ? st->cap(kMaxPasses) : kMaxPasses;
    int pass = 0;
    bool done = false;
    for (; pass < most && !done; pass++) {
      double moving = 0;
      std::fill(next.begin(), next.end(), 0.0);
      for (int i : nodes) {
        double l = c[i];
        if (l <= 0)
          continue;
        double dep = top[i] < hw ? l * settle[i] : 0.0; // Not above HW
        if (dep > 0) {
          laid[(size_t)i * nsed + is] += dep;
          top[i] += dep;
          l -= dep;
        }
        // The rest: a fifth stays, a fifth to each wet neighbour
        int ix = i % nx, iy = i / nx;
        double part = l / 5.0, kept = l;
        for (int d = 0; d < 4; d++) {
          int jx = ix + kDx[d], jy = iy + kDy[d];
          if (jx < 0 || jx >= nx || jy < 0 || jy >= ny)
            continue;
          int j = jy * nx + jx;
          if (!joined[j])
            continue;
          next[j] += part;
          kept -= part;
        }
        next[i] += kept;
        moving += l;
      }
      c.swap(next);
      done = moving < kTinyLoad * n;
    }
    passes_used = std::max(passes_used, pass);
    unsettled = unsettled || !done;
    for (int i : nodes) // What is still moving settles where it is
      if (c[i] > 0) {
        laid[(size_t)i * nsed + is] += c[i];
        top[i] += c[i];
        c[i] = 0;
      }
  }
  for (int i : nodes)
    if (loadSum(&laid[(size_t)i * nsed], nsed) > 0)
      strata.settle(i, &laid[(size_t)i * nsed]); // The surface has it
  if (st != nullptr)
    st->passes(Scheme::Tides, passes_used, unsettled);
  return true;
}

} // namespace stdsa

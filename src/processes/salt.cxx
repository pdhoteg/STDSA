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
    Salt
\*---------------------------------------------------------------------------*/

#include "salt.h"
#include "../model/stability.h"

#include <cmath>
#include <limits>
#include <ostream>
#include <vector>

namespace stdsa {

namespace {

const int kMaxSubsteps = 20000; // Sub-steps of one call, at most
const double kGravity = 9.81; // m/s2
const double kSecondsPerKa = 3.15576E10;
const double kStability = 0.2; // Of the explicit limit cs^2 / (4 D)

/// Smooth a (nx x ny) by passes of the 1-2-1 filter along x and y, mirrored
/// at the edges
void smooth(std::vector<double>& a, int nx, int ny, int passes) {
  std::vector<double> b(a.size());
  for (int p = 0; p < passes; p++) {
    for (int iy = 0; iy < ny; iy++)
      for (int ix = 0; ix < nx; ix++) {
        int i = iy * nx + ix;
        double l = a[ix > 0 ? i - 1 : i], r = a[ix + 1 < nx ? i + 1 : i];
        b[i] = 0.25 * l + 0.5 * a[i] + 0.25 * r;
      }
    for (int iy = 0; iy < ny; iy++)
      for (int ix = 0; ix < nx; ix++) {
        int i = iy * nx + ix;
        double d = b[iy > 0 ? i - nx : i], u = b[iy + 1 < ny ? i + nx : i];
        a[i] = 0.25 * d + 0.5 * b[i] + 0.25 * u;
      }
  }
}

} // namespace

bool SaltFlow::setup(const SaltInput& in, double cellside, int nx, int ny,
  const Grid& h, const Grid& roof, std::ostream& log) {
  in_ = in;
  cs_ = cellside;
  auto field = [&](const char* what, double value, const Grid& map,
      const Grid& carried, Grid& out) {
    if (carried.n_rows == (arma::uword)nx && carried.n_cols ==
        (arma::uword)ny) {
      out = carried;
      return true;
    }
    if (map.empty()) {
      out.set_size(nx, ny);
      out.fill(value);
      return true;
    }
    if ((int)map.n_rows != nx || (int)map.n_cols != ny) {
      log << "ERROR: [salt] " << what << " is " << map.n_rows << " x " <<
        map.n_cols << " nodes; the model grid is " << nx << " x " << ny <<
        std::endl;
      return false;
    }
    out = map;
    return true;
  };
  if (!field("thickness", in.thickness, in.thickness_map, h, h_) ||
      !field("roof", in.roof, in.roof_map, roof, roof_))
    return false;
  if (h_.min() < 0 || roof_.min() < 0) {
    log << "ERROR: [salt] thickness and roof must be 0 or more" << std::endl;
    return false;
  }
  if (!(in.load_spread >= 0)) {
    log << "ERROR: [salt] load_spread must be 0 or more" << std::endl;
    return false;
  }
  if (!(in.viscosity > 0) || !(in.salt_density > 0) ||
      !(in.overburden_density > 0) || !(in.water_density >= 0)) {
    log << "ERROR: [salt] viscosity and the densities must be above 0" <<
      std::endl;
    return false;
  }
  log << "Salt: up to " << h_.max() << " m thick under " << roof_.min() <<
    " to " << roof_.max() << " m of overburden, viscosity " <<
    in.viscosity << " Pa s" << std::endl;
  return true;
}

Grid SaltFlow::overburden(const Grid& deposit) const {
  Grid b = roof_ + deposit;
  return arma::clamp(b, 0.0, std::numeric_limits<double>::max());
}

bool SaltFlow::step(const Grid& deposit, const Grid& surface, double sealevel,
  double duration, Grid& dz, std::ostream& log, Stability* st,
  const Grid* more) {
  int nx = (int)h_.n_rows, ny = (int)h_.n_cols, n = nx * ny;
  dz.zeros(nx, ny);
  if (!(duration > 0) || n == 0)
    return true;
  // K = rho_s g / (12 mu), in 1 / (m ka)
  double k = in_.salt_density * kGravity / (12.0 * in_.viscosity) *
    kSecondsPerKa;
  double hmax = h_.max();
  double dmax = k * hmax * hmax * hmax; // Largest diffusivity (m2/ka)
  int nsub = 1;
  if (dmax > 0) {
    double need = duration * 4.0 * dmax / (kStability * cs_ * cs_);
    int most = st != nullptr ? st->cap(kMaxSubsteps) : kMaxSubsteps;
    if (need > most) {
      if (st != nullptr)
        st->record(Scheme::Salt, most, dmax * duration / most /
          (cs_ * cs_), kStability / 4.0, need);
      log << std::endl << "ERROR: [salt] the salt flows too fast for the "
        "step (" << (long long)std::ceil(need) << " sub-steps needed, at "
        "most " << most << "); raise the viscosity, use [time] "
        "rounds or [stability] cap_factor" << std::endl;
      return false;
    }
    nsub = need > 1 ? (int)std::ceil(need) : 1;
  }
  if (st != nullptr)
    st->record(Scheme::Salt, nsub, dmax * duration / nsub / (cs_ * cs_),
      kStability / 4.0, 0);
  double dt = (double)duration / nsub;
  Grid b = overburden(deposit);
  double ro = in_.overburden_density / (double)in_.salt_density;
  double rw = in_.water_density / (double)in_.salt_density;
  std::vector<double> h(h_.begin(), h_.end()), phi(n), out(n), fx(n), fy(n);
  std::vector<double> rise(n, 0.0), phi0(n), w0(n);
  // Head at the start, smoothed by the strength of the overburden; its
  // change as the salt moves within the call is added unsmoothed
  for (int i = 0; i < n; i++) {
    double w = sealevel - (double)surface[i];
    w0[i] = w > 0 ? w : 0;
    phi0[i] = surface[i] - b[i] + ro * b[i] + rw * w0[i];
    if (more != nullptr)
      phi0[i] += (*more)[i] / in_.salt_density;
  }
  double sigma = in_.load_spread / cs_; // Cells
  int passes = (int)std::ceil(2.0 * sigma * sigma); // Variance 1/2 a pass
  if (passes > 0)
    smooth(phi0, nx, ny, passes);
  double c = k * dt / (cs_ * cs_); // Flux factor per sub-step
  for (int sub = 0; sub < nsub; sub++) {
    for (int i = 0; i < n; i++) {
      double w = sealevel - ((double)surface[i] + rise[i]);
      if (w < 0)
        w = 0;
      phi[i] = phi0[i] + rise[i] + rw * (w - w0[i]);
    }
    // Fluxes (m of salt over a cell) across the faces to +x and +y,
    // positive toward +x / +y, and the salt each node gives
    std::fill(out.begin(), out.end(), 0.0);
    for (int iy = 0; iy < ny; iy++)
      for (int ix = 0; ix < nx; ix++) {
        int i = iy * nx + ix;
        fx[i] = fy[i] = 0;
        if (ix + 1 < nx) {
          int j = i + 1;
          double hf = 0.5 * (h[i] + h[j]);
          double f = c * hf * hf * hf * (phi[i] - phi[j]);
          fx[i] = f;
          out[f > 0 ? i : j] += std::fabs(f);
        }
        if (iy + 1 < ny) {
          int j = i + nx;
          double hf = 0.5 * (h[i] + h[j]);
          double f = c * hf * hf * hf * (phi[i] - phi[j]);
          fy[i] = f;
          out[f > 0 ? i : j] += std::fabs(f);
        }
      }
    // A node gives at most the salt it holds
    for (int i = 0; i < n; i++)
      out[i] = out[i] > h[i] && out[i] > 0 ? h[i] / out[i] : 1.0;
    for (int iy = 0; iy < ny; iy++)
      for (int ix = 0; ix < nx; ix++) {
        int i = iy * nx + ix;
        if (ix + 1 < nx) {
          int j = i + 1;
          double f = fx[i] * (fx[i] > 0 ? out[i] : out[j]);
          h[i] -= f;
          h[j] += f;
          rise[i] -= f;
          rise[j] += f;
        }
        if (iy + 1 < ny) {
          int j = i + nx;
          double f = fy[i] * (fy[i] > 0 ? out[i] : out[j]);
          h[i] -= f;
          h[j] += f;
          rise[i] -= f;
          rise[j] += f;
        }
      }
    for (int i = 0; i < n; i++)
      if (h[i] < 0) // Rounding
        h[i] = 0;
  }
  for (int i = 0; i < n; i++) {
    dz[i] = (double)rise[i];
    h_[i] = (double)h[i];
  }
  return true;
}

void SaltFlow::save(StateWriter& w) const {
  w.put(h_);
}

void SaltFlow::load(StateReader& r) {
  r.get(h_);
}

} // namespace stdsa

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
    Regional subsidence: flexural isostasy and thermal subsidence
\*---------------------------------------------------------------------------*/

#include "isostasy.h"
#include "../core/detmath.h"

#include <algorithm>
#include <cmath>
#include <ostream>

using namespace std;

namespace stdsa {

namespace {

const double kGravity = 9.81; // m/s2
const double kPi = 3.14159265358979323846;
const int kMaxPlateNodes = 160; // Plate nodes along each side, at most
const double kCellsPerAlpha = 16; // Plate cells per flexural parameter
const double kMargin = 4; // Plate margin, in flexural parameters

} // namespace

////////////////////////////////////////////////////////////////////////////////
// FLEXURE

bool Flexure::setup(const FlexureInput& in, double cellside, int nx, int ny,
  ostream& log) {
  in_ = in;
  cellside_ = cellside;
  nx_ = nx;
  ny_ = ny;
  if (!(in.mantle_density > in.water_density) || !(in.water_density > 0) ||
      !(in.sed_density > 0) || !(in.young > 0) || !(in.poisson >= 0) ||
      !(in.poisson < 0.5) || !(in.tect_density >= 0)) {
    log << "ERROR: [flexure] needs densities above 0 with the mantle density "
      "above the water density (the structural uplift density 0 or more), "
      "Young's modulus above 0 and Poisson's ratio from 0 to below 0.5" <<
      endl;
    return false;
  }
  if (in.te == 0) { // Local (Airy) isostasy
    print(log);
    return true;
  }
  double te = in.te;
  double nu = in.poisson;
  rigidity_ = (double)in.young * te * te * te / (12.0 * (1.0 - nu * nu));
  alpha_ = sqrt(sqrt(4.0 * rigidity_ /
    ((double)in.mantle_density * kGravity)));

  // Plate grid: the model grid and a margin on each side
  double lx = (nx - 1) * (double)cellside;
  double ly = (ny - 1) * (double)cellside;
  h_ = max((double)cellside, alpha_ / kCellsPerAlpha);
  for (;;) {
    pad_ = (int)ceil(kMargin * alpha_ / h_);
    pnx_ = 2 * pad_ + (int)ceil(lx / h_ - 1e-9) + 1;
    pny_ = 2 * pad_ + (int)ceil(ly / h_ - 1e-9) + 1;
    if (max(pnx_, pny_) <= kMaxPlateNodes)
      break;
    h_ *= 1.1;
  }

  // Matrix D lap(lap) + rho_m g (13-point stencil, w = 0 outside), banded:
  // nodes numbered along the shorter side first
  bool xfirst = pnx_ <= pny_;
  int nfast = xfirst ? pnx_ : pny_;
  band_ = 2 * nfast;
  int n = pnx_ * pny_;
  int w = band_ + 1;
  chol_.assign((size_t)n * w, 0.0);
  double c = rigidity_ / (h_ * h_ * h_ * h_);
  double k = (double)in.mantle_density * kGravity;
  auto index = [&](int i, int j) { return xfirst ? i + j * pnx_ :
    j + i * pny_; };
  const int stencil[13][2] = {{0, 0}, {-1, 0}, {1, 0}, {0, -1}, {0, 1},
    {-1, -1}, {1, -1}, {-1, 1}, {1, 1}, {-2, 0}, {2, 0}, {0, -2}, {0, 2}};
  const double coef[13] = {20, -8, -8, -8, -8, 2, 2, 2, 2, 1, 1, 1, 1};
  for (int j = 0; j < pny_; j++)
    for (int i = 0; i < pnx_; i++) {
      int p = index(i, j);
      for (int s = 0; s < 13; s++) {
        int i2 = i + stencil[s][0], j2 = j + stencil[s][1];
        if (i2 < 0 || i2 >= pnx_ || j2 < 0 || j2 >= pny_)
          continue;
        int q = index(i2, j2);
        if (q > p)
          continue;
        chol_[(size_t)p * w + (q - p + band_)] = coef[s] * c +
          (s == 0 ? k : 0.0);
      }
    }

  // Cholesky factor L (A = L L^T), in place
  for (int i = 0; i < n; i++) {
    double* li = &chol_[(size_t)i * w];
    int j0 = max(0, i - band_);
    for (int j = j0; j <= i; j++) {
      const double* lj = &chol_[(size_t)j * w];
      double s = li[j - i + band_];
      for (int m = j0; m < j; m++)
        s -= li[m - i + band_] * lj[m - j + band_];
      if (j == i) {
        if (!(s > 0)) {
          log << "ERROR: [flexure]: the plate matrix is not positive "
            "definite" << endl;
          return false;
        }
        li[band_] = sqrt(s);
      }
      else
        li[j - i + band_] = s / lj[band_];
    }
  }
  print(log);
  return true;
}

void Flexure::print(ostream& log) const {
  log << "Flexure: densities (kg/m3) mantle " << in_.mantle_density <<
    ", deposits " << in_.sed_density << ", water " << in_.water_density;
  if (in_.tect_density > 0)
    log << ", structural uplift " << in_.tect_density;
  if (in_.te == 0) {
    log << "; local (Airy) isostasy" << endl;
    return;
  }
  log << "; Te = " << in_.te << " m, E = " << in_.young << " Pa, nu = " <<
    in_.poisson << endl << "    rigidity D = " << rigidity_ <<
    " N m, flexural parameter = " << alpha_ / 1000 << " km; plate of " <<
    pnx_ << " x " << pny_ << " nodes " << h_ << " m apart, margin " <<
    pad_ * h_ / 1000 << " km" << endl;
}

Grid Flexure::load(const Grid& dh, const Grid& dd, const Grid* dt,
  const Grid* dm) const {
  Grid q(size(dh));
  double rs = in_.sed_density, rw = in_.water_density;
  double rt = in_.tect_density;
  if (dt && rt > 0)
    for (arma::uword i = 0; i < q.n_elem; i++)
      q(i) = (double)(kGravity * (rs * (double)dh(i) + rw * (double)dd(i) +
        rt * (double)(*dt)(i)));
  else
    for (arma::uword i = 0; i < q.n_elem; i++)
      q(i) = (double)(kGravity * (rs * (double)dh(i) + rw * (double)dd(i)));
  if (dm)
    q += kGravity * *dm;
  return q;
}

void Flexure::solve(const Grid& q, Grid& wout) const {
  wout.set_size(size(q));
  double k = (double)in_.mantle_density * kGravity;
  if (in_.te == 0) {
    for (arma::uword i = 0; i < q.n_elem; i++)
      wout(i) = (double)((double)q(i) / k);
    return;
  }
  bool xfirst = pnx_ <= pny_;
  auto index = [&](int i, int j) { return xfirst ? i + j * pnx_ :
    j + i * pny_; };
  int n = pnx_ * pny_;
  int w = band_ + 1;

  // Bilinear weights of a model node on the plate grid
  double cs = cellside_;
  auto locate = [&](int ix, double& f) {
    double u = ix * cs / h_ + pad_;
    int i0 = (int)floor(u);
    f = u - i0;
    return i0;
  };

  // Loads: force of each model node spread on its four plate nodes
  vector<double> b(n, 0.0);
  double area = cs * cs / (h_ * h_);
  for (int iy = 0; iy < ny_; iy++) {
    double fy;
    int j0 = locate(iy, fy);
    for (int ix = 0; ix < nx_; ix++) {
      double fx;
      int i0 = locate(ix, fx);
      double f = (double)q(ix, iy) * area;
      b[index(i0, j0)] += f * (1 - fx) * (1 - fy);
      b[index(i0 + 1, j0)] += f * fx * (1 - fy);
      b[index(i0, j0 + 1)] += f * (1 - fx) * fy;
      b[index(i0 + 1, j0 + 1)] += f * fx * fy;
    }
  }

  // L y = b, then L^T x = y
  for (int i = 0; i < n; i++) {
    const double* li = &chol_[(size_t)i * w];
    double s = b[i];
    for (int m = max(0, i - band_); m < i; m++)
      s -= li[m - i + band_] * b[m];
    b[i] = s / li[band_];
  }
  for (int i = n - 1; i >= 0; i--) {
    double s = b[i];
    int m1 = min(n - 1, i + band_);
    for (int m = i + 1; m <= m1; m++)
      s -= chol_[(size_t)m * w + (i - m + band_)] * b[m];
    b[i] = s / chol_[(size_t)i * w + band_];
  }

  // Deflection at the model nodes
  for (int iy = 0; iy < ny_; iy++) {
    double fy;
    int j0 = locate(iy, fy);
    for (int ix = 0; ix < nx_; ix++) {
      double fx;
      int i0 = locate(ix, fx);
      wout(ix, iy) = (double)(
        b[index(i0, j0)] * (1 - fx) * (1 - fy) +
        b[index(i0 + 1, j0)] * fx * (1 - fy) +
        b[index(i0, j0 + 1)] * (1 - fx) * fy +
        b[index(i0 + 1, j0 + 1)] * fx * fy);
    }
  }
}

////////////////////////////////////////////////////////////////////////////////
// THERMAL SUBSIDENCE

bool ThermalSubsidence::setup(const ThermalInput& in, bool flexure,
  double mantle_density, double water_density, int nx, int ny, ostream& log) {
  in_ = in;
  if ((int)in.beta.n_rows != nx || (int)in.beta.n_cols != ny) {
    log << "ERROR: [thermal] beta is " << in.beta.n_rows << " x " <<
      in.beta.n_cols << " nodes; the model grid is " << nx << " x " << ny <<
      endl;
    return false;
  }
  if (!(in.tau > 0)) {
    log << "ERROR: [thermal] time_constant must be above 0" <<
      endl;
    return false;
  }
  for (double b : in.beta)
    if (!(b >= 1)) {
      log << "ERROR: [thermal] beta: stretching factors must be 1 or "
        "more (found " << b << ")" << endl;
      return false;
    }
  e0_ = in.e0 >= 0 ? in.e0 : flexure ?
    3200.0 * ((double)mantle_density - water_density) / mantle_density :
    3200.0;
  r_.set_size(nx, ny);
  for (arma::uword i = 0; i < r_.n_elem; i++) {
    double b = in.beta(i);
    r_(i) = (double)(e0_ * b / kPi * dm::sin(kPi / b));
  }
  log << "Thermal subsidence: E0 = " << e0_ << " m" <<
    (in.e0 < 0 ? (flexure ? " (default, without water load)" :
      " (default, water-loaded)") : "") << ", time constant = " << in.tau <<
    " ka, stretching ended at " << in.rift_end << " ka, beta " <<
    in.beta.min() << " to " << in.beta.max() << endl;
  return true;
}

double ThermalSubsidence::curve(double t) const {
  double dt = t - in_.rift_end;
  return dt > 0 ? 1.0 - dm::exp(-dt / in_.tau) : 0.0;
}

void ThermalSubsidence::step(double timebeg, double timeend, Grid& dz) const {
  double f = curve(timeend) - curve(timebeg);
  dz.set_size(size(r_));
  for (arma::uword i = 0; i < dz.n_elem; i++)
    dz(i) = (double)((double)r_(i) * f);
}

} // namespace stdsa

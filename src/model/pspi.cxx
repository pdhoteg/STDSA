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
    Zero-offset modelling and PSPI depth migration
\*---------------------------------------------------------------------------*/

#include "pspi.h"
#include "../core/detmath.h"

#include <algorithm>
#include <cmath>
#include <complex>

#ifdef _OPENMP
#include <omp.h>
#endif

namespace stdsa {

namespace {

using cd = std::complex<double>;
const double kPi = 3.14159265358979323846;

int pow2AtLeast(int n) {
  int p = 1;
  while (p < n)
    p <<= 1;
  return p;
}

/// Radix-2 complex Fourier transform of one length
class Fft {
 public:
  explicit Fft(int n) : n_(n), rev_(n), tw_(n / 2) {
    int bits = 0;
    while ((1 << bits) < n)
      bits++;
    for (int i = 0; i < n; i++) {
      int r = 0;
      for (int b = 0; b < bits; b++)
        if (i & (1 << b))
          r |= 1 << (bits - 1 - b);
      rev_[i] = r;
    }
    for (int i = 0; i < n / 2; i++) {
      double a = 2 * kPi * i / n;
      tw_[i] = cd(dm::cos(a), -dm::sin(a));
    }
  }

  /// In place; inverse: opposite sign and divided by n. Elements stride
  /// apart.
  void run(cd* a, bool inverse, int stride = 1) const {
    if (n_ < 2)
      return;
    for (int i = 0; i < n_; i++)
      if (i < rev_[i])
        std::swap(a[i * stride], a[rev_[i] * stride]);
    for (int len = 2; len <= n_; len <<= 1) {
      int half = len / 2, step = n_ / len;
      for (int i = 0; i < n_; i += len)
        for (int j = 0; j < half; j++) {
          cd w = inverse ? std::conj(tw_[j * step]) : tw_[j * step];
          cd& u = a[(i + j) * stride];
          cd& v = a[(i + j + half) * stride];
          cd t = v * w;
          v = u - t;
          u += t;
        }
    }
    if (inverse) {
      double f = 1.0 / n_;
      for (int i = 0; i < n_; i++)
        a[i * stride] *= f;
    }
  }

 private:
  int n_;
  std::vector<int> rev_;
  std::vector<cd> tw_;
};

/// Slownesses of one depth interval on the padded columns and their
/// references
struct Level {
  std::vector<double> s; // Per padded column
  std::vector<double> sref; // References, increasing
  std::vector<int> lo; // Per padded column: reference below (or equal)
  std::vector<double> a; // Per padded column: weight of reference lo + 1
};

struct Engine {
  const PspiModel& m;
  const PspiSettings& set;
  int px, py, np;
  Fft fx, fy;
  std::vector<double> k2; // Squared wavenumber of each padded column
  std::vector<double> damp; // Per padded column (1 in the section)
  std::vector<int> real; // Padded column -> model column (nearest)
  std::vector<Level> model, migr;

  /// Work arrays of one frequency
  struct Buffers {
    std::vector<cd> spec, q, out;
  };

  Engine(const PspiModel& mod, const PspiSettings& s, int px_, int py_) :
      m(mod), set(s), px(px_), py(py_), np(px_ * py_), fx(px_), fy(py_) {
    k2.resize(np);
    damp.resize(np);
    real.resize(np);
    auto near = [](int i, int n, int p) {
      if (i < n)
        return i;
      return i - (n - 1) <= p - i ? n - 1 : 0;
    };
    auto dist = [](int i, int n, int p) {
      return i < n ? 0 : std::min(i - (n - 1), p - i);
    };
    double lx = std::max(1.0, (px - m.nx) / 2.0);
    double ly = std::max(1.0, (py - m.ny) / 2.0);
    for (int iy = 0; iy < py; iy++)
      for (int ix = 0; ix < px; ix++) {
        int c = iy * px + ix;
        double kx = 2 * kPi * (ix <= px / 2 ? ix : ix - px) / (px * m.dx);
        double ky = 2 * kPi * (iy <= py / 2 ? iy : iy - py) / (py * m.dy);
        k2[c] = kx * kx + ky * ky;
        auto g = [](double d, double l) {
          double u = std::sin(0.5 * kPi * std::min(1.0, d / l));
          return 1 - 0.1 * u * u;
        };
        damp[c] = g(dist(ix, m.nx, px), lx) * g(dist(iy, m.ny, py), ly);
        real[c] = near(iy, m.ny, py) * m.nx + near(ix, m.nx, px);
      }
    model = levels(1.0);
    migr = levels(set.velocity_scale);
  }

  std::vector<Level> levels(double vscale) const {
    std::vector<Level> ls(m.nz);
    int ncol = m.nx * m.ny;
    for (int k = 0; k < m.nz; k++) {
      Level& l = ls[k];
      const double* sl = &m.slowness[(size_t)k * ncol];
      double smin = sl[0] / vscale, smax = smin;
      for (int c = 1; c < ncol; c++) {
        smin = std::min(smin, sl[c] / vscale);
        smax = std::max(smax, sl[c] / vscale);
      }
      int n = 1;
      if (smax > smin * (1 + 1e-9)) {
        n = 1 + (int)std::ceil(dm::log(smax / smin) /
          dm::log(1 + set.reference_spacing) - 1e-9);
        n = std::max(2, std::min(n, set.max_references));
      }
      l.sref.resize(n);
      for (int j = 0; j < n; j++)
        l.sref[j] = n == 1 ? smin : smin + (smax - smin) * j / (n - 1);
      l.s.resize(np);
      l.lo.assign(np, 0);
      l.a.assign(np, 0.0);
      for (int c = 0; c < np; c++) {
        double s = sl[real[c]] / vscale;
        l.s[c] = s;
        if (n > 1) {
          double t = (s - smin) / (smax - smin) * (n - 1);
          int lo = std::min(n - 2, std::max(0, (int)std::floor(t)));
          l.lo[c] = lo;
          l.a[c] = t - lo;
        }
      }
    }
    return ls;
  }

  void transform(std::vector<cd>& a, bool inverse) const {
    if (px > 1)
      for (int iy = 0; iy < py; iy++)
        fx.run(&a[(size_t)iy * px], inverse);
    if (py > 1)
      for (int ix = 0; ix < px; ix++)
        fy.run(&a[ix], inverse, px);
  }

  /// One PSPI step over an interval of dz; sign -1: down (migration),
  /// +1: up (modelling)
  void step(std::vector<cd>& p, const Level& l, double w, double sign,
      Buffers& b) const {
    std::vector<cd>& spec = b.spec;
    std::vector<cd>& q = b.q;
    std::vector<cd>& out = b.out;
    spec.resize(np);
    q.resize(np);
    out.resize(np);
    double dz = m.dz;
    for (int c = 0; c < np; c++)
      p[c] *= std::polar(1.0, sign * w * 2 * l.s[c] * dz);
    spec = p;
    transform(spec, false);
    int n = (int)l.sref.size();
    if (n > 1)
      std::fill(out.begin(), out.end(), cd(0, 0));
    for (int j = 0; j < n; j++) {
      double ks = 2 * w * l.sref[j];
      double kk = ks * ks;
      for (int c = 0; c < np; c++) {
        double kz2 = kk - k2[c];
        q[c] = kz2 > 0 ?
          spec[c] * std::polar(1.0, sign * (std::sqrt(kz2) - ks) * dz) :
          cd(0, 0);
      }
      transform(q, true);
      if (n == 1) {
        for (int c = 0; c < np; c++)
          p[c] = q[c] * damp[c];
        return;
      }
      for (int c = 0; c < np; c++) {
        int lo = l.lo[c];
        if (lo == j)
          out[c] += (1 - l.a[c]) * q[c];
        else if (lo + 1 == j)
          out[c] += l.a[c] * q[c];
      }
    }
    for (int c = 0; c < np; c++)
      p[c] = out[c] * damp[c];
  }
};

} // namespace

double rickerMaxFrequency(double f) {
  // u exp(1 - u) = 1e-3 with u = (f'/f)^2, u > 1
  double u = 10;
  for (int i = 0; i < 50; i++)
    u = 1 + dm::log(u) - dm::log(1e-3);
  return f * std::sqrt(u);
}

void pspiModelAndMigrate(const PspiModel& m, const PspiSettings& s,
    PspiResult& out) {
  int ncol = m.nx * m.ny;
  int px = m.nx > 1 ? pow2AtLeast((int)std::ceil(m.nx * (1 + s.padding))) :
    1;
  int py = m.ny > 1 ? pow2AtLeast((int)std::ceil(m.ny * (1 + s.padding))) :
    1;
  Engine e(m, s, px, py);
  // The time axis is periodic: it must hold the latest reflection too, or
  // that would come in at the top of a trace cut shorter
  double latest = 0;
  for (int c = 0; c < ncol; c++) {
    double t = 0;
    for (int k = 0; k < m.nz; k++)
      t += 2 * m.slowness[(size_t)k * ncol + c] * m.dz;
    latest = std::max(latest, t);
  }
  int nt = pow2AtLeast(2 * std::max(s.ns, (int)std::ceil(latest / s.dt)));
  double df = 1.0 / (nt * s.dt);
  int kmax = std::min(nt / 2 - 1, (int)std::floor(s.max_frequency / df));

  // Reflectors of each interval, on the padded columns
  struct Src {
    int c;
    double tau, r;
  };
  std::vector<std::vector<Src>> src(m.nz);
  int deepest = -1;
  for (int iy = 0; iy < m.ny; iy++)
    for (int ix = 0; ix < m.nx; ix++)
      for (const PspiReflector& r : m.reflectors[(size_t)iy * m.nx + ix])
        if (r.k >= 0 && r.k < m.nz) {
          src[r.k].push_back({iy * px + ix, r.tau, r.r});
          deepest = std::max(deepest, r.k);
        }

  std::vector<double> co(nt), si(nt);
  for (int i = 0; i < nt; i++) {
    double a = 2 * kPi * i / nt;
    co[i] = dm::cos(a);
    si[i] = dm::sin(a);
  }
  std::vector<double> zo((size_t)ncol * s.ns, 0.0);
  std::vector<double> im((size_t)ncol * m.nz, 0.0);
  double norm = 2.0 / nt;
  // One frequency: its share of the traces and of the image
  auto one = [&](int kf, double* zf, double* imf, Engine::Buffers& b) {
    std::vector<cd> u(e.np);
    double f = kf * df, w = 2 * kPi * f;
    double fr = f / s.frequency;
    double wav = 2 / std::sqrt(kPi) * fr * fr / s.frequency *
      dm::exp(-fr * fr) / s.dt;
    // Up from the deepest reflector to the datum
    for (int k = deepest; k >= 0; k--) {
      if (k < deepest)
        e.step(u, e.model[k], w, 1, b);
      for (const Src& x : src[k])
        u[x.c] += x.r * wav * std::polar(1.0, w * x.tau);
    }
    // Zero-offset traces: the field at the datum back to time
    for (int iy = 0; iy < m.ny; iy++)
      for (int ix = 0; ix < m.nx; ix++) {
        cd d = u[iy * px + ix];
        double* t = &zf[(size_t)(iy * m.nx + ix) * s.ns];
        for (int j = 0; j < s.ns; j++) {
          int r = (int)(((long long)kf * j) % nt);
          t[j] = norm * (d.real() * co[r] + d.imag() * si[r]);
        }
      }
    // Down again, imaging at time zero
    for (int k = 0; k < m.nz; k++) {
      for (int iy = 0; iy < m.ny; iy++)
        for (int ix = 0; ix < m.nx; ix++)
          imf[(size_t)(iy * m.nx + ix) * m.nz + k] = norm *
            u[iy * px + ix].real();
      if (k + 1 < m.nz)
        e.step(u, e.migr[k], w, -1, b);
    }
  };
  // Blocks of frequencies (at the same time with OpenMP), added up in
  // the order of the frequencies: the same sums with any thread count
  int block = 1;
#ifdef _OPENMP
  block = std::max(1, omp_get_max_threads());
#endif
  size_t nzo = (size_t)ncol * s.ns, nim = (size_t)ncol * m.nz;
  // At most about 256 MB of block buffers
  block = (int)std::min((size_t)block, std::max((size_t)1,
    ((size_t)256 << 20) / ((nzo + nim) * sizeof(double))));
  std::vector<double> bz(nzo * block), bi(nim * block);
  std::vector<Engine::Buffers> bufs(block);
  for (int k0 = 1; k0 <= kmax; k0 += block) {
    int nb = std::min(block, kmax - k0 + 1);
#pragma omp parallel for schedule(dynamic, 1) if (nb > 1)
    for (int i = 0; i < nb; i++)
      one(k0 + i, &bz[nzo * i], &bi[nim * i], bufs[i]);
    for (int i = 0; i < nb; i++) {
      const double* a = &bz[nzo * i];
      for (size_t j = 0; j < nzo; j++)
        zo[j] += a[j];
      const double* b = &bi[nim * i];
      for (size_t j = 0; j < nim; j++)
        im[j] += b[j];
    }
  }
  out.zero_offset.assign(zo.begin(), zo.end());
  out.image.assign(im.begin(), im.end());
  out.frequencies = std::max(0, kmax);
  out.time_fft = nt;
  out.padded_x = px;
  out.padded_y = py;
  out.most_references = 1;
  for (int k = 0; k < m.nz; k++)
    out.most_references = std::max({out.most_references,
      (int)e.model[k].sref.size(), (int)e.migr[k].sref.size()});
}

} // namespace stdsa

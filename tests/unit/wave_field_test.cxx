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
    Tests of the wave field: one
    case per run, named by the first argument
\*---------------------------------------------------------------------------*/

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <fstream>
#include <map>
#include <sstream>
#include <string>
#include <vector>

#include "processes/wave_field.h"
#include "wave_test_support.h"

using namespace stdsa;
using namespace stdsa::test;

namespace {

/// Plane beach 1:50 from 40 m depth at the west edge,
/// 100 x 100 cells of 20 m
Grid planeBeach() {
  const int n = 101;
  Grid bed(n, n);
  for (int iy = 0; iy < n; ++iy)
    for (int ix = 0; ix < n; ++ix) bed(ix, iy) = -40.0 + ix * 20.0 / 50.0;
  return bed;
}

bool run(const Grid& bed, double ks, const WaveCondition& c, double cellside,
         bool friction, WaveFieldResult& r, Checks& check) {
  WaveFieldSettings s;
  s.cellside = cellside;
  s.sea_level = 0.0;
  s.bed_friction = friction;
  Grid rough(bed.n_rows, bed.n_cols);
  rough.fill(ks);
  std::string error;
  const bool ok = waveField(bed, rough, c, s, r, error);
  check(ok, "waveField: " + error);
  return ok;
}

// Dispersion ---------------------------------------------------------------

int dispersion() {
  Checks check;
  const double k = waveNumber(8.0, 10.0);
  // The exact root of the dispersion relation (0.0893
  // of Soulsby's example 4.1 is his eq. 52, accurate to 1 %)
  std::printf("k(T = 8 s, h = 10 m) = %.6f 1/m (required 0.088622)\n", k);
  check(std::fabs(k - 0.088622) < 0.5e-6, "k = 0.088622, the exact root");
  Random random(1);
  double worst = 0.0;
  for (int i = 0; i < 400; ++i) {
    const double T = random.range(2.0, 20.0);
    const double h = 0.01 * std::pow(5000.0 / 0.01, random.uniform());
    const double kk = waveNumber(T, h);
    const double w = 2.0 * kPi / T;
    const double res = std::fabs(w * w - kG * kk * std::tanh(kk * h)) / (w * w);
    worst = std::max(worst, res);
  }
  std::printf("largest relative residual of 400 pairs: %.2e (required "
              "1e-13)\n", worst);
  check(worst <= 1e-13, "residual at most 1e-13");
  return check.result();
}

// Plane beach ------------------------------------------------------------

int planeBeachCase() {
  Checks check;
  const Grid bed = planeBeach();
  const double T = 8.0;
  const double c0 = kG * T / (2.0 * kPi);
  for (double theta : {0.0, 20.0, 45.0}) {
    WaveCondition c;
    c.azimuth = 270.0 + theta;  // from the west, theta off the normal
    c.height = 0.1;
    c.period = T;
    WaveFieldResult r;
    if (!run(bed, 0.001, c, 20.0, false, r, check)) return 1;
    double worstAngle = 0.0, worstFlux = 0.0;
    for (int iy = 10; iy <= 90; ++iy) {
      double first = -1.0;
      for (int ix = 0; ix < 101; ++ix) {
        const double h = -bed(ix, iy);
        if (h < 2.0) continue;  // the waves begin to break near 0.7 m
        const double nx = r.normal_x(ix, iy), ny = r.normal_y(ix, iy);
        const double ex = r.dir_x(ix, iy), ey = r.dir_y(ix, iy);
        const double alpha = std::atan2(nx * ey - ny * ex, nx * ex + ny * ey);
        const double cel = 2.0 * kPi / T / refK(T, h);
        const double expected =
            std::asin(std::sin(theta * kPi / 180.0) * cel / c0);
        worstAngle = std::max(worstAngle, std::fabs(std::fabs(alpha) - expected));
        const double flux = r.energy(ix, iy) * refCg(T, h) * std::cos(expected);
        if (first < 0.0) first = flux;
        worstFlux = std::max(worstFlux, std::fabs(flux - first) / first);
      }
    }
    std::printf("theta %4.1f: largest error of alpha %.2e rad (1e-9), of E "
                "c_g cos alpha %.2e (1e-9)\n", theta, worstAngle, worstFlux);
    check(worstAngle <= 1e-9, "alpha against Snell's law");
    check(worstFlux <= 1e-9, "E c_g cos alpha constant");
  }
  return check.result();
}

// Symmetry ---------------------------------------------------------------

int symmetry() {
  Checks check;
  const Grid bed = planeBeach();
  const int n = 101;
  WaveCondition c;
  c.azimuth = 290.0;
  c.height = 0.1;
  c.period = 8.0;
  WaveFieldResult base;
  if (!run(bed, 0.001, c, 20.0, false, base, check)) return 1;
  const double largest = base.energy.max();
  // Turning the plane by 90 degrees counter-clockwise: (ix, iy) goes to
  // (n - 1 - iy, ix), and the azimuth falls by 90 degrees
  for (int turns = 1; turns <= 4; ++turns) {
    Grid b = bed;
    double az = c.azimuth;
    std::vector<int> mapx(n * n), mapy(n * n);
    for (int iy = 0; iy < n; ++iy)
      for (int ix = 0; ix < n; ++ix) {
        mapx[ix + n * iy] = ix;
        mapy[ix + n * iy] = iy;
      }
    std::string name;
    if (turns < 4) {
      for (int t = 0; t < turns; ++t) {
        Grid next(n, n);
        std::vector<int> mx(n * n), my(n * n);
        for (int iy = 0; iy < n; ++iy)
          for (int ix = 0; ix < n; ++ix) {
            next(n - 1 - iy, ix) = b(ix, iy);
          }
        for (int k = 0; k < n * n; ++k) {
          mx[k] = n - 1 - mapy[k];
          my[k] = mapx[k];
        }
        b = next;
        mapx = mx;
        mapy = my;
        az -= 90.0;
      }
      name = "turned by " + std::to_string(90 * turns);
    } else {
      for (int iy = 0; iy < n; ++iy)
        for (int ix = 0; ix < n; ++ix) b(n - 1 - ix, iy) = bed(ix, iy);
      for (int k = 0; k < n * n; ++k) mapx[k] = n - 1 - mapx[k];
      az = 360.0 - c.azimuth;
      name = "mirrored";
    }
    WaveCondition ct = c;
    ct.azimuth = az;
    WaveFieldResult r;
    if (!run(b, 0.001, ct, 20.0, false, r, check)) return 1;
    double worst = 0.0;
    for (int iy = 0; iy < n; ++iy)
      for (int ix = 0; ix < n; ++ix) {
        const int k = ix + n * iy;
        worst = std::max(worst, std::fabs(r.energy(mapx[k], mapy[k]) -
                                          base.energy(ix, iy)));
      }
    std::printf("%s: largest difference of E %.2e of the largest E "
                "(1e-12)\n", name.c_str(), worst / largest);
    check(worst <= 1e-12 * largest, name + ": same E");
  }
  return check.result();
}

// Breaking on one profile --------------------------------------------------

/// D_b of the independent integration
double refBreaking(double flux, double h, double T, double gamma) {
  const double k = refK(T, h);
  const double cg = refCg(T, h);
  const double e = std::max(flux, 0.0) / cg;
  const double hrms = std::sqrt(8.0 * e / (kRho * kG));
  const double hm = refHm(k, h, gamma);
  const double q = refQb(hrms / hm);
  return 0.25 * q * (1.0 / T) * kRho * kG * hm * hm;
}

int breaking() {
  Checks check;
  // Q_b: the solver against plain bisection
  double worstQ = 0.0, worstResidual = 0.0;
  for (int i = 0; i <= 1000; ++i) {
    const double b = 0.2 + 0.8 * i / 1000.0;
    const double q = brokenFraction(b);
    if (b > 0.2 && b < 1.0) {
      worstQ = std::max(worstQ, std::fabs(q - refQb(b)) / refQb(b));
      worstResidual = std::max(
          worstResidual, std::fabs((1.0 - q) / std::log(q) + b * b) / (b * b));
    }
  }
  std::printf("Q_b: largest difference from bisection %.2e, largest "
              "residual %.2e\n", worstQ, worstResidual);
  check(worstQ <= 1e-12 && worstResidual <= 1e-12, "Q_b solver");

  // Plane 1:20 from 10 m depth, 200 cells of 1 m, normal waves
  const int nx = 201, ny = 3;
  const double dx = 1.0, T = 8.0, hs = 1.5;
  Grid bed(nx, ny);
  for (int iy = 0; iy < ny; ++iy)
    for (int ix = 0; ix < nx; ++ix) bed(ix, iy) = -10.0 + ix * dx / 20.0;
  WaveCondition c;
  c.azimuth = 270.0;
  c.height = hs;
  c.period = T;
  WaveFieldResult r;
  if (!run(bed, 0.001, c, dx, false, r, check)) return 1;

  const double gamma = refGamma(hs, T);
  const double c0 = kG * T / (2.0 * kPi);
  const double hrms0 = hs / std::sqrt(2.0);
  double flux = kRho * kG * hrms0 * hrms0 * c0 / 16.0;
  double hin = 0.0, worst = 0.0;
  const int sub = 200;  // RK4 steps per cell
  for (int ix = 0; ix < nx; ++ix) {
    const double h1 = -bed(ix, 1);
    if (!(h1 > 0.0)) break;
    if (ix > 0) {
      const double h0 = -bed(ix - 1, 1);
      const double step = dx / sub;
      for (int s = 0; s < sub; ++s) {
        const auto depth = [&](double x) { return h0 + (h1 - h0) * x / dx; };
        const double x = s * step;
        const double k1 = -refBreaking(flux, depth(x), T, gamma);
        const double k2 = -refBreaking(flux + 0.5 * step * k1, depth(x + 0.5 * step), T, gamma);
        const double k3 = -refBreaking(flux + 0.5 * step * k2, depth(x + 0.5 * step), T, gamma);
        const double k4 = -refBreaking(flux + step * k3, depth(x + step), T, gamma);
        flux += step / 6.0 * (k1 + 2.0 * k2 + 2.0 * k3 + k4);
      }
    }
    double hrms = std::sqrt(8.0 * flux / refCg(T, h1) / (kRho * kG));
    const double hm = refHm(refK(T, h1), h1, gamma);
    if (hrms > hm) {
      hrms = hm;
      flux = kRho * kG * hm * hm / 8.0 * refCg(T, h1);
    }
    if (ix == 0) hin = hrms;
    worst = std::max(worst, std::fabs(r.hrms(ix, 1) - hrms));
  }
  std::printf("breaking: largest difference of Hrms %.2e of the incoming "
              "Hrms %.3f m (1e-6)\n", worst / hin, hin);
  check(worst <= 1e-6 * hin, "Hrms against the fine RK4 integration");
  return check.result();
}

// Measured surf-zone heights ---------------------------------------------

struct Flume {
  std::map<std::string, double> values;
  std::vector<std::pair<double, double>> depth, height;
};

double depthAt(const Flume& f, double x) {
  const auto& d = f.depth;
  if (x <= d.front().first) return d.front().second;
  if (x >= d.back().first) return d.back().second;
  for (std::size_t i = 1; i < d.size(); ++i) {
    if (x <= d[i].first) {
      const double w = (x - d[i - 1].first) / (d[i].first - d[i - 1].first);
      return d[i - 1].second + w * (d[i].second - d[i - 1].second);
    }
  }
  return d.back().second;
}

int surfZone() {
  Checks check;
  std::ifstream in(std::string(STDSA_TEST_DATA) + "/surf_zone_heights.csv");
  if (!check(static_cast<bool>(in), "the data file opens")) return 1;
  std::map<std::string, Flume> flumes;
  std::vector<std::string> order;
  std::string line;
  bool header = false;
  while (std::getline(in, line)) {
    if (line.empty() || line[0] == '#') continue;
    if (!header) { header = true; continue; }
    std::vector<std::string> cells;
    std::stringstream ss(line);
    std::string cell;
    while (std::getline(ss, cell, ',')) cells.push_back(cell);
    while (cells.size() < 4) cells.push_back("");
    const std::string& id = cells[0];
    if (!flumes.count(id)) order.push_back(id);
    Flume& f = flumes[id];
    const std::string& kind = cells[1];
    const double value = std::stod(cells[3]);
    if (kind == "depth") f.depth.push_back({std::stod(cells[2]), value});
    else if (kind == "height") f.height.push_back({std::stod(cells[2]), value});
    else f.values[kind] = value;
  }
  for (const std::string& id : order) {
    Flume& f = flumes[id];
    std::sort(f.depth.begin(), f.depth.end());
    const double xs = f.values["x_start"], hin = f.values["h_in"];
    const double T = 1.0 / f.values["f_peak"];
    const int cells = 400;
    const int nx = cells + 1, ny = 3;
    const double dx = xs / cells;
    Grid bed(nx, ny);
    for (int ix = 0; ix < nx; ++ix)
      for (int iy = 0; iy < ny; ++iy) bed(ix, iy) = -depthAt(f, ix * dx);
    // Deep-water height that shoals without loss to h_in at x_start
    const double hStart = depthAt(f, xs);
    const double c0 = kG * T / (2.0 * kPi);
    const double hrms0 = hin * std::sqrt(refCg(T, hStart) / (0.5 * c0));
    WaveCondition c;
    c.azimuth = 90.0;  // from the east: offshore is east, larger x
    c.height = std::sqrt(2.0) * hrms0;
    c.period = T;
    WaveFieldResult r;
    if (!run(bed, 0.001, c, dx, false, r, check)) return 1;
    double sum = 0.0;
    std::string pairs;
    for (const auto& m : f.height) {
      const double pos = m.first / dx;
      const int i0 = std::min(nx - 2, static_cast<int>(std::floor(pos)));
      const double w = pos - i0;
      const double model = (1.0 - w) * r.hrms(i0, 1) + w * r.hrms(i0 + 1, 1);
      sum += (model - m.second) * (model - m.second);
      char text[64];
      std::snprintf(text, sizeof(text), " %.3g:%.4f/%.4f", m.first, model,
                    m.second);
      pairs += text;
    }
    const double rms = std::sqrt(sum / f.height.size());
    const double s0 = hrms0 / (c0 * T);
    std::printf("case %s: rms difference %.4f m = %.1f %% of the incoming "
                "Hrms %.3f m (15 %%); s0 %.4f (file %.3f), gamma %.3f\n",
                id.c_str(), rms, 100.0 * rms / hin, hin, s0,
                f.values["steepness"], refGamma(c.height, T));
    std::printf("  x: model/measured%s\n", pairs.c_str());
    check(rms <= 0.15 * hin, "case " + id + ": rms difference at most 15 %");
  }
  return check.result();
}

// Friction on a flat bed ---------------------------------------------------

double refFriction(double flux, double h, double T, double ks) {
  const double k = refK(T, h);
  const double e = std::max(flux, 0.0) / refCg(T, h);
  const double hrms = std::sqrt(8.0 * e / (kRho * kG));
  const double ub = 2.0 * kPi / T * hrms / (2.0 * std::sinh(k * h));
  return 0.25 * kRho * refSwart(ub, T, ks) * ub * ub * ub;
}

int friction() {
  Checks check;
  const int nx = 501, ny = 3;
  const double dx = 100.0, T = 10.0, hs = 1.0, ks = 0.001, h = 20.0;
  Grid bed(nx, ny);
  bed.fill(-h);
  WaveCondition c;
  c.azimuth = 270.0;
  c.height = hs;
  c.period = T;
  WaveFieldResult r;
  if (!run(bed, ks, c, dx, true, r, check)) return 1;
  const double c0 = kG * T / (2.0 * kPi);
  const double hrms0 = hs / std::sqrt(2.0);
  double flux = kRho * kG * hrms0 * hrms0 * c0 / 16.0;
  const double start = flux;
  const int sub = 100;
  const double step = dx / sub;
  double worst = 0.0;
  for (int ix = 0; ix < nx; ++ix) {
    if (ix > 0) {
      for (int s = 0; s < sub; ++s) {
        const double k1 = -refFriction(flux, h, T, ks);
        const double k2 = -refFriction(flux + 0.5 * step * k1, h, T, ks);
        const double k3 = -refFriction(flux + 0.5 * step * k2, h, T, ks);
        const double k4 = -refFriction(flux + step * k3, h, T, ks);
        flux += step / 6.0 * (k1 + 2.0 * k2 + 2.0 * k3 + k4);
      }
    }
    const double model = r.energy(ix, 1) * refCg(T, h);
    worst = std::max(worst, std::fabs(model - flux) / flux);
  }
  std::printf("friction: F falls to %.4f of F0 over 50 km; largest relative "
              "difference %.2e (1e-8)\n", flux / start, worst);
  check(worst <= 1e-8, "F against the fine integration");
  return check.result();
}

// Energy budget ------------------------------------------------------------

int energyBudget() {
  Checks check;
  Random random(7);
  double worst = 0.0;
  for (int bedNo = 0; bedNo < 12; ++bedNo) {
    const int nx = 60 + bedNo, ny = 50 - bedNo;
    const double dx = random.range(20.0, 80.0);
    const Grid bed = randomBed(nx, ny, dx, random, 6);
    Grid rough(nx, ny);
    for (arma::uword i = 0; i < rough.n_elem; ++i)
      rough[i] = std::pow(10.0, random.range(-3.5, -0.8));
    const int conditions = 1 + bedNo % 3;
    for (int cc = 0; cc < conditions; ++cc) {
      WaveCondition c;
      c.azimuth = random.range(0.0, 360.0);
      c.height = random.range(0.3, 4.0);
      c.period = random.range(4.0, 14.0);
      WaveFieldSettings s;
      s.cellside = dx;
      WaveFieldResult r;
      std::string error;
      if (!check(waveField(bed, rough, c, s, r, error), error)) return 1;
      Sum loss;
      for (arma::uword i = 0; i < r.breaking.n_elem; ++i)
        loss.add((r.breaking[i] + r.bed_loss[i]) * dx * dx);
      const double net = r.flux_in - r.flux_out;
      const double e = std::fabs(loss.value() - net) / r.flux_in;
      worst = std::max(worst, e);
    }
  }
  std::printf("energy budget of 12 beds, 24 conditions: largest closure "
              "%.2e of the flux in (1e-9)\n", worst);
  check(worst <= 1e-9, "budget closes");
  return check.result();
}

// Land ---------------------------------------------------------------------

int land() {
  Checks check;
  const int nx = 50, ny = 3;
  const double dx = 20.0, T = 8.0;
  Grid bed(nx, ny);
  for (int ix = 0; ix < nx; ++ix)
    for (int iy = 0; iy < ny; ++iy) bed(ix, iy) = ix < 30 ? -60.0 : 10.0;
  WaveCondition c;
  c.azimuth = 270.0;
  c.height = 2.0;
  c.period = T;
  WaveFieldResult r;
  if (!run(bed, 0.01, c, dx, true, r, check)) return 1;
  // The flux that reaches the cliff: E c_g of the last wet node
  const double reach = r.energy(29, 1) * refCg(T, 60.0);
  const double taken = r.breaking(30, 1) * dx;
  std::printf("land: the cliff takes %.6e W/m of %.6e W/m that reach it\n",
              taken, reach);
  check(std::fabs(taken - reach) <= 1e-12 * reach,
        "the first dry node takes what reaches it");
  double behind = 0.0;
  for (int ix = 31; ix < nx; ++ix)
    for (int iy = 0; iy < ny; ++iy)
      behind = std::max({behind, r.energy(ix, iy), r.breaking(ix, iy),
                         r.bed_loss(ix, iy)});
  check(behind == 0.0, "nodes behind the cliff get nothing");
  check(std::fabs(r.flux_out) <= 1e-12 * r.flux_in, "nothing leaves");
  return check.result();
}

}  // namespace

int main(int argc, char** argv) {
  const std::string name = argc > 1 ? argv[1] : "";
  if (name == "dispersion") return dispersion();
  if (name == "plane_beach") return planeBeachCase();
  if (name == "symmetry") return symmetry();
  if (name == "breaking") return breaking();
  if (name == "surf_zone") return surfZone();
  if (name == "friction") return friction();
  if (name == "energy_budget") return energyBudget();
  if (name == "land") return land();
  std::printf("unknown case '%s'\n", name.c_str());
  return 2;
}

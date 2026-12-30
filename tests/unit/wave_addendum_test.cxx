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
    Tests of the coastal current, the tables and the tolerance of the waves:
    one case per run
\*---------------------------------------------------------------------------*/

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <fstream>
#include <string>
#include <vector>

#include "core/bed_diffusion.h"
#include "processes/longshore_current.h"
#include "processes/wave_field.h"
#include "processes/wave_transport.h"
#include "wave_test_support.h"

using namespace stdsa;
using namespace stdsa::test;

namespace {

double seconds(std::chrono::steady_clock::time_point since) {
  return std::chrono::duration<double>(std::chrono::steady_clock::now() -
                                       since).count();
}

/// Mean of |a - b| over the nodes where a or b moved from `start` by more
/// than 1e-9 m (as the step control counts them), and the mean of
/// |b - start| over the same nodes
void compare(const Grid& start, const Grid& a, const Grid& b, double& diff,
             double& change, double* p99 = nullptr, double* most = nullptr) {
  std::vector<double> d;
  double c = 0.0;
  for (arma::uword i = 0; i < start.n_elem; ++i) {
    if (std::fabs(a[i] - start[i]) > 1e-9 || std::fabs(b[i] - start[i]) > 1e-9) {
      d.push_back(std::fabs(a[i] - b[i]));
      c += std::fabs(b[i] - start[i]);
    }
  }
  diff = change = 0.0;
  if (d.empty()) return;
  double s = 0.0;
  for (double v : d) s += v;
  diff = s / d.size();
  change = c / d.size();
  std::sort(d.begin(), d.end());
  if (p99) *p99 = d[static_cast<std::size_t>(0.99 * (d.size() - 1))];
  if (most) *most = d.back();
}

// Bump -----------------------------------------------------------------

// Centre of the bump, m
const double kBumpX = 1300.0, kBumpY = 600.0;
// Its width, m: 2.5 widths out it is below 0.2 % of its height
const double kBumpWidth = 150.0;

/// Plane beach 1:50 from 40 m, with or
/// without a mound whose flanks face every way
Grid beach(bool bump) {
  const int n = 101;
  const double dx = 20.0;
  Grid bed(n, n);
  for (int iy = 0; iy < n; ++iy) {
    for (int ix = 0; ix < n; ++ix) {
      double z = -40.0 + ix * dx / 50.0;  // 1:50
      if (bump) {
        // 10 m high, width 150 m at x = 1300 m (14 m deep), y = 600 m:
        // wider than the smoothing of the contours (sigma = L0 / 2 = 50
        // m), with slopes up to 0.06, three times the beach, so that its
        // flanks face every way
        const double rx = ix * dx - kBumpX, ry = iy * dx - kBumpY;
        z += 10.0 * std::exp(-(rx * rx + ry * ry) / (kBumpWidth * kBumpWidth));
      }
      bed(ix, iy) = z;
    }
  }
  return bed;
}

int bumpCase() {
  Checks check;
  const double dx = 20.0;
  WaveCondition c;
  c.azimuth = 270.0 - 50.0;  // from the south-west, 50 degrees off the normal
  c.height = 1.0;
  c.period = 8.0;
  WaveFieldSettings s;
  s.cellside = dx;
  s.bed_friction = false;
  Grid rough(101, 101);
  rough.fill(0.001);
  WaveFieldResult plain, bumped;
  std::string error;
  if (!check(waveField(beach(false), rough, c, s, plain, error), error) ||
      !check(waveField(beach(true), rough, c, s, bumped, error), error))
    return 1;
  double ex, ey;
  waveDirection(c.azimuth, ex, ey);
  // Nodes where the old rule (|alpha0| >= 89 degrees) would have taken all
  // energy: the bump must have them, or the test proves nothing
  int facing = 0;
  for (arma::uword i = 0; i < bumped.normal_x.n_elem; ++i) {
    const double cosine = bumped.normal_x[i] * ex + bumped.normal_y[i] * ey;
    if (cosine <= std::cos(89.0 * kPi / 180.0)) ++facing;
  }
  // Two wavelengths behind the bump along the waves, from its edge 2.5
  // widths from its centre
  const double edge = 2.5 * kBumpWidth;
  const double h = 40.0 - (kBumpX + edge) / 50.0;
  const double length = 2.0 * kPi / waveNumber(c.period, h);
  const double reach = edge + 2.0 * length;
  double worst = 0.0;
  int points = 0;
  for (double extra = 0.0; extra <= 200.0; extra += dx) {
    const double x = kBumpX + (reach + extra) * ex;
    const double y = kBumpY + (reach + extra) * ey;
    const int ix = static_cast<int>(std::lround(x / dx));
    const int iy = static_cast<int>(std::lround(y / dx));
    if (ix < 0 || ix > 100 || iy < 0 || iy > 100) break;
    if (!(plain.hrms(ix, iy) > 0.0)) continue;
    worst = std::max(worst, std::fabs(bumped.hrms(ix, iy) / plain.hrms(ix, iy) -
                                      1.0));
    ++points;
  }
  std::printf("bump: %d nodes face 89 degrees or more away from the waves; "
              "%d nodes from %.0f m behind the bump (two wavelengths %.0f m "
              "from its edge): Hrms differs by at most %.2f %% (5 %%)\n",
              facing, points, reach, 2.0 * length, 100.0 * worst);
  check(facing > 0, "the bump has nodes that face away from the waves");
  check(points > 0, "nodes behind the bump");
  check(worst <= 0.05, "Hrms behind the bump within 5 % of the beach");
  return check.result();
}

// A coast with a corner, like that of example 22 --------------------------

/// Its start: bed, layers and the settings of the waves of example 22
struct Coast {
  int nx = 0, ny = 0;
  double dx = 100.0, sea = 0.0;
  Grid top;
  Strata strata;
  std::vector<WaveCondition> conditions{{120.0, 1.5, 9.0, 1.0}};
  std::vector<double> diameter{2.0e-3, 0.25e-3, 0.02e-3};

  bool load(Checks& check, int sources = 1) {
    std::ifstream in(std::string(STDSA_TEST_DATA) + "/coast_bed.txt");
    std::string comment;
    std::getline(in, comment);
    in >> nx >> ny >> sea;
    if (!check(static_cast<bool>(in) && nx > 0 && ny > 0, "coast_bed.txt"))
      return false;
    top.set_size(nx, ny);
    for (int iy = 0; iy < ny; ++iy)
      for (int ix = 0; ix < nx; ++ix) in >> top(ix, iy);
    if (!check(static_cast<bool>(in), "coast_bed.txt: all heights")) return false;
    // Fractions 0, 0.8, 0.2 in the rock and in 2 m of deposits on it
    // (the deposit thickness is a choice of the test); active layer 0.1 m
    std::string error;
    const int classes = 3;
    if (!check(Strata::make(nx, ny, classes, sources, 0.1, strata, error),
               error))
      return false;
    const double fraction[classes] = {0.0, 0.8, 0.2};
    const int types = classes * sources;
    std::vector<double> rock(types), v(types);
    strata.beginLayer();
    for (long i = 0; i < static_cast<long>(nx) * ny; ++i) {
      // With two sources the west half of the grid is source 0, the east
      // half source 1; the rock sheds both alike
      const int own = sources > 1 && (i % nx) >= nx / 2 ? 1 : 0;
      for (int t = 0; t < types; ++t) {
        rock[t] = fraction[t / sources] / sources;
        v[t] = t % sources == own ? 2.0 * fraction[t / sources] : 0.0;
      }
      if (!check(strata.setRock(i, rock.data(), error), error)) return false;
      strata.layDown(i, v.data());
    }
    strata.beginLayer();
    return true;
  }
};

int coastCurrent() {
  Checks check;
  Coast coast;
  if (!coast.load(check)) return 1;
  Grid ks;
  bedRoughness(coast.strata, coast.diameter, {0.0, 0.0, 0.0}, ks);
  std::vector<WaveFieldResult> fields(1);
  WaveFieldSettings ws;
  ws.cellside = coast.dx;
  ws.sea_level = coast.sea;
  std::string error;
  if (!check(waveField(coast.top, ks, coast.conditions[0], ws, fields[0],
                       error), error))
    return 1;
  CurrentSettings cs;
  cs.cellside = coast.dx;
  cs.sea_level = coast.sea;
  cs.mixing = 0.5;
  Grid vx, vy;
  if (!check(longshoreCurrent(coast.top, coast.conditions, fields, cs, vx, vy,
                              error), error))
    return 1;
  const WaveFieldResult& f = fields[0];
  int breaking = 0, still = 0, slow = 0;
  double least = 1e300;
  std::vector<double> speeds;
  for (arma::uword i = 0; i < vx.n_elem; ++i) {
    // Waves break at an angle: D_b > 0 and a part of e along the contours
    const double along = f.dir_y[i] * f.normal_x[i] - f.dir_x[i] * f.normal_y[i];
    // Wet nodes only: on land the field takes what reaches it as D_b
    if (!(coast.sea - coast.top[i] > 0.0)) continue;
    if (!(f.breaking[i] > 0.0) || along == 0.0) continue;
    ++breaking;
    const double v = std::hypot(vx[i], vy[i]);
    speeds.push_back(v);
    least = std::min(least, v);
    if (!(v > 0.0)) ++still;
    if (v < 0.01) ++slow;  // the speed below which a face carries nothing
  }
  std::sort(speeds.begin(), speeds.end());
  const auto at = [&](double p) {
    return speeds.empty() ? 0.0
                          : speeds[static_cast<std::size_t>(p * (speeds.size() - 1))];
  };
  std::printf("example 22's coast: %d nodes where the waves break at an "
              "angle; current there: least %.3e m/s, median %.3f, 90 %% %.3f, "
              "largest %.3f m/s; %d at 0, %d below 0.01 m/s\n",
              breaking, least, at(0.5), at(0.9), at(1.0), still, slow);
  // Along the southern and the northern coast (the rows below and above
  // the middle), the median of the breaking nodes
  for (int half = 0; half < 2; ++half) {
    std::vector<double> v;
    for (int iy = half ? coast.ny / 2 : 0; iy < (half ? coast.ny : coast.ny / 2);
         ++iy)
      for (int ix = 0; ix < coast.nx; ++ix)
        if (coast.sea - coast.top(ix, iy) > 0.0 && f.breaking(ix, iy) > 0.0)
          v.push_back(std::hypot(vx(ix, iy), vy(ix, iy)));
    std::sort(v.begin(), v.end());
    std::printf("  %s half: %zu breaking nodes, median current %.3f m/s\n",
                half ? "northern" : "southern", v.size(),
                v.empty() ? 0.0 : v[v.size() / 2]);
  }
  check(breaking > 0, "waves break at an angle somewhere");
  check(still == 0, "current not 0 wherever waves break at an angle");
  return check.result();
}

// Tables ---------------------------------------------------------------

int tables() {
  Checks check;
  Random random(7);
  double worstU = 0.0, worstH = 0.0, worstC = 0.0, worstF = 0.0;
  for (int c = 0; c < 50; ++c) {
    const double T = random.range(2.0, 20.0);
    const double hs = random.range(0.1, 6.0);
    const double gamma = breakerIndex(hs, T);
    const DepthTable table(T, gamma);
    const double omega = 2.0 * kPi / T;
    for (int j = 0; j < 2000; ++j) {
      const double h = 0.001 * std::pow(5000.0 / 0.001, random.uniform());
      const double k = refK(T, h);
      const double hm = refHm(k, h, gamma);
      const double hrms = hm * random.range(0.1, 1.0);
      const double ub = omega * hrms / (2.0 * std::sinh(k * h));
      const double u = table.orbital(hrms, h);
      if (ub > 0.0) worstU = std::max(worstU, std::fabs(u - ub) / ub);
      worstH = std::max(worstH, std::fabs(table.largestHeight(h) - hm) / hm);
      worstC = std::max(worstC,
                        std::fabs(table.at(h).per_cg * refCg(T, h) - 1.0));
    }
  }
  // Swart's friction factor, for A / k_s from its limit up to 1e14
  for (int j = 0; j < 100000; ++j) {
    const double r = 1.571 * std::pow(1.0e14, random.uniform());
    const double direct = std::exp(5.213 * std::pow(r, -0.194) - 5.977);
    const double fw = swartFriction(r, 2.0 * kPi, 1.0);  // A = r, k_s = 1 m
    worstF = std::max(worstF, std::fabs(fw - direct) / direct);
  }
  std::printf("tables of 50 conditions at 100000 depths from 0.001 to 5000 m: "
              "largest relative error of u_b %.2e, of H_m %.2e, of c_g %.2e; "
              "of f_w at 100000 sizes %.2e (1e-12)\n",
              worstU, worstH, worstC, worstF);
  check(worstU <= 1e-12, "u_b within 1e-12 of the direct solution");
  check(worstH <= 1e-12, "H_m within 1e-12 of the direct solution");
  check(worstC <= 1e-12, "c_g within 1e-12 of the direct solution");
  check(worstF <= 1e-12, "f_w within 1e-12 of the direct law");
  return check.result();
}

// Tolerance of the waves ---------------------------------------------------

int waveTolerance() {
  Checks check;
  // Plane beach 1:50 from 15 m to 5 m above the sea, no rivers; the waves
  // of example 22 at 30 degrees; the classes of example 22; one step of
  // 2 ka with the wave field held
  const int nx = 60, ny = 40;
  const double dx = 25.0;
  Grid top(nx, ny);
  for (int iy = 0; iy < ny; ++iy)
    for (int ix = 0; ix < nx; ++ix) top(ix, iy) = -15.0 + ix * dx / 50.0;
  Coast c;
  Strata strata;
  std::string error;
  Random random(3);
  Grid deposit(nx, ny);
  deposit.fill(2.0);
  if (!check(makeLayers(nx, ny, 3, 1, 0.1, deposit, strata, random, error),
             error))
    return 1;
  std::vector<double> settling;
  for (double d : c.diameter) settling.push_back(settlingSpeed(d, 0.0));
  const std::vector<double> porosity(3, 0.4);
  const std::vector<WaveCondition> conditions{{270.0 + 30.0, 1.5, 9.0, 1.0}};
  Grid ks;
  bedRoughness(strata, c.diameter, {0.0, 0.0, 0.0}, ks);
  std::vector<WaveFieldResult> fields(1);
  WaveFieldSettings ws;
  ws.cellside = dx;
  if (!check(waveField(top, ks, conditions[0], ws, fields[0], error), error))
    return 1;
  const std::vector<DepthTable> tables = depthTables(conditions);
  const DiffusivityAt k = [&](double, const Grid& h, double* d) {
    waveDiffusivity(conditions, tables, fields, settling, porosity, ks,
                    0.0, h, 3, d);
  };
  Grid result[2];
  int increments[2];
  const double tolerance[2] = {0.1, 0.001};
  for (int r = 0; r < 2; ++r) {
    Grid t = top;
    Strata s = strata;
    DiffusionSettings ds;
    ds.cellside = dx;
    ds.height_tolerance = tolerance[r];
    DiffusionReport report;
    if (!check(diffuse(t, s, 0.0, 2.0, k, ds, report, error), error)) return 1;
    result[r] = t;
    increments[r] = report.increments;
  }
  double diff, change;
  compare(top, result[0], result[1], diff, change);
  std::printf("tolerance of the waves: %d increments at 0.1 m, %d at 0.001 m; "
              "mean error %.3e m against mean bed change %.4f m: %.2e %% (5 %%)\n",
              increments[0], increments[1], diff, change,
              100.0 * diff / change);
  check(change > 0.0, "the bed changes");
  check(diff <= 0.05 * change, "mean error at most 5 % of the mean bed change");
  return check.result();
}

}  // namespace

int main(int argc, char** argv) {
  const std::string name = argc > 1 ? argv[1] : "";
  if (name == "bump") return bumpCase();
  if (name == "coast_current") return coastCurrent();
  if (name == "tables") return tables();
  if (name == "wave_tolerance") return waveTolerance();
  std::printf("unknown case '%s'\n", name.c_str());
  return 2;
}

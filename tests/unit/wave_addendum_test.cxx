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
    Tests of wave routing, coastal current and tables: one case
    per run. "Classes and sources" of the whole program is not here; the
    routing is tested with two sources per class in `routing_sources`.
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
#include "processes/wave_routing.h"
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

  RoutingSettings settings() const {
    RoutingSettings rs;
    rs.waves.cellside = dx;
    rs.waves.sea_level = sea;
    rs.mixing = 0.5;
    rs.height_tolerance = 0.1;
    rs.diameter = diameter;
    rs.class_roughness.assign(3, 0.0);
    for (double d : diameter) rs.settling.push_back(settlingSpeed(d, 0.0));
    rs.porosity.assign(3, 0.4);
    return rs;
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
  const RoutingSettings rs = c.settings();
  const std::vector<WaveCondition> conditions{{270.0 + 30.0, 1.5, 9.0, 1.0}};
  Grid ks;
  bedRoughness(strata, c.diameter, rs.class_roughness, ks);
  std::vector<WaveFieldResult> fields(1);
  WaveFieldSettings ws;
  ws.cellside = dx;
  if (!check(waveField(top, ks, conditions[0], ws, fields[0], error), error))
    return 1;
  const std::vector<DepthTable> tables = depthTables(conditions);
  const DiffusivityAt k = [&](double, const Grid& h, double* d) {
    waveDiffusivity(conditions, tables, fields, rs.settling, rs.porosity, ks,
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

// Routing, uniform coast -----------------------------------------------------

int routingUniform() {
  Checks check;
  // Straight coast along x: 1:50 from 12 m to land; waves 30 degrees off
  // the normal, so the current runs along x and is the same in every column
  const int nx = 40, ny = 40;
  const double dx = 25.0;
  Grid top(nx, ny);
  for (int iy = 0; iy < ny; ++iy)
    for (int ix = 0; ix < nx; ++ix) top(ix, iy) = -12.0 + iy * dx / 50.0;
  Coast c;
  RoutingSettings rs = c.settings();
  rs.waves.cellside = dx;
  rs.lengths.assign(8, 0.25);  // 2 ka in 8 sub-steps
  const std::vector<WaveCondition> conditions{{180.0 + 30.0, 1.5, 9.0, 1.0}};
  Strata strata;
  Random random(5);
  Grid deposit(nx, ny);
  deposit.fill(2.0);
  std::string error;
  if (!check(makeLayers(nx, ny, 3, 1, 0.1, deposit, strata, random, error),
             error))
    return 1;
  // The same mixture at every node, so that the coast is uniform
  {
    Strata even;
    if (!check(Strata::make(nx, ny, 3, 1, 0.1, even, error), error)) return 1;
    const double rock[3] = {0.0, 0.8, 0.2}, v[3] = {0.0, 1.6, 0.4};
    even.beginLayer();
    for (long i = 0; i < static_cast<long>(nx) * ny; ++i) {
      if (!check(even.setRock(i, rock, error), error)) return 1;
      even.layDown(i, v);
    }
    even.beginLayer();
    strata = even;
  }
  Grid both = top, slope = top;
  Strata sb = strata, ss = strata;
  RoutingReport rb, rsl;
  if (!check(routeByWaves(both, sb, 0.0, 2.0, conditions, rs, rb, error),
             error))
    return 1;
  rs.current = false;
  if (!check(routeByWaves(slope, ss, 0.0, 2.0, conditions, rs, rsl, error),
             error))
    return 1;
  double worst = 0.0, change = 0.0;
  for (arma::uword i = 0; i < top.n_elem; ++i) {
    worst = std::max(worst, std::fabs(both[i] - slope[i]));
    change = std::max(change, std::fabs(slope[i] - top[i]));
  }
  std::printf("routing, uniform coast: the current moved %.4e m3 in and "
              "%.4e m3 out over the edges; bed with current and down-slope "
              "part against the down-slope part alone: largest difference "
              "%.3e m (1e-6), largest down-slope change %.3f m\n",
              rb.in, rb.out, worst, change);
  check(rb.out > 0.0, "the current carries sediment");
  check(worst <= 1e-6, "no change of the bed beyond the down-slope part");
  return check.result();
}

// Routing, volume ------------------------------------------------------------

/// One step of the routing on a random bed with land, 1 or 2 sources
struct Random22 {
  int nx = 30, ny = 30, sources = 1;
  double dx = 50.0;
  Grid top;
  Strata strata;
  std::vector<WaveCondition> conditions;

  bool make(std::uint64_t seed, int sourceCount, Checks& check) {
    sources = sourceCount;
    Random random(seed);
    top = randomBed(nx, ny, dx, random, 5);
    Grid deposit(nx, ny);
    for (arma::uword i = 0; i < deposit.n_elem; ++i)
      deposit[i] = random.uniform() < 0.15 ? 0.0 : random.range(0.0, 2.0);
    std::string error;
    if (!check(makeLayers(nx, ny, 3, sources, 0.2, deposit, strata, random,
                          error), error))
      return false;
    const int count = 1 + static_cast<int>(seed % 2);
    for (int c = 0; c < count; ++c) {
      WaveCondition w;
      w.azimuth = random.range(0.0, 360.0);
      w.height = random.range(0.5, 3.0);
      w.period = random.range(5.0, 12.0);
      w.share = 1.0 / count;
      conditions.push_back(w);
    }
    return true;
  }
};

int routingVolume() {
  Checks check;
  double worst = 0.0;
  int substeps = 0;
  for (int bed = 0; bed < 12; ++bed) {
    Random22 w;
    if (!w.make(500 + bed, 1 + bed % 2, check)) return 1;
    Coast c;
    RoutingSettings rs = c.settings();
    rs.waves.cellside = w.dx;
    const std::vector<double> before = budget(w.strata);
    const Grid top0 = w.top;
    const std::vector<double> lost = rockLost(w.strata);
    RoutingReport report;
    std::string error;
    if (!check(routeByWaves(w.top, w.strata, 0.0, 1.0e-2, w.conditions, rs,
                            report, error), error))
      return 1;
    substeps += report.substeps;
    const std::vector<double> after = budget(w.strata);
    const double area = w.dx * w.dx;
    Sum moved;
    for (arma::uword i = 0; i < w.top.n_elem; ++i) {
      moved.add(std::fabs(w.top[i] - top0[i]) / 2.0);
      moved.add(w.strata.rockLost(i) - lost[i]);
    }
    moved.add((report.in + report.out) / area);
    const double scale = std::max(moved.value(), 1e-300);
    // Each class: its types summed over the sources
    for (int k = 0; k < 3; ++k) {
      double change = 0.0, edges = 0.0;
      for (int s = 0; s < w.sources; ++s) {
        const int t = k * w.sources + s;
        change += after[t] - before[t];
        edges += (report.type_in[t] - report.type_out[t]) / area;
      }
      worst = std::max(worst, std::fabs(change - edges) / scale);
    }
    check(report.unbalanced == 0.0, "nothing unbalanced");
  }
  std::printf("routing, volume: 12 random beds with land, 1 and 2 sources, "
              "%d sub-steps: each class closes to %.2e of the volume moved "
              "(1e-10)\n", substeps, worst);
  check(worst <= 1e-10, "each class closes within 1e-10");
  return check.result();
}

// Routing with two sources per class ---------------------------------------

int routingSources() {
  Checks check;
  double worst = 0.0, worstClass = 0.0;
  for (int bed = 0; bed < 4; ++bed) {
    Random22 one, two;
    if (!one.make(700 + bed, 1, check)) return 1;
    // The same bed and the same classes, each split into two sources: the
    // west half of the grid source 0, the east half source 1
    two = one;
    const Grid top0 = one.top;
    std::string error;
    two.sources = 2;
    if (!check(Strata::make(two.nx, two.ny, 3, 2, 0.2, two.strata, error),
               error))
      return 1;
    two.strata.beginLayer();
    std::vector<double> v1(3), v2(6), r2(6);
    for (long i = 0; i < static_cast<long>(one.nx) * one.ny; ++i) {
      const int own = (i % one.nx) >= one.nx / 2 ? 1 : 0;
      one.strata.volumes(i, 1, v1.data());
      const double* r1 = one.strata.rock(i);
      for (int t = 0; t < 6; ++t) {
        r2[t] = r1[t / 2] / 2.0;
        v2[t] = t % 2 == own ? v1[t / 2] : 0.0;
      }
      if (!check(two.strata.setRock(i, r2.data(), error), error)) return 1;
      two.strata.layDown(i, v2.data());
    }
    two.strata.beginLayer();
    Coast c;
    RoutingSettings rs = c.settings();
    rs.waves.cellside = one.dx;
    // The first two sub-steps that the control keeps for one source. The
    // flux through a node is up to 1e5 times its active layer on these
    // beds, so a difference of rounding between the two runs grows about
    // 1e3 times in each sub-step; over two it is still at rounding level
    {
      Random22 probe = one;
      RoutingReport r;
      if (!check(routeByWaves(probe.top, probe.strata, 0.0, 1.0e-2,
                              probe.conditions, rs, r, error), error))
        return 1;
      rs.lengths.assign(r.lengths.begin(),
                        r.lengths.begin() + std::min<std::size_t>(2, r.lengths.size()));
    }
    double span = 0.0;
    for (double l : rs.lengths) span += l;
    RoutingReport a, b;
    if (!check(routeByWaves(one.top, one.strata, 0.0, span, one.conditions,
                            rs, a, error), error) ||
        !check(routeByWaves(two.top, two.strata, 0.0, span, two.conditions,
                            rs, b, error), error))
      return 1;
    for (arma::uword i = 0; i < one.top.n_elem; ++i) {
      worst = std::max(worst, std::fabs(one.top[i] - two.top[i]));
      const std::vector<double> c1 = column(one.strata, i);
      const std::vector<double> c2 = column(two.strata, i);
      for (int k = 0; k < 3; ++k)
        worstClass = std::max(worstClass, std::fabs(c1[k] - c2[2 * k] - c2[2 * k + 1]));
    }
    double moved = 0.0;
    for (arma::uword i = 0; i < one.top.n_elem; ++i)
      moved = std::max(moved, std::fabs(one.top[i] - top0[i]));
    std::printf("  bed %d: %zu sub-steps, %.4f ka; largest change of the bed "
                "%.3f m; out %.4e and %.4e m3\n", bed, rs.lengths.size(), span,
                moved, a.out, b.out);
    // The limit lies above the rounding noise of the routing: moving the
    // bed by 1e-14 m changes this volume by up to 1.6e-7 of itself
    check(std::fabs(a.out - b.out) <= 1e-6 * std::max(a.out, 1.0),
          "the same volume leaves with two sources");
  }
  std::printf("routing with two sources per class against one: largest "
              "difference of the bed %.3e m, of the volume of a class in a "
              "column %.3e m (1e-6)\n", worst, worstClass);
  check(worst <= 1e-6, "the same bed with two sources per class");
  check(worstClass <= 1e-6, "the same classes with two sources per class");
  return check.result();
}

// Faces that open with the depth ------------------------------------------

/// A node filled to the sea lets nothing pass, a node just below it must let
/// next to nothing pass. For every node less than 1 m deep of random beds
/// after one sub-step: the node at two depths, the first so small that the
/// routing takes it for full, the second just large enough to be wet. The
/// fields and the current see water in both cases, so what differs in the
/// next sub-step comes from the opening alone.
int routingOpening() {
  Checks check;
  // Either side of 1e-9 m, below which a node counts as full
  const double full = 1.0e-10, film = 1.1e-9;
  // The capacity of a node is up to some 1e4 m in these sub-steps. Open by
  // film / 0.1 m = 1.1e-8 it moves up to about 1e-4 m
  const double limit = 1.0e-4;
  double worst = 0.0;
  long nodes = 0;
  for (int bed = 0; bed < 4; ++bed) {
    Random22 start;
    if (!start.make(700 + bed, 1, check)) return 1;
    Coast c;
    RoutingSettings rs = c.settings();
    rs.waves.cellside = start.dx;
    std::string error;
    RoutingReport r;
    {
      Random22 probe = start;
      if (!check(routeByWaves(probe.top, probe.strata, 0.0, 1.0e-2,
                              probe.conditions, rs, r, error), error))
        return 1;
    }
    const double step = r.lengths[0];
    rs.lengths = {step};
    if (!check(routeByWaves(start.top, start.strata, 0.0, step,
                            start.conditions, rs, r, error), error))
      return 1;
    for (arma::uword i = 0; i < start.top.n_elem; ++i) {
      if (start.top[i] > 0.0 || start.top[i] < -1.0) continue;
      ++nodes;
      Random22 a = start, b = start;
      a.top[i] = -full;
      b.top[i] = -film;
      if (!check(routeByWaves(a.top, a.strata, 0.0, step, a.conditions, rs,
                              r, error), error) ||
          !check(routeByWaves(b.top, b.strata, 0.0, step, b.conditions, rs,
                              r, error), error))
        return 1;
      for (arma::uword j = 0; j < start.top.n_elem; ++j) {
        if (j != i) worst = std::max(worst, std::fabs(a.top[j] - b.top[j]));
      }
    }
  }
  std::printf("routing, opening of the faces: %ld nodes near the sea, full "
              "against a film of 1.1e-9 m: largest difference of another "
              "node %.2e m (%.0e)\n", nodes, worst, limit);
  check(nodes > 0, "there are nodes near the sea");
  check(worst <= limit, "a film of water carries next to nothing");
  return check.result();
}

// Routing, convergence --------------------------------------------------------

int routingConvergence() {
  Checks check;
  Coast coast;
  if (!coast.load(check)) return 1;
  const Grid start = coast.top;
  const Strata layers = coast.strata;
  RoutingSettings rs = coast.settings();

  // One step of 2 ka with the control
  Grid top = start;
  Strata strata = layers;
  RoutingReport report;
  std::string error;
  const std::vector<double> before = budget(strata);
  const std::vector<double> lost = rockLost(strata);
  auto clock = std::chrono::steady_clock::now();
  if (!check(routeByWaves(top, strata, 0.0, 2.0, coast.conditions, rs, report,
                          error), error))
    return 1;
  const double time = seconds(clock);
  std::printf("example 22, one step of 2 ka: %.2f s, %d sub-steps (%zu "
              "parts), %d rejected, limit %s; largest accepted difference "
              "%.4f m; sweeps up to %d, %d cycles unconverged; spilled %.4e "
              "m3, %.4e m3 above the sea; %ld diffusion increments\n",
              time, report.substeps, report.lengths.size(), report.rejected,
              report.limit_reached ? "reached" : "not reached",
              report.largest_difference, report.largest_sweeps,
              report.unconverged, report.spilled, report.above_sea,
              report.diffusion_increments);
  // The volumes of this step
  {
    const std::vector<double> after = budget(strata);
    const double area = coast.dx * coast.dx;
    Sum moved;
    for (arma::uword i = 0; i < top.n_elem; ++i) {
      moved.add(std::fabs(top[i] - start[i]) / 2.0);
      moved.add(strata.rockLost(i) - lost[i]);
    }
    moved.add((report.in + report.out) / area);
    double worst = 0.0;
    for (int t = 0; t < strata.types(); ++t) {
      const double change = after[t] - before[t];
      const double edges = (report.type_in[t] - report.type_out[t]) / area;
      worst = std::max(worst, std::fabs(change - edges) / moved.value());
    }
    std::printf("  volume: in %.4e m3, out %.4e m3; each class closes to "
                "%.2e (1e-10)\n", report.in, report.out, worst);
    check(worst <= 1e-10, "volumes of the step close");
  }

  // The same sub-steps again, and each of them halved
  RoutingSettings replay = rs;
  replay.lengths = report.lengths;
  Grid same = start;
  Strata sameStrata = layers;
  RoutingReport r1;
  if (!check(routeByWaves(same, sameStrata, 0.0, 2.0, coast.conditions, replay,
                          r1, error), error))
    return 1;
  check(arma::approx_equal(same, top, "absdiff", 0.0),
        "the kept sub-steps taken again give the same bed");
  replay.lengths.clear();
  for (double l : report.lengths) {
    replay.lengths.push_back(0.5 * l);
    replay.lengths.push_back(0.5 * l);
  }
  Grid fine = start;
  Strata fineStrata = layers;
  RoutingReport r2;
  clock = std::chrono::steady_clock::now();
  if (!check(routeByWaves(fine, fineStrata, 0.0, 2.0, coast.conditions, replay,
                          r2, error), error))
    return 1;
  const double fineTime = seconds(clock);
  double diff, change, p99 = 0.0, most = 0.0;
  compare(start, top, fine, diff, change, &p99, &most);
  std::printf("  against twice the sub-steps (%zu, %.2f s): mean difference "
              "%.4f m, 99 %% %.3f m, largest %.3f m; mean bed change %.4f m; "
              "ratio %.2f %% (10 %%)\n",
              replay.lengths.size(), fineTime, diff, p99, most, change,
              100.0 * diff / change);
  check(change > 0.0, "the bed changes");
  check(diff <= 0.10 * change,
        "mean difference to twice the sub-steps at most 10 % of the mean "
        "bed change");
  return check.result();
}

}  // namespace

int main(int argc, char** argv) {
  const std::string name = argc > 1 ? argv[1] : "";
  if (name == "bump") return bumpCase();
  if (name == "coast_current") return coastCurrent();
  if (name == "tables") return tables();
  if (name == "wave_tolerance") return waveTolerance();
  if (name == "routing_uniform") return routingUniform();
  if (name == "routing_volume") return routingVolume();
  if (name == "routing_sources") return routingSources();
  if (name == "routing_opening") return routingOpening();
  if (name == "routing_convergence") return routingConvergence();
  std::printf("unknown case '%s'\n", name.c_str());
  return 2;
}

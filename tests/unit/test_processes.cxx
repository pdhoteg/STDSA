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
    Processes against their exact or published behaviour: compaction with
    erosion and reburial, weight of the deposits, means of curves over a
    step, stream power with any slope exponent, organic carbon, inclined
    shear, a thrust sequence, gaps opened by lateral motion, cementation
\*---------------------------------------------------------------------------*/

#include <cmath>
#include <functional>
#include <limits>
#include <map>
#include <sstream>
#include <string>
#include <vector>

#include "check.h"
#include "core/piecewise_curve.h"
#include "core/strata.h"
#include "model/pspi.h"
#include "processes/bedrock.h"
#include "processes/cementation.h"
#include "processes/compaction.h"
#include "processes/faults.h"
#include "processes/isostasy.h"
#include "processes/organic.h"
#include "processes/stream_power.h"
#include "processes/tides.h"

using namespace stdsa;
using test::atMost;
using test::near;

namespace {

Strata columns(int nx, int ny, int classes, double active = 1e-3) {
  Strata s;
  std::string error;
  CHECK_THAT(Strata::make(nx, ny, classes, 1, active, s, error), error);
  std::vector<double> rock(classes, 1.0 / classes);
  for (long node = 0; node < (long)nx * ny; node++)
    s.setRock(node, rock.data(), error);
  return s;
}

PiecewiseCurve curve(const Curve& points) {
  PiecewiseCurve c;
  std::string error;
  CHECK_THAT(PiecewiseCurve::make(points, c, error), error);
  return c;
}

void burial() {
  CompactionInput in;
  in.porosity = Vec{0.63, 0.0};
  in.decay = Vec{1960.0, 1960.0};
  in.grain_density = Vec{2720.0, 2650.0};
  Strata s = columns(1, 1, 2);
  std::vector<Grid> reached, shifts;
  std::vector<ByteGrid> cut;
  Grid top(1, 1, arma::fill::zeros), none;
  auto lay = [&](double mud, double sand) {
    s.beginLayer();
    const double load[2] = {mud, sand};
    top(0) += s.settle(0, load);
  };
  auto erode = [&](double h) {
    double load[2] = {0, 0};
    s.beginLayer();
    top(0) -= s.cut(0, h, false, load).dz < 0 ? h : h;
  };
  auto compact = [&]() {
    compactColumns(top, s, reached, top, in, {}, none, shifts, cut);
    return s.thickness(0, 1);
  };
  Grid thick, mass;
  lay(100, 0);
  const double fresh = compact();
  near("a layer at the surface", fresh, 100, 1e-9);
  depositMass(s, reached, in, 1030, thick, mass);
  const double grains = (mass(0) - 1030 * thick(0)) / (2720 - 1030);
  const double pores = 0.63 * 1960 * (1 - std::exp(-100.0 / 1960));
  near("grains of the layer (m)", grains, 100 - pores, 1e-6);

  lay(0, 2000);
  const double deep = compact();
  near("buried under 2 km", deep, compactedThickness(100, 0, 2000, 0.63, 1960),
    0.01);
  depositMass(s, reached, in, 1030, thick, mass);
  near("its grains are all there", (mass(0) - 1030 * thick(0) -
    2000 * (2650 - 1030)) / (2720 - 1030), grains, 1e-3);
  erode(2000);
  near("unroofed: it does not swell", compact(), deep, 1e-3);
  lay(0, 2000);
  near("buried as deep again: no change", compact(), deep, 0.01);
  // Layers so thin that 1 - exp(-h/c) has no digits left: the porosity is
  // that of one depth
  for (double h : {1e-18, 1e-15, 1e-13, 1e-10, 1e-6}) {
    const double from = 1 - 0.7 * std::exp(-10.0 / 500);
    const double to = 1 - 0.7 * std::exp(-60.0 / 500);
    near("a very thin layer", compactedThickness(h, 10, 60, 0.7, 500) / h,
         from / to, 1e-7);
  }
  lay(0, 1000);
  near("buried deeper: as if once", compact(),
    compactedThickness(100, 0, 3000, 0.63, 1960), 0.02);

  // Layers taken over from a result are at their present depth
  Strata old = columns(1, 1, 2);
  const double mud[2] = {100, 0}, sand[2] = {0, 2000};
  old.beginLayer();
  old.settle(0, mud);
  old.beginLayer();
  old.settle(0, sand);
  const std::vector<Grid> bases = layerBases(old);
  near("base of the lower layer", bases[0](0), 2100, 1e-9);
  near("base of the upper layer", bases[1](0), 2000, 1e-9);
}

void stepMeans() {
  const PiecewiseCurve bump = curve({{0, 0}, {5, 10}, {10, 0}});
  CHECK(!bump.bends(0, 5));
  CHECK(!bump.bends(5, 10));
  CHECK(bump.bends(4, 6));
  CHECK(!bump.bends(12, 14));
  near("mean over a peak", bump.stepMean(0, 10, 1), 5, 1e-9);
  near("straight part", bump.stepMean(0, 4, 1), 4, 1e-9);
}

void streamPower() {
  // One channel to the sea; steep, with a small slope exponent
  for (double n : {0.5, 0.67, 1.0, 2.0}) {
    const int nx = 12;
    Strata s = columns(nx, 3, 1);
    s.beginLayer();
    Grid top(nx, 3);
    for (int iy = 0; iy < 3; iy++)
      for (int ix = 0; ix < nx; ix++)
        top(ix, iy) = ix * 40.0 - 20;
    const Grid before = top;
    StreamPowerInput in;
    in.k = 200;
    in.n = n;
    in.transport = 1e10;
    Grid q;
    double lost = 0, sea = 0;
    erodeByStreamPower(top, s, Vec{1.0}, 100, 0, 5, 0, Vec{0.01}, in, q, lost,
      sea);
    bool fine = true, cuts = false;
    for (int iy = 0; iy < 3; iy++)
      for (int ix = 1; ix < nx; ix++) {
        const double z = top(ix, iy);
        fine = fine && std::isfinite(z) && z <= before(ix, iy) + 20 &&
          z >= before.min() - 1;
        cuts = cuts || z < before(ix, iy) - 1;
      }
    CHECK_THAT(fine, "stream power with n = " + std::to_string(n));
    CHECK_THAT(cuts, "it cuts with n = " + std::to_string(n));
  }
}

void coveredRock() {
  // A thin cover of loose sediment on hard rock goes first; the rock below
  // it is then cut at its own rate, however the time is divided
  auto cut = [](double erodibility, double cover, int calls) {
    const int nx = 12;
    Strata s = columns(nx, 3, 1);
    s.beginLayer();
    Grid top(nx, 3);
    for (int iy = 0; iy < 3; iy++)
      for (int ix = 0; ix < nx; ix++) {
        const double load[1] = {cover};
        top(ix, iy) = ix * 40.0 - 20 +
          (cover > 0 ? s.settle((long)iy * nx + ix, load) : 0.0);
      }
    StreamPowerInput in;
    in.k = 200;
    in.sed_k = 50;
    in.transport = 1e10;
    const Grid rock(nx, 3, arma::fill::value(erodibility));
    Grid q;
    double lost = 0, sea = 0;
    for (int c = 0; c < calls; c++)
      erodeByStreamPower(top, s, Vec{1.0}, 100, c * 5.0 / calls,
        (c + 1) * 5.0 / calls, 0, Vec{0.01}, in, q, lost, sea, &rock);
    return s.rockLost(1 * nx + 6);
  };
  near("no cut into rock that rivers do not cut", cut(0, 0.3, 1), 0, 1e-9);
  const double bare = cut(0.1, 0, 1);
  CHECK_THAT(bare > 0, "bare rock is cut");
  near("rock under a thin cover, one call", cut(0.1, 0.3, 1), bare,
    0.2 * bare);
  near("rock under a thin cover, 16 calls", cut(0.1, 0.3, 16), bare,
    0.2 * bare);
}

void rockLookedUp() {
  // Soft rock 3 m thick on rock that rivers do not cut: the cut stops
  // there within one call, to an increment of 1 m
  const int nx = 12;
  Strata s = columns(nx, 3, 1);
  s.beginLayer();
  Grid top(nx, 3), start;
  for (int iy = 0; iy < 3; iy++)
    for (int ix = 0; ix < nx; ix++) top(ix, iy) = ix * 40.0 - 20;
  start = top;
  StreamPowerInput in;
  in.k = 200;
  in.transport = 1e10;
  Grid rock(nx, 3, arma::fill::ones), q;
  double lost = 0, sea = 0;
  erodeByStreamPower(top, s, Vec{1.0}, 100, 0, 50, 0, Vec{0.01}, in, q, lost,
    sea, &rock, nullptr, [&] {
      for (arma::uword i = 0; i < top.n_elem; i++)
        rock(i) = start(i) - top(i) < 3 ? 1.0 : 0.0;
    });
  double most = 0;
  for (long i = 0; i < (long)top.n_elem; i++)
    most = std::max(most, s.rockLost(i));
  CHECK_THAT(most >= 3, "the soft rock is cut through");
  test::atMost("cut into the hard rock (m)", most - 3, 1.02);
}

void carbon() {
  OrganicInput in;
  in.productivity = 100;
  in.burial_max = 1;
  in.burial_rate = 1e-9;
  in.anoxic_efficiency = 1;
  Grid top(3, 1), deposit(3, 1, arma::fill::ones), oxygen, c;
  top(0) = -1;
  top(1) = -20;
  top(2) = -400;
  bottomOxygen(top, 0, in, oxygen);
  buriedCarbon(top, deposit, oxygen, 0, 1, 0, in, c);
  // All that reaches the floor is buried: g/m2 in 1 ka
  near("1 m of water: the production", c(0) / 1000, 100, 0.1);
  near("20 m of water: the production", c(1) / 1000, 100, 0.1);
  near("400 m: Suess (1980)", c(2) / 1000, 100 / (0.0238 * 400 + 0.212), 0.1);
}

FaultInput fault(int count) {
  FaultInput f;
  f.factor = Vec(count, arma::fill::ones);
  for (int i = 0; i < count; i++)
    f.trace.push_back({{(double)(1000 + 1500 * i), -1e6},
      {(double)(1000 + 1500 * i), 1e6}});
  f.type = Vec(count, arma::fill::value(2.0));
  f.dip = Vec(count, arma::fill::value(30.0));
  f.time_curve.resize(count);
  return f;
}

void faults() {
  std::ostringstream log;
  // Thrusts of 10 m of slip each, one step of 25 m
  FaultInput f = fault(3);
  ThrustSequenceInput seq;
  seq.faults = Vec{1.0, 2.0, 3.0};
  seq.rule = 1;
  seq.slip = Vec{10.0};
  FaultSet set;
  CHECK_THAT(set.build(f, seq, 100, 60, 3, log), log.str());
  Grid tect(60, 3, arma::fill::zeros), step;
  CHECK(set.addDisplacement(tect, 0, 25, step, Grid(), log));
  near("first thrust", std::fabs(set.lastSlip()[0]), 10, 1e-9);
  near("second thrust", std::fabs(set.lastSlip()[1]), 10, 1e-9);
  near("third thrust", std::fabs(set.lastSlip()[2]), 5, 1e-9);

  // Inclined shear: the lines keep the motion across themselves. With the
  // shear vertical, the subsidence is the slope of the fault at the foot
  FaultInput n = fault(1);
  n.type = Vec{1.0};
  n.dip = Vec{60.0};
  n.profile = Vec{2.0};
  n.detach_depth = Vec{3000.0};
  n.fw_ratio = Vec{0.0};
  n.taper = Vec{3.0};
  std::map<double, std::vector<double>> found;
  for (double angle : {90.0, 60.0}) {
    n.shear_angle = Vec{angle};
    FaultSet one;
    CHECK_THAT(one.build(n, ThrustSequenceInput(), 100, 60, 3, log),
      log.str());
    Grid t(60, 3, arma::fill::zeros);
    CHECK(one.addDisplacement(t, 0, 1, step, Grid(), log));
    const double most = std::fabs(t.min()) > t.max() ? t.min() : t.max();
    for (int ix = 0; ix < 60; ix++)
      found[angle].push_back(t(ix, 1) / most);
  }
  const double tand = std::tan(60 * M_PI / 180), k = tand / 3000;
  const double lean = std::tan(30 * M_PI / 180);
  auto at = [&](double angle, double x) { // Distance x from the trace
    const std::vector<double>& v = found[angle];
    const int i = 10 + (int)(x / 100), j = 10 - (int)(x / 100);
    return std::max(i < 60 ? v[i] : 0.0, j >= 0 ? v[j] : 0.0);
  };
  near("vertical shear at 900 m", at(90, 900) / at(90, 100),
    std::exp(-k * 800), 0.01);
  // Foot of the line that comes out at x = xi + depth lean
  auto wanted = [&](double x) {
    double xi = x;
    for (int i = 0; i < 200; i++)
      xi += 0.3 * (x - xi - 3000 * (1 - std::exp(-k * xi)) * lean);
    const double s = tand * std::exp(-k * xi);
    return s / (1 + s * lean);
  };
  near("inclined shear at 900 m", at(60, 900) / at(60, 100),
    wanted(900) / wanted(100), 0.01);
}

void gaps() {
  // A rigid hanging wall slides 500 m away: the gap of five nodes is
  // filled from the ground next to it, not from the columns that left
  FaultInput f = fault(1);
  f.type = Vec{1.0};
  f.dip = Vec{45.0};
  f.lateral = Vec{1.0};
  f.taper = Vec{3.0};
  std::ostringstream log;
  FaultSet set;
  CHECK_THAT(set.build(f, ThrustSequenceInput(), 100, 60, 3, log), log.str());
  Grid tect(60, 3, arma::fill::zeros), step;
  CHECK(set.addDisplacement(tect, 0, 1000, step, Grid(), log));
  std::vector<int> src;
  CHECK(set.lateralSources(src));
  bool ordered = true;
  int most = 0;
  for (int ix = 1; ix < 60; ix++) {
    ordered = ordered && src[ix] >= src[ix - 1];
    most = std::max(most, src[ix] - src[ix - 1]);
    std::printf("%d ", src[ix]);
  }
  std::printf("\n");
  CHECK(ordered);
  near("largest jump of the source (nodes)", most, 1, 0);
}

void cement() {
  // A layer below the active layer and one within it: each loses the same
  // part, however the active layer is shared
  Strata s = columns(1, 1, 2, 10.0);
  const double load[2] = {4, 0};
  s.beginLayer();
  s.settle(0, load);
  s.beginLayer();
  s.settle(0, load);
  CementationInput in;
  in.from = Vec{1.0};
  in.to = Vec{2.0};
  in.meteoric_rate = 0.1;
  in.meteoric_depth = 100;
  Grid top(1, 1, arma::fill::value(50.0)), done;
  cementColumns(top, s, 100, 0, 1, curve({{0, 0}}), in, done);
  near("cemented in 1 ka (m)", done(0), 8 * (1 - std::exp(-0.1)), 1e-9);
}

void foldedRock() {
  // The bedrock boundary at the surface 0; folding thickens the deposits
  // by 5 m and lifts the ground as much: the rock stays
  Strata s = columns(1, 1, 1);
  s.beginLayer();
  const double load[1] = {10};
  s.settle(0, load);
  BedrockUnitInput in;
  in.base = {0.0, -1000.0};
  in.base_map.resize(2);
  in.erodibility = Vec{1.0, 2.0};
  in.fractions.resize(2);
  std::ostringstream log;
  BedrockUnits units;
  if (!CHECK_THAT(units.setup(in, s, log), log.str())) return;
  const double factor[1] = {1.5};
  s.stretch(0, factor);
  // Rock at 1 m before; 10 m of deposit, now 15 m; the ground rose by 5 m,
  // all of it in the tectonics
  Grid top(1, 1, arma::fill::value(16.0)), tect(1, 1, arma::fill::value(5.0));
  Grid fold(1, 1, arma::fill::value(5.0)), unit, k;
  units.update(top, tect, fold, s, unit, k);
  near("unit under folded deposits", unit(0), 1, 0);
}

void latestReflection() {
  // A reflector later than the trace is long must not come in at its top
  PspiModel m;
  m.nz = 60;
  m.dz = 50;
  m.slowness.assign(60, 1.0 / 2000);
  m.reflectors.resize(1);
  PspiReflector r;
  r.k = 53;
  r.tau = 0;
  r.r = 1;
  m.reflectors[0].push_back(r);
  PspiSettings s;
  s.dt = 0.004;
  s.ns = 256; // 1.02 s; the reflection comes at 2.65 s
  s.frequency = 25;
  s.max_frequency = rickerMaxFrequency(25);
  PspiResult out;
  pspiModelAndMigrate(m, s, out);
  double most = 0;
  for (double v : out.zero_offset) most = std::max(most, std::fabs(v));
  test::atMost("late reflection in a short trace", most, 1e-3);
}

/// Peak flow per width where the water is stored behind the node
double peakFlow(double stored, double width, double period) {
  return 3.14159265358979323846 / 2 * stored / (period * 1800) / width;
}

void tidalCurrentsCase() {
  const double cs = 100, range = 2, period = 12.42;
  TidalCurrents t;
  // A channel three nodes wide between dry banks, its sea in the east: the
  // water stored behind a node goes through it, at the same speed over the
  // width. The bed is uneven along the channel only
  Grid bed(40, 5, arma::fill::value(5));
  for (int x = 0; x < 39; x++)
    for (int y = 1; y < 4; y++)
      bed(x, y) = -3 - 0.5 * std::sin(0.7 * x);
  for (int y = 1; y < 4; y++) bed(39, y) = -20;
  CHECK(tidalCurrents(bed, cs, 0, range, period, 10, t));
  double worst = 0;
  for (int x = 0; x < 39; x++) {
    const double want = peakFlow(cs * cs * range * (x + 0.5), cs, period);
    for (int y = 1; y < 4; y++)
      worst = std::max(worst, std::fabs(t.flow[x + 40 * y] / want - 1));
  }
  atMost("flow of a channel against its prism", worst, 1e-9);
  near("mean depth (m)", t.depth[10 + 80], 3 + 0.5 * std::sin(7.0), 1e-12);
  near("no current in the open sea", t.velocity(39, 2), 0, 0);

  // A wide bay with a flat bed: the same flow over the whole width. A deep
  // channel along it carries more
  Grid bay(40, 21, arma::fill::value(-3));
  bay.row(39).fill(-20);
  CHECK(tidalCurrents(bay, cs, 0, range, period, 10, t));
  near("flat bay: side against middle", t.velocity(30, 0) / t.velocity(30, 10),
       1, 1e-9);
  bay.submat(0, 10, 38, 10).fill(-6);
  CHECK(tidalCurrents(bay, cs, 0, range, period, 10, t));
  near("h^2 in a channel 6 m deep against 3 m: flow",
       t.flow[20 + 40 * 10] / t.flow[20], 4, 0.1);

  // A sea at both ends takes half each, and none flows in the middle
  Grid two(41, 3, arma::fill::value(-3));
  two.row(0).fill(-20);
  two.row(40).fill(-20);
  CHECK(tidalCurrents(two, cs, 0, range, period, 10, t));
  near("two seas: no flow in the middle", t.flow[20 + 41], 0, 1e-12);
  near("two seas: the same to both", t.flow[1 + 41] / t.flow[39 + 41], 1,
       1e-9);

  // Turned by a quarter, an uneven bay gives the same
  Grid rough(30, 20);
  for (int x = 0; x < 30; x++)
    for (int y = 0; y < 20; y++)
      rough(x, y) = -2 + 2.5 * std::sin(0.9 * x + 0.3 * y) * std::cos(0.8 * y);
  rough.row(29).fill(-20);
  CHECK(tidalCurrents(rough, cs, 0, range, period, 10, t));
  const Grid before = t.velocity;
  const Grid turned = arma::flipud(rough.t());
  CHECK(tidalCurrents(turned, cs, 0, range, period, 10, t));
  const Grid back = arma::flipud(t.velocity).t();
  atMost("turned by a quarter (m/s)", arma::abs(back - before).max(), 1e-9);

  // A pond that high water does not reach has no tide
  Grid pond(20, 3, arma::fill::value(-2));
  pond.row(19).fill(-20);
  pond.row(8).fill(4);
  CHECK(tidalCurrents(pond, cs, 0, range, period, 10, t));
  near("pond without a tide", t.velocity(4, 1), 0, 0);
  CHECK(t.velocity(12, 1) > 0);
}

/// The tides keep the volume of each class, and scour no deeper than the
/// depth at which the flow reaches the critical speed
void tidalBed() {
  const int nx = 40, ny = 21, n = nx * ny;
  Strata s = columns(nx, ny, 2, 0.5);
  Grid top(nx, ny, arma::fill::value(-1.5)), velocity;
  top.row(nx - 1).fill(-20);
  s.beginLayer();
  const double load[2] = {6, 6};
  for (int i = 0; i < n; i++) s.settle(i, load);
  const Grid start = top;
  TideInput in;
  in.range = 3;
  in.factor = 5;
  in.critical_velocity = Vec{0.35, 0.2};
  TideTotals totals;
  std::string error;
  for (int k = 0; k < 20; k++)
    CHECK_THAT(moveByTides(top, s, 200, 0.1 * k, 0.1 * (k + 1), 0,
                           Vec{0.03, 0.0005}, in, velocity, totals, error),
               error);
  CHECK(totals.eroded > 0);
  atMost("change of the volume (m over a node)",
         std::fabs(arma::accu(top - start)) / n, 1e-9);
  atMost("fastest current after 2 ka (m/s)", velocity.max(), 0.45);
}

} // namespace

int main(int argc, char** argv) {
  const std::map<std::string, std::function<void()>> cases = {
    {"burial", burial}, {"step_means", stepMeans},
    {"stream_power", streamPower}, {"covered_rock", coveredRock},
    {"rock_looked_up", rockLookedUp}, {"carbon", carbon}, {"faults", faults},
    {"gaps", gaps}, {"cement", cement}, {"folded_rock", foldedRock},
    {"latest_reflection", latestReflection},
    {"tidal_currents", tidalCurrentsCase}, {"tidal_bed", tidalBed}};
  const auto chosen = cases.find(argc > 1 ? argv[1] : "");
  if (chosen == cases.end()) {
    std::printf("give one of the cases\n");
    return 1;
  }
  chosen->second();
  return test::result();
}

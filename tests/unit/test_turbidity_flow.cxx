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
    Tests of the current over a given floor, against exact solutions
\*---------------------------------------------------------------------------*/

#include "turbidity_check.h"
#include "processes/turbidity_currents.h"
#include "processes/turbidity_flow.h"
#include "processes/turbidity_laws.h"

#include <algorithm>
#include <random>

using namespace stdsa;

namespace {

const double kDeep = 1000.0;  // level of the sea, far above every current

/// Runs a current without sources; false if it has no finite speed
bool follow(TurbidityFlow& flow, double time) {
  double t = 0.0;
  while (t < time) {
    const double dt = flow.advance(time - t, {});
    if (!(dt > 0.0)) return false;
    t += dt;
  }
  return true;
}

void stillLayer() {
  const int n = 40;
  TurbidityFlow flow(n, n, 1, 100.0, 0.001);
  std::mt19937 random(1);
  std::uniform_real_distribution<double> rough(0.0, 20.0);
  Grid top(n, n);
  for (double& z : top) z = -500.0 + rough(random);
  // A rim above the layer, because water leaves freely over the edges
  for (int i = 0; i < n; ++i) {
    top(i, 0) = top(i, n - 1) = top(0, i) = top(n - 1, i) = -450.0;
  }
  flow.setFloor(top, 0.0);
  // Some of the floor is higher than the top of the layer
  const double level = -485.0;
  for (int iy = 0; iy < n; ++iy) {
    for (int ix = 0; ix < n; ++ix) {
      const double h = std::max(0.0, level - top(ix, iy));
      flow.thickness(ix, iy) = h;
      flow.grains(ix, iy, 0) = 0.01 * h;
      if (h > 0.0) flow.touch(ix, iy);
    }
  }
  double fastest = 0.0;
  for (int i = 0; i < 1000; ++i) {
    if (!(flow.advance(1.0e9, {}) > 0.0)) fastest = 1.0;
    for (int iy = 0; iy < n; ++iy) {
      for (int ix = 0; ix < n; ++ix) {
        fastest = std::max(fastest, flow.speed(ix, iy));
      }
    }
  }
  check::below("largest speed in 1000 increments (m/s)", fastest, 1.0e-12);
}

/// Ritter's solution: thickness at x after time t, the dam at x = 0
double ritter(double x, double t, double height, double wave) {
  const double speed = x / t;
  if (speed <= -wave) return height;
  if (speed >= 2.0 * wave) return 0.0;
  const double part = (2.0 * wave - speed) / (3.0 * wave);
  return part * part * height;
}

void damBreak() {
  const double length = 2000.0, height = 10.0, c = 0.01, time = 300.0;
  const int cells[] = {200, 400, 800};
  const double limit[] = {0.6, 0.3, 0.15};  // percent
  const double wave = std::sqrt(kGrainWeight * c * height);
  for (int run = 0; run < 3; ++run) {
    for (const bool turned : {false, true}) {
      const int n = cells[run];
      const double side = length / n;
      TurbidityFlow flow(turned ? 1 : n, turned ? n : 1, 1, side, 0.0);
      flow.setMixing(false);
      flow.setFloor(Grid(turned ? 1 : n, turned ? n : 1, arma::fill::zeros),
                    kDeep);
      const auto node = [&](int i) { return turned ? Node(0, i) : Node(i, 0); };
      for (int i = 0; i < n / 2; ++i) {
        const Node p = node(i);
        flow.thickness(p.x, p.y) = height;
        flow.grains(p.x, p.y, 0) = height * c;
        flow.touch(p.x, p.y);
      }
      check::that("runs", follow(flow, time));
      double error = 0.0;
      const int parts = 20;  // of a cell, for the mean of the solution
      for (int i = 0; i < n; ++i) {
        double exact = 0.0;
        for (int j = 0; j < parts; ++j) {
          const double x =
            (i + (j + 0.5) / parts) * side - length / 2.0;
          exact += ritter(x, time, height, wave) / parts;
        }
        const Node p = node(i);
        error += std::fabs(flow.thickness(p.x, p.y) - exact) * side;
      }
      check::below(std::to_string(n) + " cells, error (% of volume)",
                   100.0 * error / (height * length / 2.0), limit[run]);
    }
  }
}

/// Steady current along x: discharge, momentum and grains per width
struct Steady { double q, m, s; };
struct Current { double h, u, c; };

const double kSlope = 0.05, kDrag = 0.004;
const double kSize = 0.1e-3, kFall = 0.00789;

/// The fast one of the two states with these fluxes
Current stateOf(const Steady& f) {
  // m = q^2 / h + G h^2 / 2 with G = weight * s / q. Below the critical
  // thickness the right side falls with h.
  const double g = kGrainWeight * f.s / f.q;
  double low = 0.0;
  double high = std::cbrt(f.q * f.q / g);
  for (int i = 0; i < 100; ++i) {
    const double h = (low + high) / 2.0;
    (f.q * f.q / h + g * h * h / 2.0 > f.m ? low : high) = h;
  }
  const double h = (low + high) / 2.0;
  return {h, f.q / h, f.s / f.q};
}

double lift(double speed) {
  return kFall * looseErosion(std::sqrt(kDrag) * speed, kSize, kFall, kSize,
                              0.0);
}

/// Change along x, eqs. 17a to c of Parker et al. (1986)
Steady change(const Steady& f, bool grains) {
  const Current a = stateOf(f);
  const double weight = kGrainWeight * a.c;
  const double ri = weight * a.h / (a.u * a.u);
  Steady d;
  d.q = mixingRate(ri) * a.u;
  d.m = weight * a.h * kSlope - kDrag * a.u * a.u;
  d.s = grains ? lift(a.u) -
                   kFall * floorRatio(std::sqrt(kDrag) * a.u, kFall) * a.c
               : 0.0;
  return d;
}

Steady rungeKutta(const Steady& f, double dx, bool grains) {
  const auto add = [](const Steady& a, const Steady& b, double x) {
    return Steady{a.q + b.q * x, a.m + b.m * x, a.s + b.s * x};
  };
  const Steady k1 = change(f, grains);
  const Steady k2 = change(add(f, k1, dx / 2.0), grains);
  const Steady k3 = change(add(f, k2, dx / 2.0), grains);
  const Steady k4 = change(add(f, k3, dx), grains);
  // Weights 1, 2, 2, 1 over 6: the method of order 4
  Steady next = add(f, k1, dx / 6.0);
  next = add(next, k2, dx / 3.0);
  next = add(next, k3, dx / 3.0);
  return add(next, k4, dx / 6.0);
}

/// Largest errors of thickness, speed and concentration. The first `held`
/// cells are held on the solution.
double steadyError(double side, bool grains, int held) {
  const double length = 4000.0;
  const int n = static_cast<int>(length / side + 0.5);
  const double h0 = 2.0, u0 = 1.0, c0 = 0.004;
  std::vector<Current> exact(n);
  // Cell i reaches from i * side to (i + 1) * side. A cell of the scheme holds
  // the means of thickness, discharge and grains, so the solution is averaged
  // over each cell, too.
  const Steady start{h0 * u0,
                     h0 * u0 * u0 + kGrainWeight * c0 * h0 * h0 / 2.0,
                     h0 * u0 * c0};
  const int parts = 40;  // steps of the solution in a cell
  Steady f = start;
  for (int i = 0; i < n; ++i) {
    double h = 0.0, q = 0.0, s = 0.0;
    for (int j = 0; j < parts; ++j) {
      // The value in the middle of each part
      const Steady middle = rungeKutta(f, side / parts / 2.0, grains);
      const Current a = stateOf(middle);
      h += a.h;
      q += a.h * a.u;
      s += a.h * a.c;
      f = rungeKutta(f, side / parts, grains);
    }
    exact[i] = {h / parts, q / h, s / h};
  }

  TurbidityFlow flow(n, 1, 1, side, kDrag);
  Grid top(n, 1);
  for (int i = 0; i < n; ++i) top(i, 0) = -kSlope * side * i;
  flow.setFloor(top, kDeep);
  const auto hold = [&](int cells) {
    for (int i = 0; i < cells; ++i) {
      flow.thickness(i, 0) = exact[i].h;
      flow.momentumX(i, 0) = exact[i].h * exact[i].u;
      flow.momentumY(i, 0) = 0.0;
      flow.grains(i, 0, 0) = exact[i].h * exact[i].c;
      flow.touch(i, 0);
    }
  };
  hold(n);
  // Twice the time that water needs through all cells at the first speed
  double t = 0.0;
  while (t < 2.0 * length / u0) {
    const double dt = flow.advance(1.0e9, {});
    if (!(dt > 0.0)) return 1.0e9;
    t += dt;
    if (grains) {
      for (int i = 0; i < n; ++i) {
        const double h = flow.thickness(i, 0);
        if (h < TurbidityFlow::kDry) continue;
        const double u = flow.speed(i, 0);
        const double loss =
          dt * kFall * floorRatio(std::sqrt(kDrag) * u, kFall) / h;
        double& s = flow.grains(i, 0, 0);
        s = s / (1.0 + loss) + dt * lift(u);
      }
    }
    hold(held);
  }
  double error = 0.0;
  double far = 0.0;  // the same from 200 m on, where the inlet is forgotten
  for (int i = held; i < n; ++i) {
    const double h = flow.thickness(i, 0);
    error = std::max(error, std::fabs(h / exact[i].h - 1.0));
    error = std::max(error, std::fabs(flow.speed(i, 0) / exact[i].u - 1.0));
    error = std::max(error,
                     std::fabs(flow.grains(i, 0, 0) / h / exact[i].c - 1.0));
    if (i * side >= 200.0) {
      far = std::max({far, std::fabs(h / exact[i].h - 1.0),
                      std::fabs(flow.speed(i, 0) / exact[i].u - 1.0),
                      std::fabs(flow.grains(i, 0, 0) / h / exact[i].c - 1.0)});
    }
  }
  check::tell("largest error beyond 200 m (%)", 100.0 * far);
  check::tell("speed at the end (m/s)", exact[n - 1].u);
  return 100.0 * error;
}

void steadyWithGrains() {
  for (const double side : {20.0, 10.0, 5.0}) {
    check::below("cells of " + std::to_string(static_cast<int>(side)) +
                   " m, largest error (%)",
                 steadyError(side, true, 2), 7.0);
  }
}

/// The edge of the grid lets no water in, so the outermost cells lose some
/// within each increment. Six held cells keep that away from the others.
void steadyWithoutGrains() {
  const double sides[] = {20.0, 10.0, 5.0};
  const double limits[] = {2.5, 1.5, 1.0};
  for (int i = 0; i < 3; ++i) {
    check::below("cells of " + std::to_string(static_cast<int>(sides[i])) +
                   " m, largest error (%)",
                 steadyError(sides[i], false, 6), limits[i]);
  }
}

/// Still water in a closed box: all grains settle, and lie on the floor
void closedBox() {
  const int n = 5;
  Strata strata;
  std::string error;
  Strata::make(n, n, 2, 1, 0.1, strata, error);
  strata.beginLayer();
  TurbiditySettings settings;
  settings.cellside = 100.0;
  settings.diameter = {0.12e-3, 0.02e-3};
  settings.settling = {0.01109, 3.0e-4};
  settings.porosity = {0.4, 0.6};
  // Land all around
  Grid top(n, n);
  top.fill(10.0);
  for (int iy = 1; iy < n - 1; ++iy) {
    for (int ix = 1; ix < n - 1; ++ix) top(ix, iy) = -100.0;
  }
  const double h = 10.0;
  const double grains[] = {0.03, 0.02};
  for (int type = 0; type < 2; ++type) {
    Strata bed = strata;
    TurbidityFlow flow(n, n, 2, settings.cellside, settings.drag);
    flow.setFloor(top, 0.0);
    for (int iy = 1; iy < n - 1; ++iy) {
      for (int ix = 1; ix < n - 1; ++ix) {
        flow.thickness(ix, iy) = h;
        flow.grains(ix, iy, type) = grains[type];
        flow.touch(ix, iy);
      }
    }
    TurbidityExchange exchange(flow, bed, settings, 0.0, nullptr);
    const double w = settings.settling[type];
    const double dt = 0.01 * h / (w * floorRatio(0.0, w));
    double worst = 0.0;
    double t = 0.0;
    const int steps = 150;  // 78 % of the grains settle
    for (int i = 1; i <= steps; ++i) {
      t += flow.advance(dt, {});
      exchange.run(dt, 1.0);
      const double exact = grains[type] * std::exp(-0.01 * i);
      worst = std::max(worst,
                       std::fabs(flow.grains(2, 2, type) / exact - 1.0));
    }
    check::near("time (s)", t, steps * dt, 1.0e-10);
    check::below("grains against the exponential (%)", 100.0 * worst, 1.0);
    exchange.settleAll(1.0);
    const double solid =
      bed.totals()[type] * (1.0 - settings.porosity[type]);
    check::near("grains in the deposit", solid, 9.0 * grains[type], 1.0e-12);
    check::near("rise of the floor", flow.floor(2, 2) + 100.0,
                bed.deposits(2 * n + 2), 1.0e-11);
  }
}

void roundSpreading() {
  const int half = 80;
  const int n = 2 * half + 1;
  const double side = 50.0;
  TurbidityFlow flow(n, n, 1, side, kDrag);
  flow.setFloor(Grid(n, n, arma::fill::zeros), kDeep);
  const double height = 50.0, radius = 800.0;
  const int parts = 10;  // of a cell, for the round edge of the column
  for (int iy = 0; iy < n; ++iy) {
    for (int ix = 0; ix < n; ++ix) {
      int inside = 0;
      for (int j = 0; j < parts * parts; ++j) {
        const double x = (ix - half - 0.5 + (j % parts + 0.5) / parts) * side;
        const double y = (iy - half - 0.5 + (j / parts + 0.5) / parts) * side;
        inside += x * x + y * y <= radius * radius;
      }
      if (inside == 0) continue;
      const double h = height * inside / (parts * parts);
      flow.thickness(ix, iy) = h;
      flow.grains(ix, iy, 0) = 0.01 * h;
      flow.touch(ix, iy);
    }
  }
  check::that("runs", follow(flow, 900.0));
  int front = half;
  while (front > 0 && flow.thickness(half + front, half) < 0.01) --front;
  check::tell("way to the front (m)", front * side);
  double worst = 0.0, uneven = 0.0;
  for (int r = 0; r <= 0.8 * front; ++r) {
    const double along = flow.thickness(half + r, half);
    const double d = r / std::sqrt(2.0);
    const int i = static_cast<int>(d);
    const double part = d - i;
    const double across =
      (1.0 - part) * flow.thickness(half + i, half + i) +
      part * flow.thickness(half + i + 1, half + i + 1);
    worst = std::max(worst, std::fabs(across / along - 1.0));
    for (const Node& p : {Node(half - r, half), Node(half, half + r),
                          Node(half, half - r)}) {
      uneven =
        std::max(uneven, std::fabs(flow.thickness(p.x, p.y) / along - 1.0));
    }
  }
  check::below("diagonals against axes (%)", 100.0 * worst, 3.0);
  check::below("the four axes against each other (%)", 100.0 * uneven,
               1.0e-9);
}

/// Water and grains leave over all edges, and none is lost on the way
void edges() {
  const int n = 40;
  TurbidityFlow flow(n, n, 2, 100.0, kDrag);
  flow.setMixing(false);
  flow.setFloor(Grid(n, n, arma::fill::zeros), kDeep);
  double before = 0.0;
  for (int iy = 10; iy < 30; ++iy) {
    for (int ix = 10; ix < 30; ++ix) {
      flow.thickness(ix, iy) = 40.0;
      flow.grains(ix, iy, 0) = 0.4;
      flow.grains(ix, iy, 1) = 0.2;
      before += 0.6;
      flow.touch(ix, iy);
    }
  }
  check::that("runs", follow(flow, 6000.0));
  const double left = flow.left(0) + flow.left(1);
  check::above("part of the grains that left", left / before, 0.2);
  check::near("in the current and left", flow.grainsInFlow() + left, before,
              1.0e-11);
  check::near("types keep their ratio", flow.left(1) / flow.left(0), 0.5,
              1.0e-11);
}

} // namespace

int main(int count, char** arguments) {
  return check::run({{"still_layer", stillLayer},
                     {"dam_break", damBreak},
                     {"steady_with_grains", steadyWithGrains},
                     {"steady_without_grains", steadyWithoutGrains},
                     {"closed_box", closedBox},
                     {"round_spreading", roundSpreading},
                     {"edges", edges}},
                    count, arguments);
}

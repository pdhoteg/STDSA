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
    Tests of the growth at one node
\*---------------------------------------------------------------------------*/

#include <algorithm>
#include <numeric>

#include "growth_check.h"
#include "processes/column_growth.h"
#include "processes/growth_laws.h"

using namespace stdsa;

namespace {

PiecewiseCurve light() {
  PiecewiseCurve curve;
  std::string error;
  lightCurve(LightSettings(), curve, error);
  return curve;
}

GrowthGroup reef(double rate) {
  GrowthGroup group;
  group.rate = rate;
  group.depth = light();
  return group;
}

/// Motion of a grid of one node
VerticalMotion crust(double rate, const PiecewiseCurve& time = {}) {
  Movement m;
  m.rate = rate;
  m.time = time;
  VerticalMotion motion;
  std::string error;
  VerticalMotion::make(1, 1, {m}, motion, error);
  return motion;
}

/// A node with its groups, sea and crust
struct Model {
  std::vector<GrowthGroup> groups;
  PiecewiseCurve sea;                       // empty: 0
  const VerticalMotion* motion = nullptr;   // null: at rest
  bool motion_done = true;
  GrowthControl control;
};

struct Outcome {
  double z = 0;                 // bed at the end, with all motion
  std::vector<double> laid;     // per group
  double thickness = 0;
  double highest = -1e300;      // greatest height above the sea at the ends of
                                // the steps, before a motion that comes later
  double closure = 0;           // greatest error of sum = change of height
  int divisions = 0;
  bool resolved = true;
};

/// Computes the node from time 0 to `end` in equal steps
Outcome compute(const Model& model, double z, double end, long steps) {
  Outcome out;
  out.z = z;
  out.laid.assign(model.groups.size(), 0.0);
  std::vector<double> rate, laid(model.groups.size());
  for (const GrowthGroup& group : model.groups) rate.push_back(group.rate);
  for (long i = 0; i < steps; ++i) {
    const double t0 = end * i / steps, t1 = end * (i + 1) / steps;
    GrowthStep step = GrowthStep::make(t0, t1, model.sea, model.groups,
                                       model.motion, model.motion_done);
    step.control = model.control;
    const double moved = model.motion ? model.motion->moved(0, t0, t1) : 0;
    const double weight = model.motion ? model.motion->weight(0, 0) : 0;
    ColumnGrowth column(step);
    const double start = out.z + (model.motion_done ? moved : 0);
    const ColumnResult result =
      column.grow(start, rate.data(), &weight, 0, laid.data());
    const double bed = start + result.thickness;
    const double sea = valueBefore(model.sea, t1);
    const double with_motion = bed + (model.motion_done ? 0 : moved);
    out.highest = std::max(out.highest, bed - sea);
    out.closure = std::max(out.closure,
                           std::abs(with_motion - sea - result.height));
    out.z = with_motion;
    for (std::size_t g = 0; g < laid.size(); ++g) out.laid[g] += laid[g];
    out.thickness += result.thickness;
    out.divisions = std::max(out.divisions, result.divisions);
    out.resolved = out.resolved && result.resolved;
  }
  return out;
}

/// The same in one step by very small steps of the midpoint rule, straight
/// from the equation. The small steps meet the points of all curves in time.
std::vector<double> integrate(const Model& model, double z, double end,
                              long small_steps) {
  std::vector<double> times{0, end};
  addTimes(model.sea, 0, end, times);
  for (const GrowthGroup& g : model.groups) addTimes(g.time, 0, end, times);
  if (model.motion) {
    for (const double t : model.motion->bends(0, end)) times.push_back(t);
  }
  sortUnique(times);
  const std::size_t groups = model.groups.size();
  std::vector<char> stops;
  std::vector<PiecewiseCurve> depth;
  for (const GrowthGroup& g : model.groups) {
    depth.push_back(g.depth.empty() ? underWaterCurve() : g.depth);
    stops.push_back(!growsAboveSea(g.depth));
  }
  const auto moved = [&](double t) {
    return model.motion ? model.motion->moved(0, 0, t) : 0;
  };
  // Both cases start from the bed without the motion of the step. Only if
  // the motion comes later must that bed stay below the sea.
  std::vector<double> laid(groups, 0.0), k(groups);
  const auto rates = [&](double t, double thickness) {
    const double bed = z + thickness - model.sea.value(t);
    const double h = bed + moved(t);
    for (std::size_t g = 0; g < groups; ++g) {
      const GrowthGroup& group = model.groups[g];
      const bool held = !model.motion_done && stops[g] && bed >= 0;
      k[g] = held ? 0 : group.rate * group.time.value(t, 1) *
                          depth[g].value(h);
    }
    return std::accumulate(k.begin(), k.end(), 0.0);
  };
  double thickness = 0;
  for (std::size_t i = 0; i + 1 < times.size(); ++i) {
    const double length = times[i + 1] - times[i];
    const long n = std::max(1L, std::lround(small_steps * length / end));
    const double dt = length / static_cast<double>(n);
    for (long j = 0; j < n; ++j) {
      const double t = times[i] + length * j / n;
      const double middle = thickness + dt / 2 * rates(t, thickness);
      thickness += dt * rates(t + dt / 2, middle);
      for (std::size_t g = 0; g < groups; ++g) laid[g] += dt * k[g];
    }
  }
  return laid;
}

double total(const std::vector<double>& values) {
  return std::accumulate(values.begin(), values.end(), 0.0);
}

double greatestDifference(const std::vector<double>& a,
                          const std::vector<double>& b) {
  double worst = 0;
  for (std::size_t i = 0; i < a.size(); ++i) {
    worst = std::max(worst, std::abs(a[i] - b[i]));
  }
  return worst;
}

void reefAtTheSea() {
  Model model;
  model.groups = {reef(5)};
  for (const double z : {-20.0, -0.5, -40.0}) {
    const Outcome one = compute(model, z, 100, 1);
    check::atMost("bed against the sea, one step", one.highest, 1e-12);
    for (const int steps : {10, 100, 1000}) {
      const Outcome many = compute(model, z, 100, steps);
      const std::string text = ", " + std::to_string(steps) + " steps";
      check::near("surface from " + std::to_string(z) + text, many.z, one.z,
                  1e-10);
      check::atMost("bed against the sea" + text, many.highest, 1e-12);
    }
  }
}

void lastMetre() {
  Model model;
  model.groups = {reef(5)};
  double worst = 0;
  for (int i = 1; i <= 100; ++i) {
    const double t = i * 0.02;
    worst = std::max(worst, std::abs(compute(model, -0.5, t, 1).z +
                                     0.5 * std::exp(-5 * t)));
  }
  check::atMost("against -0.5 exp(-G t), m", worst, 1e-7);
}

void from20m() {
  Model model;
  model.groups = {reef(5)};
  check::near("height after 3 ka", compute(model, -20, 3, 1).z, -5.0911,
              0.002);
}

void keepsUp() {
  Model model;
  model.groups = {reef(3)};
  model.sea = check::curve({{0, 0}, {100, 200}});
  for (const double z : {-10.0, -0.1, -25.0}) {
    check::near("height below the sea from " + std::to_string(z),
                compute(model, z, 60, 1).z - 120, -2.0 / 3, 1e-6);
  }
}

void drowns() {
  Model model;
  model.groups = {reef(3)};
  model.sea = check::curve({{0, 0}, {100, 200}});
  check::near("from 31 m", compute(model, -31, 60, 1).z - 120, -0.667, 1e-3);
  check::near("from 32 m", compute(model, -32, 60, 1).z - 120, -95.4, 0.2);
  double up = 31, down = 32;
  for (int i = 0; i < 40; ++i) {
    const double middle = (up + down) / 2;
    (compute(model, -middle, 100, 1).z - 200 > -1 ? up : down) = middle;
  }
  check::near("limit of the depth", up, 31.50, 0.005);
}

void subsidence() {
  const VerticalMotion sinks = crust(-2);
  Model crust_moves, sea_moves;
  crust_moves.groups = sea_moves.groups = {reef(3)};
  crust_moves.motion = &sinks;
  sea_moves.sea = check::curve({{0, 0}, {100, 200}});
  for (const double z : {-5.0, -31.0, -32.0}) {
    for (const int steps : {1, 60}) {
      check::near("thickness from " + std::to_string(z) + " in " +
                  std::to_string(steps) + " steps",
                  compute(crust_moves, z, 60, steps).thickness,
                  compute(sea_moves, z, 60, steps).thickness, 1e-10);
    }
  }
}

void motionAfter() {
  const VerticalMotion sinks = crust(-2);
  Model before, after;
  // A sea that rises slowly, so that the bed reaches it and follows it
  before.sea = after.sea = check::curve({{0, 0}, {50, 10}});
  before.motion = after.motion = &sinks;
  after.motion_done = false;
  // Growth that goes on right up to the sea always lacks the room of one
  // step. With light that fades near the sea the bed lies lower, and the
  // difference falls faster.
  GrowthGroup even;
  even.rate = 5;
  for (const bool fades : {false, true}) {
    before.groups = after.groups = {fades ? reef(5) : even};
    const double exact = compute(before, -3, 50, 1).z;
    double previous = 0;
    for (const int steps : {50, 100, 200, 400, 800}) {
      const Outcome out = compute(after, -3, 50, steps);
      check::atMost("bed against the sea before the motion, " +
                    std::to_string(steps) + " steps", out.highest, 1e-12);
      const double difference = std::abs(out.z - exact);
      std::printf("        difference to the motion before: %.4e m\n",
                  difference);
      if (previous > 0 && !fades) {
        check::between("order in the step", std::log2(previous / difference),
                       0.95, 1.05);
      } else if (previous > 1e-12) {
        check::isTrue("order in the step at least 1",
                      difference <= previous / 2);
      }
      previous = difference;
    }
  }
}

/// Four groups with different curves; the last one also grows above the sea
std::vector<GrowthGroup> fourGroups() {
  std::vector<GrowthGroup> groups(4);
  groups[0] = reef(1.5);
  groups[1].rate = 0.8;
  groups[1].depth = check::curve({{-250, 0}, {-150, 0.4}, {-80, 0.9},
                                  {-40, 1}, {-15, 1}, {-5, 0.5}, {0, 0}});
  groups[2].rate = 0.6;
  groups[2].depth = check::curve({{-0.5, 1}, {0, 0}});
  groups[3].rate = 0.3;
  groups[3].depth = check::curve({{-3, 0}, {-1, 1}, {1, 0.4}, {2, 0}});
  return groups;
}

void severalGroups() {
  Model model;
  model.groups = fourGroups();
  model.sea = check::curve({{0, 0}, {40, 30}});
  const VerticalMotion sinks = crust(-0.6), rises = crust(0.35);
  for (const VerticalMotion* motion : {&sinks, &rises}) {
    model.motion = motion;
    for (const double z : {-60.0, -25.0, -4.0}) {
      const std::string from = " from " + std::to_string(z);
      model.motion_done = true;
      // The test gives the bed without the motion to both computations
      const Outcome out = compute(model, z, 40, 1);
      check::atMost("sum of the groups - change of height" + from,
                    out.closure, 1e-12);
      check::atMost("sum of the groups - thickness" + from,
                    std::abs(total(out.laid) - out.thickness), 1e-12);
      check::atMost("a group against a fine integration" + from,
                    greatestDifference(out.laid,
                                       integrate(model, z, 40, 2000000)),
                    1e-6);
      model.motion_done = false;
      const Outcome later = compute(model, z, 40, 1);
      check::atMost("sum with the motion after" + from, later.closure, 1e-12);
      // The bed crosses the sea to and fro in the fine integration, which is
      // then only right to its step
      check::atMost("a group with the motion after" + from,
                    greatestDifference(later.laid,
                                       integrate(model, z, 40, 2000000)),
                    5e-5);
    }
  }
}

void jumps() {
  Model model;
  GrowthGroup shallow, deep;
  shallow.rate = 3;
  shallow.depth = check::curve({{-10, 0}, {-10, 1}, {-4, 1}, {-4, 0.2},
                                {0, 0.2}, {0, 0}});
  deep.rate = 1;
  deep.depth = check::curve({{-40, 0}, {-4, 0}, {-4, 1}, {0, 1}, {0, 0}});
  model.groups = {shallow, deep};
  // Below the jump at -4 m the groups give 3, above it 1.6 m/ka
  const auto seaRise = [&](double rise) {
    model.sea = check::curve({{0, 0}, {100, 100 * rise}});
  };
  seaRise(2);
  Outcome out = compute(model, -9, 20, 1);
  check::near("rise between both sides: stays at the jump", out.z - 40, -4,
              1e-12);
  // 5 m at 1 m/ka, then 15 ka with 2 = 3 p + 1.6 (1 - p)
  const double part = 0.4 / 1.4;
  check::near("first group in the mixture", out.laid[0],
              15 + 15 * (3 * part + 0.6 * (1 - part)), 1e-10);
  check::near("second group", out.laid[1], 15 * (1 - part), 1e-10);
  check::atMost("sum - change of height", out.closure, 1e-12);
  out = compute(model, -3.5, 20, 1);
  check::near("from above", out.z - 40, -4, 1e-12);
  seaRise(1);
  out = compute(model, -9, 20, 1);
  check::near("slower rise: grows to the sea", out.z - 20, 0, 1e-12);
  seaRise(3.5);
  out = compute(model, -9, 20, 1);
  // 1 m at 0.5 m/ka down to -10 m, then no growth at all
  check::near("faster rise: falls below", out.z - 70, -10 - 18 * 3.5, 1e-10);
  check::near("growth until then", out.thickness, 6, 1e-10);
  check::atMost("against a fine integration",
                greatestDifference(out.laid,
                                   integrate(model, -9, 20, 1000000)), 1e-4);

  // The crust sinks after the growth. The bed follows the sea until the
  // depth with the motion passes the jump at 16 m after 8 ka, where the bed
  // lies at the jump and at the sea at the same time.
  GrowthGroup light_only;
  light_only.rate = 4;
  light_only.depth = check::curve({{-16, 0}, {-16, 1}, {0, 1}, {0, 0}});
  const VerticalMotion sinks = crust(-2), rests = crust(0);
  model.groups = {light_only};
  model.motion = &sinks;
  model.motion_done = false;
  seaRise(1);
  out = compute(model, 0, 10, 1);
  check::near("jump passed at the sea", out.thickness, 8, 1e-12);
  check::atMost("sum - change of height", out.closure, 1e-12);
  check::isTrue("resolved", out.resolved);
  // A sea that falls meets the bed after 1 ka and leaves it dry
  model.motion = &rests;
  seaRise(-1);
  out = compute(model, -5, 10, 1);
  check::near("bed that comes out of the sea", out.thickness, 4, 1e-12);
  check::atMost("sum - change of height", out.closure, 1e-12);
}

PiecewiseCurve sine(double end, int points, double middle, double height,
                    double waves, double phase) {
  std::vector<std::pair<double, double>> list;
  for (int i = 0; i < points; ++i) {
    const double t = end * i / (points - 1);
    list.emplace_back(t, middle + height * std::sin(6.283185307179586 *
                                                    waves * t / end + phase));
  }
  return check::curve(list);
}

/// Sea, time curves and motion that all vary
Model varied(const VerticalMotion& motion) {
  Model model;
  model.groups = fourGroups();
  model.groups[0].rate = 4;
  model.groups[0].time = sine(100, 40, 1, 0.9, 3, 0);
  model.groups[1].time = sine(100, 40, 1, 0.5, 5, 1);
  model.sea = sine(100, 40, 0, 25, 2, 0.5);
  model.motion = &motion;
  return model;
}

void variedCurves() {
  const VerticalMotion motion = crust(-0.5, sine(100, 40, 0.5, 1, 1.5, 2));
  Model model = varied(motion);
  for (const double z : {-5.0, -30.0, -45.0}) {
    const std::string from = " from " + std::to_string(z);
    model.control = GrowthControl();
    const std::vector<double> fine = integrate(model, z, 100, 4000000);
    const Outcome out = compute(model, z, 100, 1);
    check::atMost("error of the thickness" + from,
                  std::abs(out.thickness - total(fine)), 0.01);
    check::atMost("greatest error of a group" + from,
                  greatestDifference(out.laid, fine), 0.01);
    check::isTrue("resolved, divisions " + std::to_string(out.divisions),
                  out.resolved);
    // Without the tolerance, against a much finer division of the same code
    model.control.equal_parts = 4096;
    const std::vector<double> limit = compute(model, z, 100, 1).laid;
    check::atMost("4096 parts against the fine integration" + from,
                  greatestDifference(limit, fine), 1e-5);
    std::vector<double> errors;
    for (const int parts : {1, 4, 16, 64}) {
      model.control.equal_parts = parts;
      errors.push_back(greatestDifference(
        compute(model, z, 100, 1).laid, limit));
      std::printf("        %d parts: error %.3e m\n", parts, errors.back());
    }
    check::between("order of the error" + from,
                   std::log2(errors.front() / errors.back()) / 6, 1.8, 2.3);
  }
}

void oneOrMany() {
  const VerticalMotion motion = crust(-0.5, sine(100, 40, 0.5, 1, 1.5, 2));
  const Model model = varied(motion);
  for (const double z : {-5.0, -30.0, -45.0}) {
    const double one = compute(model, z, 100, 1).thickness;
    double low = one, high = one;
    for (const int steps : {3, 10, 100, 1000}) {
      const double many = compute(model, z, 100, steps).thickness;
      low = std::min(low, many);
      high = std::max(high, many);
    }
    check::atMost("range of the thickness for 1 to 1000 steps from " +
                  std::to_string(z), high - low, 0.002);
  }
}

/// Random groups, seas and motions, with jumps, and beds that start exactly
/// at a point of a curve or at the sea
void randomCases() {
  check::Random random(11);
  double worst = 0, closure = 0, highest = 0;
  int unresolved = 0;
  for (int n = 0; n < 600; ++n) {
    Model model;
    const int groups = 1 + n % 3;
    for (int g = 0; g < groups; ++g) {
      GrowthGroup group;
      group.rate = random.from(0, 4);
      std::vector<std::pair<double, double>> points;
      double h = -20;
      for (int i = 0; i < 6; ++i) {
        points.emplace_back(h, std::max(0.0, random.from(-0.3, 1)));
        if (random.from(0, 1) < 0.6) h += std::floor(random.from(1, 6));
        if (h >= 0) break;
      }
      const bool above = n % 5 == 4 && g == 0;
      points.emplace_back(0, random.from(0, 1));
      points.emplace_back(above ? 4 : 0, 0);
      group.depth = check::curve(points);
      model.groups.push_back(group);
    }
    model.sea = check::curve({{0, 0}, {4, std::floor(random.from(-3, 12))},
                              {10, std::floor(random.from(-3, 20))}});
    const VerticalMotion motion = crust(std::floor(random.from(-4, 3)) / 2);
    model.motion = &motion;
    model.motion_done = n % 2 == 0;
    const double z = -std::floor(random.from(0, 20));
    const Outcome out = compute(model, z, 10, 1);
    const double error =
      greatestDifference(out.laid, integrate(model, z, 10, 100000));
    if (error > 2e-3 || out.closure > 1e-12) {
      std::printf("        case %d: error %.3e, sum %.3e\n", n, error,
                  out.closure);
    }
    worst = std::max(worst, error);
    closure = std::max(closure, out.closure);
    if (!out.resolved) ++unresolved;
    if (n % 5 != 4) {
      // Where the sea falls or the crust rises, a bed can come out of it
      const bool rises = model.sea.value(10) > model.sea.value(4);
      if (rises && model.sea.value(4) > 0 && motion.weight(0, 0) <= 0) {
        highest = std::max(highest, out.highest);
      }
    }
  }
  // At a jump the fine integration goes to and fro, one small step wide
  check::atMost("greatest error of a group", worst, 2e-3);
  check::atMost("sum - change of height", closure, 1e-12);
  check::atMost("bed against a sea that rises", highest, 1e-12);
  check::isTrue("all cases resolved", unresolved == 0);
}

} // namespace

int main(int count, char** arguments) {
  return check::runCase(count, arguments,
                        {{"reef_at_the_sea", reefAtTheSea},
                         {"last_metre", lastMetre},
                         {"from_20_m", from20m},
                         {"keeps_up", keepsUp},
                         {"drowns", drowns},
                         {"subsidence", subsidence},
                         {"motion_after", motionAfter},
                         {"several_groups", severalGroups},
                         {"jumps", jumps},
                         {"varied_curves", variedCurves},
                         {"one_or_many", oneOrMany},
                         {"random", randomCases}});
}

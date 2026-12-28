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

\*---------------------------------------------------------------------------*/

#include <cmath>
#include <functional>
#include <limits>
#include <random>

#include "core/detmath.h"
#include "model/run_loop.h"
#include "tests/unit/check.h"

using namespace stdsa;

namespace {

constexpr int kNx = 6, kNy = 5;

using Action = std::function<bool(const Pass&, ModelState&, Volumes&,
                                  std::string&)>;

/// A link that does what the test wants
class TestLink : public Link {
public:
  TestLink(std::string name, int place, Action action,
           std::vector<ProcessMap> maps = {})
      : name_(std::move(name)), place_(place), action_(std::move(action)),
        maps_(std::move(maps)) {}
  const std::string& name() const override { return name_; }
  int place() const override { return place_; }
  void describe(std::string&) const override {}
  std::vector<ProcessMap> maps() const override { return maps_; }
  bool run(const Pass& pass, ModelState& state, Volumes& volumes,
           std::string& error) override {
    return action_(pass, state, volumes, error);
  }

private:
  std::string name_;
  int place_;
  Action action_;
  std::vector<ProcessMap> maps_;
};

using Links = std::vector<std::unique_ptr<Link>>;

void add(Links& links, const std::string& name, int place, Action action,
         std::vector<ProcessMap> maps = {}) {
  links.push_back(std::make_unique<TestLink>(name, place, std::move(action),
                                             std::move(maps)));
}

/// Crust that calls back
class TestCrust : public Crust {
public:
  std::function<void(const Pass&, ModelState&, const ColumnsMoved&)> action;
  const std::string& name() const override { return name_; }
  bool move(const Pass& span, ModelState& state, const ColumnsMoved& moved,
            Volumes&, std::string&, std::string&) override {
    action(span, state, moved);
    return true;
  }

private:
  const std::string name_ = "crust";
};

ModelState flatState(double height) {
  ModelState state;
  std::string error;
  CHECK(Strata::make(kNx, kNy, 2, 1, 0.1, state.strata, error));
  const double rock[] = {0.25, 0.75};
  for (long n = 0; n < kNx * kNy; ++n)
    CHECK(state.strata.setRock(n, rock, error));
  state.top = Grid(kNx, kNy, arma::fill::value(height));
  return state;
}

StepPlan planOf(double start, double length, int steps, int rounds) {
  StepPlan plan;
  std::string error;
  CHECK(StepPlan::make(start, length, steps, rounds, plan, error));
  return plan;
}

/// Two processes that act on the same height at the same time
void mirror(bool decay_first, const std::vector<double>& wanted) {
  const double exact = dm::exp(-1.0) - 1;       // -0.632121
  double before = 0;
  for (std::size_t i = 0; i < wanted.size(); ++i) {
    Links links;
    add(links, "decay", decay_first ? 1 : 2,
        [](const Pass& p, ModelState& s, Volumes&, std::string&) {
          s.top *= dm::exp(-(p.end - p.begin));
          return true;
        });
    add(links, "fall", decay_first ? 2 : 1,
        [](const Pass& p, ModelState& s, Volumes&, std::string&) {
          s.top -= p.end - p.begin;
          return true;
        });
    ModelState state = flatState(0);
    std::string log, error;
    const int rounds = 1 << i;
    RunLoop loop(planOf(0, 1, 1, rounds), std::move(links), LoopParts());
    CHECK(loop.step(0, state, log, error));
    const double height = state.top[7];
    test::atMost((decay_first ? "decay, fall; rounds " : "fall, decay; rounds ") +
                     std::to_string(rounds) + ": " + std::to_string(height) +
                     ", off by",
                 std::fabs(height - wanted[i]), 1e-6);
    const double off = std::fabs(height - exact);
    if (i > 0) test::near("  error of half the rounds / error", before / off,
                          4.0, 0.1);
    before = off;
  }
}

/// The calls come in the right order, from links given in any order
void sequence() {
  std::mt19937 random(7);
  for (int trial = 0; trial < 5; ++trial) {
    std::vector<std::string> calls;
    std::vector<int> places;
    for (int p = 1; p <= place::organic; ++p) places.push_back(p);
    std::shuffle(places.begin(), places.end(), random);
    Links links;
    for (const int p : places)
      add(links, "p" + std::to_string(p), p,
          [&calls, p](const Pass& pass, ModelState& state, Volumes&,
                      std::string&) {
            calls.push_back((pass.backward ? "-" : "+") + std::to_string(p));
            // Whether the surface has the motion of the round already
            if (p != place::organic) CHECK(state.motion_done == pass.backward);
            return true;
          });
    TestCrust crust;
    crust.action = [&](const Pass&, ModelState&, const ColumnsMoved&) {
      calls.push_back("crust");
    };
    LoopParts parts;
    parts.crust = &crust;
    const int rounds = 3;
    RunLoop loop(planOf(0, 1, 1, rounds), std::move(links), parts);
    ModelState state = flatState(0);
    std::string log, error;
    CHECK(loop.step(0, state, log, error));
    std::vector<std::string> wanted;
    for (int r = 0; r < rounds; ++r) {
      for (int p = 1; p < place::organic; ++p)
        wanted.push_back("+" + std::to_string(p));
      wanted.push_back("crust");
      for (int p = place::organic - 1; p > 0; --p)
        wanted.push_back("-" + std::to_string(p));
    }
    wanted.push_back("+" + std::to_string(place::organic));
    CHECK(calls == wanted);
  }
}

/// Lays down `thickness` at every node; tells the volumes times `told`
Action rain(double thickness, double told) {
  return [=](const Pass&, ModelState& state, Volumes& volumes, std::string&) {
    const double laid[] = {thickness, 0};
    for (long n = 0; n < kNx * kNy; ++n) {
      state.strata.layDown(n, laid);
      state.top[n] += thickness;
    }
    volumes.made[0] = thickness * kNx * kNy * 100 * told;
    return true;
  };
}

/// A process that loses the part `loss` of what it moves, in one pass, is
/// found
void lossyLink(double loss) {
  for (const bool stop : {false, true}) {
    for (const int lossy_step : {-1, 2}) {
      Links links;
      int step = -1;
      add(links, "honest", 1, rain(0.5, 1));
      add(links, "leaky", 2,
          [&](const Pass& pass, ModelState& state, Volumes& volumes,
              std::string& error) {
            step = pass.step;
            const bool lossy = step == lossy_step && pass.backward;
            return rain(0.5, lossy ? 1 + loss : 1)(pass, state, volumes,
                                                   error);
          });
      ModelState state = flatState(-20);
      VolumeBalance balance;
      balance.start(100, stop, state);
      LoopParts parts;
      parts.balance = &balance;
      parts.cell_area = 100;
      RunLoop loop(planOf(0, 1, 5, 1), std::move(links), parts);
      std::string log, error;
      for (int j = 0; j < 5; ++j) CHECK(loop.step(j, state, log, error));
      if (lossy_step < 0) {
        CHECK_THAT(log.empty(), "no warning without a loss: " + log);
        CHECK(!balance.mustStop());
        test::atMost("two honest processes, of the volume moved",
                     balance.runFinding().relative, 1e-12);
        continue;
      }
      CHECK(log.find("WARNING") == log.rfind("WARNING"));
      CHECK(log.find("leaky") != std::string::npos);
      CHECK(log.find("step 3") != std::string::npos);
      CHECK(log.find("honest") == std::string::npos);
      CHECK(balance.mustStop() == stop);
      CHECK(balance.stopMessage().find("leaky, step 3") !=
            std::string::npos);
      CHECK(balance.report().find("above the limit in 1 of") !=
            std::string::npos);
      // Over the whole run a small loss of one pass is within the limit
      const bool much = loss > 1e-7;
      CHECK((balance.runFinding().relative > VolumeBalance::run_limit) ==
            much);
      CHECK((balance.report().find("do not add up") != std::string::npos) ==
            much);
      if (!stop) std::printf("%s", log.c_str());
    }
  }

  // A process that does not report its volumes is not checked, and the
  // difference is not put in their place
  Links links;
  add(links, "silent", 1,
      [](const Pass& pass, ModelState& state, Volumes& volumes,
         std::string& error) {
        rain(0.5, 1)(pass, state, volumes, error);
        volumes.made[0] = 0;
        volumes.complete = false;
        volumes.missing = "what it made is not reported";
        return true;
      });
  ModelState state = flatState(-20);
  VolumeBalance balance;
  balance.start(100, true, state);
  LoopParts parts;
  parts.balance = &balance;
  parts.cell_area = 100;
  RunLoop loop(planOf(0, 1, 1, 1), std::move(links), parts);
  std::string log, error;
  CHECK(loop.step(0, state, log, error));
  CHECK(log.empty() && !balance.mustStop());
  CHECK(balance.report().find("not checked: what it made is not reported") !=
        std::string::npos);
  CHECK(balance.runFinding().not_checked == 1);
}

/// A value that is not finite stops the run
void notFinite() {
  for (const double value : {std::numeric_limits<double>::infinity(),
                             std::numeric_limits<double>::quiet_NaN()}) {
    Links links;
    int after = 0;
    add(links, "wild", 4,
        [=](const Pass& pass, ModelState& state, Volumes&, std::string&) {
          if (pass.step == 1) state.top(4, 2) = value;
          return true;
        });
    add(links, "next", 5,
        [&](const Pass& pass, ModelState&, Volumes&, std::string&) {
          after += pass.step == 1;
          return true;
        });
    RunLoop loop(planOf(0, 1, 3, 1), std::move(links), LoopParts());
    ModelState state = flatState(0);
    std::string log, error;
    CHECK(loop.step(0, state, log, error));
    CHECK(!loop.step(1, state, log, error));
    CHECK(error.find("wild, step 2") != std::string::npos);
    CHECK(error.find("(4, 2)") != std::string::npos);
    CHECK(after == 0);
    std::printf("%s\n", error.c_str());
  }
  // The message of a process that fails is passed on
  Links links;
  add(links, "broken", 1,
      [](const Pass&, ModelState&, Volumes&, std::string& error) {
        error = "no water";
        return false;
      });
  RunLoop loop(planOf(0, 1, 1, 1), std::move(links), LoopParts());
  ModelState state = flatState(0);
  std::string log, error;
  CHECK(!loop.step(0, state, log, error));
  CHECK(error.find("broken, step 1") != std::string::npos);
  CHECK(error.find("no water") != std::string::npos);
}

/// Maps: sums, peaks and last values, and those that go with the columns
void mapsOfStep() {
  Links links;
  int pass_number = 0;
  add(links, "maps", 1,
      [&](const Pass&, ModelState& s, Volumes&, std::string&) {
        ++pass_number;
        s.karst += 1;
        s.event_speed.transform(
            [&](double v) { return std::max(v, 10.0 - pass_number); });
        s.turbidity = Grid(kNx, kNy, arma::fill::value(pass_number));
        if (pass_number == 1)
          for (int i = 0; i < kNx; ++i) s.karst(i, 0) += 100 * i;
        s.top -= 0.5;
        return true;
      },
      {{"KARST_MAP", &ModelState::karst, MapKind::sum, 0, true},
       {"EVENT_SPEED_MAP", &ModelState::event_speed, MapKind::peak},
       {"TURBIDITY_MAP", &ModelState::turbidity}});
  TestCrust crust;
  int others = 0;
  crust.action = [&](const Pass& span, ModelState& state,
                     const ColumnsMoved& moved) {
    if (span.step > 0) return;
    // Every column goes one cell to the east
    std::vector<int> source(kNx * kNy);
    for (int n = 0; n < kNx * kNy; ++n) source[n] = n % kNx ? n - 1 : n;
    moved(source, Grid(kNx, kNy, arma::fill::zeros));
    CHECK(state.top.n_elem == source.size());
  };
  LoopParts parts;
  parts.crust = &crust;
  parts.moved = [&](const std::vector<int>&, const Grid&) { ++others; };
  RunLoop loop(planOf(0, 1, 2, 1), std::move(links), parts);
  ModelState state = flatState(0);
  std::string log, error;
  CHECK(loop.step(0, state, log, error));
  CHECK(others == 1);
  CHECK(state.karst(3, 0) == 1 + 200 + 1);
  CHECK(state.karst(3, 1) == 2);
  CHECK(state.event_speed(2, 2) == 9);
  CHECK(state.turbidity(2, 2) == 2);
  CHECK(loop.netChange()(3, 3) == -1);
  CHECK(loop.step(1, state, log, error));
  CHECK(state.karst(3, 0) == 2);
  CHECK(state.event_speed(2, 2) == 7);
  CHECK(loop.netChange()(3, 3) == -1);
}

} // namespace

int main() {
  mirror(true, {-0.606531, -0.625584, -0.630477, -0.631709});
  mirror(false, {-0.683940, -0.645235, -0.635409, -0.632943});
  sequence();
  lossyLink(1e-6);
  lossyLink(1e-8);
  notFinite();
  mapsOfStep();
  return test::result();
}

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

#include "core/detmath.h"
#include "model/links/carbonates.h"
#include "model/links/coast.h"
#include "model/run_loop.h"
#include "tests/unit/small_model.h"
#include "tests/unit/small_run.h"

using namespace stdsa;

namespace {

using Links = std::vector<std::unique_ptr<Link>>;

const char* const kSea =
    "[grid]\ncellside = 100\nnx = 20\nny = 6\n"
    "[bathymetry]\nplane = {z0 = -2, slope_x = -0.01, slope_y = 0}\n"
    "[sediments]\ndiameters = [0.2, 0.02]\n"
    "[time]\nstep_duration = 1\nstep_count = 2\nsealevel = 0\n"
    "[[wave]]\nsources = [[90, 1, 6, 0.3]]\n";

/// The wave field is made from the bed at the moment the waves act, and for
/// growth at the start of a backward pass
void waveFields(const test::Folder& folder, bool growth_needs_waves) {
  test::SmallModel model(
      folder, std::string(kSea) +
                  "[[growth]]\nfactor = 0.1\nsed_id = 1\n"
                  "level_curve = [[-30, 1], [0, 1]]\n" +
                  (growth_needs_waves
                       ? "orbital_curve = [[0, 0.5], [1, 1]]\n" : ""));
  auto sea = std::make_shared<WaveSea>(model.settings);
  Links links;
  std::vector<std::string> notes;
  addCoastLinks(model.settings, sea, links);
  addCarbonateLinks(model.settings, sea, links, notes);
  CHECK(links.size() == 2);

  // Links in between change the bed, so that its state can be told apart
  Grid at_start, left;
  long made = 0;
  const auto lower = [&](ModelState& state) {
    state.top -= 0.125;
    left = state.top;
  };
  const auto same = [](const Grid& a, const Grid& b) {
    return test::greatestDifference(a, b) == 0;
  };
  const long extra = growth_needs_waves ? 1 : 0;
  links.push_back(std::make_unique<test::CallLink>(
      place::tides, [&](const Pass& pass, ModelState& state) {
        if (!pass.backward) {
          CHECK(sea->made() == made);
          lower(state);
          return;
        }
        // The waves have just acted, on the bed that the others had left
        made += 1;
        CHECK(sea->made() == made);
        CHECK(same(sea->bed(), left));
      }));
  links.push_back(std::make_unique<test::CallLink>(
      place::pelagic_rain, [&](const Pass& pass, ModelState& state) {
        if (!pass.backward) {
          made += 1;
          CHECK(sea->made() == made);
          CHECK(same(sea->bed(), left));
        }
        lower(state);
      }));
  links.push_back(std::make_unique<test::CallLink>(
      place::cementation, [&](const Pass& pass, ModelState& state) {
        if (pass.backward) {
          // The first process of a backward pass; growth is still to come
          made += extra;
          CHECK(sea->made() == made);
          if (growth_needs_waves) CHECK(same(sea->bed(), state.top));
          CHECK(sea->seaLevel() == 0);
        }
        lower(state);
      }));
  StepPlan plan;
  std::string log, error;
  CHECK(StepPlan::make(0, 1, 2, 2, plan, error));
  RunLoop loop(plan, std::move(links), LoopParts());
  for (int j = 0; j < 2; ++j)
    CHECK_THAT(loop.step(j, model.state, log, error), error);
  std::printf("wave fields made in 4 rounds, growth %s waves: %ld\n",
              growth_needs_waves ? "with" : "without", sea->made());
  CHECK(sea->made() == 4 * (2 + extra));
}

/// Growth sees what the processes before it have laid down in the forward
/// pass, and the same map in the backward pass
void suspendedSediment(const test::Folder& folder) {
  test::SmallModel model(
      folder,
      "[grid]\ncellside = 100\nnx = 12\nny = 6\n"
      "[bathymetry]\nplane = {z0 = -20, slope_x = 0, slope_y = 0}\n"
      "[sediments]\ndiameters = [1, 0.02]\n"
      "[time]\nstep_duration = 1\nstep_count = 1\nsealevel = 0\n"
      "[[growth]]\nfactor = 0.1\nsed_id = 1\n"
      "level_curve = [[-30, 1], [0, 1]]\nclarity_curve = [[0, 1], [9, 0]]\n");
  Links links;
  std::vector<std::string> notes;
  addCarbonateLinks(model.settings, nullptr, links, notes);
  double thickness = 0.05;
  const auto mud = [&](const Pass&, ModelState& state) {
    const double laid[] = {0, thickness};
    for (arma::uword n = 0; n < state.top.n_elem; ++n) {
      state.strata.layDown(static_cast<long>(n), laid);
      state.top[n] += thickness;
    }
    thickness += 1;
  };
  links.push_back(std::make_unique<test::CallLink>(place::rivers, mud));
  links.push_back(std::make_unique<test::CallLink>(place::karst, mud));
  int seen = 0;
  links.push_back(std::make_unique<test::CallLink>(
      place::pelagic_rain, [&](const Pass& pass, ModelState& state) {
        if (!pass.backward) return;
        // After growth in the backward pass, which came after 1.05 m and
        // 2.05 m of mud had been laid down. The map is that of the first
        // 0.05 m in half a ka
        ++seen;
        double worst = 0;
        for (const double v : state.turbidity)
          worst = std::max(worst, std::fabs(v - 0.1));
        test::atMost("mud that growth sees, against 0.1 m/ka", worst, 1e-9);
      }));
  StepPlan plan;
  std::string log, error;
  CHECK(StepPlan::make(0, 1, 1, 1, plan, error));
  RunLoop loop(plan, std::move(links), LoopParts());
  CHECK_THAT(loop.step(0, model.state, log, error), error);
  CHECK(seen == 1);
}

/// Crust that moves at a given rate in each round
class SteadyCrust : public Crust {
public:
  std::vector<double> rates;             // m/ka, one per round
  double known = 0;                      // of [[tectonics]] in it
  const std::string& name() const override { return name_; }
  bool move(const Pass& span, ModelState& state, const ColumnsMoved&,
            Volumes& volumes, std::string&, std::string&) override {
    const double rate = rates[round_++ % rates.size()];
    state.top += rate * (span.end - span.begin);
    state.other_motion = Grid(state.top.n_rows, state.top.n_cols,
                              arma::fill::value(rate - known));
    volumes.surface = false;
    return true;
  }

private:
  const std::string name_ = "crust";
  std::size_t round_ = 0;
};

/// The height after a time t of growth at 1 m/ka * (1 + z / 20) on ground
/// that rises at `rate`
double grown(double z, double rate, double t) {
  const double rest = -20 * (rate + 1);
  return rest + (z - rest) * dm::exp(t / 20);
}

/// Growth follows the motion of the crust: exact where the motion is known
void growthOnMovingCrust(const test::Folder& folder) {
  const std::string text =
      "[grid]\ncellside = 100\nnx = 4\nny = 3\n"
      "[bathymetry]\nplane = {z0 = -10, slope_x = 0, slope_y = 0}\n"
      "[time]\nstep_duration = 1\nstep_count = 3\nsealevel = 0\n"
      "[[growth]]\nfactor = 1\nsed_id = 1\n"
      "level_curve = [[-20, 0], [0, 1]]\n";
  const auto run = [&](const std::string& more, SteadyCrust& crust,
                       int rounds, const Grid& before) {
    test::SmallModel model(folder, text + more);
    model.state.other_motion = before;
    Links links;
    std::vector<std::string> notes;
    addCarbonateLinks(model.settings, nullptr, links, notes);
    StepPlan plan;
    std::string log, error;
    CHECK(StepPlan::make(0, 1, 3, rounds, plan, error));
    LoopParts parts;
    parts.crust = &crust;
    RunLoop loop(plan, std::move(links), parts);
    for (int j = 0; j < 3; ++j)
      CHECK_THAT(loop.step(j, model.state, log, error), error);
    return model.state.top(2, 1);
  };

  for (const int rounds : {1, 4}) {
    for (const double rate : {-0.6, 0.4}) {
      const std::string name = " at " + std::to_string(rate) + " m/ka, " +
                               std::to_string(rounds) + " round(s), m";
      // [[tectonics]] is known ahead: no error of the division in time
      SteadyCrust uplift;
      uplift.rates = {rate};
      uplift.known = rate;
      const double a =
          run("[[tectonics]]\nfactor = " + std::to_string(rate) + "\nmap = " +
                  test::evenMap(4, 3, "1") + "\n",
              uplift, rounds, Grid());
      test::atMost("growth, tectonics" + name,
                   std::fabs(a - grown(-10, rate, 3)), 1e-9);
      // Another motion whose rate is known from before
      SteadyCrust other;
      other.rates = {rate};
      const double b = run("", other, rounds,
                           Grid(4, 3, arma::fill::value(rate)));
      test::atMost("growth, steady motion" + name,
                   std::fabs(b - grown(-10, rate, 3)), 1e-9);
    }
  }

  // A motion that changes: a forward pass goes on at the rate of the round
  // before, and at none in the first round
  SteadyCrust jerky;
  jerky.rates = {-0.8, 0.5, -0.2};
  const double c = run("", jerky, 1, Grid());
  double wanted = -10, last = 0;
  for (const double rate : jerky.rates) {
    const double half = 0.5;
    const double in_place = grown(wanted, last, half) - last * half;
    wanted = grown(in_place + rate * half, rate, half);
    last = rate;
  }
  test::atMost("growth, motion that changes, m", std::fabs(c - wanted), 1e-9);
}

} // namespace

int main() {
  test::Folder folder;
  waveFields(folder, true);
  waveFields(folder, false);
  suspendedSediment(folder);
  growthOnMovingCrust(folder);
  return test::result();
}

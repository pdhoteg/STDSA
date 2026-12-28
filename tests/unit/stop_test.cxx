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

#include "model/links/all_links.h"
#include "tests/unit/small_run.h"

namespace {

constexpr int kLossyStep = 2;     // from 0
double loss = 0;                  // part of what is moved, in one pass

/// Lays down sediment on every node and once reports more than it laid down
class LossyRain : public stdsa::Link {
public:
  LossyRain(double area, int types)
      : area_(area), thickness_(types, 0.25) {}
  const std::string& name() const override { return name_; }
  int place() const override { return 9; }
  void describe(std::string&) const override {}
  bool run(const stdsa::Pass& pass, stdsa::ModelState& state,
           stdsa::Volumes& volumes, std::string&) override {
    double sum = 0;
    for (const double t : thickness_) sum += t;
    for (arma::uword n = 0; n < state.top.n_elem; ++n) {
      state.strata.layDown(n, thickness_.data());
      state.top[n] += sum;
    }
    const bool lossy = pass.step == kLossyStep && pass.backward;
    for (std::size_t k = 0; k < thickness_.size(); ++k)
      volumes.made[k] = thickness_[k] * area_ * state.top.n_elem *
                        (lossy ? 1 + loss : 1);
    return true;
  }

private:
  std::string name_ = "leaky rain";
  double area_;
  std::vector<double> thickness_;
};

} // namespace

/// Takes the place of the function that makes the links of a run
std::vector<std::unique_ptr<stdsa::Link>> stdsa::makeLinks(
    const LinkSettings& settings, std::vector<std::string>&) {
  std::vector<std::unique_ptr<Link>> links;
  links.push_back(std::make_unique<LossyRain>(
      100.0 * 100.0, static_cast<int>(settings.in->sed_diameters.n_elem)));
  return links;
}

int main() {
  test::Folder folder;
  const std::string touched = folder.file("done"), table = folder.file("x.csv");
  for (const double part : {0.0, 1e-8})
    for (const bool stop : {false, true}) {
      loss = part;
      std::filesystem::remove(touched);
      std::filesystem::remove(table);
      const test::RunOutput run = test::runText(
          folder, "leaky",
          "export = [\"" + table + "\"]\npostprocess = \"touch '" + touched +
              "'\"\n[grid]\ncellside = 100\nnx = 8\nny = 5\n"
              "[bathymetry]\nplane = {z0 = -20, slope_x = 0, slope_y = 0}\n"
              "[sediments]\ndiameters = [0.5, 0.02]\n"
              "[time]\nstep_duration = 1\nstep_count = 5\nsealevel = 0\n"
              "[stability]\non_limit = \"" + (stop ? "stop" : "warn") +
              "\"\n");
      const bool ended = stop && part > 0;
      CHECK_THAT(run.started && run.ok == !ended, run.log);
      CHECK_THAT(run.says("volume balance: leaky rain, step 3") == (part > 0),
                 run.log);
      CHECK_THAT(run.says("ERROR: volume balance: leaky rain, step 3") ==
                     ended, run.log);
      // The start and the steps up to the one with the loss are kept, and
      // nothing comes after a run that was stopped
      const std::size_t blocks =
          test::resultOf(folder.file("leaky.gridb")).time.size();
      CHECK(blocks == (ended ? kLossyStep + 2u : 6u));
      CHECK(std::filesystem::exists(touched) == !ended);
      CHECK(std::filesystem::exists(table) == !ended);
      std::printf("loss %g, on_limit %s: %zu blocks, %s\n", part,
                  stop ? "stop" : "warn", blocks,
                  run.ok ? "to the end" : "stopped");
    }
  return test::result();
}

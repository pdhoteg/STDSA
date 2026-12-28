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

#include <algorithm>

#include "model/links/all_links.h"
#include "model/run_loop.h"
#include "tests/unit/small_model.h"
#include "tests/unit/small_run.h"

using namespace stdsa;

namespace {

/// Passes everything on to a link, and measures the time that it takes
class TimedLink : public Link {
public:
  TimedLink(std::unique_ptr<Link> link, double& seconds)
      : link_(std::move(link)), seconds_(seconds) {}
  const std::string& name() const override { return link_->name(); }
  int place() const override { return link_->place(); }
  void describe(std::string& text) const override { link_->describe(text); }
  std::vector<ProcessMap> maps() const override { return link_->maps(); }
  bool beginPass(const Pass& pass, ModelState& state,
                 std::string& error) override {
    test::Timer timer;
    const bool good = link_->beginPass(pass, state, error);
    seconds_ += timer.seconds();
    return good;
  }
  bool run(const Pass& pass, ModelState& state, Volumes& volumes,
           std::string& error) override {
    test::Timer timer;
    const bool good = link_->run(pass, state, volumes, error);
    seconds_ += timer.seconds();
    return good;
  }
  void remarks(std::string& text) override { link_->remarks(text); }

private:
  std::unique_ptr<Link> link_;
  double& seconds_;
};

} // namespace

int main(int argc, char* argv[]) {
  const bool limit = argc < 2 || std::string(argv[1]) != "no-limit";
  test::Folder folder;
  test::SmallModel model(
      folder,
      "[grid]\ncellside = 100\nnx = 160\nny = 100\n"
      "[bathymetry]\nplane = {z0 = 20, slope_x = -0.004, slope_y = 0}\n"
      "[sediments]\ndiameters = [2, 0.25, 0.02]\n"
      "[time]\nstep_duration = 2\nstep_count = 50\nsealevel = 0\n"
      "[[dispersion]]\ndiffusivity = [30, 60, 120]\n"
      "[[channel]]\nflood_share = 0.0017\nsources = ["
      "[300, 2500, 79.2, 0.000185, 0.000185, 0.000158], "
      "[300, 7500, 79.2, 0.000185, 0.000185, 0.000158]]\n");
  double processes = 0;
  std::vector<std::string> notes;
  std::vector<std::unique_ptr<Link>> links;
  for (auto& link : makeLinks(model.settings, notes))
    links.push_back(std::make_unique<TimedLink>(std::move(link), processes));
  StepPlan plan;
  std::string log, error;
  CHECK(StepPlan::make(0, 2, 50, 1, plan, error));
  VolumeBalance balance;
  balance.start(1e4, false, model.state);
  LoopParts parts;
  parts.balance = &balance;
  parts.cell_area = 1e4;
  RunLoop loop(plan, std::move(links), parts);
  test::Timer timer;
  for (int j = 0; j < 50; ++j)
    CHECK_THAT(loop.step(j, model.state, log, error), error);
  const double all = timer.seconds();
  std::printf("%.2f s in all, %.4f s in the loop\n", all, all - processes);
  test::atMost("time of the loop itself / time of a run with rivers",
               (all - processes) / all, limit ? 0.02 : 1);
  return test::result();
}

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
    The parts of a model from a run file, for tests that drive the links or
    the crust themselves
\*---------------------------------------------------------------------------*/

#pragma once

#include <functional>
#include <memory>
#include <string>
#include <vector>

#include "io/run_file.h"
#include "model/links/link.h"
#include "model/links/run_settings.h"
#include "model/run_start.h"
#include "processes/flow_mobility.h"
#include "tests/unit/check.h"

namespace test {

struct SmallModel {
  stdsa::ModelInput in;
  stdsa::LinkSettings settings;
  stdsa::ModelState state;

  /// `text` without a title and an output
  SmallModel(const Folder& folder, const std::string& text) {
    const std::string path = folder.file("small.toml");
    writeBytes(path, "output = \"" + folder.file("small.gridb") + "\"\n" +
                         text);
    std::string error;
    std::vector<std::string> faults, remarks;
    check(stdsa::readRunFile(path, in, error), error, __FILE__, __LINE__);
    stdsa::checkStartInput(in, faults, remarks);
    check(faults.empty(), faults.empty() ? "" : faults[0], __FILE__,
          __LINE__);
    stdsa::RunStart start;
    check(stdsa::startFromSurface(in, stdsa::GrainSources(), start, error),
          error, __FILE__, __LINE__);
    in.mobility = stdsa::flowMobility(in.sed_diameters);
    if (in.sea_level_curve.empty())
      stdsa::PiecewiseCurve::make({stdsa::Point(0, in.sealevel)},
                                  in.sea_level_curve, error);
    settings.in = &in;
    settings.sea = in.sea_level_curve;
    settings.start = in.time;
    settings.nx = static_cast<int>(start.top.n_rows);
    settings.ny = static_cast<int>(start.top.n_cols);
    settings.grains = stdsa::grainProperties(
        in, static_cast<int>(in.sed_diameters.n_elem), 1);
    state.time = in.time;
    state.strata = start.strata;
    state.top = start.top;
  }
  SmallModel(const SmallModel&) = delete;
  SmallModel& operator=(const SmallModel&) = delete;
};

/// A link that calls a function
class CallLink : public stdsa::Link {
public:
  using Call = std::function<void(const stdsa::Pass&, stdsa::ModelState&)>;
  CallLink(int place, Call call)
      : name_("call " + std::to_string(place)), place_(place),
        call_(std::move(call)) {}
  const std::string& name() const override { return name_; }
  int place() const override { return place_; }
  void describe(std::string&) const override {}
  bool run(const stdsa::Pass& pass, stdsa::ModelState& state,
           stdsa::Volumes&, std::string&) override {
    call_(pass, state);
    return true;
  }

private:
  std::string name_;
  int place_;
  Call call_;
};

} // namespace test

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

#include "model/links/land.h"

#include <cmath>

#include "core/number_text.h"
#include "processes/hillslope.h"
#include "processes/sheet_flow.h"
#include "processes/stream_power.h"

namespace stdsa {

namespace {

const char* const kOnlySums =
    "what leaves over the edges is reported as one sum of all sediments";

/// Books what a process reports to have left the grid. The process tells
/// only the sum of all types, which is all types at once if it is 0
void leftAsSum(double lost, Volumes& volumes) {
  if (lost == 0) return;
  volumes.left[0] = lost;
  volumes.by_type = false;
  volumes.missing = kOnlySums;
}

class StreamPowerLink : public Link {
public:
  explicit StreamPowerLink(const LinkSettings& s)
      : s_(s), settling_(s.grains.settling_flow) {}

  const std::string& name() const override { return name_; }
  int place() const override { return place::stream_power; }

  void describe(std::string& text) const override {
    const StreamPowerInput& in = s_.in->stream;
    text += "Stream power: erodibility " + numberText(in.k) + ", m " +
            numberText(in.m) + ", n " + numberText(in.n) + ", runoff " +
            numberText(in.runoff) + " m/a, transport " +
            numberText(in.transport) + ", sediment_erodibility " +
            numberText(in.sed_k) + "\n";
    if (in.rain_gradient != 0 || in.windward != 0)
      text += "  rain: " + numberText(in.rain_gradient) +
              " more per km of height, " + numberText(in.windward) +
              " per unit of slope toward the wind from " +
              numberText(in.wind_azimuth) + " degrees\n";
  }

  bool run(const Pass& pass, ModelState& state, Volumes& volumes,
           std::string&) override {
    double lost = 0, to_sea = 0;
    std::function<void()> look_up_rock;
    if (state.rock_units)
      look_up_rock = [&state] {
        state.rock_units->update(state.top, state.tectonics,
                                 state.fold_growth, state.strata,
                                 state.bedrock_unit, state.rock_erodibility);
      };
    erodeByStreamPower(
        state.top, state.strata, s_.in->mobility, s_.cellside(), pass.begin,
        pass.end, s_.seaMean(pass.begin, pass.end), settling_, s_.in->stream,
        discharge_, lost, to_sea,
        state.rock_erodibility.is_empty() ? nullptr : &state.rock_erodibility,
        state.stability, look_up_rock);
    leftAsSum(lost, volumes);
    to_sea_ += to_sea;
    return true;
  }

  void report(std::string& text) const override {
    text += "Stream power: " + numberText(std::round(to_sea_)) +
            " m3 brought to the sea\n";
  }
  void save(StateWriter& w) const override {
    w.put(discharge_);
    w.put(to_sea_);
  }
  void load(StateReader& r) override {
    r.get(discharge_);
    r.get(to_sea_);
  }

private:
  const std::string name_ = "stream power";
  const LinkSettings& s_;
  const Vec settling_;
  Grid discharge_;             // of the last pass, m3/s
  double to_sea_ = 0;
};

class HillslopeLink : public Link {
public:
  explicit HillslopeLink(const LinkSettings& s) : s_(s) {}

  const std::string& name() const override { return name_; }
  int place() const override { return place::hillslope; }

  void describe(std::string& text) const override {
    const HillslopeInput& in = s_.in->hillslope;
    text += "Hillslope: diffusivity " + numberText(in.diffusivity) + " m2/ka";
    if (in.critical_slope > 0)
      text += ", critical slope " + numberText(in.critical_slope);
    text += "\n";
  }

  bool run(const Pass& pass, ModelState& state, Volumes&,
           std::string&) override {
    double moved = 0, to_sea = 0;
    // Nothing crosses the edges of the grid
    diffuseHillslopes(state.top, state.strata, s_.cellside(),
                      pass.end - pass.begin,
                      s_.seaMean(pass.begin, pass.end), s_.in->hillslope,
                      moved, to_sea, state.stability);
    return true;
  }

private:
  const std::string name_ = "hillslope";
  const LinkSettings& s_;
};

class SheetFlowLink : public Link {
public:
  explicit SheetFlowLink(const LinkSettings& s)
      : s_(s), settling_(s.grains.settling_flow) {}

  const std::string& name() const override { return name_; }
  int place() const override { return place::sheet_flow; }

  std::vector<ProcessMap> maps() const override {
    return {{"SFLOW_DISCHARGE_MAP", &ModelState::sheet_discharge},
            {"SFLOW_DEPTH_MAP", &ModelState::sheet_depth}};
  }

  void describe(std::string& text) const override {
    const SheetFlowInput& in = s_.in->sflow;
    text += "Sheet flow: " + std::to_string(in.factor.n_elem) +
            " group(s), sed_factor " + numberText(in.sed_factor) +
            ", plume_length " + numberText(in.plume_length) + " m\n";
  }

  bool run(const Pass& pass, ModelState& state, Volumes& volumes,
           std::string&) override {
    double lost = 0, to_sea = 0;
    moveBySheetFlow(state.top, state.strata, s_.in->mobility, s_.cellside(),
                    pass.begin, pass.end, s_.seaMean(pass.begin, pass.end),
                    settling_, s_.in->sflow, state.sheet_discharge,
                    state.sheet_depth, lost, to_sea, state.stability);
    leftAsSum(lost, volumes);
    to_sea_ += to_sea;
    return true;
  }

  void report(std::string& text) const override {
    text += "Sheet flow: " + numberText(std::round(to_sea_)) +
            " m3 brought to the sea\n";
  }
  void save(StateWriter& w) const override { w.put(to_sea_); }
  void load(StateReader& r) override { r.get(to_sea_); }

private:
  const std::string name_ = "sheet flow";
  const LinkSettings& s_;
  const Vec settling_;
  double to_sea_ = 0;
};

bool sheetFlowOn(const SheetFlowInput& in) {
  for (const double f : in.factor)
    if (f > 0) return true;
  return false;
}

} // namespace

void addLandLinks(const LinkSettings& s,
                  std::vector<std::unique_ptr<Link>>& links) {
  if (streamPowerOn(s.in->stream))
    links.push_back(std::make_unique<StreamPowerLink>(s));
  if (hillslopeOn(s.in->hillslope))
    links.push_back(std::make_unique<HillslopeLink>(s));
  if (sheetFlowOn(s.in->sflow))
    links.push_back(std::make_unique<SheetFlowLink>(s));
}

void checkLand(SettingsCheck& c) {
  const StreamPowerInput& stream = c.in.stream;
  std::string name = "[stream_power]";
  c.atLeastZero(name, "erodibility", stream.k);
  c.atLeastZero(name, "m", stream.m);
  c.atLeastZero(name, "transport", stream.transport);
  c.aboveZero(name, "n", stream.n);
  c.aboveZero(name, "runoff", stream.runoff);
  c.aboveZero(name, "sediment_erodibility", stream.sed_k);
  c.aboveZero(name, "plume_length", stream.plume_length);
  for (const double v :
       {stream.rain_gradient, stream.windward, stream.wind_azimuth})
    if (!std::isfinite(v)) c.fault(name, "has a value that is not finite");

  name = "[hillslope]";
  c.atLeastZero(name, "diffusivity", c.in.hillslope.diffusivity);
  c.atLeastZero(name, "critical_slope", c.in.hillslope.critical_slope);

  const SheetFlowInput& sheet = c.in.sflow;
  if (sheet.factor.is_empty()) return;
  for (arma::uword g = 0; g < sheet.factor.n_elem; ++g) {
    const std::string group = "[[sheet_flow]] " + std::to_string(g + 1);
    c.atLeastZero(group, "factor", sheet.factor[g]);
    if (g < sheet.time_curve.size())
      c.factorCurve(group, "time_curve", sheet.time_curve[g]);
  }
  if (static_cast<int>(sheet.map.n_rows) != c.nx ||
      static_cast<int>(sheet.map.n_cols) != c.ny ||
      sheet.map.n_slices != sheet.factor.n_elem)
    c.fault("[[sheet_flow]]", "needs a map of the size of the grid in each "
                              "group");
  c.atLeastZero("[[sheet_flow]]", "sed_factor", sheet.sed_factor);
  c.aboveZero("[[sheet_flow]]", "plume_length", sheet.plume_length);
}

} // namespace stdsa

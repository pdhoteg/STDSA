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

#include "model/links/coast.h"

#include <cmath>

#include "core/number_text.h"
#include "processes/longshore_current.h"
#include "processes/shoreface.h"
#include "processes/tides.h"
#include "processes/wave_settings.h"
#include "processes/wave_transport.h"

namespace stdsa {

namespace {

class TidesLink : public Link {
public:
  explicit TidesLink(const LinkSettings& s)
      : s_(s), settling_(s.grains.settling_flow) {}

  const std::string& name() const override { return name_; }
  int place() const override { return place::tides; }

  std::vector<ProcessMap> maps() const override {
    return {{"TIDE_VELOCITY_MAP", &ModelState::tide_velocity}};
  }

  void describe(std::string& text) const override {
    const TideInput& in = s_.in->tide;
    text += "Tides: range " + numberText(in.range) + " m, factor " +
            numberText(in.factor) + " m/ka, period " +
            numberText(in.period) + " h, open_depth " +
            numberText(in.open_depth) + " m, excursion " +
            numberText(in.excursion) + " m\n";
  }

  bool run(const Pass& pass, ModelState& state, Volumes&,
           std::string& error) override {
    TideTotals totals;
    // Nothing crosses the edges of the grid
    if (!moveByTides(
            state.top, state.strata, s_.cellside(), pass.begin, pass.end,
                s_.seaMean(pass.begin, pass.end), settling_, s_.in->tide,
                state.tide_velocity, totals, error, state.stability))
      return false;
    eroded_ += totals.eroded;
    return true;
  }

  void report(std::string& text) const override {
    text += "Tides: " + numberText(std::round(eroded_)) +
            " m3 taken up by the currents\n";
  }
  void save(StateWriter& w) const override { w.put(eroded_); }
  void load(StateReader& r) override { r.get(eroded_); }

private:
  const std::string name_ = "tides";
  const LinkSettings& s_;
  const Vec settling_;
  double eroded_ = 0;
};

class WavesLink : public Link {
public:
  WavesLink(const LinkSettings& s, std::shared_ptr<WaveSea> sea)
      : s_(s), sea_(std::move(sea)) {}

  const std::string& name() const override { return name_; }
  int place() const override { return place::waves; }

  std::vector<ProcessMap> maps() const override {
    std::vector<ProcessMap> maps = {
        {"WAVE_ERG_MAP", &ModelState::wave_energy},
        {"WAVE_ERGVX_MAP", &ModelState::wave_energy_x},
        {"WAVE_ERGVY_MAP", &ModelState::wave_energy_y},
        {"WAVE_HEIGHT_MAP", &ModelState::wave_height},
        {"WAVE_ORBITAL_MAP", &ModelState::wave_orbital}};
    if (s_.in->wave_currents.on) {
      maps.push_back({"WAVE_CUR_VX_MAP", &ModelState::current_x});
      maps.push_back({"WAVE_CUR_VY_MAP", &ModelState::current_y});
    }
    return maps;
  }

  void describe(std::string& text) const override {
    std::size_t number = 0;
    for (const WaveGroup& group : s_.in->wave.groups) {
      text += "Waves, group " + std::to_string(++number) +
              (group.move_sediment ? ":" : " (moves no sediment):") + "\n";
      for (const WaveCondition& c : group.sources)
        text += "  from " + numberText(c.azimuth) + " degrees, Hs " +
                numberText(c.height) + " m, period " + numberText(c.period) +
                " s, " + numberText(c.share) + " of the time\n";
    }
    if (s_.in->wave_currents.on)
      text += "Longshore current (a map only): mixing " +
              numberText(s_.in->wave_currents.mixing) + "\n";
  }

  bool run(const Pass& pass, ModelState& state, Volumes&,
           std::string& error) override {
    if (!sea_->make(pass, state, error)) return false;
    makeMaps(state);
    // Every round ends with a backward pass, so the current of a forward
    // pass is never seen
    if (s_.in->wave_currents.on && pass.backward &&
        !makeCurrent(state, error))
      return false;
    return moveSediment(pass, state, error);
  }

  void save(StateWriter& w) const override { w.put(next_increment_); }
  void load(StateReader& r) override { r.get(next_increment_); }

private:
  void makeMaps(ModelState& state) const {
    const auto nx = state.top.n_rows, ny = state.top.n_cols;
    if (sea_->fields().empty()) {
      for (Grid* map : {&state.wave_energy, &state.wave_energy_x,
                        &state.wave_energy_y, &state.wave_height,
                        &state.wave_orbital})
        map->zeros(nx, ny);
      return;
    }
    WaveMaps maps;
    waveMaps(sea_->conditions(), sea_->fields(), maps);
    state.wave_energy = std::move(maps.energy);
    state.wave_energy_x = std::move(maps.energy_x);
    state.wave_energy_y = std::move(maps.energy_y);
    state.wave_height = std::move(maps.height);
    state.wave_orbital = std::move(maps.orbital);
  }

  bool makeCurrent(ModelState& state, std::string& error) const {
    const auto nx = state.top.n_rows, ny = state.top.n_cols;
    if (sea_->fields().empty()) {
      state.current_x.zeros(nx, ny);
      state.current_y.zeros(nx, ny);
      return true;
    }
    CurrentSettings settings;
    settings.cellside = s_.cellside();
    settings.sea_level = sea_->seaLevel();
    settings.mixing = s_.in->wave_currents.mixing;
    return longshoreCurrent(sea_->bed(), sea_->conditions(), sea_->fields(),
                            settings, state.current_x, state.current_y,
                            error);
  }

  /// The conditions of the groups that move sediment, over the pass
  bool moveSediment(const Pass& pass, ModelState& state,
                    std::string& error) {
    std::vector<WaveCondition> conditions;
    std::vector<WaveFieldResult> some;
    bool all = true;
    for (const char moves : sea_->moves()) all = all && moves;
    for (std::size_t i = 0; i < sea_->moves().size(); ++i) {
      if (!sea_->moves()[i]) continue;
      conditions.push_back(sea_->conditions()[i]);
      if (!all) some.push_back(sea_->fields()[i]);
    }
    if (conditions.empty()) return true;
    const std::vector<WaveFieldResult>& fields = all ? sea_->fields() : some;

    const Grains& grains = s_.grains;
    const double level = sea_->seaLevel();
    const std::vector<DepthTable> tables = depthTables(conditions);
    ShoreDirection direction;
    shoreDirection(conditions, tables, fields, grains.class_settling_waves,
                   grains.class_porosity, sea_->roughness(), level, state.top,
                   grains.classes, direction);
    const DiffusivityAt diffusivity = [&](double, const Grid& top,
                                          double* d) {
      waveDiffusivity(conditions, tables, fields, grains.class_settling_waves,
                      grains.class_porosity, sea_->roughness(), level, top,
                      grains.classes, d);
    };
    ShorefaceSettings settings;
    settings.cellside = s_.cellside();
    settings.sea_level = level;
    settings.height_tolerance = s_.in->stability.wave_height_tolerance;
    settings.first_increment = next_increment_;
    settings.settling = grains.class_settling_waves;
    ShorefaceReport report;
    // Nothing crosses the edges of the grid
    if (!shoreface(state.top, state.strata, pass.begin, pass.end, diffusivity,
                   direction, settings, report, error))
      return false;
    next_increment_ = report.next_increment;
    if (state.stability)
      state.stability->solved(Scheme::WaveDispersion, report.increments,
                              report.rejected, 0, report.largest_height);
    return true;
  }

  const std::string name_ = "waves";
  const LinkSettings& s_;
  std::shared_ptr<WaveSea> sea_;
  double next_increment_ = 0;            // of the last pass, ka
};

std::vector<double> asVector(const Vec& v) {
  return std::vector<double>(v.begin(), v.end());
}

} // namespace

void addCoastLinks(const LinkSettings& s,
                   const std::shared_ptr<WaveSea>& waves,
                   std::vector<std::unique_ptr<Link>>& links) {
  if (tidesOn(s.in->tide)) links.push_back(std::make_unique<TidesLink>(s));
  if (!s.in->wave.groups.empty())
    links.push_back(std::make_unique<WavesLink>(s, waves));
}

void checkCoast(SettingsCheck& c) {
  const TideInput& tide = c.in.tide;
  std::string name = "[tide]";
  c.atLeastZero(name, "range", tide.range);
  c.atLeastZero(name, "factor", tide.factor);
  c.atLeastZero(name, "open_depth", tide.open_depth);
  c.aboveZero(name, "period", tide.period);
  c.aboveZero(name, "excursion", tide.excursion);
  c.factorCurve(name, "time_curve", tide.time_curve);
  if ((tide.range != 0 || !tide.critical_velocity.is_empty()) &&
      c.oneForEach(name, "critical_velocity", tide.critical_velocity))
    for (const double v : tide.critical_velocity)
      c.aboveZero(name, "critical_velocity", v);

  std::string error;
  std::vector<WaveCondition> conditions;
  std::size_t number = 0;
  for (const WaveGroup& group : c.in.wave.groups) {
    const std::string table = "[[wave]] " + std::to_string(++number);
    std::vector<std::vector<double>> rows;
    for (const WaveCondition& w : group.sources)
      rows.push_back({w.azimuth, w.height, w.period, w.share});
    if (!waveSources(table, rows, conditions, error))
      c.faults.push_back(error);
    for (const Point& p : group.time_curve)
      if (!(p.y >= 0)) {
        c.fault(table, "time_curve must be 0 or more");
        break;
      }
  }
  if (!c.in.wave.groups.empty() && !checkShares(conditions, error))
    c.faults.push_back(error);
  if (c.in.wave_currents.on &&
      !checkCurrentSettings(!c.in.wave.groups.empty(),
                            c.in.wave_currents.mixing, error))
    c.faults.push_back(error);
  if (!checkSedimentWaveSettings(asVector(c.in.sed_roughness),
                                 asVector(c.in.sed_settling), c.classes,
                                 error))
    c.faults.push_back(error);
}

} // namespace stdsa

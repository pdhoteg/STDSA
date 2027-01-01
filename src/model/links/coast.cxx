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

#include <algorithm>
#include <cmath>
#include <set>

#include "core/number_text.h"
#include "processes/longshore_current.h"
#include "processes/longshore_drift.h"
#include "processes/overwash.h"
#include "processes/shoreface.h"
#include "processes/tides.h"
#include "processes/wave_mud.h"
#include "processes/wave_settings.h"
#include "processes/wave_transport.h"

namespace stdsa {

namespace {

/// Rise of the sea in a step (m) above which bars can drown because the step
/// is too long
const double kMostRise = 0.2;

/// Classes finer than this are mud, m
const double kMud = 6.25e-5;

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
    if (s_.in->longshore_drift.on)
      maps.push_back({"DRIFT_MAP", &ModelState::drift});
    if (s_.in->overwash.on)
      maps.push_back({"OVERWASH_MAP", &ModelState::overwash, MapKind::sum, 0,
                      true});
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
    if (s_.in->longshore_drift.on) {
      const double depth = s_.in->longshore_drift.active_depth;
      text += "Longshore drift: depth of the moving shoreface " +
              (depth > 0 ? numberText(depth) + " m"
                         : std::string("from the heights of the waves")) +
              "\n";
      if (s_.in->longshore_drift.balance_given)
        text += "Sand balance of the coast: " +
                numberText(s_.in->longshore_drift.sand_balance) +
                " m3 per m and year where waves reach it; what comes in over "
                "one edge leaves over the other\n";
      if (movingDirections() == 1)
        text += "WARNING: [longshore_drift] with waves from one direction "
                "only: where they come at a steep angle the coast can "
                "become ragged, above all on cells much finer than 100 m; "
                "give several directions with their shares of the time\n";
    }
    if (s_.in->overwash.on) describeOverwash(text);
    if (s_.in->wave_mud.on) {
      const WaveMudInput& m = s_.in->wave_mud;
      text += "Mud under waves: rests where " +
              (m.height > 0 ? "mean waves of " + numberText(m.height) +
                                  " m and " + numberText(m.period) + " s"
                            : std::string("waves of the mean height")) +
              " press on the bed with less than " +
              numberText(m.critical_stress) + " Pa; firm mud holds up to " +
              numberText(m.mud_strength) + " Pa\n";
    }
  }

  bool run(const Pass& pass, ModelState& state, Volumes& volumes,
           std::string& error) override {
    if (first_layer_ == 0) first_layer_ = state.strata.layers();
    if (!sea_->make(pass, state, error)) return false;
    makeMaps(state);
    // Every round ends with a backward pass, so the current of a forward
    // pass is never seen
    if (s_.in->wave_currents.on && pass.backward &&
        !makeCurrent(state, error))
      return false;
    return moveSediment(pass, state, volumes, error);
  }

  void report(std::string& text) const override {
    if (s_.in->wave_mud.on) {
      text += "Mud under waves: " + numberText(std::round(mud_taken_)) +
              " m3 taken up, " + numberText(std::round(mud_settled_)) +
              " m3 settled, " + numberText(std::round(mud_left_)) +
              " m3 left over the edges, " +
              numberText(std::round(mud_waits_)) + " m3 wait in the water\n";
      if (unsolved_ > 0)
        text += "WARNING: mud under waves: the spreading was not solved in " +
                std::to_string(unsolved_) +
                " pass(es); the mud waited in the water\n";
    }
    if (!s_.in->longshore_drift.on) return;
    double waits = 0;
    for (const double v : waiting_.volume) waits += v;
    text += "Longshore drift: " + numberText(std::round(drift_in_)) +
            " m3 came in over the edges and " +
            numberText(std::round(drift_out_)) + " m3 left, " +
            numberText(std::round(waits)) +
            " m3 wait for room at the coast; at most " +
            numberText(std::round(1000 * most_waiting_) / 10) +
            " % of the sand of a pass waited\n";
    if (s_.in->longshore_drift.balance_given)
      text += "Sand balance of the coast: " +
              numberText(std::round(gained_)) + " m3 gained, " +
              numberText(std::round(lost_)) + " m3 lost, " +
              numberText(std::round(unmet_)) +
              " m3 not possible; waves reached " +
              numberText(std::round(
                  balance_time_ > 0 ? exposed_ / balance_time_ : 0)) +
              " m of coast in the mean\n";
    if (s_.in->overwash.on)
      text += "Overwash: " + numberText(std::round(washed_)) +
              " m3 washed over bars, " + numberText(std::round(freed_)) +
              " m3 of finer grains set free; at most " +
              numberText(std::round(most_bars_)) + " m of coast had bars\n";
  }

  void save(StateWriter& w) const override {
    w.put(next_increment_);
    if (s_.in->wave_mud.on) {
      w.put(first_layer_);
      w.put(waiting_mud_);
      for (const double v : {mud_taken_, mud_settled_, mud_left_, mud_waits_})
        w.put(v);
      w.put(unsolved_);
    }
    w.put(waiting_.x);
    w.put(waiting_.y);
    w.put(waiting_.volume);
    w.put(drift_in_);
    w.put(drift_out_);
    w.put(most_waiting_);
    if (s_.in->longshore_drift.balance_given)
      for (const double v : {gained_, lost_, unmet_, exposed_, balance_time_})
        w.put(v);
    if (!s_.in->overwash.on) return;
    w.put(washed_);
    w.put(freed_);
    w.put(most_bars_);
  }
  void load(StateReader& r) override {
    r.get(next_increment_);
    if (s_.in->wave_mud.on) {
      r.get(first_layer_);
      r.get(waiting_mud_);
      for (double* v : {&mud_taken_, &mud_settled_, &mud_left_, &mud_waits_})
        r.get(*v);
      r.get(unsolved_);
    }
    r.get(waiting_.x);
    r.get(waiting_.y);
    r.get(waiting_.volume);
    r.get(drift_in_);
    r.get(drift_out_);
    r.get(most_waiting_);
    if (s_.in->longshore_drift.balance_given)
      for (double* v :
           {&gained_, &lost_, &unmet_, &exposed_, &balance_time_})
        r.get(*v);
    if (!s_.in->overwash.on) return;
    r.get(washed_);
    r.get(freed_);
    r.get(most_bars_);
  }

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

  /// Directions of the waves that move sediment
  std::size_t movingDirections() const {
    std::set<double> all;
    for (const WaveGroup& group : s_.in->wave.groups)
      if (group.move_sediment)
        for (const WaveCondition& c : group.sources)
          if (c.height > 0 && c.share > 0) all.insert(c.azimuth);
    return all.size();
  }

  void describeOverwash(std::string& text) const {
    const OverwashInput& o = s_.in->overwash;
    text += "Overwash: bars narrower than " + numberText(o.width) +
            " m, built up to " + numberText(o.crest_height) +
            " m above the sea, at most " + numberText(o.rate) +
            " m3 per m of coast and year\n";
    if (2 * s_.cellside() > o.width)
      text += "WARNING: [overwash] with cells wider than half of the "
              "critical width: bars one cell wide can break where real ones "
              "stand\n";
    double rise = 0;
    const double length = s_.in->step_duration;
    for (int step = 1; step < s_.in->step_count; ++step) {
      const double begin = s_.start + step * length;
      rise = std::max(rise, s_.seaMean(begin, begin + length) -
                                s_.seaMean(begin - length, begin));
    }
    if (rise > kMostRise)
      text += "WARNING: [overwash] and a sea that rises by up to " +
              numberText(std::round(100 * rise) / 100) +
              " m in a step: bars can drown because the steps are too long; "
              "keep the rise below " + numberText(kMostRise) + " m\n";
  }

  /// Sand over the bars
  bool overwash(const Pass& pass, ModelState& state,
                const std::vector<WaveCondition>& conditions,
                Volumes& volumes, std::string& error) {
    const OverwashInput& in = s_.in->overwash;
    OverwashSettings settings;
    settings.cellside = s_.cellside();
    settings.sea_level = sea_->seaLevel();
    settings.width = in.width;
    settings.crest = in.crest_height;
    settings.rate = in.rate;
    settings.active_depth = s_.in->longshore_drift.active_depth;
    settings.diameter = s_.grains.class_diameter;
    settings.settling = s_.grains.class_settling_waves;
    settings.porosity = s_.grains.class_porosity;
    Grid thickness;
    OverwashReport report;
    if (!washOver(state.top, state.strata, pass.begin, pass.end, conditions,
                  settings, waiting_, thickness, report, error))
      return false;
    state.overwash += thickness;
    // Fine grains wait outside the columns until the drift lays them down
    for (int t = 0; t < state.strata.types(); ++t) {
      volumes.left[t] += report.freed[t];
      washed_ += report.laid[t];
      freed_ += report.freed[t];
    }
    most_bars_ = std::max(most_bars_, report.bars);
    return true;
  }

  /// Sand and gravel along the coast
  bool moveAlong(const Pass& pass, ModelState& state,
                 const std::vector<WaveCondition>& conditions,
                 const std::vector<WaveFieldResult>& fields,
                 Volumes& volumes, std::string& error) {
    DriftSettings settings;
    settings.cellside = s_.cellside();
    settings.sea_level = sea_->seaLevel();
    settings.active_depth = s_.in->longshore_drift.active_depth;
    settings.diameter = s_.grains.class_diameter;
    settings.settling = s_.grains.class_settling_waves;
    settings.porosity = s_.grains.class_porosity;
    settings.balance_given = s_.in->longshore_drift.balance_given;
    settings.sand_balance = s_.in->longshore_drift.sand_balance;
    const int types = state.strata.types();
    std::vector<double> before(types, 0.0);
    for (std::size_t i = 0; i < waiting_.volume.size(); ++i)
      before[i % types] += waiting_.volume[i];
    DriftReport report;
    if (!moveAlongCoast(state.top, state.strata, pass.begin, pass.end,
                        conditions, fields, settings, waiting_, state.drift,
                        report, error))
      return false;
    // Waiting sand is outside the columns: what begins to wait has left them
    for (int t = 0; t < types; ++t) {
      const double more = report.waiting[t] - before[t];
      volumes.brought[t] += report.in[t] + std::max(0.0, -more);
      volumes.left[t] += report.out[t] + std::max(0.0, more);
      if (settings.balance_given) {
        volumes.brought[t] += report.gained[t];
        volumes.left[t] += report.lost[t];
        gained_ += report.gained[t];
        lost_ += report.lost[t];
      }
      drift_in_ += report.in[t];
      drift_out_ += report.out[t];
    }
    if (settings.balance_given) {
      const double span = pass.end - pass.begin;
      unmet_ += report.unmet;
      exposed_ += report.exposed * span;
      balance_time_ += span;
    }
    most_waiting_ = std::max(most_waiting_, report.most_waiting);
    if (state.stability)
      state.stability->passes(Scheme::LongshoreDrift, report.increments,
                              report.limit_reached);
    return true;
  }

  /// Mud rests only where the waves let it
  bool moveMud(ModelState& state,
               const std::vector<WaveCondition>& conditions,
               const std::vector<WaveFieldResult>& fields, Volumes& volumes,
               std::string& error) {
    const WaveMudInput& in = s_.in->wave_mud;
    WaveMudSettings settings;
    settings.cellside = s_.cellside();
    settings.sea_level = sea_->seaLevel();
    settings.critical_stress = in.critical_stress;
    settings.mud_strength = in.mud_strength;
    settings.height = in.height;
    settings.period = in.period;
    settings.diameter = s_.grains.class_diameter;
    // Rivers and plumes lay mud after the last pass of the waves, so the mud
    // of the step before is fresh too. What was there before the first step
    // never is
    settings.fresh_from = std::max(first_layer_, state.strata.layers() - 1);
    const int types = state.strata.types();
    std::vector<double> before(types, 0.0);
    for (std::size_t i = 0; i < waiting_mud_.size(); ++i)
      before[i % types] += waiting_mud_[i];
    const double area = s_.cellside() * s_.cellside();
    WaveMudReport report;
    if (!restMud(state.top, state.strata, conditions, fields, settings,
                 waiting_mud_, report, error))
      return false;
    if (!error.empty()) {
      // The mud of this call waits, and the next pass tries again
      ++unsolved_;
      error.clear();
    }
    // Waiting mud is outside the columns, as waiting sand
    mud_waits_ = 0;
    for (int t = 0; t < types; ++t) {
      const double more = report.waiting[t] - before[t] * area;
      volumes.brought[t] += std::max(0.0, -more);
      volumes.left[t] += report.left[t] + std::max(0.0, more);
      mud_taken_ += report.taken[t];
      mud_settled_ += report.settled[t];
      mud_left_ += report.left[t];
      mud_waits_ += report.waiting[t];
    }
    return true;
  }

  /// The conditions of the groups that move sediment, over the pass
  bool moveSediment(const Pass& pass, ModelState& state, Volumes& volumes,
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
    if (conditions.empty()) {
      if (s_.in->longshore_drift.on)
        state.drift.zeros(state.top.n_rows, state.top.n_cols);
      return true;
    }
    const std::vector<WaveFieldResult>& fields = all ? sea_->fields() : some;
    if (s_.in->overwash.on &&
        !overwash(pass, state, conditions, volumes, error))
      return false;
    if (s_.in->longshore_drift.on &&
        !moveAlong(pass, state, conditions, fields, volumes, error))
      return false;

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
      // Mud has no beach profile of its own: it moves by `moveMud`
      if (s_.in->wave_mud.on)
        for (long i = 0; i < static_cast<long>(top.n_elem); ++i)
          for (int k = 0; k < grains.classes; ++k)
            if (grains.class_diameter[k] < kMud) d[i * grains.classes + k] = 0;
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
    return !s_.in->wave_mud.on ||
           moveMud(state, conditions, fields, volumes, error);
  }

  const std::string name_ = "waves";
  const LinkSettings& s_;
  std::shared_ptr<WaveSea> sea_;
  double next_increment_ = 0;            // of the last pass, ka
  // Longshore drift
  WaitingSand waiting_;
  double drift_in_ = 0, drift_out_ = 0;  // over the edges of the grid, m3
  double most_waiting_ = 0;              // part of the sand moved in a pass
  // Given sand balance of the coast, m3
  double gained_ = 0, lost_ = 0, unmet_ = 0;
  double exposed_ = 0;                   // coast that waves reach, m times ka
  double balance_time_ = 0;              // ka
  // Overwash
  double washed_ = 0, freed_ = 0;        // sand, and finer grains, m3
  double most_bars_ = 0;                 // length of coast in a pass, m
  // Mud
  int first_layer_ = 0;                  // layer of the first step, 0: none
  std::vector<double> waiting_mud_;      // m, the types of a node together
  double mud_taken_ = 0, mud_settled_ = 0, mud_left_ = 0, mud_waits_ = 0;
  int unsolved_ = 0;                     // passes without a solution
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
  if (c.in.longshore_drift.on) {
    bool moves = false;
    for (const WaveGroup& group : c.in.wave.groups)
      moves = moves || group.move_sediment;
    std::vector<double> diameter = asVector(c.in.sed_diameters);
    for (double& d : diameter) d /= 1000.0;  // mm to m
    if (!checkDriftSettings(moves, diameter,
                            c.in.longshore_drift.active_depth, error))
      c.faults.push_back(error);
    if (!std::isfinite(c.in.longshore_drift.sand_balance))
      c.fault("[longshore_drift]", "sand_balance must be a number");
  }
  if (c.in.overwash.on) {
    const OverwashInput& o = c.in.overwash;
    c.aboveZero("[overwash]", "width", o.width);
    c.atLeastZero("[overwash]", "crest_height", o.crest_height);
    c.aboveZero("[overwash]", "rate", o.rate);
    if (!c.in.longshore_drift.on)
      c.fault("[overwash]", "needs [longshore_drift]: waves carry sand along "
                            "a bar as well as over it");
    if (o.width > 0 && c.in.cellside > o.width)
      c.fault("[overwash]", "needs cells no wider than width (" +
                                numberText(o.width) +
                                " m): wider ones cannot show a bar");
  }
  if (c.in.wave_mud.on) {
    const WaveMudInput& m = c.in.wave_mud;
    c.aboveZero("[wave_mud]", "critical_stress", m.critical_stress);
    c.aboveZero("[wave_mud]", "mud_strength", m.mud_strength);
    bool moves = false, mud = false;
    for (const WaveGroup& group : c.in.wave.groups)
      moves = moves || group.move_sediment;
    for (const double d : c.in.sed_diameters) mud = mud || d / 1000.0 < kMud;
    if (!moves)
      c.fault("[wave_mud]", "needs a [[wave]] group that moves sediment");
    if (!mud) c.fault("[wave_mud]", "needs a sediment finer than 0.0625 mm");
  }
  if (!checkSedimentWaveSettings(asVector(c.in.sed_roughness),
                                 asVector(c.in.sed_settling), c.classes,
                                 error))
    c.faults.push_back(error);
}

} // namespace stdsa

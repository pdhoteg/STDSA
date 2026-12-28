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

#include "model/links/deep_water.h"

#include <algorithm>
#include <cmath>
#include <limits>

#include "core/number_text.h"
#include "processes/organic.h"
#include "processes/pelagic.h"
#include "processes/slope_failure.h"
#include "processes/turbidity_settings.h"

namespace stdsa {

namespace {

// Turbidity currents ------------------------------------------------------

class TurbidityLink : public Link {
public:
  explicit TurbidityLink(const LinkSettings& s) : s_(s) {
    const Grains& grains = s.grains;
    const std::vector<int>& origins = s.in->provenance.turbidity_source;
    std::size_t number = 0;                // of the source, over all groups
    for (const TurbidityGroup& input : s.in->turbidity) {
      Group group;
      group.time_curve = input.time_curve;
      TurbidityBasin basin;
      basin.nx = s.nx;
      basin.ny = s.ny;
      basin.cellside = s.cellside();
      basin.diameter = grains.class_diameter;
      basin.settling = grains.class_settling_waves;
      basin.porosity = grains.class_porosity;
      basin.origins = grains.sources;
      // Each source of a group can have an origin of its own
      for (const std::vector<double>& row : input.sources) {
        TurbidityGroup one = input;
        one.sources = {row};
        basin.origin = s.in->provenance.on && number < origins.size()
                           ? origins[number] : 0;
        ++number;
        std::vector<TurbiditySource> sources;
        std::string error;                 // the settings were checked before
        if (readTurbidityGroup(one, basin, sources, group.settings, error))
          group.sources.insert(group.sources.end(), sources.begin(),
                               sources.end());
      }
      groups_.push_back(group);
    }
    if (cementationOn(s.in->cementation))
      for (const double t : s.in->cementation.to)
        cement_.push_back(static_cast<int>(t) - 1);
    for (std::vector<double>* v : {&brought_, &left_, &refused_})
      v->assign(grains.types(), 0.0);
  }

  const std::string& name() const override { return name_; }
  int place() const override { return place::turbidity_currents; }

  std::vector<ProcessMap> maps() const override {
    return {{"EVENT_SPEED_MAP", &ModelState::event_speed, MapKind::peak, 0,
             true},
            {"EVENT_THICKNESS_MAP", &ModelState::event_thickness,
             MapKind::peak, 0, true}};
  }

  void describe(std::string& text) const override {
    for (std::size_t g = 0; g < groups_.size(); ++g)
      text += "Turbidity currents, group " + std::to_string(g + 1) + ": " +
              std::to_string(groups_[g].sources.size()) +
              " source(s), one event in " +
              numberText(groups_[g].settings.period) + " ka\n";
  }

  bool run(const Pass& pass, ModelState& state, Volumes& volumes,
           std::string& error) override {
    if (!described_) {
      // The state of the sources depends on the floor that they begin on
      described_ = true;
      for (const Group& group : groups_)
        notes_ += describeSources(
            state.top, s_.seaMean(pass.begin, pass.end), group.sources,
            group.settings);
    }
    for (const Group& group : groups_) {
      const double factor =
          curveMean(group.time_curve, pass.begin, pass.end);
      const std::vector<TurbiditySource> sources =
          scaledSources(group.sources, factor);
      if (sources.empty()) continue;
      Grid depth;
      const bool limited = erodibleDepth(state, depth);
      TurbidityReport report;
      if (!runTurbidity(state.top, state.strata, pass.begin, pass.end,
                        s_.start, s_.seaMean(pass.begin, pass.end), sources,
                        group.settings, state.event_speed,
                        state.event_thickness, report, error,
                        limited ? &depth : nullptr))
        return false;
      for (int k = 0; k < s_.grains.types(); ++k) {
        volumes.brought[k] += report.in[k];
        volumes.left[k] += report.out[k];
        brought_[k] += report.in[k];
        left_[k] += report.out[k];
        if (!report.refused.empty()) refused_[k] += report.refused[k];
      }
      events_ += report.events;
      if (report.events > 0) notes_ += describeStep(report);
    }
    return true;
  }

  void remarks(std::string& text) override {
    text += notes_;
    if (!notes_.empty() && notes_.back() != '\n') text += "\n";
    notes_.clear();
  }

  void report(std::string& text) const override {
    const auto sum = [](const std::vector<double>& v) {
      double all = 0;
      for (const double x : v) all += x;
      return numberText(std::round(all));
    };
    text += "Turbidity currents: " + std::to_string(events_) +
            " event(s), " + sum(brought_) + " m3 brought, " + sum(left_) +
            " m3 left the grid, " + sum(refused_) +
            " m3 did not enter from dry sources\n";
  }

  void save(StateWriter& w) const override {
    w.put(described_);
    w.put(brought_);
    w.put(left_);
    w.put(refused_);
    w.put(events_);
  }
  void load(StateReader& r) override {
    r.get(described_);
    r.get(brought_);
    r.get(left_);
    r.get(refused_);
    r.get(events_);
  }

private:
  struct Group {
    std::vector<TurbiditySource> sources;
    TurbiditySettings settings;
    Curve time_curve;
  };

  /// Depth to which each node may be cut: the deposits above the first
  /// layer that is more than half cement, and all deposits, but no more,
  /// where the rock cannot be eroded. False if there is no limit anywhere
  bool erodibleDepth(const ModelState& state, Grid& depth) const {
    const Strata& strata = state.strata;
    const long nodes = static_cast<long>(state.top.n_elem);
    const double none = std::numeric_limits<double>::infinity();
    bool limited = false;
    depth.set_size(state.top.n_rows, state.top.n_cols);
    std::vector<double> volume(strata.types());
    for (long n = 0; n < nodes; ++n) {
      const bool hard = !state.rock_erodibility.is_empty() &&
                        !(state.rock_erodibility[n] > 0);
      depth[n] = none;
      if (cement_.empty()) {
        if (hard) depth[n] = strata.deposits(n);
      }
      else {
        double above = 0;
        bool found = false;
        for (int layer = strata.layers(); layer > 0 && !found; --layer) {
          strata.volumes(n, layer, volume.data());
          double all = 0, bound = 0;
          for (const double v : volume) all += v;
          for (const int t : cement_) bound += volume[t];
          if (all > 0 && bound > all / 2) found = true;
          else above += all;
        }
        if (found || hard) depth[n] = above;
      }
      limited = limited || depth[n] < none;
    }
    return limited;
  }

  const std::string name_ = "turbidity currents";
  const LinkSettings& s_;
  std::vector<Group> groups_;
  std::vector<int> cement_;              // types
  bool described_ = false;
  std::vector<double> brought_, left_, refused_;   // since the start, m3
  long events_ = 0;
  std::string notes_;
};

// Pelagic rain ------------------------------------------------------------

class PelagicLink : public Link {
public:
  explicit PelagicLink(const LinkSettings& s) : s_(s) {
    // The process tells the volume of all types together. If only one type
    // falls, it is the volume of that type
    int number = 0;
    const PelagicInput& in = s.in->pelagic;
    const Vec& second = in.hemipelagic_composition.is_empty()
                            ? in.composition : in.hemipelagic_composition;
    for (int t = 0; t < s.grains.types(); ++t) {
      const bool falls = (in.rate > 0 && in.composition[t] > 0) ||
                         (in.hemipelagic > 0 && second[t] > 0);
      if (!falls) continue;
      only_ = t;
      ++number;
    }
    if (number != 1) only_ = -1;
  }

  const std::string& name() const override { return name_; }
  int place() const override { return place::pelagic_rain; }

  std::vector<ProcessMap> maps() const override {
    return {{"PELAGIC_MAP", &ModelState::pelagic, MapKind::sum, 0, true}};
  }

  void describe(std::string& text) const override {
    const PelagicInput& in = s_.in->pelagic;
    text += "Pelagic rain: " + numberText(in.rate) + " m/ka, " +
            numberText(in.hemipelagic) + " m/ka more at the shore\n";
  }

  bool run(const Pass& pass, ModelState& state, Volumes& volumes,
           std::string&) override {
    const double made = rainPelagic(
        state.top, state.strata, s_.cellside(),
        pass.begin + (pass.end - pass.begin) / 2, pass.end - pass.begin,
        s_.seaMean(pass.begin, pass.end), s_.in->pelagic, state.pelagic);
    volumes.made[only_ >= 0 ? only_ : 0] = made;
    if (only_ < 0) {
      volumes.by_type = false;
      volumes.missing = "the rain is reported as one sum of all sediments";
    }
    return true;
  }

private:
  const std::string name_ = "pelagic";
  const LinkSettings& s_;
  int only_ = -1;
};

// Slope failure -----------------------------------------------------------

class SlopeFailureLink : public Link {
public:
  explicit SlopeFailureLink(const LinkSettings& s) : s_(s) {}

  const std::string& name() const override { return name_; }
  int place() const override { return place::slope_failure; }

  std::vector<ProcessMap> maps() const override {
    return {{"SLOPE_FAILURE_MAP", &ModelState::slope_failure, MapKind::sum, 0,
             true}};
  }

  void describe(std::string& text) const override {
    const SlopeFailureInput& in = s_.in->slope_failure;
    text += "Slope failure: runout_angle " + numberText(in.runout_angle) +
            " degrees";
    if (in.fine_diameter > 0)
      text += ", grains finer than " + numberText(in.fine_diameter) +
              " mm run on to " + numberText(in.turbidite_angle) + " degrees";
    if (in.bedrock) text += ", the rock may fail too";
    if (in.submarine_only) text += ", only under the sea";
    text += "\n";
  }

  bool run(const Pass& pass, ModelState& state, Volumes&,
           std::string&) override {
    SlopeFailureTotals totals;
    // Nothing crosses the edges of the grid
    failSlopes(state.top, state.strata, s_.cellside(),
               s_.seaMean(pass.begin, pass.end), s_.grains.diameters_mm,
               s_.in->slope_failure, state.slope_failure, totals,
               state.stability);
    failed_ += totals.failed;
    turbidite_ += totals.turbidite;
    events_ += totals.events;
    unsettled_ += totals.unsettled;
    return true;
  }

  void report(std::string& text) const override {
    text += "Slope failure: " + numberText(events_) + " failure(s) of nodes, " +
            numberText(std::round(failed_)) + " m3 failed, " +
            numberText(std::round(turbidite_)) +
            " m3 of it carried on by turbidity currents\n";
    if (unsettled_ > 0)
      text += "WARNING: slope failure did not come to rest within its passes " +
              std::to_string(unsettled_) + " time(s)\n";
  }
  void save(StateWriter& w) const override {
    w.put(failed_);
    w.put(turbidite_);
    w.put(events_);
    w.put(unsettled_);
  }
  void load(StateReader& r) override {
    r.get(failed_);
    r.get(turbidite_);
    r.get(events_);
    r.get(unsettled_);
  }

private:
  const std::string name_ = "slope failure";
  const LinkSettings& s_;
  double failed_ = 0, turbidite_ = 0, events_ = 0;
  long unsettled_ = 0;
};

// Organic carbon ----------------------------------------------------------

class OrganicLink : public Link {
public:
  explicit OrganicLink(const LinkSettings& s) : s_(s) {}

  const std::string& name() const override { return name_; }
  int place() const override { return place::organic; }

  std::vector<ProcessMap> maps() const override {
    return {{"TOC_MAP", &ModelState::toc},
            {"OXYGEN_MAP", &ModelState::oxygen, MapKind::last, 1}};
  }

  void describe(std::string& text) const override {
    text += "Organic carbon: productivity " +
            numberText(s_.in->organic.productivity) + " gC/m2/a\n";
  }

  /// The pass is the whole layer step
  bool run(const Pass& pass, ModelState& state, Volumes&,
           std::string&) override {
    const Strata& strata = state.strata;
    const double level = s_.seaMean(pass.begin, pass.end);
    const double duration = pass.end - pass.begin;
    Grid deposit(state.top.n_rows, state.top.n_cols), carbon;
    for (arma::uword n = 0; n < deposit.n_elem; ++n)
      deposit[n] = strata.thickness(static_cast<long>(n), strata.layers());
    bottomOxygen(state.top, level, s_.in->organic, state.oxygen);
    buriedCarbon(state.top, deposit, state.oxygen, pass.begin + duration / 2,
                 duration, level, s_.in->organic, carbon);
    state.toc.zeros(state.top.n_rows, state.top.n_cols);
    const double dry = s_.in->organic.dry_density * 1000;   // g/m3
    for (arma::uword n = 0; n < deposit.n_elem; ++n)
      if (carbon[n] > 0)
        state.toc[n] = 100 * carbon[n] / (carbon[n] + dry * deposit[n]);
    return true;
  }

private:
  const std::string name_ = "organic";
  const LinkSettings& s_;
};

} // namespace

void addDeepWaterLinks(const LinkSettings& s,
                       std::vector<std::unique_ptr<Link>>& links) {
  if (!s.in->turbidity.empty())
    links.push_back(std::make_unique<TurbidityLink>(s));
  if (pelagicOn(s.in->pelagic))
    links.push_back(std::make_unique<PelagicLink>(s));
  if (slopeFailureOn(s.in->slope_failure))
    links.push_back(std::make_unique<SlopeFailureLink>(s));
  if (organicOn(s.in->organic))
    links.push_back(std::make_unique<OrganicLink>(s));
}

void checkDeepWater(SettingsCheck& c) {
  // Turbidity currents
  if (!c.in.turbidity.empty() &&
      static_cast<int>(c.in.sed_diameters.n_elem) == c.classes) {
    const bool own_settling =
        static_cast<int>(c.in.sed_settling.n_elem) == c.classes;
    const bool own_porosity =
        static_cast<int>(c.in.compaction.porosity.n_elem) == c.classes;
    ModelInput grains_only;
    grains_only.sed_diameters = c.in.sed_diameters;
    if (own_settling) grains_only.sed_settling = c.in.sed_settling;
    if (own_porosity) grains_only.compaction.porosity = c.in.compaction.porosity;
    const Grains grains = grainProperties(grains_only, c.classes, 1);
    TurbidityBasin basin;
    basin.nx = c.nx;
    basin.ny = c.ny;
    basin.cellside = c.in.cellside;
    basin.diameter = grains.class_diameter;
    basin.settling = grains.class_settling_waves;
    basin.porosity = grains.class_porosity;
    std::size_t number = 0;
    for (const TurbidityGroup& group : c.in.turbidity) {
      ++number;
      std::vector<TurbiditySource> sources;
      TurbiditySettings settings;
      std::string error;
      if (!readTurbidityGroup(group, basin, sources, settings, error))
        c.fault("[[turbidity_current]] " + std::to_string(number) + ":",
                error);
      for (const Point& p : group.time_curve)
        if (!(p.y >= 0)) {
          c.fault("[[turbidity_current]] " + std::to_string(number),
                  "time_curve must be 0 or more");
          break;
        }
    }
  }

  // Pelagic rain
  const PelagicInput& rain = c.in.pelagic;
  std::string name = "[pelagic]";
  c.atLeastZero(name, "rate", rain.rate);
  c.atLeastZero(name, "hemipelagic", rain.hemipelagic);
  c.atLeastZero(name, "min_depth", rain.min_depth);
  c.atLeastZero(name, "lysocline", rain.lysocline);
  c.atLeastZero(name, "ccd", rain.ccd);
  c.aboveZero(name, "shore_length", rain.shore_length);
  if (!(rain.full_depth >= rain.min_depth))
    c.fault(name, "full_depth must be at least min_depth");
  if (rain.rate != 0 || rain.hemipelagic != 0 ||
      !rain.composition.is_empty())
    c.composition(name, "composition", rain.composition);
  if (!rain.hemipelagic_composition.is_empty())
    c.composition(name, "hemipelagic_composition",
                  rain.hemipelagic_composition);
  c.sedimentNumbers(name, "carbonate", rain.carbonate);
  c.factorCurve(name, "time_curve", rain.time_curve);

  // Slope failure
  const SlopeFailureInput& failure = c.in.slope_failure;
  name = "[slope_failure]";
  const auto angle = [&](const char* key, double v) {
    if (!(v > 0 && v < 90))
      c.fault(name, std::string(key) + " must be above 0 and below 90 "
                        "degrees, not " + numberText(v));
  };
  if (!failure.critical_angle.is_empty() &&
      c.oneForEach(name, "critical_angle", failure.critical_angle))
    for (const double v : failure.critical_angle) angle("critical_angle", v);
  angle("runout_angle", failure.runout_angle);
  angle("turbidite_angle", failure.turbidite_angle);
  c.atLeastZero(name, "fine_diameter", failure.fine_diameter);

  // Organic carbon
  const OrganicInput& organic = c.in.organic;
  name = "[organic]";
  c.atLeastZero(name, "productivity", organic.productivity);
  c.atLeastZero(name, "omz_top", organic.omz_top);
  c.atLeastZero(name, "omz_bottom", organic.omz_bottom);
  c.atLeastZero(name, "stagnant_depth", organic.stagnant_depth);
  c.within(name, "burial_max", organic.burial_max, 0, 1);
  c.within(name, "anoxic_efficiency", organic.anoxic_efficiency, 0, 1);
  c.aboveZero(name, "burial_rate", organic.burial_rate);
  c.aboveZero(name, "dry_density", organic.dry_density);
  c.mapSize(name, "productivity_map", organic.productivity_map);
  c.factorCurve(name, "time_curve", organic.time_curve);
}

} // namespace stdsa

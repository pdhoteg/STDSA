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

#include "model/links/carbonates.h"

#include <algorithm>
#include <cmath>

#include "core/grid_checks.h"
#include "core/number_text.h"
#include "processes/cementation.h"
#include "processes/in_place_growth.h"
#include "processes/karst.h"
#include "processes/water_clarity.h"

namespace stdsa {

namespace {

// Growth --------------------------------------------------------------------

class GrowthLink : public Link {
public:
  GrowthLink(const LinkSettings& s, std::shared_ptr<WaveSea> waves,
             std::vector<std::string>& notes)
      : s_(s), waves_(std::move(waves)) {
    const GrowthInput& in = s.in->growth;
    std::string error;                     // the settings were checked before
    for (std::size_t g = 0; g < in.groups.size(); ++g) {
      GrowthFactors factors;
      if (!completeGrowth(in.groups[g], waves_ != nullptr, factors, notes,
                          error) ||
          !(factors.rate > 0))
        continue;
      GrowthGroup group;
      group.rate = factors.rate;
      group.type = static_cast<int>(in.sed_id[g]) - 1;
      group.depth = factors.depth;
      group.time = factors.time;
      groups_.push_back(group);
      types_.push_back(group.type);
      needs_waves_ = needs_waves_ || factors.water_motion ||
                     !factors.orbital.empty() || !factors.energy.empty();
      needs_clarity_ = needs_clarity_ || !factors.clarity.empty();
      factors_.push_back(std::move(factors));
    }
    clarityDistance(in.groups, distance_, error);
    VerticalMotion::make(s.nx, s.ny, s.in->tect, motion_, error);
  }

  const std::string& name() const override { return name_; }
  int place() const override { return place::growth; }

  std::vector<ProcessMap> maps() const override {
    if (!needs_clarity_) return {};
    return {{"TURBIDITY_MAP", &ModelState::turbidity}};
  }

  void describe(std::string& text) const override {
    for (std::size_t g = 0; g < groups_.size(); ++g) {
      text += "Growth, group " + std::to_string(g + 1) + ": at most " +
              numberText(groups_[g].rate) + " m/ka of sediment " +
              std::to_string(groups_[g].type / s_.grains.sources + 1);
      if (factors_[g].water_motion) text += ", water in motion";
      if (!factors_[g].clarity.empty()) text += ", clear water";
      text += "\n";
    }
    if (needs_clarity_)
      text += "  suspended sediment spreads over " + numberText(distance_) +
              " m\n";
  }

  bool beginPass(const Pass& pass, ModelState& state,
                 std::string& error) override {
    // In a backward pass growth comes before the waves act
    if (pass.backward && needs_waves_ && !waves_->make(pass, state, error))
      return false;
    if (!pass.backward && needs_clarity_)
      record_ = recordSediment(state.strata, types_);
    return true;
  }

  bool run(const Pass& pass, ModelState& state, Volumes& volumes,
           std::string& error) override {
    const int nx = s_.nx, ny = s_.ny;
    // The backward pass keeps the map of the forward pass of its round
    if (needs_clarity_ && !pass.backward && !settle(pass, state, error))
      return false;

    std::vector<GrowthWaves> waves;
    double still = 1;
    if (needs_waves_)
      for (std::size_t i = 0; i < waves_->fields().size(); ++i) {
        const WaveCondition& condition = waves_->conditions()[i];
        const WaveFieldResult& field = waves_->fields()[i];
        GrowthWaves w;
        w.time_share = condition.share;
        w.period = condition.period;
        w.orbital = field.orbital;
        w.power = field.breaking + field.bed_loss;
        waves.push_back(std::move(w));
        still -= condition.share;
      }
    // For the rest of the time the water is still
    if (still > 1e-12) {
      GrowthWaves calm;
      calm.time_share = still;
      calm.period = 1;
      calm.orbital.zeros(nx, ny);
      calm.power.zeros(nx, ny);
      waves.push_back(std::move(calm));
    }
    std::vector<Grid> share(groups_.size());
    for (std::size_t g = 0; g < groups_.size(); ++g)
      if (!growthShare(nx, ny, factors_[g], waves,
                       needs_clarity_ ? state.turbidity : Grid(), share[g],
                       error))
        return false;

    const Grid& other = state.other_motion;
    const bool moves = motion_.movements() > 0 ||
                       (!other.is_empty() && !allZero(other));
    if (!motion_.setEvenRate(other.is_empty() ? Grid(nx, ny,
                                                     arma::fill::zeros)
                                              : other,
                             error))
      return false;
    GrowthReport report;
    if (!growInPlace(state.top, state.strata, pass.begin, pass.end, s_.sea,
                     groups_, share, moves ? &motion_ : nullptr,
                     state.motion_done, s_.cellArea(), report, error))
      return false;
    volumes.made = report.volume;
    unresolved_ += report.unresolved;
    if (state.stability)
      state.stability->passes(Scheme::Growth,
                              static_cast<int>(report.divisions),
                              report.unresolved > 0);
    return true;
  }

  void report(std::string& text) const override {
    if (unresolved_ > 0)
      text += "WARNING: growth needed more divisions of time than allowed at " +
              std::to_string(unresolved_) + " node(s) in all\n";
  }

  void save(StateWriter& w) const override { w.put(unresolved_); }
  void load(StateReader& r) override { r.get(unresolved_); }

private:
  /// What was laid down since the pass began, spread over the water
  bool settle(const Pass& pass, ModelState& state, std::string& error) {
    const double level = s_.seaMean(pass.begin, pass.end);
    Grid source;
    if (!suspendedSource(record_, state.strata, types_, state.top, level,
                         pass.end - pass.begin, source, error))
      return false;
    ByteGrid wet(s_.nx, s_.ny);
    for (arma::uword n = 0; n < wet.n_elem; ++n)
      wet[n] = state.top[n] < level;
    return spreadSuspended(source, wet, distance_, s_.cellside(),
                           state.turbidity, error);
  }

  const std::string name_ = "growth";
  const LinkSettings& s_;
  std::shared_ptr<WaveSea> waves_;
  std::vector<GrowthGroup> groups_;
  std::vector<GrowthFactors> factors_;
  std::vector<int> types_;
  bool needs_waves_ = false, needs_clarity_ = false;
  double distance_ = 350;                // m
  VerticalMotion motion_;                // [[tectonics]]
  SedimentRecord record_;                // at the start of the forward pass
  long unresolved_ = 0;
};

// Karst ---------------------------------------------------------------------

class KarstLink : public Link {
public:
  explicit KarstLink(const LinkSettings& s) : s_(s) {
    const Vec& soluble = s.in->karst.soluble;
    if (soluble.n_elem == 1) only_ = static_cast<int>(soluble[0]) - 1;
  }

  const std::string& name() const override { return name_; }
  int place() const override { return place::karst; }

  std::vector<ProcessMap> maps() const override {
    return {{"EXPOSURE_MAP", &ModelState::exposure, MapKind::sum, 0, true},
            {"KARST_MAP", &ModelState::karst, MapKind::sum, 0, true}};
  }

  void describe(std::string& text) const override {
    text += "Karst: " + numberText(s_.in->karst.rate) +
            " m/ka above the sea, sealed by " +
            numberText(s_.in->karst.cover) + " m\n";
  }

  bool run(const Pass& pass, ModelState& state, Volumes& volumes,
           std::string&) override {
    const double gone = dissolveExposed(
        state.top, state.strata, s_.cellside(), pass.begin, pass.end,
        curveInPass(s_.sea, pass.begin, pass.end), s_.in->karst,
        state.exposure, state.karst);
    volumes.dissolved[only_ >= 0 ? only_ : 0] = gone;
    if (only_ < 0 && gone != 0) {
      volumes.by_type = false;
      volumes.missing = "what dissolves is reported as one sum of all "
                        "sediments";
    }
    return true;
  }

private:
  const std::string name_ = "karst";
  const LinkSettings& s_;
  int only_ = -1;                        // the type, if only one dissolves
};

// Cementation ---------------------------------------------------------------

class CementationLink : public Link {
public:
  explicit CementationLink(const LinkSettings& s) : s_(s) {}

  const std::string& name() const override { return name_; }
  int place() const override { return place::cementation; }

  std::vector<ProcessMap> maps() const override {
    return {{"CEMENT_MAP", &ModelState::cement, MapKind::sum, 0, true}};
  }

  void describe(std::string& text) const override {
    const CementationInput& in = s_.in->cementation;
    text += "Cementation: marine " + numberText(in.marine_rate) +
            " 1/ka, meteoric " + numberText(in.meteoric_rate) + " 1/ka\n";
  }

  bool run(const Pass& pass, ModelState& state, Volumes& volumes,
           std::string&) override {
    const CementationInput& in = s_.in->cementation;
    const double bound = cementColumns(
        state.top, state.strata, s_.cellside(), pass.begin, pass.end,
        curveInPass(s_.sea, pass.begin, pass.end), in, state.cement);
    cemented_ += bound;
    if (in.from.n_elem == 1) {
      volumes.changed[static_cast<int>(in.from[0]) - 1] = -bound;
      volumes.changed[static_cast<int>(in.to[0]) - 1] = bound;
    }
    else if (bound != 0) {
      // Grains only change their type, so the sum of all types is 0. Which
      // types they are is not reported; the two entries tell how much changed
      volumes.changed[0] = -bound;
      volumes.changed[1] = bound;
      volumes.by_type = false;
      volumes.missing = "what is cemented is reported as one sum of all "
                        "sediments";
    }
    return true;
  }

  void report(std::string& text) const override {
    text += "Cementation: " + numberText(std::round(cemented_)) +
            " m3 cemented\n";
  }
  void save(StateWriter& w) const override { w.put(cemented_); }
  void load(StateReader& r) override { r.get(cemented_); }

private:
  const std::string name_ = "cementation";
  const LinkSettings& s_;
  double cemented_ = 0;
};

} // namespace

void addCarbonateLinks(const LinkSettings& s,
                       const std::shared_ptr<WaveSea>& waves,
                       std::vector<std::unique_ptr<Link>>& links,
                       std::vector<std::string>& notes) {
  bool grows = false;
  for (const GrowthSettings& group : s.in->growth.groups)
    grows = grows || group.factor > 0;
  if (grows) links.push_back(std::make_unique<GrowthLink>(s, waves, notes));
  if (karstOn(s.in->karst)) links.push_back(std::make_unique<KarstLink>(s));
  if (cementationOn(s.in->cementation))
    links.push_back(std::make_unique<CementationLink>(s));
}

void checkCarbonates(SettingsCheck& c) {
  // Growth
  const GrowthInput& growth = c.in.growth;
  const bool has_waves = !c.in.wave.groups.empty();
  if (growth.sed_id.size() != growth.groups.size())
    c.fault("[[growth]]", "sed_id is needed in each group");
  std::string error;
  for (std::size_t g = 0; g < growth.groups.size(); ++g) {
    const std::string name = "[[growth]] " + std::to_string(g + 1);
    if (g < growth.sed_id.size()) {
      Vec id(1);
      id[0] = growth.sed_id[g];
      c.sedimentNumbers(name, "sed_id", id);
    }
    GrowthFactors factors;
    std::vector<std::string> notes;
    if (!completeGrowth(growth.groups[g], has_waves, factors, notes, error))
      c.fault(name + ":", error);
    c.mapSize(name, "map", growth.groups[g].map);
  }
  double distance = 0;
  if (!growth.groups.empty() &&
      !clarityDistance(growth.groups, distance, error))
    c.fault("[[growth]]:", error);

  // Karst
  const KarstInput& karst = c.in.karst;
  std::string name = "[karst]";
  c.atLeastZero(name, "rate", karst.rate);
  c.atLeastZero(name, "cover", karst.cover);
  c.sedimentNumbers(name, "soluble", karst.soluble);
  if (karst.rate != 0 && karst.soluble.is_empty())
    c.fault(name, "soluble needs at least one sediment number");
  c.factorCurve(name, "time_curve", karst.time_curve);

  // Cementation
  const CementationInput& cement = c.in.cementation;
  name = "[cementation]";
  c.atLeastZero(name, "marine_rate", cement.marine_rate);
  c.atLeastZero(name, "marine_depth", cement.marine_depth);
  c.atLeastZero(name, "marine_max_depth", cement.marine_max_depth);
  c.atLeastZero(name, "meteoric_rate", cement.meteoric_rate);
  c.atLeastZero(name, "meteoric_depth", cement.meteoric_depth);
  c.sedimentNumbers(name, "from", cement.from);
  c.sedimentNumbers(name, "to", cement.to);
  c.factorCurve(name, "time_curve", cement.time_curve);
  if (cement.from.n_elem != cement.to.n_elem)
    c.fault(name, "from and to must have the same length");
  if (cementationOn(cement) && cement.from.is_empty())
    c.fault(name, "from and to need at least one sediment number");
  for (arma::uword i = 0; i < cement.from.n_elem; ++i) {
    for (arma::uword j = 0; j < i; ++j)
      if (cement.from[i] == cement.from[j])
        c.fault(name, "from has sediment " + numberText(cement.from[i]) +
                          " twice");
    for (const double to : cement.to)
      if (cement.from[i] == to)
        c.fault(name, "sediment " + numberText(to) +
                          " stands in from and in to");
  }
}

} // namespace stdsa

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

#include "model/links/rivers.h"

#include <cmath>
#include <limits>

#include "core/number_text.h"
#include "processes/river_settings.h"
#include "processes/rivers.h"

namespace stdsa {

namespace {

/// Deposits up to this thickness do not cover the rock, m
constexpr double kBareRock = 1e-3;

class RiversLink : public Link {
public:
  explicit RiversLink(const LinkSettings& s) : s_(s) {
    const int types = s.grains.types();
    is_cement_.assign(types, 0);
    if (cementationOn(s.in->cementation))
      for (const double t : s.in->cementation.to)
        is_cement_[static_cast<int>(t) - 1] = 1;
    for (const char c : is_cement_) cement_ = cement_ || c;
    for (const RiverGroup& group : s.in->rivers) {
      Group g;
      g.settings.cellside = s.cellside();
      g.settings.flood_share = group.flood_share;
      g.settings.ridge_width = group.ridge_width;
      g.settings.breakout_height = group.breakout_height;
      g.settings.mud_with_sand = group.mud_with_sand;
      edgeFromName(group.open_edge, g.settings.open_edge);
      g.settings.diameter = s.grains.diameter;
      g.settings.settling = s.grains.settling_flow;
      g.settings.porosity = s.grains.porosity;
      g.input = &group;
      groups_.push_back(g);
    }
    brought_.assign(types, 0.0);
    left_.assign(types, 0.0);
  }

  const std::string& name() const override { return name_; }
  int place() const override { return place::rivers; }

  void describe(std::string& text) const override {
    for (std::size_t g = 0; g < groups_.size(); ++g) {
      const RiverGroup& in = *groups_[g].input;
      text += "Rivers, group " + std::to_string(g + 1) + ": " +
              std::to_string(in.sources.size()) + " source(s), in flood " +
              numberText(in.flood_share) + " of the time, ridge_width " +
              numberText(in.ridge_width) + ", breakout_height " +
              numberText(in.breakout_height) + ", mud_with_sand " +
              numberText(in.mud_with_sand) + ", rock_erodibility " +
              numberText(in.rock_erodibility) + "\n";
    }
  }

  bool run(const Pass& pass, ModelState& state, Volumes& volumes,
           std::string& error) override {
    for (std::size_t i = 0; i < groups_.size(); ++i) {
      Group& group = groups_[i];
      const RiverGroup& in = *group.input;
      const double water =
          curveMean(in.water_curve, pass.begin, pass.end);
      const double supply = curveMean(in.time_curve, pass.begin, pass.end);
      if (!(water > 0)) {
        // Without water there is no river, and nothing comes with it
        note("Rivers, group " + std::to_string(i + 1) +
             ": no water in some passes; the supply of these does not enter");
        continue;
      }
      std::vector<RiverSource> sources;
      for (const std::vector<double>& row : in.sources) {
        RiverSource source;
        source.x = row[0];
        source.y = row[1];
        source.water = row[2] * water;
        source.supply.assign(row.begin() + 3, row.end());
        for (double& v : source.supply) v *= supply;
        sources.push_back(source);
      }

      group.settings.max_fall = [&](long node, double discharge,
                                    double slope) {
        return greatestFall(state, in.rock_erodibility, node, discharge,
                            slope);
      };
      RiverReport report;
      // At a jump of the sea at the end of the pass, the level is the one
      // before the jump
      const bool good = moveRivers(
          state.top, state.strata, pass.end - pass.begin,
          s_.sea.value(pass.begin), valueBefore(s_.sea, pass.end), sources,
          group.settings, group.state, report, error);
      group.settings.max_fall = nullptr;
      if (!good) return false;
      if (state.stability)
        state.stability->passes(Scheme::Rivers,
                                static_cast<int>(report.increments), false);
      for (int k = 0; k < s_.grains.types(); ++k) {
        volumes.brought[k] += report.in[k];
        volumes.left[k] += report.out[k];
        brought_[k] += report.in[k];
        left_[k] += report.out[k];
      }
      breakouts_ += report.breakouts;
      if (!report.notes.empty()) note(report.notes);
    }
    return true;
  }

  void remarks(std::string& text) override {
    text += new_notes_;
    new_notes_.clear();
  }

  void report(std::string& text) const override {
    double in = 0, out = 0;
    for (const double v : brought_) in += v;
    for (const double v : left_) out += v;
    text += "Rivers: " + numberText(std::round(in)) + " m3 brought, " +
            numberText(std::round(out)) + " m3 left the grid with them, " +
            std::to_string(breakouts_) + " breakout(s)\n";
  }

  void save(StateWriter& w) const override {
    for (const Group& group : groups_) w.put(group.state.pack());
    w.put(brought_);
    w.put(left_);
    w.put(breakouts_);
    w.put(static_cast<std::uint64_t>(notes_.size()));
    for (const std::string& n : notes_) w.put(n);
  }
  void load(StateReader& r) override {
    for (Group& group : groups_) {
      std::vector<double> numbers;
      r.get(numbers);
      std::string error;
      if (r.ok() && !group.state.unpack(numbers, error)) r.fail(error);
    }
    r.get(brought_);
    r.get(left_);
    r.get(breakouts_);
    std::uint64_t n = 0;
    r.get(n);
    notes_.clear();
    for (std::uint64_t i = 0; i < n && r.ok(); ++i) {
      std::string text;
      r.get(text);
      notes_.push_back(text);
    }
  }

private:
  struct Group {
    const RiverGroup* input = nullptr;
    RiverSettings settings;
    RiverState state;
  };

  /// Greatest fall of the ground under a river, m/ka: that of the rock where
  /// it is bare. Cemented grains hold the ground in proportion to their
  /// share of the surface. Loose ground has no limit
  double greatestFall(const ModelState& state, double erodibility, long node,
                      double discharge, double slope) const {
    if (!state.strata.holds(node, kBareRock)) {
      const double unit = state.rock_erodibility.is_empty()
                              ? 1.0
                              : state.rock_erodibility[node];
      return rockFallRate(erodibility * unit, discharge, slope);
    }
    if (cement_) {
      std::vector<double> surface(is_cement_.size());
      state.strata.surface(node, surface.data());
      double share = 0;
      for (std::size_t t = 0; t < surface.size(); ++t)
        if (is_cement_[t]) share += surface[t];
      if (share > 0) return rockFallRate(erodibility, discharge, slope) / share;
    }
    return std::numeric_limits<double>::infinity();
  }

  void note(const std::string& text) {
    for (const std::string& n : notes_)
      if (n == text) return;
    notes_.push_back(text);
    new_notes_ += text;
    if (text.back() != '\n') new_notes_ += "\n";
  }

  const std::string name_ = "channels";
  const LinkSettings& s_;
  std::vector<Group> groups_;
  std::vector<char> is_cement_;          // per type
  bool cement_ = false;
  std::vector<double> brought_, left_;   // since the start, m3
  long breakouts_ = 0;
  std::vector<std::string> notes_;       // each is told once
  std::string new_notes_;
};

} // namespace

void addRiverLinks(const LinkSettings& s,
                   std::vector<std::unique_ptr<Link>>& links) {
  if (!s.in->rivers.empty()) links.push_back(std::make_unique<RiversLink>(s));
}

void checkRivers(SettingsCheck& c) {
  for (std::size_t g = 0; g < c.in.rivers.size(); ++g) {
    RiverGroup group = c.in.rivers[g];
    if (c.in.rivers.size() > 1 && group.name == "[[channel]]")
      group.name += " " + std::to_string(g + 1);
    for (const std::string& text :
         checkRiverGroup(group, c.classes, c.nx, c.ny, c.in.cellside))
      c.faults.push_back(text);
  }
}

} // namespace stdsa

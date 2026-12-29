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

#include "model/links/slope_dispersion.h"

#include "core/bed_diffusion.h"
#include "core/number_text.h"
#include "processes/slope_dispersion.h"

namespace stdsa {

namespace {

class DispersionLink : public Link {
public:
  explicit DispersionLink(const LinkSettings& s)
      : s_(s), groups_(s.in->disp) {
    for (const SlopeDispersionGroup& group : groups_) {
      PiecewiseCurve curve;
      std::string error;     // the points were checked before
      if (!group.time_curve.empty())
        PiecewiseCurve::make(group.time_curve, curve, error);
      time_.push_back(curve);
    }
  }

  const std::string& name() const override { return name_; }
  int place() const override { return place::slope_dispersion; }

  void describe(std::string& text) const override {
    for (std::size_t g = 0; g < groups_.size(); ++g) {
      text += "Slope dispersion, group " + std::to_string(g + 1) +
              ": diffusivity";
      for (const double d : groups_[g].diffusivity)
        text += " " + numberText(d);
      text += " m2/ka\n";
    }
  }

  bool run(const Pass& pass, ModelState& state, Volumes&,
           std::string& error) override {
    const Curve sea = pointsInPass(s_.sea, pass.begin, pass.end);
    for (std::size_t g = 0; g < groups_.size(); ++g)
      groups_[g].time_curve = pointsInPass(time_[g], pass.begin, pass.end);
    const int classes = s_.grains.classes;
    const DiffusivityAt diffusivity = [&](double time, const Grid& top,
                                          double* d) {
      slopeDiffusivity(groups_, sea, time, top, classes, d);
    };
    DiffusionSettings settings;
    settings.cellside = s_.cellside();
    settings.height_tolerance = s_.in->stability.height_tolerance;
    settings.first_increment = next_increment_;
    DiffusionReport report;
    // Nothing crosses the edges of the grid
    if (!diffuse(state.top, state.strata, pass.begin, pass.end, diffusivity,
                 settings, report, error))
      return false;
    next_increment_ = report.next_increment;
    if (state.stability)
      state.stability->solved(Scheme::Dispersion, report.increments,
                              report.rejected, report.largest_beta,
                              report.largest_error);
    return true;
  }

  void save(StateWriter& w) const override { w.put(next_increment_); }
  void load(StateReader& r) override { r.get(next_increment_); }

private:
  const std::string name_ = "dispersion";
  const LinkSettings& s_;
  std::vector<SlopeDispersionGroup> groups_;   // with the times of the pass
  std::vector<PiecewiseCurve> time_;           // of the settings
  double next_increment_ = 0;                  // of the last pass, ka
};

} // namespace

void addDispersionLinks(const LinkSettings& s,
                        std::vector<std::unique_ptr<Link>>& links) {
  bool on = false;
  for (const SlopeDispersionGroup& group : s.in->disp)
    for (const double d : group.diffusivity) on = on || d > 0;
  if (on) links.push_back(std::make_unique<DispersionLink>(s));
}

void checkDispersion(SettingsCheck& c) {
  std::string error;
  if (!c.in.disp.empty() &&
      !checkSlopeDispersion(c.in.disp, c.classes, c.nx, c.ny, error))
    c.fault("[[dispersion]]:", error);
}

} // namespace stdsa

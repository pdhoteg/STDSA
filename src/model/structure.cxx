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
    Structure
\*---------------------------------------------------------------------------*/

#include "structure.h"
#include "../core/grid_ops.h"

#include <cmath>
#include <limits>

using namespace std;

namespace stdsa {

namespace {

void describeTectonics(const TectonicsInput& t, ostream& log) {
  log << "Tectonics: " << t.factor.n_rows << " group(s)" << endl;
  for (int i = 0; i < (int)t.factor.n_rows; i++) {
    log << "  group " << i + 1 << ": factor " << t.factor(i);
    if (!t.time_curve.empty())
      log << ", " << t.time_curve[i].size() << " time curve point(s)";
    log << endl;
  }
  if (!t.map.empty())
    log << "  " << t.map.n_slices << " map(s)" << endl;
}

} // namespace

bool Structure::setup(const ModelInput& in, const ModelState& s,
  bool continued, ostream& log) {
  in_ = &in;
  int nx = (int)s.top.n_rows;
  int ny = (int)s.top.n_cols;

  tect_on_ = !in.tect.factor.empty();
  if (tect_on_)
    describeTectonics(in.tect, log);

  if (!faults_.build(in.fault, in.thrust_seq, in.cellside, nx, ny, log))
    return false;
  if (faults_.size() > 0) {
    log << "Faults: " << faults_.size() << endl;
    faults_.print(log);
  }
  faults_on_ = faults_.active();
  lateral_ = faults_on_ && faults_.lateral();
  fold_ = in.fold_layers;
  stack_ = in.stack_thrusts;
  if ((fold_ || stack_) && !faults_on_) {
    log << "ERROR: [structure]: fold_layers and stack_thrusts need faults "
      "([[fault]] with a slip rate)" << endl;
    return false;
  }
  if (stack_ && !lateral_) {
    log << "ERROR: [structure]: stack_thrusts needs lateral motion "
      "(lateral = true on the thrusts)" << endl;
    return false;
  }
  if (fold_ && !(in.fold_depth_step > 0)) {
    log << "ERROR: [structure]: fold_depth_step must be above 0" << endl;
    return false;
  }
  faults_.setDepthStep(in.fold_depth_step);
  faults_.setStacking(stack_);
  if (fold_)
    log << "Structure: buried layers fold with the fault profiles (depth "
      "step " << in.fold_depth_step << " m)" << endl;
  if (stack_)
    log << "Structure: thrusts carry their hanging wall over the footwall "
      "(FAULT_BURIED)" << endl;

  float order = in.struct_order;
  float nsub = in.struct_substeps;
  if ((order != 0 && order != 1) || nsub < 1 || nsub != std::floor(nsub)) {
    log << "ERROR: [structure]: order must be \"end\" or \"start\" and "
      "substeps a whole number of 1 or more" << endl;
    return false;
  }
  first_ = order == 1;
  substeps_ = (int)nsub;
  if (split())
    log << "Structure: at the " << (first_ ? "start" : "end") <<
      " of each step, " << substeps_ << " sub-step" <<
      (substeps_ > 1 ? "s" : "") << " per step" << endl;

  flexure_on_ = flexureOn(in.flexure);
  thermal_on_ = thermalOn(in.thermal);
  if (flexure_on_ && !flexure_.setup(in.flexure, in.cellside, nx, ny, log))
    return false;
  if (thermal_on_ && !thermal_.setup(in.thermal, flexure_on_,
      in.flexure.mantle_density, in.flexure.water_density, nx, ny, log))
    return false;

  salt_on_ = saltOn(in.salt);
  if (salt_on_) {
    if (!salt_.setup(in.salt, in.cellside, nx, ny, in.carried.salt_thickness,
        in.carried.salt_roof, log))
      return false;
    salt_top0_ = s.tectonics.empty() ? s.top : Grid(s.top - s.tectonics);
    salt_roof_ = salt_.overburden(Grid(size(s.top), arma::fill::zeros));
  }

  // A run that continues needs the tectonics of the result it continues
  // from, to add to
  if (on() && s.tectonics.empty() && continued) {
    log << "ERROR: tectonics, faults, flexure and thermal subsidence need "
      "the TECTONICS map of the result continued from; run that stage with "
      "a [[tectonics]] group (factor = 0 will do)" << endl;
    return false;
  }

  // Maps carried on from the result continued from
  auto carried = [&](const Grid& g, bool on) {
    if (g.n_rows == s.top.n_rows && g.n_cols == s.top.n_cols)
      return g;
    return on ? Grid(size(s.top), arma::fill::zeros) : Grid();
  };
  flex_before_ = carried(in.carried.flexure, flexure_on_);
  thermal_before_ = carried(in.carried.thermal, thermal_on_);
  if (flexure_on_) {
    // Loads are counted from the initial state
    flex_.zeros(size(s.top));
    flex_top0_ = s.tectonics.empty() ? s.top : Grid(s.top - s.tectonics);
    float sea0 = interpolateValue(in.sealevel_curve, s.time);
    flex_water0_ = arma::clamp(sea0 - s.top, 0.0F,
      std::numeric_limits<float>::max());
    // Structural uplift is counted from the start too
    flex_tect0_ = s.tectonics.empty() ?
      Grid(size(s.top), arma::fill::zeros) : s.tectonics;
  }
  if (thermal_on_)
    thermal_subs_.zeros(size(s.top));
  return true;
}

bool Structure::on() const {
  return tect_on_ || faults_on_ || flexure_on_ || thermal_on_ || salt_on_;
}

vector<string> Structure::parts() const {
  vector<string> names;
  if (tect_on_)
    names.push_back("tectonics");
  if (faults_on_)
    names.push_back(lateral_ ? "faults, with lateral motion" : "faults");
  if (salt_on_)
    names.push_back("salt");
  if (thermal_on_)
    names.push_back("thermal subsidence");
  if (flexure_on_)
    names.push_back("flexure");
  return names;
}

bool Structure::fold(ModelState& s, Horizons& horizons, ostream& log) {
  const vector<float>& slip = faults_.lastSlip();
  vector<size_t> active;
  for (size_t i = 0; i < slip.size(); i++)
    if (slip[i] != 0 && faults_.depthDependent(i))
      active.push_back(i);
  if (active.empty())
    return true;
  bool ok = true;
  // Displacement of the ground at depth below node (ix, iy)
  auto at = [&](int ix, int iy, double depth) {
    double u = 0;
    for (size_t i : active) {
      double r = 0;
      if (!faults_.responseAt(i, ix, iy, depth, r))
        ok = false;
      u += slip[i] * r;
    }
    return u;
  };
  int nx = (int)s.top.n_rows, ny = (int)s.top.n_cols;
  for (int iy = 0; iy < ny; iy++)
    for (int ix = 0; ix < nx; ix++) {
      SedColumn& col = s.columns(ix, iy);
      double depth = 0, utop = at(ix, iy, 0.0);
      for (int layer = (int)col.nLayers() - 1; layer >= 1; layer--) {
        double h = col.thickAt(layer);
        if (h <= 0)
          continue;
        double ubase = at(ix, iy, depth + h);
        double hnew = std::max(0.0, h + utop - ubase);
        SedColumn::mult(col[layer], (float)(hnew / h));
        depth += h;
        utop = ubase;
      }
    }
  horizons.fold(s.top, [&](int ix, int iy, double depth) {
    return at(ix, iy, 0.0) - at(ix, iy, depth); });
  if (!ok)
    log << endl << "ERROR: the displacement at depth of a fault could not "
      "be computed" << endl;
  return ok;
}

bool Structure::run(const StepTime& t, ModelState& s, ResultFile& out,
  ostream& log, const MoveColumns& move, Horizons& horizons) {
  const ModelInput& in = *in_;
  if (s.tectonics.empty()) { // First step: written as initial state
    s.tectonics.zeros(s.top.n_rows, s.top.n_cols);
    out.put("TECTONICS", s.tectonics);
    if (faults_on_) // Every layer has a fault throw
      out.put("FAULT_THROW", s.tectonics);
    if (stack_)
      out.put("FAULT_BURIED", s.tectonics);
    if (!flex_before_.empty())
      out.put("FLEX_DEFLECTION", flex_before_);
    if (!thermal_before_.empty())
      out.put("THERMAL_SUBS", thermal_before_);
    if (salt_on_) {
      out.put("SALT_THICKNESS", salt_.thickness());
      out.put("SALT_ROOF", salt_roof_);
    }
  }
  Grid surface; // Surface at the start (thrust sequence by taper)
  if (faults_on_ && faults_.sequenceByTaper())
    surface = s.top;
  s.top -= s.tectonics;
  Grid told = lateral_ ? s.tectonics : Grid();
  if (!updateTectonics(s.tectonics, t.begin, t.end, in.tect)) {
    log << endl << "ERROR: tectonics failed in step " << t.step + 1 << endl;
    return false;
  }
  if (faults_on_) {
    if (!faults_.addDisplacement(s.tectonics, t.begin, t.end, throw_,
        surface, log)) {
      log << endl << "ERROR: faults failed in step " << t.step + 1 << endl;
      return false;
    }
    step_throw_ = step_throw_.empty() ? throw_ : step_throw_ + throw_;
    if (fold_ && !fold(s, horizons, log))
      return false;
    if (lateral_) {
      vector<int> src;
      bool moved = faults_.lateralSources(src);
      if (stack_) {
        // Footwall columns covered by the hanging wall: their sediment is
        // buried under the node (the sheet slides over it: it stays there)
        if (buried_.empty())
          buried_.zeros(size(s.top));
        const vector<int>& under = faults_.buried();
        int nx = (int)s.top.n_rows;
        for (size_t q = 0; q < under.size(); q++) {
          if (under[q] < 0)
            continue;
          const SedColumn& col = s.columns((int)q % nx, (int)q / nx);
          double h = 0;
          for (int layer = 1; layer < (int)col.nLayers(); layer++)
            h += col.thickAt(layer);
          buried_[under[q]] = (float)((double)buried_[under[q]] + h);
        }
      }
      if (!moved)
        src.clear();
      move(src, told); // The buried footwall stays
    }
  }
  if (salt_on_) { // The salt flows: the surface moves with it
    float sea = interpolateValue(in.sealevel_curve, t.end);
    Grid deposit = s.top - salt_top0_;
    Grid dz;
    if (!salt_.step(deposit, Grid(s.top + s.tectonics), sea, t.duration, dz,
        log, s.stability)) {
      log << endl << "ERROR: salt failed in step " << t.step + 1 << endl;
      return false;
    }
    s.tectonics += dz;
    salt_roof_ = salt_.overburden(deposit);
  }
  if (thermal_on_) { // Thermal subsidence lowers the tectonics
    Grid dz;
    thermal_.step(t.begin, t.end, dz);
    s.tectonics -= dz;
    thermal_subs_ += dz;
  }
  if (flexure_on_) {
    // Load change since the start: net deposit (the surface is without the
    // tectonics here) and water depth on the surface moved so far
    float sea = interpolateValue(in.sealevel_curve, t.end);
    Grid depth = arma::clamp(sea - (s.top + s.tectonics), 0.0F,
      std::numeric_limits<float>::max());
    Grid w;
    if (in.flexure.tect_density > 0) {
      // Structural uplift: the tectonics less the flexure and thermal
      // subsidence it holds
      Grid dt = s.tectonics + flex_ - flex_tect0_;
      if (thermal_on_)
        dt += thermal_subs_;
      flexure_.solve(flexure_.load(s.top - flex_top0_, depth - flex_water0_,
        &dt), w);
    }
    else
      flexure_.solve(flexure_.load(s.top - flex_top0_,
        depth - flex_water0_), w);
    s.tectonics -= w - flex_;
    flex_ = w;
  }
  return true;
}

void Structure::writeMaps(ResultFile& out) const {
  if (faults_on_)
    out.put("FAULT_THROW", step_throw_);
  if (stack_)
    out.put("FAULT_BURIED", buried_.empty() ?
      Grid(size(step_throw_), arma::fill::zeros) : buried_);
  if (!flex_before_.empty())
    out.put("FLEX_DEFLECTION", flexure_on_ ? Grid(flex_before_ + flex_) :
      flex_before_);
  if (!thermal_before_.empty())
    out.put("THERMAL_SUBS", thermal_on_ ?
      Grid(thermal_before_ + thermal_subs_) : thermal_before_);
  if (salt_on_) {
    out.put("SALT_THICKNESS", salt_.thickness());
    out.put("SALT_ROOF", salt_roof_);
  }
}

////////////////////////////////////////////////////////////////////////////////
// CHECKPOINT

void Structure::save(StateWriter& w) const {
  w.tag("faults");
  faults_.save(w);
  w.tag("structure maps");
  w.put(throw_);
  w.put(step_throw_);
  w.put(buried_);
  w.put(flex_);
  w.put(thermal_subs_);
  w.tag("salt");
  salt_.save(w);
}

void Structure::load(StateReader& r) {
  r.tag("faults");
  faults_.load(r);
  r.tag("structure maps");
  r.get(throw_);
  r.get(step_throw_);
  r.get(buried_);
  r.get(flex_);
  r.get(thermal_subs_);
  r.tag("salt");
  salt_.load(r);
}

} // namespace stdsa

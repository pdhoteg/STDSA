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
    Structure: the vertical movement of the model ([[tectonics]], [[fault]],
    [thermal], [flexure]), summed in the tectonics map, and the lateral
    motion of the faults

    In each (sub-)step the tectonics maps of the groups are added, then the
    fault displacement (the columns move sideways where faults have a
    strike-slip or heave part), then the thermal subsidence, then the
    flexure of the plate under the load change since the start of the run.
    Salt flow ([salt]) runs after the faults, before the thermal
    subsidence.

    fold_layers: the faults whose profile changes with depth (inclined
    shear, trishear, fault bend, detachment fold) move each buried layer
    by their displacement at its depth, not by that of the surface: the
    layers thicken or thin between their top and base, and the horizons
    (HORIZON_SHIFT) fold with them, older layers more than the growth
    strata above them.

    stack_thrusts: with lateral motion, a thrust (reverse rake) carries
    its hanging wall over the footwall instead of stopping it at the
    trace; the footwall columns it covers, and those that move under it,
    are buried: their sediment thickness (above the basement) is summed
    in FAULT_BURIED (m, since the start of the run), the repeated section
    under each node.
\*---------------------------------------------------------------------------*/

#pragma once

#include <functional>
#include <ostream>
#include <string>
#include <vector>

#include "horizons.h"
#include "model_input.h"
#include "model_state.h"

namespace stdsa {

class Structure {
public:
  /// Lateral motion: node i now holds the column of node src[i] (src
  /// empty: nothing moved); told is the tectonics before the move
  using MoveColumns = std::function<void(const std::vector<int>& src,
    const Grid& told)>;

  /// Check the settings and set up for the initial state s; continued:
  /// the run continues from a result. On error write a message to log and
  /// return false.
  bool setup(const ModelInput& in, const ModelState& s, bool continued,
    std::ostream& log);

  /// The mass of the deposits at the start of the run, from which the loads
  /// of flexure and salt count (with [compaction]); after Horizons::start
  void weigh(const ModelState& s, const Horizons& horizons);

  /// The movements of [[tectonics]]
  const VerticalMotion& vertical() const { return vertical_; }

  /// Whether anything moves the surface vertically
  bool on() const;
  bool faults() const { return faults_on_; }
  bool lateral() const { return lateral_; }
  /// Names of the parts that run (tectonics, faults, ...)
  std::vector<std::string> names() const;

  /// Equal parts into which a span must be divided so that no column is
  /// carried further than one cell in a part (1: no lateral motion)
  int parts(double begin, double end) const;

  /// Start of a step
  void beginStep() { step_throw_.reset(); }

  /// Update s.tectonics over t. The old tectonics is removed from s.top
  /// (the caller adds the new one). Folding of buried layers lowers the
  /// horizons. On error write a message to log and return false.
  bool run(const Pass& t, ModelState& s, ResultFile& out,
    std::ostream& log, const MoveColumns& move, Horizons& horizons);

  /// Whether buried layers fold
  bool foldLayers() const { return fold_; }

  /// Maps written with every step after TECTONICS: FAULT_THROW,
  /// FAULT_BURIED, FLEX_DEFLECTION, THERMAL_SUBS, SALT_THICKNESS, SALT_ROOF
  void writeMaps(ResultFile& out) const;

  /// State kept from step to step, for a checkpoint (checkpoint.h)
  void save(StateWriter& w) const;
  void load(StateReader& r);

private:
  const ModelInput* in_ = nullptr;
  bool tect_on_ = false; // [[tectonics]] given
  VerticalMotion vertical_; // Its movements
  bool faults_on_ = false;
  bool lateral_ = false; // Faults move the columns sideways
  bool flexure_on_ = false;
  bool thermal_on_ = false;
  bool salt_on_ = false;
  bool fold_ = false; // fold_layers
  bool stack_ = false; // stack_thrusts

  FaultSet faults_;
  Grid throw_; // Vertical displacement of the faults in a (sub-)step
  Grid step_throw_; // ... summed over the step
  Grid buried_; // Sediment buried under thrusts since the start (m)

  /// Fold the buried layers by the slip of the last interval
  bool fold(ModelState& s, Horizons& horizons, std::ostream& log);

  Flexure flexure_;
  ThermalSubsidence thermal_;
  Grid flex_; // Deflection since the start of the run (m, down)
  Grid flex_top0_; // Initial surface without the tectonics
  Grid flex_water0_; // Initial water depth
  Grid flex_tect0_; // Initial tectonics (structural uplift load)
  Grid flex_before_; // FLEX_DEFLECTION before this run (empty: not written)
  Grid thermal_subs_; // Thermal subsidence since the start of the run
  Grid thermal_before_; // THERMAL_SUBS before this run (empty: not written)

  // With [compaction] the deposits load by their mass (kg/m2)
  bool weighed_ = false;
  Grid thick0_; // Their thickness at the start (m)
  Grid flex_mass0_, salt_mass0_; // Their mass at the start, with the water
                                 // density of [flexure] and of [salt]

  SaltFlow salt_;
  Grid salt_top0_; // Initial surface without the tectonics
  Grid salt_roof_; // Overburden on the salt after the last run (m)
};

} // namespace stdsa

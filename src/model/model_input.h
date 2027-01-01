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
    Settings of a run, as read from its TOML file (io/run_file.h), and the
    initial state built from them (run_start.h)

    Process settings with several groups ([[dispersion]], [[fault]], ...)
    hold one entry per group in every field: a key a group leaves out is 0,
    an empty curve or table, or an empty map.
\*---------------------------------------------------------------------------*/

#pragma once

#include <string>
#include <vector>

#include "../core/piecewise_curve.h"
#include "../core/types.h"
#include "../io/grid_file.h"
#include "../processes/river_settings.h"
#include "../processes/backstrip.h"
#include "../processes/bedrock.h"
#include "../processes/compaction.h"
#include "../processes/slope_dispersion.h"
#include "../processes/faults.h"
#include "../processes/growth_laws.h"
#include "../processes/hillslope.h"
#include "../processes/isostasy.h"
#include "../processes/sheet_flow.h"
#include "../processes/slope_failure.h"
#include "../processes/karst.h"
#include "../processes/cementation.h"
#include "../processes/pelagic.h"
#include "../processes/organic.h"
#include "../processes/salt.h"
#include "../processes/tides.h"
#include "../processes/stream_power.h"
#include "../processes/vertical_motion.h"
#include "../processes/turbidity_settings.h"
#include "../processes/wave_input.h"
#include "checkpoint.h"
#include "stability.h"
#include "facies.h"
#include "provenance.h"
#include "sequence.h"
#include "synthetic.h"

namespace stdsa {

/// Bathymetry imported from a file of points (X Y Z, .evg) or an IRAP grid
struct BathymetryImport {
  std::string file; // Empty: not imported
  double z_factor = 1; // Multiplies the depths (-1 for positive depths)
  int nx = 0; // Nodes west-east (0: from the extent of the data)
  int ny = 0; // Nodes south-north
  bool fit_origin = true; // Origin from the data ([grid] gives none)
};

/// Maps of the last step of a result a run continues from, carried on
/// into the new result (empty: none)
struct CarriedMaps {
  Grid wave_energy; // WAVE_ERG_MAP
  Grid wave_energy_x; // WAVE_ERGVX_MAP
  Grid wave_energy_y; // WAVE_ERGVY_MAP
  Grid current_x; // WAVE_CUR_VX_MAP
  Grid current_y; // WAVE_CUR_VY_MAP
  Grid wave_height; // WAVE_HEIGHT_MAP
  Grid wave_orbital; // WAVE_ORBITAL_MAP
  Grid sheet_discharge; // SFLOW_DISCHARGE_MAP
  Grid sheet_depth; // SFLOW_DEPTH_MAP
  Grid turbidity; // TURBIDITY_MAP
  Grid fault_throw; // FAULT_THROW
  Grid flexure; // FLEX_DEFLECTION
  Grid thermal; // THERMAL_SUBS
  Grid salt_thickness; // SALT_THICKNESS
  Grid salt_roof; // SALT_ROOF
};

/// [[growth]]: the settings of each group and the sediment it makes
struct GrowthInput {
  std::vector<GrowthSettings> groups;
  std::vector<double> sed_id; // 1 = SED1, ...
};

/// [[start_layer]]: loose sediment under the start surface
struct StartLayerInput {
  Grid thickness; // m; 1 x 1: one value
  std::vector<Grid> fractions; // Per sediment; 1 x 1: one value
};

/// All settings of a run
struct ModelInput {
  // Run
  std::string title;
  std::string outfile; // Result file (.grid or .gridb); empty: stdout
  ValueSize output_size = ValueSize::bits32; // Of the values in the result
  std::string postprocess; // Shell command run after the run
  std::vector<std::string> exports; // .pvd, .vts or .nc files
  double export_every = 1; // Time steps between the .pvd files
  std::string run_dir; // Folder of relative paths (empty: current folder)
  std::string continue_from; // Result the run continues from

  // Grid
  double cellside = 100;
  double xorigin = 0;
  double yorigin = 0;
  double rotation = 0; // Degrees clockwise

  // Initial state
  Grid top; // Surface: the bathymetry, then the last surface read
  Grid tectonics; // Uplift of the initial state (m)
  BathymetryImport bathymetry_import;
  // Maps and fault traces imported from points and lines (for the log)
  std::vector<std::string> import_notes;
  Vec sed_diameters; // mm, one per sediment
  Vec sed_roughness; // m, per sediment, bed roughness under waves (0 or
                     // none: 2.5 diameters)
  Vec sed_settling; // m/s, per sediment, settling speed (0 or none: from
                    // the diameter)
  Vec mobility; // Of each sediment in flow over land (flow_mobility.h)
  double active_layer = 0.1; // Mixed top of the bed that the flow reaches (m)
  std::vector<Grid> base_fractions; // Per sediment; 1 x 1: one value
  std::vector<StartLayerInput> start_layers; // From the surface down

  // Time
  double time = 0; // Start (ka)
  double sealevel = 0; // m
  bool sealevel_given = false;
  double step_duration = 1; // ka
  double step_count = 1;
  PiecewiseCurve sea_level_curve; // Sea level vs time
  Curve sealevel_curve; // Its points, for the processes that take these

  double rounds = 1; // Rounds in a step: how often the processes meet

  // Structure
  bool fold_layers = false; // Buried layers move with the fault profiles
  double fold_depth_step = 100; // Depth spacing of that motion (m)
  bool stack_thrusts = false; // Thrusts carry the hanging wall over the
                              // footwall (FAULT_BURIED)

  // Extra maps written with every step ([maps])
  bool map_erosion = false; // EROSION, EXHUMATION

  // Processes
  GrowthInput growth;
  std::vector<SlopeDispersionGroup> disp; // [[dispersion]] groups
  std::vector<RiverGroup> rivers; // [[channel]] groups
  std::vector<TurbidityGroup> turbidity; // [[turbidity_current]] groups
  WaveInput wave;
  WaveCurrentInput wave_currents;
  LongshoreDriftInput longshore_drift;
  OverwashInput overwash;
  WaveMudInput wave_mud;
  std::vector<Movement> tect; // [[tectonics]] groups
  FaultInput fault;
  ThrustSequenceInput thrust_seq;
  SheetFlowInput sflow;
  StreamPowerInput stream;
  HillslopeInput hillslope;
  SlopeFailureInput slope_failure;
  KarstInput karst;
  CementationInput cementation;
  PelagicInput pelagic;
  OrganicInput organic;
  CompactionInput compaction;
  BackstripInput backstrip;
  SyntheticInput synthetic; // [synthetic], [[seismic]], [[well]]
  ProvenanceInput provenance; // [provenance]
  FaciesInput facies; // [[facies]]
  CheckpointInput checkpoint; // [checkpoint]
  StabilityInput stability; // [stability]
  std::string budget_file; // [budget] file: grain-class budget per step
  SequenceInput sequence; // [sequence]: shoreline trajectory, systems tracts
                           // and process (CSV; empty: none)
  BedrockUnitInput bedrock;
  FlexureInput flexure;
  ThermalInput thermal;
  SaltInput salt;
  TideInput tide;

  // Filled while the initial state is built
  CarriedMaps carried;
  std::vector<Grid> surfaces_written; // Surfaces of the initial layers
};

} // namespace stdsa

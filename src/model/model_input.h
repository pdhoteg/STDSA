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
    initial state built from them (initial_state.h)

    Process settings with several groups ([[dispersion]], [[fault]], ...)
    hold one entry per group in every field: a key a group leaves out is 0,
    an empty curve or table, or an empty map.
\*---------------------------------------------------------------------------*/

#pragma once

#include <string>
#include <vector>

#include "../core/types.h"
#include "../processes/channels.h"
#include "../processes/backstrip.h"
#include "../processes/bedrock.h"
#include "../processes/compaction.h"
#include "../processes/dispersion.h"
#include "../processes/faults.h"
#include "../processes/growth.h"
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
#include "../processes/tectonics.h"
#include "../processes/wave_currents.h"
#include "../processes/waves.h"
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
  float z_factor = 1; // Multiplies the depths (-1 for positive depths)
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
  Grid sheet_discharge; // SFLOW_DISCHARGE_MAP
  Grid sheet_depth; // SFLOW_DEPTH_MAP
  Grid turbidity; // TURBIDITY_MAP
  Grid fault_throw; // FAULT_THROW
  Grid flexure; // FLEX_DEFLECTION
  Grid thermal; // THERMAL_SUBS
  Grid salt_thickness; // SALT_THICKNESS
  Grid salt_roof; // SALT_ROOF
};

/// All settings of a run
struct ModelInput {
  // Run
  std::string title;
  std::string outfile; // Result file (.grid or .gridb); empty: stdout
  std::string postprocess; // Shell command run after the run
  std::vector<std::string> exports; // .pvd, .vts or .nc files
  float export_every = 1; // Time steps between the .pvd files
  std::string run_dir; // Folder of relative paths (empty: current folder)
  std::string continue_from; // Result the run continues from

  // Grid
  float cellside = 100;
  float xorigin = 0;
  float yorigin = 0;
  float rotation = 0; // Degrees clockwise

  // Initial state
  Grid top; // Surface: the bathymetry, then the last surface read
  Grid tectonics; // Uplift of the initial state (m)
  BathymetryImport bathymetry_import;
  // Maps and fault traces imported from points and lines (for the log)
  std::vector<std::string> import_notes;
  Vec sed_diameters; // mm, one per sediment
  std::vector<Grid> base_fractions; // Per sediment; 1 x 1: one value

  // Time
  float time = 0; // Start (ka)
  float sealevel = 0; // m
  bool sealevel_given = false;
  float step_duration = 1; // ka
  float step_count = 1;
  Curve sealevel_curve; // Sea level vs time

  // Structure: 0 tectonics and faults at the end of each step, 1 at the
  // start, before transport; and the sub-steps a step is split into
  float struct_order = 0;
  float struct_substeps = 1;
  bool fold_layers = false; // Buried layers move with the fault profiles
  float fold_depth_step = 100; // Depth spacing of that motion (m)
  bool stack_thrusts = false; // Thrusts carry the hanging wall over the
                              // footwall (FAULT_BURIED)

  // Extra maps written with every step ([maps])
  bool map_erosion = false; // EROSION, EXHUMATION

  // Processes
  GrowthInput growth;
  DispersionInput disp;
  ChannelInput channel;
  WaveInput wave;
  WaveCurrentInput wave_currents;
  TectonicsInput tect;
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

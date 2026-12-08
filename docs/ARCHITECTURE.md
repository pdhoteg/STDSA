# STDSA code architecture

STDSA (Syn-Tectonic Deformation and Sedimentation Architecture) is a C++17
program for sedimentary and stratigraphic forward modelling. This page
describes how the code is organised. The input and result files are
described in [FILE_FORMATS.md](FILE_FORMATS.md).

## 1. Layout

```
CMakeLists.txt              builds everything, registers the checks
tests/check_example.cmake   runs one example and compares its result
                            with the stored one (an ensemble example:
                            its members.csv, sensitivity.csv or
                            best.csv; also stored .sgy and .las files;
                            with [checkpoint], again after a restart
                            from each checkpoint) (ctest)
examples/                   the example runs (run files, maps, curves,
                            results) and their scripts
src/
  app/main.cxx              STDSA program: one Simulation per run file
                            (options --set, --measures, --restart), or an
                            ensemble (--ensemble)
  model/
    model_input.h           ModelInput: the settings of a run, one struct
                            per process, and the initial state
    initial_state.h/.cxx    buildInitialState(): sediment columns from the
                            bathymetry or from a continue_from result;
                            the start of the result file
    process.h               ModelState, StepTime, ResultFile and the
                            Process interface
    transport.h/.cxx        the transport processes (Process classes) and
                            makeTransport(), which checks their settings
                            and lists those a run uses, in order
    structure.h/.cxx        Structure: tectonics, faults, salt, thermal
                            subsidence and flexure
    horizons.h/.cxx         Horizons: the written surfaces, followed under
                            compaction, lateral fault motion and folding
    simulation.h/.cxx       Simulation: set-up, time loop, surface and
                            grain-class budgets ([budget]),
                            measures, export, postprocessing
    measures.h/.cxx         [[measure]] tables and their values at the end
                            of a run (computeMeasures, measures.csv;
                            misfit to an observed isopach or horizon)
    ensemble.h/.cxx         runEnsemble(): members of a base run file
                            (latin hypercube, grid, Morris, list), run as
                            STDSA processes, members.csv and the
                            sensitivity (Spearman, Morris mu*/sigma);
                            calibration (Nelder-Mead, best.csv)
    synthetic.h/.cxx        synthetic seismic and wells of the final
                            columns: rock physics, Ricker traces
                            (writeSynthetics)
    pspi.h/.cxx             zero-offset modelling (exploding reflector)
                            and PSPI depth migration of a section or
                            volume (pspiModelAndMigrate)
    provenance.h/.cxx       [provenance]: names of the sources, copies of
                            the grain classes per source (expandProvenance),
                            PROV_<NAME> maps and source volumes
    facies.h/.cxx           [[facies]]: class of every layer by user rules,
                            FACIES maps, net-to-gross and net bodies
    checkpoint.h/.cxx       [checkpoint]: StateWriter / StateReader, the
                            checkpoint file (header, hashes) for restarts
    stability.h/.cxx        [stability]: record of the explicit schemes
                            (increments, diffusion numbers, caps), its
                            table and warnings, and the settings that
                            change the increments
    sequence.h/.cxx         [sequence]: shoreline of the whole grid in
                            every step, systems tracts, key surfaces,
                            ACCOMMODATION / A_TO_S / SYSTEMS_TRACT maps,
                            sequence.csv and the table in the log
  processes/
    waves.h/.cxx            wave energy (rays, refraction, dissipation), vectors
    wave_currents.h/.cxx    wave-induced longshore currents and the sediment
                            they carry
    dispersion.h/.cxx       slope and wave dispersion (diffusion) of sediment
    channels.h/.cxx         channel flow, erosion, deposition, rework;
                            ChannelState (paths and load kept between steps)
    channel_paths.h/.cxx    channel path geometry (down-slope paths, shifts)
    sheet_flow.h/.cxx       sheet flow: routing of water from source maps,
                            erosion, deposition and the plume at the sea
                            (moveByOverlandFlow, shared with stream power)
    tides.h/.cxx            tides: currents from the tidal prism, erosion
                            and settling (TideInput, moveByTides)
    stream_power.h/.cxx     stream-power erosion of the land by runoff,
                            orographic rain (StreamPowerInput,
                            erodeByStreamPower)
    bedrock.h/.cxx          bedrock units: the unit at the top of the
                            rock, its erodibility factor and what it sheds
                            (BedrockUnitInput, BedrockUnits)
    hillslope.h/.cxx        hillslope diffusion of the land (HillslopeInput,
                            diffuseHillslopes)
    pelagic.h/.cxx          pelagic and hemipelagic rain, carbonate
                            dissolution below the CCD (PelagicInput,
                            rainPelagic)
    slope_failure.h/.cxx    slope failure: slumps, debris flows and
                            turbidity currents (SlopeFailureInput,
                            failSlopes)
    karst.h/.cxx            subaerial exposure and karst dissolution
                            (KarstInput, dissolveExposed)
    cementation.h/.cxx      early cementation: marine and meteoric
                            cement turns a class into its cemented one
                            (CementationInput, cementColumns,
                            cementedFractions)
    organic.h/.cxx          organic matter: bottom-water oxygen and the
                            TOC of the deposit (OrganicInput,
                            bottomOxygen, buriedCarbon)
    basins.h/.cxx           sub-basins (filling of closed depressions)
    growth.h/.cxx           in-situ growth (carbonates, aggradation),
                            turbidity for growth by water clarity,
                            carbonate factory presets (growthFactory)
    compaction.h/.cxx       compaction of the columns by burial (Athy's
                            law), lowering of the earlier surfaces
    backstrip.h/.cxx        backstripping after the run: decompaction
                            and Airy tectonic subsidence (BackstripInput,
                            thicknessAtDepth, backstripColumns)
    tectonics.h/.cxx        vertical tectonics
    faults.h/.cxx           kinematic faults (FaultInput, FaultSet),
                            cross-fault profiles (inclined shear,
                            trishear, Okada elastic dislocation, fault
                            bend, detachment fold),
                            hard linkage (joinTraces), lateral motion of
                            the columns (lateralSources), displacement at
                            depth (responseAt), thrust sequences, thrust
                            stacking
    isostasy.h/.cxx         regional subsidence: Flexure (thin elastic
                            plate, banded Cholesky) and ThermalSubsidence
                            (uniform stretching)
    salt.h/.cxx             salt flow under the model: withdrawal
                            minibasins and diapirs (SaltInput, SaltFlow)
  core/
    types.h                 Vec, Grid, IntGrid, ByteGrid, Volume, GridData,
                            Curve, CurveList, TableList, Point, Node
    detmath.h               portable math (same results on every platform)
    geometry.h/.cxx         points: distances, angles, rotation, segments
    grid_ops.h/.cxx         grid, curve and stencil utilities
    sediment_column.h/.cxx  SedColumn: layers of sediment thicknesses at a node
    column_grid.h/.cxx      ColumnGrid: one SedColumn per node (stratigraphy)
    triangulation.h/.cxx    Delaunay triangulation, linear interpolation
  io/
    toml.h/.cxx             small TOML reader
    run_file.h/.cxx         readRunFile(): a TOML run file straight into
                            ModelInput, every table and key checked,
                            after the --set changes (applySetting);
                            readMapFile(): one .grid or .gridb map
    grid_reader.h/.cxx      GridReader: line parser of .grid results (and
                            of .gridb results through gridb.h)
    grid_data.h/.cxx        rank and conversion of raw values of a result
    grid_writer.h/.cxx      write(...) for every data type (.grid or .gridb),
                            also the top-layer fractions of a ColumnGrid
    gridb.h/.cxx            binary .gridb files: records, to and from text
    surface_names.h/.cxx    BATHYMETRY / SURFACE_<time> names
    surface_import.h/.cxx   import in world coordinates: X Y Z / IRAP
                            points resampled on the grid (bathymetry and
                            any map), lines of interpretation files
                            (readPolylines: fault traces)
    seismic_files.h/.cxx    SEG-Y and LAS writers (writeSegy, writeLas)
    result_export.h/.cxx    export of a result: ParaView (.pvd, .vts),
                            NetCDF (.nc); horizons and layers of the
                            final state for the other formats
    reservoir_export.cxx    Eclipse corner-point grid (.grdecl), ZMAP+
                            (.zmap) and CPS-3 (.cps) horizon grids,
                            layer table (.csv), horizon points (.xyz)
```

Dependencies go one way: `app → model → processes → core`, and
`model → io → core`. `core` includes nothing of the other folders,
`processes` only `core` (a process function gets its settings as its own
struct, never `ModelInput`), and `io` only `core` (`run_file.cxx` also
fills `ModelInput`). All code is in `namespace stdsa`.

Run state: everything a run keeps from step to step belongs to its
`Simulation`: the `ModelState`, the process objects (channel paths, fault
set, flexure plate) and the horizons; there are no function-local statics
with state. So several run files in one call (`STDSA a.toml b.toml`) give
the same results as separate calls. The one run-wide table is the
sediment types of `SedColumn` (count and transportabilities, static),
which `buildInitialState` resets at the start of every run.

## 2. Main classes

- **`ModelInput`** (`model/model_input.h`): the settings of a run as
  `readRunFile` reads them. Each process table is one struct, declared in
  the process header; tables with several groups (`[[dispersion]]`,
  `[[fault]]`, ...) hold one entry per group in every field, a key a group
  leaves out being 0, an empty curve or an empty map. Group maps are one
  `Volume` slice per group.

  | Member | Struct | Table |
  |---|---|---|
  | `wave` | `WaveInput` (`waves.h`) | `[[wave]]` |
  | `wave_currents` | `WaveCurrentInput` (`wave_currents.h`) | `[wave_currents]` |
  | `disp` | `DispersionInput` (`dispersion.h`) | `[[dispersion]]` |
  | `channel` | `ChannelInput` (`channels.h`) | `[[channel]]` |
  | `sflow` | `SheetFlowInput` (`sheet_flow.h`) | `[[sheet_flow]]` |
  | `tide` | `TideInput` (`tides.h`) | `[tide]` |
  | `stream` | `StreamPowerInput` (`stream_power.h`) | `[stream_power]` |
  | `bedrock` | `BedrockUnitInput` (`bedrock.h`) | `[[bedrock_unit]]` |
  | `hillslope` | `HillslopeInput` (`hillslope.h`) | `[hillslope]` |
  | `pelagic` | `PelagicInput` (`pelagic.h`) | `[pelagic]` |
  | `slope_failure` | `SlopeFailureInput` (`slope_failure.h`) | `[slope_failure]` |
  | `karst` | `KarstInput` (`karst.h`) | `[karst]` |
  | `cementation` | `CementationInput` (`cementation.h`) | `[cementation]` |
  | `organic` | `OrganicInput` (`organic.h`) | `[organic]` |
  | `growth` | `GrowthInput` (`growth.h`) | `[[growth]]` |
  | `compaction` | `CompactionInput` (`compaction.h`) | `[compaction]` |
  | `backstrip` | `BackstripInput` (`backstrip.h`) | `[backstrip]` |
  | `synthetic` | `SyntheticInput` (`synthetic.h`) | `[synthetic]`, `[[seismic]]`, `[[well]]`, `[depth_migration]` |
  | `provenance` | `ProvenanceInput` (`provenance.h`) | `[provenance]` |
  | `facies` | `FaciesInput` (`facies.h`) | `[[facies]]` |
  | `checkpoint` | `CheckpointInput` (`checkpoint.h`) | `[checkpoint]` |
  | `stability` | `StabilityInput` (`stability.h`) | `[stability]` |
  | `budget_file` | `std::string` | `[budget]` `file` |
  | `sequence` | `SequenceInput` (`sequence.h`) | `[sequence]` |
  | `tect` | `TectonicsInput` (`tectonics.h`) | `[[tectonics]]` |
  | `fault` | `FaultInput` (`faults.h`) | `[[fault]]` |
  | `thrust_seq` | `ThrustSequenceInput` (`faults.h`) | `[thrust_sequence]` |
  | `struct_order`, `struct_substeps`, `fold_layers`, `fold_depth_step`, `stack_thrusts` | (plain members) | `[structure]` |
  | `map_erosion` | (plain member) | `[maps]` |
  | `flexure` | `FlexureInput` (`isostasy.h`) | `[flexure]` |
  | `thermal` | `ThermalInput` (`isostasy.h`) | `[thermal]` |
  | `salt` | `SaltInput` (`salt.h`) | `[salt]` |

  `readRunFile` checks every table and key (unknown keys, kinds of values,
  missing keys, map sizes and geometry) and resolves relative paths; maps
  are read as `(float)strtod` of their text, so a `.grid` map and the
  same values typed in the run file give the same model.
- **`buildInitialState`** (`model/initial_state.h`): a new run starts
  from its bathymetry (a map, a plane or imported points) on a basement
  of the base fractions. A run with `continue_from` reads the result it
  continues from: every step of it becomes a layer, lowered by its
  `HORIZON_SHIFT` and with its composition taken from where the faults
  moved it (`HORIZON_DX`, `HORIZON_DY`); the maps of its last step
  (tectonics, fault throw, flexure, wave and flow maps) are carried on.
  The header and the initial layers are written to the new result.
- **`Process`** (`model/process.h`): one process of the time steps. A
  process has a name (used in messages and in the surface budget),
  `describe()` (its settings, at the start), `prepare()` (before any
  process of a (sub-)step runs), `run(StepTime, ModelState, ResultFile,
  log)` and `reportTotals()` (after the budget). `ModelState` is what the
  processes change: the sediment columns, the surface, the tectonics and
  the maps written with every step (wave energy, currents, turbidity,
  sheet flow, tides, pelagic rain, slope failure, exposure and karst,
  cement, organic matter), and a pointer to the `Stability` record of
  the run (below). `StepTime` is the span of a step or sub-step. A map that
  a process makes in the first step is written with the initial state
  (unless carried from the result continued from). `makeTransport`
  (`model/transport.h`) checks the settings and lists the processes a run
  uses, in the order they run:
  1. channel refill: the channels reworked in the step before are filled
     with the load they held
  2. waves (energy, then dispersion by waves)
  3. wave currents
  4. slope dispersion
  5. channels (flow, erosion, deposition, rework)
  6. sheet flow
  7. tides
  8. hillslope diffusion
  9. stream power
  10. growth
  11. pelagic rain
  12. slope failure
  13. karst
  14. cementation
  15. organic matter (TOC)

  The process classes are thin: each calls the functions of its
  `processes/` file with the state, the cell side, the step times, the
  sea-level curve and its settings struct, for example
  `disperseSediment(s.top, s.columns, cellside, t.begin, t.end,
  sealevel_curve, in.disp)`; the per-group functions inside a process
  take single values. A new process is a new class in `transport.cxx` and
  one line in `makeTransport`.
- **`Simulation`** (`model/simulation.h`): one run. `run()` reads the
  run file and builds the initial state (`readInput`), sets up the
  processes (`setup`), then calls `step()` for each step:
  1. a new top layer on every column
  2. the transport processes in their order (`transport`)
  3. compaction
  4. the structure (`Structure::run`)
  5. the output (`writeStep`)

  With `[structure]` order "start" or sub-steps, each sub-step runs the
  transport and `moveStructure` (the structure before the transport for
  order "start", after it for "end"); compaction and output follow once.
  `moveStructure` adds the new uplift to the surface at once, and
  `writeStep` then writes the surface less the tectonics, so the result
  has the same frame as in the default order, where `Structure::run`
  takes the old uplift off the surface and `writeStep` adds the new one
  after writing.

  After each process `afterProcess` checks the surface for NaN or infinite
  values (the run stops with the process, step and node) and adds the
  volume by which the process raised and lowered the surface to its row
  of the surface budget; for the structure this is the change of the
  uplift. `run()` prints the budget at the end of the run.

  With `[budget]` (`ModelInput::budget_file`) `afterProcess` also sums
  the volume of each grain class in the layers above the basement
  (`classInventory`, the copies of a class from different sources
  together) and adds the change since the last process to the row of
  the process, for the step and for the run. `step` writes the rows of
  the step to the CSV (`writeBudgetStep`) before `writeStep`;
  `reportClassBudget` prints the run totals, their sum and the change of
  the grid from the start. `run` opens the CSV after a restart keeping
  the rows up to the checkpoint (`openBudgetFile`); the checkpoint keeps
  the totals and the starting volumes when the table is given. An
  ensemble gives each member its own `budget.csv`.

  With `[sequence]` (`ModelInput::sequence`) `step` gives the
  `Sequence` the surface with the uplift so far, the uplift, the layer
  count of every column and the sea level at the start of the step
  (`beginStep`, before the new layer is added), and `writeStep` the same
  at the end, after the new uplift is added to the surface (`endStep`):
  it finds the sea (water joined to the grid edge, flood fill), the land
  area and the length of the shoreline (marching squares), the move and
  the relative sea-level change, the tract and key surface, and fills
  the three maps written after `FACIES`. `run` opens `sequence.csv`
  after a restart keeping the rows up to the checkpoint; the checkpoint
  keeps the tract so far and the table. `report` prints the table after
  the budgets. An ensemble gives each member its own `sequence.csv`.

  `setSettings` passes the `--set` changes to `readRunFile`, which applies
  them to the parsed TOML tree (`applySetting`) before the tree is read,
  so a changed value is checked like any other. With `setMeasureFile`
  (`--measures`) the `[[measure]]` tables are read at the start and
  `computeMeasures` takes their values from the final columns and surface
  after the budget (`measures.csv` next to the result). The maps of the
  misfit measures are read with the `[[measure]]` tables.
- **`runEnsemble`** (`model/ensemble.h`): reads the ensemble file, makes
  the members (a value per parameter each; the random numbers are
  splitmix64 from the seed, the same on every platform, and the values are
  rounded to the six digits written), checks the base run file with the
  first member's values, then runs the members on `threads` threads, each
  as an STDSA process (`posix_spawnp`; `std::system` on Windows) with
  `--set` and `--measures`, its output going to the member's `run.log`.
  It reads back each `measures.csv`, writes `members.csv` and the
  sensitivity (`sensitivity.csv`: Spearman rank correlation, or for Morris
  the mean absolute, mean and standard deviation of the elementary
  effects). The members are separate processes because the sediment
  classes are static members of `SedColumn`, one set per process; the
  results do not depend on the number of threads. A `Runner` runs one
  batch of members at a time (numbered on from the batch before).
  `calibrate` (method `calibrate`) drives it with a Nelder–Mead simplex
  in the unit cube of the parameters: each iteration is one batch of the
  four trial points (reflection, expansion, outside and inside
  contraction), so the path does not depend on the number of threads;
  points already run are taken from the members run before. It writes
  `members.csv` with the stage and misfit of each member, and `best.csv`.
- **`Structure`** (`model/structure.h`): moves the tectonics, then the
  faults, then the salt (`SaltFlow::step`: the change of the salt
  thickness is added to the tectonics), then the thermal subsidence
  (`ThermalSubsidence::step`) and
  last the flexure: the load change since the start of the run
  (`Flexure::load`: the surface less the initial one, the water depth
  less the initial one) is solved for the deflection (`Flexure::solve`),
  whose change in the step is taken off the tectonics. `Flexure::setup`
  builds the plate grid (model grid plus a margin) and factorises its
  banded matrix once; the model loads are spread on it and the
  deflection read back bilinearly. Lateral fault motion is handed to
  `Simulation::moveColumns`, which gathers the columns
  (`ColumnGrid::gather`) and the surface (keeping each column's elevation
  in the frame of the old tectonics) and moves the horizons.

  `FaultSet::addDisplacement` first picks the fault of a thrust sequence
  that slips (`updateSequence`; by accumulated slip, or by the taper of
  the crests on the surface at the start of the (sub-)step) and keeps the
  slip of each fault (`lastSlip`). With `fold_layers`, `Structure::fold`
  then rescales every layer of each column by the difference of the
  displacement at its top and base (`FaultSet::responseAt`: the response
  of a copy of the fault made shallower by the depth, cached every
  `fold_depth_step` m and interpolated) and moves the horizons by
  `Horizons::fold`. With `stack_thrusts`, `lateralSources` lets the
  columns of a slipping thrust cross onto its footwall, keeps the motion
  of the sheet for them (`carried_x_`, `carried_y_`), gives them the node
  when they meet a footwall column and lists the footwall columns covered
  (`buried()`); `Structure` sums their sediment in `FAULT_BURIED`.
  With `[maps] erosion = true`, `Simulation` keeps the change of the
  surface by the transport in the step (`step_change_`) and its eroded
  part summed over the run (`exhumation_`), both moved with the columns,
  and writes `EROSION` and `EXHUMATION`.
- **`Horizons`** (`model/horizons.h`): with compaction, lateral motion or
  folding of buried layers
  the run keeps every surface it wrote, how far it has sunk since, where
  erosion cut it and how far each layer has moved. `compactColumns`
  lowers a surface by what the sediment below it lost, and stops moving
  it where erosion cut it (the lowest surface of the step lies below it).
  After the last step `Horizons::write` writes `HORIZON_SHIFT` (with
  lateral motion: the written surface less the one followed) and
  `HORIZON_DX`, `HORIZON_DY`; `buildInitialState` and the export
  (`erodedSurfaces`, `stateGrid`) use them.

  With `[backstrip]` `writeStep` keeps the water depth (sea level less
  the surface with its tectonics) and the number of layers of each column
  at the end of every step (both moved with the columns), and after the
  last step `backstripColumns` takes each column apart: the deposit of
  steps up to k is the layers below the fewest the column had from step
  k on (erosion takes whole layers off the top); each is moved back up
  to the surface keeping its solid (`thicknessAtDepth`, the compaction
  law solved both ways) and the column is replaced by water in Airy
  isostasy. It writes `BACKSTRIP_THICKNESS` and `BACKSTRIP_SUBSIDENCE`.

  With `[cementation]` the layer counts are kept the same way, and after
  the last step `cementedFractions` writes `CEMENT_FRACTION`: for each
  step, the part of its deposit that is now of a cemented class (the
  result layers keep the composition they had when written). A growth
  group with a `factory` takes the level and clarity curves of that
  preset (`growthFactory`) where it gives none of its own; a dispersion,
  growth or tectonics group without a map acts everywhere
  (`groupMaps`), also next to groups that have one.

  With `[synthetic]` the layer counts and the time of each step are kept
  the same way, and after the measures `Simulation::writeSyntheticFiles`
  hands the final columns, surface and sea level to `writeSynthetics`
  (`model/synthetic.h`). Its `Model` gives each layer of a column (top
  down) its mean porosity over the layer, matrix velocity and grain
  density, then density and velocity (Raymer–Hunt–Gardner, Wood), the
  two-way time of its top from the datum, and the reflection spikes of
  the column (sea or first layer above, basement below). A trace is the
  sum of Ricker wavelets at the spikes, evaluated at the samples within
  ±√40/(πf) of each spike; the trace length comes from the deepest
  basement of the whole grid, so all lines share it. `[[seismic]]`
  regions become SEG-Y files (`writeSegy`), `[[well]]` nodes LAS files
  (`writeLas`), the age of a layer from the layer counts as in
  backstripping, the `SYN` curve the trace evaluated at the time of each
  depth. The result file does not change.

  A `[[seismic]]` table with `depth_migration = true` then goes to
  `migrateSection` (`synthetic.cxx`): a `TimeDepth` profile per trace
  (replacement velocity, water, layers, basement from the datum down)
  gives each depth step its mean slowness and each reflection spike its
  depth step and the two-way time from the top of the step down to it;
  `pspiModelAndMigrate` (`model/pspi.h`) continues each frequency up from
  the deepest reflector to the datum (the zero-offset section, back to
  time by a cosine/sine table) and down again with the slownesses divided
  by `velocity_scale`, summing the field at each depth (the image). A
  PSPI step is a lens shift, a radix-2 FFT over x (and y), one phase
  shift and inverse FFT per reference slowness, and a linear
  interpolation in slowness per trace; padded traces are damped at each
  step. The frequencies run in blocks (one per OpenMP thread, at most
  about 256 MB of buffers) whose shares are added in the order of the
  frequencies, so the files are the same with any number of threads.

  With `[provenance]` each grain class is carried as one copy per source
  (SedColumn groups). In `buildInitialState`, before the columns are
  made, `setupProvenance` names the sources (basement, channel sources,
  growth groups, pelagic rain, bedrock units; same name, one source) and
  `SedColumn::setGroupSize(g)` is called before `setNumSediments(nclass
  g)`: sediment k g + t is class k from source t, and the basement
  fractions go into copy 0. After the result header (written with the
  class diameters) `expandProvenance` rewrites every per-sediment setting
  of `ModelInput` per copy: values of a class repeated over its copies
  (diameters, compaction, critical angles and velocities, synthetic
  rock properties), sediment numbers to all copies (pelagic carbonate,
  karst soluble, cementation pairs copy to copy), compositions into the
  copy of their source (channel source rows, growth `sed_id`, pelagic
  composition, bedrock unit fractions). The processes then need no
  change: they see nclass g sediments. `writeStep` writes `SED<i>` per
  class (`classTopFrac`, summed over the copies) and one
  `PROV_<NAME>` per source (`sourceFraction`); after the budget
  `reportProvenance` logs the volume of each source (`sourceVolumes`).
  `expandMeasures` turns the `sediments` and `sources` of a measure into
  copies; the synthetic wells sum the copies per class and per source.

  With `[[facies]]` the simulation keeps a `Facies` object: the class of
  every layer of every column (one byte per layer). `writeStep`, after
  the tectonics of the step is added to the surface, calls `afterStep`:
  at each node the layers added since the last step (one, or more when a
  process leaves a working layer behind, as dispersion does) are summed
  into one deposit and classed (`classOf`: the first class whose water
  depth, grain-fraction and thickness ranges hold; grain classes summed
  over provenance copies), layers removed by erosion are dropped, and the
  `FACIES` map is written. `moveColumns` gathers the classes with the
  columns. After the last step `finish` joins the net layers
  (union-find over all layers of all columns: up each column across
  empty layers, and between west-east and south-north neighbours where
  their elevation ranges, from the final surface down, overlap; a
  sweep over the two sorted layer lists), ranks the bodies by volume
  and writes `NET_TO_GROSS`, `NET_THICKNESS`, `CONNECTED_FRACTION` and
  `NET_BODY` (per step, from the layer counts as `cementedFractions`)
  and the facies report. The synthetic wells read the classes for their
  `FACIES` curve. Nothing in the run reads the classes: the result is
  the run without `[[facies]]` plus these maps.

  Checkpoints (`checkpoint.h`): after each step that `[checkpoint]`
  names, `writeCheckpointFile` records the length and FNV-1a hash of the
  result file so far and `saveState` writes the state with a
  `StateWriter`: the grain-class constants of `SedColumn` (the
  transportabilities: channel flow scales them and scales them back, and
  the float rounding of that must be kept), the columns, every
  `ModelState` grid and the simulation's own grids and budgets, then
  `Structure` (each fault's slip, linkage, absorbed trace, sequence
  state; flexure, thermal and salt grids), `Horizons`, `Facies` and each
  transport process through `Process::save` (channel paths and held
  loads, step totals). Each part starts with a `tag`, so that a reader
  out of step stops at the part where it starts. A restart
  (`setRestart`, `restartRun`) builds the set-up as a new run but writes
  its start to a temporary file; it checks the fingerprint of the run
  file (`runFingerprint`: the parsed tree after `--set`, without
  `step_count`, `[checkpoint]` and `output`), that the temporary start
  equals the start of the result and that the result holds the bytes the
  checkpoint hashed, then `loadState` reads the parts back in the same
  order (`StateReader`, which checks every length), the result is cut to
  the checkpoint (`resize_file`) and the time loop starts after the
  checkpoint step. A process with state carried between steps must save
  and load it; ctest restarts example 55 from each of its checkpoints,
  and a run of every example with a checkpoint in the middle restarted
  from it must give the same bytes.

  Stability (`stability.h`): `Simulation` owns a `Stability` made from
  `[stability]` and hands a pointer to it to the processes through
  `ModelState::stability`; each explicit scheme takes it as a last
  argument (`Stability* st`, null by default: the scheme as before).
  The scheme asks it for its increments (`diffusionNumber()`, at most
  per increment; `cap(n)`, its cap n times `cap_factor`, n itself when
  the factor is 1) and tells it what a call used: `record(scheme, used,
  number, limit, needed)` for a scheme that computes its increments
  (slope and wave dispersion, hillslope, salt, sheet flow, stream power,
  growth; needed above used: the cap cut the call short) and
  `passes(scheme, used, capped)` for one that runs until the load has
  settled (tides, slope failure). Slope dispersion also compares the
  surface before and after each increment (`reversals`), and hillslope
  counts the nodes its flux limiter cut (`limited`). With the defaults
  the increments are those of the code without it: recording reads the
  run only, and every example result stays the same bytes. After each
  step `Simulation` stops the run when `on_limit = "stop"` and a cap was
  reached (`mustStop`); after the budget it writes the table and the
  warnings (`report`). The record is saved in the checkpoint after the
  facies.

  Sheet flow and stream power share `moveByOverlandFlow` (sheet_flow.cxx):
  the water from a source grid is routed over the land, highest node
  first, and each node erodes up to the transport capacity or deposits
  above it, passing its load on; the sea gets the coarse load next to the
  entry and the fines as a plume. Sheet flow splits the water among the
  lower neighbours by slope, with increments of at most 0.25 m. Stream
  power (`erodeByStreamPower`, uniform runoff on the land, an
  `ErosionLaw`) sends it down the steepest neighbour over the surface with
  its depressions filled (`fillDepressions`, priority flood from the sea;
  from the grid edges only if there is no sea), limits erosion to the
  incision of `streamIncision` (the stream-power law solved implicitly
  from the outlets up) and uses increments of at most 1 m.

  With `[[bedrock_unit]]`, `Simulation::transport` first calls
  `BedrockUnits::update`: for each node the unit with the highest base
  at or below the top of the rock (the surface less the deposits and the
  tectonics) gives `BEDROCK_UNIT_MAP`, the rock erodibility factor
  (`ModelState::rock_erodibility`, handed to the `ErosionLaw` as
  `rock_k`) and the fractions of the basement layer
  (`ColumnGrid::setBasementFractions`; the `[sediments]` ones below all
  bases), so every process that erodes the basement sheds the unit.

  `FaultSet::addDisplacement` sums each fault's slip; when a fault with
  `link_to` reaches its `link_threshold`, `linkFault` joins its trace to
  the other one (`joinTraces`), recomputes its response and stops the
  other fault.

  Profiles (`profile`): `faultResponse` computes the response per m of
  slip of each node from its distance to the trace and its side: decay,
  inclined shear (`inclinedShearShape`, bisection for the point of the
  listric fault under the shear line) or trishear (`trishearShape`,
  linear velocity field in the tip frame); for the elastic profile
  `elasticResponse` then replaces it by the sum of Okada rectangles
  (`okadaSurface`, Chinnery sum of `okadaCorner`) over the trace patches.
  `addDisplacement` raises the tip of blind trishear and elastic faults
  with `propagation` and recomputes their response when it moves. The
  fault-bend profile lifts the band between the surface ends of the two
  axial surfaces (`flat_depth`, `detachment_depth`) and gives the sheet
  its lateral speed (1 per m of slip on the flats, cos(dip) over the
  ramp); the detachment fold lifts a cosine of half-width `fold_width`.

  Lateral motion (`lateral = true`): `faultResponse` also gives each
  lateral fault its horizontal displacement per m of slip (`ux`, `uy`) and
  the side of each node (`side`: hanging wall, footwall, beyond the tips).
  `addDisplacement` adds slip × (ux, uy) to the motion each column has not
  made yet (`rx_`, `ry_`); `lateralSources` sends every column whole cells
  (stopped on its side of each lateral fault), lets each node take the
  column arriving closest to it (if none arrives, the column of its
  upstream neighbour on the same side of every lateral fault, so a sheet
  that speeds up is stretched; at the inflow edge, its own copy), moves
  the rest of the motion with the columns and returns the source node of
  every node.
- **`SedColumn`** (`core/sediment_column.h`): the layers of one node,
  stored as one flat `vector<float>` (`numSediments()` values per layer,
  basement first). Erosion, deposition and load operations work on it. The
  sediment types (count, transportabilities) are shared by all columns of a
  run (static). With groups (`setGroupSize(g)`, provenance) the types are
  g copies of each grain class with the same transportability; the
  operations that pick types in order of transportability (`remove`,
  `deposit`, `depositThickness` coarse first) and `transMean` work on the
  classes (their copies summed) and move the copies of a class in
  proportion, so the tags do not change what moves. With g = 1 they are
  the plain operations.
- **`ColumnGrid`** (`core/column_grid.h`): all columns, stored row by row
  in one `vector<SedColumn>`; `addEmptyLayer`, `removeTopLayer`,
  `mergeTopLayer`, `addLayerFromTops`, `createBasement`, `gather` (lateral
  motion).
- **`GridReader`** (`io/grid_reader.h`): reads `.grid` and `.gridb`
  results (`continue_from`, export); `write(...)` in `io/grid_writer.h`
  writes results, text or binary (`io/gridb.h`) as the file name says.

**Code conventions.**
- **Grids:** a grid `g` is indexed `g(ix, iy)`, with `nx = g.n_rows` (west
  to east) and `ny = g.n_cols`. Loops and sizes use `nx`/`ny`/`ix`/`iy`,
  never row/column names.
- **Points and curves:** `Point` (`core/types.h`) is a plain `{x, y}` struct
  with vector arithmetic. `Curve` is a `std::vector<Point>`, and `Node` an
  integer `{x, y}`.
- **Parameter comments:** a trailing comment describes the parameter. It
  ends in "(updated)" when the function changes the argument, and in
  "(result)" when the function only writes it. A comment that would only
  repeat the name is left out.

## 3. Building

```bash
cmake -S . -B build
cmake --build build
```

This builds the library `stdsa_core` and the program `STDSA`. Armadillo is
found in `$ARMADILLO_ROOT` or Homebrew; with MSVC, OpenBLAS from the
Armadillo examples is linked and `setargv.obj` expands wildcards for STDSA.
`-ffp-contract=off` is required: results must not depend on fused
multiply-add. `-DSTDSA_OPENMP=ON` (off by default) links OpenMP (Homebrew
`libomp` on macOS): the erosion of each round of `dispersionIncrement`
(the nodes of a round never feed each other, and their loads are passed
on in the order of the round) and the per-column loop of
`compactColumns` then run on `OMP_NUM_THREADS` threads, with the same
result bytes as on one. It does not make the examples faster, nor a grid
of 640 x 400 nodes: most of the time goes into steps that must run in
order (the profile iterations of `advanceChannel`, the rounds of
dispersion one after the other). The PSPI depth migration
(`pspiModelAndMigrate`) does gain: its frequencies are independent and
run in blocks, one per thread. Without CMake:

```bash
clang++ -std=c++17 -O2 -ffp-contract=off -I<armadillo>/include \
  -I<dir with stdsa_config.h> $(find src -name '*.cxx') \
  -L<armadillo>/lib -larmadillo -o STDSA
```

## 4. Checking a change

```bash
ctest --test-dir build -C Release -j 8 --output-on-failure
```

runs one test per example (`tests/check_example.cmake`): the example runs in
`build/check/examples/<name>` and its result is compared byte for byte with
`examples/<name>/output/result.gridb` (for an ensemble example, the
`output/ensemble/members.csv` and `sensitivity.csv` or `best.csv`; with
synthetics, also its `.sgy` and `.las` files; with exports or
`[budget]` or `[sequence]`, also the `.grdecl`, `.zmap`, `.cps`, `.csv`
and `.xyz` files). An example with
`[checkpoint]` (55) is then restarted from each of its checkpoints and
compared again. The log (`run.log`) is not compared; it ends with the
stability table of the run (section 4r of `FILE_FORMATS.md`). A
change that keeps the physics must
keep every result identical. A change that is meant to change results needs
new example results (`examples/run_examples.py`) and a look at the figures
(`examples/check_examples.py`).

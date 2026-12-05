# STDSA code architecture

STDSA (Syn-Tectonic Deformation and Sedimentation Architecture) is a C++17
program for sedimentary and stratigraphic forward modelling. This page
describes how the code is organised. The input and result files are
described in [FILE_FORMATS.md](FILE_FORMATS.md).

## 1. Layout

```
CMakeLists.txt              builds everything, registers the checks
tests/check_example.cmake   runs one example and compares its result
                            with the stored one (ctest)
examples/                   the example runs (run files, maps, curves,
                            results) and their scripts
src/
  app/main.cxx              STDSA program: one Simulation per run file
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
    structure.h/.cxx        Structure: tectonics, faults, thermal
                            subsidence and flexure
    horizons.h/.cxx         Horizons: the written surfaces, followed under
                            compaction, lateral fault motion and folding
    simulation.h/.cxx       Simulation: set-up, time loop, surface budget,
                            export, postprocessing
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
    stream_power.h/.cxx     stream-power erosion of the land by runoff,
                            orographic rain (StreamPowerInput,
                            erodeByStreamPower)
    hillslope.h/.cxx        hillslope diffusion of the land (HillslopeInput,
                            diffuseHillslopes)
    basins.h/.cxx           sub-basins (filling of closed depressions)
    growth.h/.cxx           in-situ growth (carbonates, aggradation),
                            turbidity for growth by water clarity
    compaction.h/.cxx       compaction of the columns by burial (Athy's
                            law), lowering of the earlier surfaces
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
                            ModelInput, every table and key checked;
                            readMapFile(): one .grid or .gridb map
    grid_reader.h/.cxx      GridReader: line parser of .grid results (and
                            of .gridb results through gridb.h)
    grid_data.h/.cxx        rank and conversion of raw values of a result
    grid_writer.h/.cxx      write(...) for every data type (.grid or .gridb),
                            also the top-layer fractions of a ColumnGrid
    gridb.h/.cxx            binary .gridb files: records, to and from text
    surface_names.h/.cxx    BATHYMETRY / SURFACE_<time> names
    surface_import.h/.cxx   bathymetry import: X Y Z / IRAP points,
                            resampling
    result_export.h/.cxx    export of a result: ParaView (.pvd, .vts),
                            NetCDF (.nc)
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
  | `stream` | `StreamPowerInput` (`stream_power.h`) | `[stream_power]` |
  | `hillslope` | `HillslopeInput` (`hillslope.h`) | `[hillslope]` |
  | `growth` | `GrowthInput` (`growth.h`) | `[[growth]]` |
  | `compaction` | `CompactionInput` (`compaction.h`) | `[compaction]` |
  | `tect` | `TectonicsInput` (`tectonics.h`) | `[[tectonics]]` |
  | `fault` | `FaultInput` (`faults.h`) | `[[fault]]` |
  | `thrust_seq` | `ThrustSequenceInput` (`faults.h`) | `[thrust_sequence]` |
  | `struct_order`, `struct_substeps`, `fold_layers`, `fold_depth_step`, `stack_thrusts` | (plain members) | `[structure]` |
  | `map_erosion` | (plain member) | `[maps]` |
  | `flexure` | `FlexureInput` (`isostasy.h`) | `[flexure]` |
  | `thermal` | `ThermalInput` (`isostasy.h`) | `[thermal]` |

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
  sheet flow). `StepTime` is the span of a step or sub-step. A map that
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
  7. hillslope diffusion
  8. stream power
  9. growth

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
- **`Structure`** (`model/structure.h`): moves the tectonics, then the
  faults, then the thermal subsidence (`ThermalSubsidence::step`) and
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
  run (static).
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
multiply-add. Without CMake:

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
`examples/<name>/output/result.gridb`. A change that keeps the physics must
keep every result identical. A change that is meant to change results needs
new example results (`examples/run_examples.py`) and a look at the figures
(`examples/check_examples.py`).

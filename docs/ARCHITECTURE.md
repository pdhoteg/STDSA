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
  app/main.cxx              STDSA program: one Simulation per input file
  model/
    simulation.h/.cxx       Simulation: input, time loop, output, postprocessing
    model_input.h/.cxx      ModelInput (all keywords), registerKeywords(),
                            readInitialState(), writeOutputHeader/InputLayer()
  processes/
    waves.h/.cxx            wave energy (rays, refraction, dissipation), vectors
    dispersion.h/.cxx       slope and wave dispersion (diffusion) of sediment
    channels.h/.cxx         channel flow, erosion, deposition, rework;
                            ChannelState (paths and load kept between steps)
    channel_paths.h/.cxx    channel path geometry (down-slope paths, shifts)
    basins.h/.cxx           sub-basins (filling of closed depressions)
    growth.h/.cxx           in-situ growth (carbonates, aggradation)
    tectonics.h/.cxx        vertical tectonics
    faults.h/.cxx           kinematic faults (FaultInput, FaultSet)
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
    toml_input.h/.cxx       TOML run files and .grid maps ->
                            keyword text for GridReader
    grid_reader.h/.cxx      GridReader: line parser of .grid files and of
                            keyword text in memory (.gridb via gridb.h)
    grid_input.h/.cxx       GridInput: keyword registry, INCLUDE, re-read rules
    grid_data.h/.cxx        rank and conversion of raw keyword values
    grid_writer.h/.cxx      write(...) for every data type (.grid or .gridb),
                            also the top-layer fractions of a ColumnGrid
    gridb.h/.cxx            binary .gridb files: records, to and from text
    surface_names.h/.cxx    BATHYMETRY / SURFACE_<time> names
    surface_import.h/.cxx   BATHYMETRY_FILE: X Y Z / IRAP import, resampling
    result_export.h/.cxx    export of a result: ParaView (.pvd, .vts),
                            NetCDF (.nc)
```

Dependencies go one way: `app → model → processes → core`, and
`model → io → core`. `core` includes nothing of the other folders,
`processes` only `core` (a process gets its keywords as its own input
struct, never `ModelInput`), and `io` only `core`. All code is in
`namespace stdsa`.

Run state: everything a run keeps from step to step is a member of its
`Simulation` (columns, wave maps, `ChannelState`, `FaultSet`), or of its
`GridInput` while reading; there are no function-local statics with state.
So several input files in one call (`STDSA a.toml b.toml`) give the same
results as separate calls. The one run-wide table is the sediment types of
`SedColumn` (count and transportabilities, static), which
`readInitialState` resets at the start of every run.

## 2. Main classes

- **`Simulation`** (`model/simulation.h`): one run. `run()` reads the input
  (`readInput`, `reportInput`, `selectProcesses`), then for each cycle
  calls `step(icycle)`, which runs the processes in a fixed order:
  1. new top layer
  2. refill of the channels reworked in the previous step
  3. waves (energy, then dispersion by waves)
  4. slope dispersion
  5. channels (flow, erosion, deposition, rework)
  6. growth
  7. tectonics and faults
  8. output (`writeStep`)

  The state of a run lives in its members (`columns_`, wave maps,
  `channels_`, `faults_`), not in globals.
- **`ModelInput`** (`model/model_input.h`): all keyword values, filled by
  `GridInput` through `registerKeywords()`. The keywords of each process
  are one input struct, declared in the process header, one entry per
  `<PROCESS>_FACTOR` group:

  | Member | Struct | Keywords |
  |---|---|---|
  | `wave` | `WaveInput` (`waves.h`) | `WAVE_FACTOR`, `WAVE_SED_FACTOR`, `WAVE_SOURCES`, `TIME_WAVE_CURVE` |
  | `disp` | `DispersionInput` (`dispersion.h`) | `DISP_FACTOR`, `LEVEL_DISP_CURVE`, `TIME_DISP_CURVE`, `DISP_MAP` |
  | `channel` | `ChannelInput` (`channels.h`) | `CHANNEL_FACTOR`, `CHANNEL_REWORK_FACTOR`, `CHANNEL_EVENT_PERIOD`, `CHANNEL_EVENT_DURATION`, `CHANNEL_SOURCES`, `TIME_CHANNEL_CURVE` |
  | `growth` | `GrowthInput` (`growth.h`) | `GROWTH_FACTOR`, `GROWTH_SED_ID`, `LEVEL_GROWTH_CURVE`, `GROWTH_MAP`, `TIME_GROWTH_CURVE`, `ERG_GROWTH_CURVE`, `CLARITY_GROWTH_CURVE` |
  | `tect` | `TectonicsInput` (`tectonics.h`) | `TECT_FACTOR`, `TECT_MAP`, `TIME_TECT_CURVE` |
  | `fault` | `FaultInput` (`faults.h`) | `FAULT_*`, `TIME_FAULT_CURVE` |

  A process is called with the grid state (`top`, `columns`), the cell
  side, the step times, the sea-level curve and its input struct, for
  example `disperseSediment(top, columns, cellside, t0, t1, sealevel_curve,
  in.disp)`; the per-group functions inside a process take single values.
- **`SedColumn`** (`core/sediment_column.h`): the layers of one node,
  stored as one flat `vector<float>` (`numSediments()` values per layer,
  basement first). Erosion, deposition and load operations work on it. The
  sediment types (count, transportabilities) are shared by all columns of a
  run (static).
- **`ColumnGrid`** (`core/column_grid.h`): all columns, stored row by row
  in one `vector<SedColumn>`; `addEmptyLayer`, `removeTopLayer`,
  `mergeTopLayer`, `addLayerFromTops`, `createBasement`.
- **`GridReader` / `GridInput`** (`io/`): reading `.grid` and `.gridb`
  results and the keyword text made from TOML input (`io/toml_input.h`);
  `write(...)` in `io/grid_writer.h` writes results, text or binary
  (`io/gridb.h`) as the file name says.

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

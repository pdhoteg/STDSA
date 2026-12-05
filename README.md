# STDSA

**Syn-Tectonic Deformation and Sedimentation Architecture**

STDSA is a forward model of how sedimentary basins fill over geological time.
On a 2-D grid it moves sediment downslope by diffusion, routes it through
channels and as sheet flow, grows carbonate in place, reworks it with waves
and the longshore currents they drive, compacts it as it is buried, and
moves the ground with tectonic uplift, subsidence and faults, flexural
isostasy and thermal subsidence, all under a changing sea level. The deposit
of every time step is kept as a layer, so the result is a full 3-D
stratigraphy that can be cut, mapped and exported.

| Process | What it does |
|---|---|
| Dispersion | diffusion of sediment downslope, scaled by water depth, time and position |
| Channels | flow from point sources along down-slope paths: erosion, deposition, rework, filling of closed basins |
| Growth | in-place production (carbonate, organic) controlled by depth, wave energy, water clarity and time |
| Waves | wave energy from offshore sources with refraction and dissipation; dispersion by waves |
| Wave currents | longshore currents driven by waves breaking at an angle to the shore; drift of sediment along the coast |
| Sheet flow | unconfined flow from source areas spreading downhill: erosion, sorted deposition, and a sediment plume where it reaches the sea |
| Stream power | rivers fed by rain on all the land, cutting valleys into rising ground (detachment-limited incision, solved implicitly) and carrying the debris to fans, lakes and the sea; orographic rain (more with height and on slopes facing the wind) |
| Hillslope diffusion | soil creep and slope wash moving the ground of the land downslope, linear or non-linear up to a critical slope |
| Compaction | loss of porosity with burial depth: buried layers thin and the horizons above them sink |
| Tectonics | vertical uplift and subsidence from maps and time curves |
| Faults | kinematic normal, reverse, strike-slip and oblique faults with along-strike taper; relay ramps and hard linkage of overlapping faults; cross-fault profiles (exponential decay, listric inclined shear, trishear fault-propagation folds with tip propagation, elastic dislocation, flat–ramp–flat fault-bend folds, detachment folds); lateral motion of the sediment columns (strike-slip offset, heave); folding of buried layers by the displacement at their depth; thrust sheets carried over their footwall (buried sections); thrust sequences (forward-breaking, break-back, out of sequence, critical-taper wedges); structure before or after transport, in sub-steps |
| Flexure | isostatic response of an elastic plate (or local, Airy) to the changing load of sediment, water and, optionally, thrust sheets and folds (flexural foreland basins) |
| Thermal subsidence | post-rift subsidence of stretched lithosphere as it cools (stretching-factor map) |
| Sea level | any sea-level curve; runs can also go forward into the future |

Runs are described in a TOML file. Results are `.grid` (text) or `.gridb`
(binary) files with all time steps, and can be exported for ParaView (`.pvd`,
`.vts`) and as NetCDF (`.nc`). Maps of the erosion of each step and of the
exhumation since the start can be written with them.

![Atoll example](examples/10_lagoon_ring/output/summary.png)

## Contents

- [Building](#building)
- [Tutorial](#tutorial)
- [Examples](#examples)
- [Testing](#testing)
- [Repository layout](#repository-layout)
- [Documentation](#documentation)
- [License](#license)

## Building

STDSA needs a C++17 compiler, CMake 3.20 or later and the
[Armadillo](https://arma.sourceforge.net/) linear algebra library.

**macOS** (Homebrew):

```bash
brew install cmake armadillo
```

**Linux** (Debian / Ubuntu):

```bash
sudo apt install build-essential cmake libarmadillo-dev
```

**Windows** (Visual Studio 2022): download Armadillo, unpack it and set the
environment variable `ARMADILLO_ROOT` to its folder. The OpenBLAS library
that comes with the Armadillo examples is linked.

Then, from the repository folder:

```bash
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build -j 8
```

This makes the program `build/STDSA` (`build/Release/STDSA.exe` on Windows).
Run it without arguments to see its usage.

## Tutorial

All commands are run from the repository folder.

### 1. Run an example

```bash
build/STDSA examples/04_birdsfoot_lobes/run.toml
```

STDSA prints the input it read and the progress of every step, and writes
the result to `examples/04_birdsfoot_lobes/output/result.gridb`. This
example, a river-dominated delta building into calm water, runs in a few
seconds.

### 2. Look at the result

With Python 3, NumPy and Matplotlib installed:

```bash
python examples/check_examples.py 04_birdsfoot_lobes
```

prints measures of the deposit (volume, area, thickness, composition,
shoreline movement, slope) and draws `examples/04_birdsfoot_lobes/output/summary.png`:
the initial and final surface, deposit thickness, composition, and two
sections coloured by sediment type. Each example's `NOTE.md` says which
values to compare with its real-world analog.

`examples/wheeler.py` draws the Wheeler diagram and the systems tracts of a
result along a section, and `examples/sedfault.py` the throw, throw rate and
growth strata along its faults (see [examples/README.md](examples/README.md)).

### 3. Make your own run

Copy an example run file and change it:

```bash
mkdir -p my_runs
cp examples/10_lagoon_ring/run.toml my_runs/lagoon.toml
```

A run file has a few main parts:

```toml
title = "Lagoon ring: atoll on a subsiding volcanic cone"
output = "my_runs/lagoon/result.gridb"          # .grid (text) or .gridb (binary)
export = ["my_runs/lagoon/lagoon.pvd", "my_runs/lagoon/lagoon.nc"]
export_every = 5                                 # every 5th step in the .pvd

[grid]
cellside = 100                                   # m

[bathymetry]
file = "examples/10_lagoon_ring/maps/bathymetry.grid"

[sediments]
diameters = [2, 0.25, 0.02, 1]                   # mm
base_fractions = [0, 0.2, 0.8, 0]

[time]
start = 0                                        # ka
step_duration = 2                                # ka
step_count = 50
sealevel = 0                                     # m
sealevel_curve = { include = "examples/10_lagoon_ring/curves/sealevel.toml" }

[[dispersion]]                                   # one table per process group
factor = 0.03                                    # m2/ka
...
```

Change the output to your own folder, then run it:

```bash
build/STDSA my_runs/lagoon.toml
```

The `export` line also writes a ParaView time series (`lagoon.pvd`, open it
in ParaView and step through the model as it grows) and a NetCDF file
(`lagoon.nc`) with all time steps.

Things to try:

- change `step_count`, `step_duration` or the sea-level curve;
- change `factor` of a process group, or add a group (`[[channel]]`,
  `[[wave]]`, `[wave_currents]`, `[[sheet_flow]]`, `[[growth]]`,
  `[compaction]`, `[[tectonics]]`, `[[fault]]`, `[structure]`,
  `[flexure]`, `[thermal]`);
- start from your own bathymetry: a `.grid` map, X Y Z points or an IRAP grid
  in world coordinates (`[bathymetry] file = ...`);
- continue a finished run with `continue_from = "my_runs/lagoon/result.gridb"`.

Every key is described in [docs/FILE_FORMATS.md](docs/FILE_FORMATS.md). A
wrong key, type or map size stops the run with the file, line and reason.

Several run files can be given at once (`build/STDSA a.toml b.toml`); they run
in turn, so a run with `continue_from` can read the result of the one before.
Paths in a run file are taken from the current folder, or from the run file's
own folder when the environment variable `STDSA_RUN_RELATIVE` is set.

## Examples

[`examples/`](examples/README.md) holds 39 runs, one for each classic
depositional setting, each with its nearest real-world analog and what to
check:

| Group | Examples |
|---|---|
| Alluvial and fluvial | coalescing alluvial fans · braided gravel plain · meandering river · sheetflood fan delta |
| Deltas and coasts | river-dominated delta · wave-dominated delta · tide-influenced delta · strandplain · longshore spit · compacting mud delta |
| Carbonates | ooid ramp · rimmed shelf · atoll · mixed reef–river shelf · pinnacle reefs · fringing reef cut by fan deltas |
| Deep water | basin-floor turbidite fan · gullied slope |
| Tectonic basins | half-graben lake · thrust-front foreland wedge · pull-apart trough · relay ramp rift · flexural sag delta · offset fan belt · listric rollover delta · blind thrust fold · footwall uplift gulf · fault-bend piggy-back basin · detachment fold growth strata · thrust range and foreland · thrust-load foredeep · orographic range rain · critical-taper wedge · trishear folded layers · thrust stack |
| Sea level | forced regression · transgression · highstand–lowstand cycles · incised valley fill |

Each folder holds the run file, its maps and curves, a note, the result and
its summary figure. To run them all, four at a time:

```bash
python examples/run_examples.py
```

## Testing

```bash
ctest --test-dir build -C Release -j 8 --output-on-failure
```

runs every example and compares its result byte for byte with the stored
one in `examples/<name>/output/`. The results are the same on macOS, Linux
and Windows: the code uses its own portable math functions and is compiled
without fused multiply-add.

## Repository layout

```
CMakeLists.txt        build and tests
src/
  app/                the STDSA program
  model/              the run: settings, initial state, processes,
                      time loop, output
  processes/          dispersion, channels, basins, growth, waves,
                      wave currents, sheet flow, stream power,
                      hillslope diffusion, compaction,
                      tectonics, faults, flexure and thermal
                      subsidence
  core/               sediment columns, grids, geometry, triangulation
  io/                 TOML run files, .grid/.gridb reading and writing,
                      surface import, ParaView and NetCDF export
examples/             39 example runs and their scripts
tests/                ctest script
docs/
  FILE_FORMATS.md     run files, maps, results, export
  ARCHITECTURE.md     code layout, main classes, building, checking
```

## Documentation

- [docs/FILE_FORMATS.md](docs/FILE_FORMATS.md): every run-file key, maps,
  surfaces and import, faults, result files and export.
- [docs/ARCHITECTURE.md](docs/ARCHITECTURE.md): how the code is organised,
  for those who want to change or extend it.
- [examples/README.md](examples/README.md): the examples and their scripts.

## License

Copyright (C) 2026 Prashant Dhote.

STDSA is free software under the GNU General Public License v3.0; see
[LICENSE](LICENSE).

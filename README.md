# STDSA

**Syn-Tectonic Deformation and Sedimentation Architecture**

STDSA is a forward model of how sedimentary basins fill over geological time.
On a 2-D grid it moves sediment downslope by diffusion, routes it through
rivers, lakes and sheet flow, grows carbonate in place, reworks it with waves,
compacts it as it is buried, and
moves the ground with tectonic uplift, subsidence and faults, salt flow,
flexural isostasy and thermal subsidence, all under a changing sea level. The deposit
of every time step is kept as a layer, so the result is a full 3-D
stratigraphy that can be cut, mapped and exported.

| Process | What it does |
|---|---|
| Dispersion | diffusion of sediment downslope with a diffusivity per grain class (so the deposits sort), scaled by water depth, time and position; solved to a set height error |
| Rivers and lakes | rivers from point sources, their width, depth and transport from their water and grain size: beds that rise or cut down to carry the load, ridges that break out to lower ground, lakes with outlets, mouth bars that step forward, mud spreading over the sea |
| Turbidity currents | short, large flows of muddy water from point sources, spreading over the sea floor: they erode where they are fast and lay down lobes where they slow |
| Growth | in-place production (carbonate, organic) controlled by depth, wave energy, water clarity and time; carbonate factory presets (tropical, cool-water, mud-mound) |
| Waves | waves from offshore with shoaling, refraction, breaking and bed friction; each grain size moves toward its own natural beach profile, so shorefaces build out or retreat and sort |
| Wave currents | maps of the longshore current driven by waves breaking at an angle to the shore |
| Longshore drift | sand and gravel carried along the coast by the waves: spits, one-sided deltas and straightened coasts; volumes close per grain class |
| Overwash | storm waves carry sand over thin bars into the water behind them, so that a barrier stays above a rising sea and moves landward |
| Mud under waves | waves keep mud moving in shallow water; it comes to rest below the depth that the mean waves stir, or in shelter |
| Sheet flow | unconfined flow from source areas spreading downhill: erosion, sorted deposition, and a sediment plume where it reaches the sea |
| Tides | currents from the tidal prism draining through estuaries and bays: channels scoured to fit the prism, sand kept near the channels and mud settling on the flats; peak velocity map |
| Stream power | rivers fed by rain on all the land, cutting valleys into rising ground (detachment-limited incision, solved implicitly) and carrying the debris to fans, lakes and the sea; orographic rain (more with height and on slopes facing the wind) |
| Bedrock units | the rock under the deposits as dipping or mapped units, each with its own erodibility under stream power and the sediment it sheds: hard layers hold scarps, weak ones are stripped; geological map of the outcrop |
| Hillslope diffusion | soil creep and slope wash moving the ground of the land downslope, linear or non-linear up to a critical slope |
| Pelagic rain | background rain of carbonate ooze and hemipelagic clay, thinning away from the shore, with the carbonate dissolved below the lysocline and CCD; condensed sections on starved basin floors |
| Organic matter | TOC of the deposit from the surface productivity, the water depth, the sedimentation rate and the bottom-water oxygen (oxygen-minimum zone, stagnant silled basins): a source-rock indicator |
| Slope failure | slumps and debris flows where the ground is steeper than its critical angle, running out to debris lobes, with the fines carried on by turbidity currents |
| Karst | dissolution of the carbonates while they are above the sea, sealed by insoluble cover; exposure time and karst maps |
| Cementation | early marine cement in the shallow sea floor and meteoric cement in exposed carbonates, turning loose grains into hard, hard-to-move cemented ones; cemented part of each step's deposit |
| Compaction | loss of porosity with burial depth: buried layers thin and the horizons above them sink |
| Tectonics | vertical uplift and subsidence from maps and time curves |
| Faults | kinematic normal, reverse, strike-slip and oblique faults with along-strike taper; relay ramps and hard linkage of overlapping faults; cross-fault profiles (exponential decay, listric inclined shear, trishear fault-propagation folds with tip propagation, elastic dislocation, flat–ramp–flat fault-bend folds, detachment folds); lateral motion of the sediment columns (strike-slip offset, heave); folding of buried layers by the displacement at their depth; thrust sheets carried over their footwall (buried sections); thrust sequences (forward-breaking, break-back, out of sequence, critical-taper wedges) |
| Flexure | isostatic response of an elastic plate (or local, Airy) to the changing load of sediment, water and, optionally, thrust sheets and folds (flexural foreland basins) |
| Salt | a viscous salt layer under the model that flows away from under depocentres (withdrawal minibasins) toward thin roofs (diapirs), and downslope under a sloping floor |
| Backstripping | after the run, the deposits of each step are decompacted and replaced by water (Airy isostasy): decompacted thickness and tectonic subsidence through time |
| Thermal subsidence | post-rift subsidence of stretched lithosphere as it cools (stretching-factor map) |
| Sea level | any sea-level curve; runs can also go forward into the future |
| Ensembles and sensitivity | one run file run many times with some of its values changed (Latin hypercube, grid, Morris or a list), run several at a time; measures of each member (thickness, volume, sand fraction, net-to-gross, shoreline, misfit to an observed isopach or horizon) and which values they depend on most (Morris mu* and sigma, rank correlation) |
| Calibration | the values that fit observations best (targets: measures with an observed value and sigma, e.g. wells, shoreline, isopach and horizon maps), found by a Nelder–Mead simplex search whose trial runs run together |
| Synthetic seismic and wells | after the run, the deposits turned into porosity, velocity and density (rock physics per sediment), and written as synthetic seismic lines or volumes (SEG-Y, normal incidence, Ricker wavelet) and well logs (LAS: porosity, velocity, density, impedance, age, lithology and the synthetic trace) to compare with real seismic and wells; optionally also the zero-offset section (exploding reflector, with diffractions) and its PSPI depth migration, with a velocity error if wanted |
| Facies, net-to-gross and sand bodies | the deposit of every step classed by user rules (grain fractions, water depth, bed thickness) into named facies; net-to-gross, net thickness and connected sand bodies after the run (the part of the net in the largest body), facies logs in the synthetic wells |
| Checkpoints and restarts | the full state of a run written at chosen steps; a stopped run continues from any of them, or a finished one runs on to a later time, with the same result byte for byte as a run without a stop |
| Stability control | every run records how many increments each scheme (dispersion, hillslope, salt, sheet flow, stream power, growth, tides, slope failure) needed and used, the diffusion number it reached against its explicit limit (for dispersion: the increments tried again and the largest estimated error) and the calls cut short by a cap, and warns at the end; `[stability]` sets the height tolerance of dispersion and the largest diffusion number of an increment of hillslope diffusion, raises the caps, or stops the run when a cap is reached |
| Sediment budget | the log of every run ends with the volume balance of each process (brought in, made, carried off, dissolved, and the difference from the layers and the surface); `[budget]` adds, for every step, process and grain class, the volume added to or taken from the deposit (a CSV table and the run totals in the log) |
| Sequence stratigraphy | `[sequence]` measures the shoreline of the whole grid in every step, names the systems tract of the step (falling-stage, lowstand, transgressive, highstand) from the relative sea-level change at the shoreline and the move of the shoreline, picks the key surfaces (BSFR, SB, MRS, MFS) and maps the accommodation, A/S and the tract of every layer |
| Provenance | sediment tagged by where it came from (the basement and what is eroded from it, each channel source, growth, pelagic rain, bedrock units; named sources): maps of the part of each step's deposit from each source, source volumes in the log, source logs in the synthetic wells and measures per source |

Runs are described in a TOML file; the bathymetry, horizons and fault
traces can come from interpretation exports in world coordinates. Results are `.grid` (text) or `.gridb`
(binary) files with all time steps, and can be exported for ParaView (`.pvd`,
`.vts`), as NetCDF (`.nc`), and for reservoir and mapping programs (Eclipse
corner-point grid `.grdecl` with porosity, facies and net, ZMAP+ and CPS-3
horizon grids, `.csv` and `.xyz` tables). Maps of the erosion of each step and of the
exhumation since the start can be written with them, and synthetic seismic
(`.sgy`) and wells (`.las`) next to them.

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

`-DSTDSA_OPENMP=ON` builds with OpenMP (on macOS `brew install libomp`):
some grid loops then run on several cores with the same results, but on
grids of the examples' size it is not faster; the depth migration of
`[[seismic]]` (its frequencies) does run many times faster. An ensemble runs several
members at a time (`threads` in its ensemble file).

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
diffusivity = [243.5, 455.5, 974.6, 300.1]       # m2/ka, one per grain class
...
```

Change the output to your own folder, then run it:

```bash
build/STDSA my_runs/lagoon.toml
```

The `export` line also writes a ParaView time series (`lagoon.pvd`, open it
in ParaView and step through the model as it grows) and a NetCDF file
(`lagoon.nc`) with all time steps. Add `"my_runs/lagoon/lagoon.grdecl"`
to the list for a corner-point grid of the final layers (Petrel,
ResInsight, OPM), or `.zmap`, `.cps`, `.csv`, `.xyz` for the horizons and
a table of the layers (example 57).

Things to try:

- change `step_count`, `step_duration` or the sea-level curve;
- change `factor` of a process group (`diffusivity` for dispersion), or add a group (`[[channel]]`,
  `[[wave]]`, `[wave_currents]`, `[[sheet_flow]]`, `[[growth]]`,
  `[compaction]`, `[[tectonics]]`, `[[fault]]`, `[structure]`,
  `[flexure]`, `[thermal]`, `[salt]`, `[backstrip]`, `[[bedrock_unit]]`,
  `[cementation]`);
- look at a result as seismic and wells: add `[synthetic]` with
  `[[seismic]]` lines and `[[well]]` logs (example 52) and open the
  `.sgy` and `.las` files in any seismic or log viewer;
- see where the deposit came from: add `[provenance]` with names for the
  sources (example 53) and look at the `PROV_<NAME>` maps;
- class the deposit into facies: add `[[facies]]` rules (example 54) and
  look at the `FACIES`, `NET_TO_GROSS` and `CONNECTED_FRACTION` maps;
- start from your own bathymetry: a `.grid` map, X Y Z points or an IRAP grid
  in world coordinates (`[bathymetry] file = ...`); take fault traces and
  horizons from your interpretation the same way (`trace = { file =
  "faults.csv", name = "F1" }`, `base = { file = "top.xyz", z_factor =
  -1 }`; example 59);
- try many values at once with an ensemble file (`--ensemble`, below), or
  let it find the values that fit your observations (`method = "calibrate"`);
- continue a finished run with `continue_from = "my_runs/lagoon/result.gridb"`;
- for a long run, add `[checkpoint]` with `every = 10` (steps): if the run
  stops, `build/STDSA --restart my_runs/lagoon/result_30.ckpt
  my_runs/lagoon.toml` goes on from step 30 to the same result (example
  55); with a larger `step_count` it runs a finished run on;
- read the stability table at the end of the log: a warning names the
  scheme and what to change, e.g. `[stability] height_tolerance = 0.005`
  for more accurate dispersion, `diffusion_number = 0.2` for more
  hillslope increments or `cap_factor` for a cap that was
  reached (example 56);
- add `[budget]` with `file = "my_runs/lagoon/budget.csv"` for the volume
  of each grain class every process added or took away in each step
  (example 58);
- add `[sequence]` for the systems tract of each step, the key surfaces
  and the `SYSTEMS_TRACT`, `ACCOMMODATION` and `A_TO_S` maps (example
  60);
- add `depth_migration = true` to a `[[seismic]]` table for its
  zero-offset section and PSPI depth image (example 61).

The [user manual](docs/USER_MANUAL.md) goes through every process and
structural regime with its example. Every key is described in
[docs/FILE_FORMATS.md](docs/FILE_FORMATS.md). A
wrong key, type or map size stops the run with the file, line and reason.

Several run files can be given at once (`build/STDSA a.toml b.toml`); they run
in turn, so a run with `continue_from` can read the result of the one before.
Paths in a run file are taken from the current folder, or from the run file's
own folder when the environment variable `STDSA_RUN_RELATIVE` is set.

Any value of a run file can be changed on the command line, and measures
of the result written at the end:

```bash
build/STDSA examples/25_compacting_mud_delta/run.toml \
  --set "dispersion[1].diffusivity=500" --set "output='my_runs/d/result.gridb'"
build/STDSA --ensemble examples/50_delta_supply_ensemble/ensemble.toml
build/STDSA --ensemble examples/51_delta_calibration/ensemble.toml
```

The second runs 40 members of a delta, four at a time, and writes
`members.csv` (the values and measures of each member) and
`sensitivity.csv` (which values move the shoreline, the sand fraction, ...)
to `examples/50_delta_supply_ensemble/output/ensemble/`. The third searches
the sand supply, subsidence and sea level that fit observations of the
same delta (sand fraction, shoreline, an isopach and a horizon map) and
writes the best fit to `best.csv`. See section 7 of
[docs/FILE_FORMATS.md](docs/FILE_FORMATS.md).

## Examples

[`examples/`](examples/README.md) holds 64 runs, one for each classic
depositional setting, each with its nearest real-world analog and what to
check:

| Group | Examples |
|---|---|
| Alluvial and fluvial | coalescing alluvial fans · braided gravel plain · large river on a flood plain · sheetflood fan delta · armoured gravel bed |
| Deltas and coasts | river-dominated delta · wave-dominated delta · tide-influenced delta · macrotidal estuary · strandplain · longshore spit · barrier coast in a rising sea · sand and mud on a wave-swept shelf · compacting mud delta |
| Carbonates | ooid ramp · rimmed shelf · atoll · mixed reef–river shelf · pinnacle reefs · fringing reef cut by fan deltas · karstified platform · carbonate factory ramp · cemented platform top |
| Deep water | basin-floor turbidite fan · gullied slope · fan-delta collapse · pelagic drape and CCD · silled-basin source rock |
| Tectonic basins | half-graben lake · thrust-front foreland wedge · pull-apart trough · relay ramp rift · flexural sag delta · offset fan belt · listric rollover delta · blind thrust fold · footwall uplift gulf · fault-bend piggy-back basin · detachment fold growth strata · thrust range and foreland · thrust-load foredeep · orographic range rain · critical-taper wedge · trishear folded layers · thrust stack · salt withdrawal minibasins · backstripped shelf margin |
| Eroding land | cuesta scarp retreat |
| Sea level | forced regression · transgression · highstand–lowstand cycles · incised valley fill |
| Ensembles and calibration | delta supply ensemble (what moves the shoreline) · delta calibration (supply, subsidence and sea level from observations) |
| Seismic and wells | synthetic seismic margin (shelf-margin clinoforms in SEG-Y lines and LAS wells) · pinnacle depth imaging (velocity pull-up under reefs in time, removed by PSPI depth migration) |
| Provenance | rift provenance fans (footwall fans, axial river and dip-slope stream tracked in the fill of a half-graben) |
| Facies and net-to-gross | shoreface facies cycles (shoreface, shelf and channel sands, net-to-gross and connected sand bodies through two sea-level cycles) |
| Checkpoints and restarts | gulf rift checkpoints (a linked-fault rift run written in four restartable parts) |
| Stability control | ria stability control (steep valley walls, slope dispersion and a slow-mud tide, with the increments that keep the schemes stable) |
| Export, budget and import | deltaic reservoir export (corner-point grid, horizon grids and layer table) · shelf sediment budget (each grain class by process and step through a sea-level cycle) · imported fault interpretation (a half-graben on a UTM grid from interpreted fault traces and a depth horizon) |
| Sequence stratigraphy | shelf systems tracts (shoreline trajectory, systems tracts and key surfaces of a delta through a sea-level cycle) |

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
one in `examples/<name>/output/` (for the ensemble examples, their
`members.csv` and `sensitivity.csv` or `best.csv`; with synthetics, also
the `.sgy` and `.las` files; example 55 is also restarted from each of
its checkpoints). The stored results come from macOS (Apple
silicon, Clang). The code is compiled without fused multiply-add, but it uses
the mathematical functions of the system: on another system or compiler
results can differ in the last digits, and these tests can then fail although
the program is right.

## Repository layout

```
CMakeLists.txt        build and tests
src/
  app/                the STDSA program
  model/              the run: settings, initial state, processes,
                      time loop, output, measures, ensembles,
                      calibration, synthetic seismic and wells,
                      zero-offset modelling and PSPI depth migration,
                      provenance, facies, checkpoints,
                      stability record, grain-class budget,
                      shoreline trajectory and systems tracts
  processes/          dispersion, rivers, turbidity currents,
                      growth, waves,
                      wave currents, sheet flow, tides, stream power,
                      bedrock units,
                      hillslope diffusion, pelagic rain, slope
                      failure, karst, cementation, organic matter,
                      compaction, backstripping,
                      tectonics, faults, salt, flexure and thermal
                      subsidence
  core/               sediment columns, grids, geometry, triangulation
  io/                 TOML run files, .grid/.gridb reading and writing,
                      surface, horizon and fault-trace import,
                      ParaView, NetCDF, GRDECL,
                      ZMAP+/CPS-3 and CSV/XYZ export,
                      SEG-Y and LAS files
examples/             64 example runs and their scripts
tests/                ctest script and unit tests
docs/
  USER_MANUAL.md      worked examples of every process and regime
  FILE_FORMATS.md     run files, maps, results, export, SEG-Y, LAS
  ARCHITECTURE.md     code layout, main classes, building, checking
```

## Documentation

- [docs/USER_MANUAL.md](docs/USER_MANUAL.md): how to build, run and read
  models, with a worked example for every process and structural regime.
- [docs/FILE_FORMATS.md](docs/FILE_FORMATS.md): every run-file key, maps,
  surfaces and import, faults, result files and export.
- [docs/ARCHITECTURE.md](docs/ARCHITECTURE.md): how the code is organised,
  for those who want to change or extend it.
- [examples/README.md](examples/README.md): the examples and their scripts.

## License

Copyright (C) 2026 Prashant Dhote.

STDSA is free software under the GNU General Public License v3.0; see
[LICENSE](LICENSE).

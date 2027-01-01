# STDSA file formats

| File | Use |
|---|---|
| `.toml` | run file (input) and curve files |
| `.grid` | maps (input) and results (output), text |
| `.gridb` | results and maps, binary (32-bit or 64-bit floats) |
| `.pvd`, `.vts`, `.nc` | exported results for ParaView and NetCDF readers (section 6) |
| `.grdecl`, `.zmap`, `.cps`, `.csv`, `.xyz` | exported final layers and horizons for reservoir and mapping programs (section 6) |
| `ensemble.toml`, `.csv` | ensemble file (input; a `.toml` file) and the measures, sensitivity and calibration of an ensemble (output, section 7) |

## 1. Run file (`.toml`)

A run is described in a TOML file. Example (`examples/08_ooid_ramp/run.toml`):

```toml
title = "Ooid ramp: carbonate ramp without a rim"
output = "examples/08_ooid_ramp/output/result.gridb"  # .grid (text) or .gridb (binary)

[grid]
cellside = 500  # m

[bathymetry]
file = "examples/08_ooid_ramp/maps/bathymetry.grid"

[sediments]
diameters = [2, 0.25, 0.02, 0.4]  # mm
base_fractions = [0, 0.3, 0.7, 0]

[time]
start = 0
step_duration = 0.2  # ka
step_count = 50  # 10 ka in all
sealevel = -10  # m
sealevel_curve = { include = "examples/08_ooid_ramp/curves/sealevel.toml" }

[[dispersion]]
diffusivity = [405.9, 759.2, 1624, 658.7]  # m2/ka, one per grain class
level_curve = { include = "examples/08_ooid_ramp/curves/disp_level.toml" }

[[wave]]
sources = [  # azimuth (deg, from), height Hs (m), period (s), share of the time (the rest is calm)
  [90, 1, 5, 0.4],
]

[[growth]]
factor = 0.3  # m/ka
sed_id = 4
light = { extinction = 0.08, surface = 2000, saturation = 200, tidal_depth = 1 }
```

### TOML syntax

Comments `#`; strings `"..."` (escapes `\n \t \" \\`) or `'...'`; integers and
decimals (exponent and `_` separators allowed); `true`/`false`; arrays (may span
lines, trailing comma allowed); inline tables `{ k = v, ... }`; tables `[name]`
and arrays of tables `[[name]]`. Dotted keys, dates, multi-line strings, `inf`
and `nan` are not supported. A key given twice is an error.

### Keys

| Key | Meaning |
|---|---|
| `title` | run title, written to the result |
| `output` | result file, `.grid` (text) or `.gridb` (binary); the folder is created |
| `output_bits` | size of the values in the result: 32 (default, about 7 digits) or 64 (every value as calculated; the file is about twice as large) |
| `postprocess` | shell command run after the model (after the export) |
| `export` | a file name or a list: after the run the result is exported to each (`.pvd`, `.vts`, `.nc`, `.grdecl`, `.zmap`, `.cps`, `.csv` or `.xyz`; section 6). Needs `output` |
| `export_every` | with a `.pvd` export, write every n-th time step (default 1; the last step is always written) |
| `continue_from` | an earlier result (`.grid` or `.gridb`): the run continues from its last state (with compaction or lateral motion of faults, its surfaces are first moved by its `HORIZON_SHIFT`, and each layer takes its composition from where it was written, by `HORIZON_DX` and `HORIZON_DY`). `[grid]`, `[bathymetry]` and the `diameters` and `base_fractions` of `[sediments]` then come from that result and are not allowed; `active_layer`, `roughness` and `settling_velocity` are not in it: give them again. Going on from a result is approximate, since it does not hold the composition of the active layer and the courses of the rivers; a restart from a checkpoint is exact (section 4q) |
| `include` | a file name or a list of TOML files merged into this one (keys already present win); also allowed inside a table |
| `initial_tectonics` | map: uplift of the initial state (m); not with `continue_from` |
| `[grid]` `cellside`, `xorigin`, `yorigin`, `rotation` | cell size (m), world position of node (0, 0) (m), rotation (degrees clockwise) |
| `[grid]` `nx`, `ny` | grid size; needed for a `plane` bathymetry, checked against the maps otherwise |
| `[bathymetry]` `file` | a `.grid` map, or a file to import (X Y Z points, `.evg`, IRAP grid; see section 3) |
| `[bathymetry]` `z_factor` | z multiplier for an imported file (−1 for depths positive down) |
| `[bathymetry]` `values` | rows `[[z, z, ...], ...]`, south row first |
| `[bathymetry]` `plane` | `{ z0 = , slope_x = , slope_y = }`: z = z0 + slope_x·x + slope_y·y (slopes in m/m) |
| `[sediments]` `diameters` | grain diameter of each sediment type (mm) |
| `[sediments]` `base_fractions` | basement fraction of each type: a number or a `.grid` map each |
| `[[start_layer]]` `thickness`, `fractions` | loose sediment that lies on the rock when the run starts, one table per layer, the top one first: `thickness` (m, a number or a map; required; 0 where the layer is missing) and `fractions` (one per sediment, a number or a map each, brought to a sum of 1; required). The start surface keeps its height: the layers lie under it, and the rock begins below the lowest one. Waves, rivers and all other processes cut and move them like deposits, without the resistance of rock; with `[provenance]` they belong to the `basement`; with `[compaction]` they are at rest at the start and settle only under what is laid on them. In the result each layer is a block before the first step, as after `continue_from` (`STEPS_BEFORE`). Its time only gives the order: one step apart, not the age of the layer. Not with `continue_from` |
| `[sediments]` `roughness`, `settling_velocity` | optional, one value per sediment type: bed roughness k_s under waves (m; 0 or none: 2.5 diameters; e.g. 0.16 m measured on a reef flat, Lowe et al. 2005) and settling speed (m/s; 0 or none: from the diameter, Soulsby 1997, eq. 102; types finer than 0.0625 mm settle as 0.0625 mm grains). A settling speed given here also holds for tides and for the plumes of sheet flow and stream power, which else take it from Ferguson and Church (2004) |
| `[sediments]` `active_layer` | thickness (m, above 0, default 0.1) of the active layer: the top of the bed whose grains mix and take part in each exchange with a flow. Below it the layers keep their composition. Over rock thinner than this, the rock under the deposits is exposed in proportion |
| `[time]` `start` | start time (ka, default 0); not with `continue_from` (the run starts at the end of that result) |
| `[time]` `step_duration`, `step_count` | step length (ka) and number of steps |
| `[time]` `rounds` | how often the processes meet within a step (a whole number, 1 to 1000; default 1). In each round all processes run over half of its time, the crust moves, and the processes run over the other half in the opposite order. More rounds give a smaller error of the step, for runs with waves and growth above all, and take more time. The step still writes one layer |
| `[time]` `sealevel`, `sealevel_curve` | initial sea level (m) and sea level through time (time ka, level m); without a curve the sea stays at `sealevel` (in a run with `continue_from`, by default at the last level of that result) |
| `[structure]` `fold_layers`, `fold_depth_step`, `stack_thrusts` | with faults (section 4): `fold_layers = true` moves each buried layer by the fault displacement at its own depth (fault profiles that change with depth; levels `fold_depth_step` m apart, default 100); `stack_thrusts = true` (needs `lateral` thrusts) carries thrust sheets over their footwall and sums the sediment they bury in `FAULT_BURIED` |
| `[thrust_sequence]` `faults`, `rule`, `slip`, `critical_taper` | one fault of a list slips at a time (section 4): `faults` fault numbers (1, 2, ... in file order, at least 2), `rule` `"slip"` (each in turn until it has slipped `slip` m, also within a step: one value or one per fault) or `"taper"` (critical-taper wedge, `critical_taper` in degrees) |
| `[[dispersion]]` `diffusivity`, `level_curve`, `time_curve`, `map` | slope dispersion (section 4u): `diffusivity` (m²/ka, required) one number for all grain classes or one per class, and its multipliers by elevation relative to sea level, time and position. The groups add up. The old key `factor` is refused |
| `[[growth]]` `factor`, `sed_id`, `light`, `water_motion`, `level_curve`, `time_curve`, `clarity_curve`, `clarity_distance`, `energy_curve`, `orbital_curve`, `map`, `factory` | growth in place: the rate `factor` (m/ka, 0 or more) of sediment `sed_id` times its factors (section 4m): `light` the light law of the depth or `level_curve` vs elevation relative to sea level (m), not both; `water_motion` the supply by moving water under the waves, or `orbital_curve` vs their orbital velocity at the bed (m/s), not both; `energy_curve` vs the power the waves lose (W/m²); `clarity_curve` vs the rate (m/ka) at which sediment that is not grown settles there (`TURBIDITY_MAP`; 0 is clear water), spread over about `clarity_distance` m (default 350, one value for the run); `time_curve`; `map`; `factory` (`"tropical"`, `"cool_water"` or `"mud_mound"`) gives the depth law and the `clarity_curve` where they are not given. With several waves the factor is worked out for each and averaged by its share of the time; in the rest of the time the water is still. A negative `factor` or curve value is refused: `[karst]` dissolves sediment |
| `[[channel]]` `sources`, `time_curve`, `water_curve`, `flood_share`, `ridge_width`, `breakout_height`, `mud_with_sand`, `rock_erodibility`, `open_edge` | rivers from point sources (section 4w): `sources` (required) one row per river: x, y (m), water in flood (m³/s), then the supply of each sediment (m³/s, volume as laid down with pores, long-term mean) |
| `[[turbidity_current]]` `sources`, `event_period`, `event_duration`, `time_curve`, `drag`, `mud_strength`, `mud_erosion`, `full_duration` | turbidity currents (section 4x): `sources` (required) rows: x, y (m), width (m), water (m³/s) and sediment of each type (m³/s with pores), both during an event. `event_period` (ka) from one event to the next and `event_duration` (hours) are required. `time_curve`: factor of water and sediment vs time. `drag` (default 0.004, at least 0.001), `mud_strength` (Pa, default 1), `mud_erosion` (m/s, default 1e-7), `full_duration` (default false). The old keys `event_period` and `event_duration` of `[[channel]]` are refused |
| `[[wave]]` `sources`, `time_curve`, `move_sediment` | waves from the open sea (section 4v): `sources` (required) rows: azimuth the waves come from (degrees clockwise from north), significant height Hs in deep water (m), peak period (s) and, optionally, the share of the time (above 0, at most 1; default 1). The shares of all rows of all groups add up to at most 1; the rest of the time is calm. `time_curve`: factor of the heights vs time. `move_sediment` (default true): the waves move each sediment type toward the profile at balance of its grain size (section 4v); false: they only give wave energy (growth, maps). The old keys `factor` and `sed_factor` are refused |
| `[wave_currents]` `mixing` | longshore current driven by the waves, one table; needs `[[wave]]` (section 4v). `mixing`: constant M of the mixing by breaking waves, ν = M h (D_b/ρ)^(1/3) (Battjes 1975; default 0.5 after Goda 2006; 0: none). The result is a map of the current; sand along the coast comes with `[longshore_drift]`. The old keys `factor`, `sed_factor` and `max_depth` are refused |
| `[longshore_drift]` `active_depth`, `sand_balance` | sand and gravel carried along the coast by the waves, one table, off when absent; needs `[[wave]]` with `move_sediment` and a sediment of at least 0.1 mm (section 4v). `active_depth` (m): depth to which the shoreface moves with the coast; absent or 0: from the heights of the waves. `sand_balance` (m³ per m of coast and year, pores included; negative: a loss): what the coast gives to or receives from the coast beyond the grid; absent: the edges decide it |
| `[overwash]` `width`, `crest_height`, `rate` | storm waves that wash sand over thin bars, one table, off when absent; needs `[longshore_drift]` and cells no wider than `width` (section 4v). `width` (m, default 200): critical width, wider bars stay as they are; `crest_height` (m, default 2): height above the sea to which the top of a bar is built; `rate` (m³ per m of coast and year, default 5): greatest amount washed over |
| `[wave_mud]` `height`, `period`, `critical_stress`, `mud_strength` | waves keep mud (finer than 0.0625 mm) out of shallow water, one table, off when absent; needs a `[[wave]]` group that moves sediment and a sediment finer than 0.0625 mm (section 4v). `height` (m) and `period` (s): mean waves of the coast, significant height in deep water, both or neither (neither: the mean of the `[[wave]]` conditions); `critical_stress` (Pa, default 0.08): up to which mud can rest; `mud_strength` (Pa, default 1): stress that firm mud withstands |
| `[[sheet_flow]]` `factor`, `map`, `time_curve`, `sed_factor`, `plume_length` | unconfined flow from sources over the land: `map` (required) gives the sources, `factor` the water (m³/s) per unit of the map; the water runs downhill, split among the lower neighbours by slope, and carries `sed_factor` × discharge × slope × time (m³ per m³/s, unit slope and ka) of sand of 0.25 mm, and of a class with diameter d (mm) 0.25 / max(d, 0.1) times as much, as in the law of Engelund and Hansen (1967) at the same flow (0.1 mm is a chosen limit), eroding below and depositing (coarsest first) above that; at the sea coarse grains fill the water next to the entry up to sea level and fine ones spread as a plume, `plume_length` (m, default 2000) being the decay length of the finest sediment (others settle faster). `sed_factor` and `plume_length` are one value for all groups |
| `[compaction]` `porosity`, `decay_length`, `grain_density` | mechanical compaction by burial, one table, one value per sediment each: porosity at the surface (0 to below 1) and the depth (m) at which it falls to 1/e of that (φ = φ0·e^(−z/c)); a layer takes the thickness-weighted mean of its sediments. A layer keeps its solid and thins as it goes deeper, after the other processes of the step; it does not swell when erosion unloads it, and buried again it compacts further only below the greatest depth it has had. `grain_density` (kg/m3, one value or one per sediment, default 2650) gives the weight of the deposits, grains and pores full of water, for `[flexure]` and `[salt]`. Typical values for deep burial: sand 0.49 and 3700 m, shale 0.63 and 1960 m, chalk 0.70 and 1400 m; young muds near the surface are looser and compact faster (example 25: 0.75 and 300 m) |
| `[backstrip]` `grain_density`, `mantle_density`, `water_density` | backstripping after the last step, one table (section 4k; needs `[compaction]`): `grain_density` (kg/m3, one value or one per sediment, default 2650), `mantle_density` (default 3300), `water_density` (default 1030) |
| `[synthetic]` `matrix_velocity`, `grain_density`, `porosity`, `decay_length`, `fluid_velocity`, `fluid_density`, `basement_velocity`, `basement_density`, `replacement_velocity`, `datum`, `frequency`, `sample_interval`, `length`, `well_step` | synthetic seismic and wells after the last step, one table (section 4n): `matrix_velocity` (m/s, one value or one per sediment; required), `grain_density` (kg/m3, default 2650), `porosity` and `decay_length` (per sediment; default those of `[compaction]`, required without it; no `decay_length`: constant porosity), `fluid_velocity` 1500 m/s and `fluid_density` 1030 kg/m3 (pore water and sea), `basement_velocity` 4500 m/s and `basement_density` 2600 kg/m3, `replacement_velocity` 2000 m/s (above sea level), `datum` (elevation of time zero, m; default the highest of the final surface and sea level), `frequency` (Ricker peak, Hz, default 30), `sample_interval` (ms, default 2, at most 65), `length` (ms; 0, the default: to the deepest basement plus the wavelet), `well_step` (m, default 0.5) |
| `[[seismic]]` `file`, `x`, `y`, `every`, `depth_migration` | a synthetic seismic line or volume, one table each (needs `[synthetic]`): `file` (`.sgy` or `.segy`, in the folder of the result; required), `x`, `y` (m from the grid origin: a number for the nearest node line, `[min, max]`; absent: the whole grid), `every` (every n-th node, default 1), `depth_migration` (true: also the zero-offset section, its PSPI depth migration and the velocities in depth, section 4n; default false) |
| `[depth_migration]` `depth_step`, `depth`, `velocity_scale`, `reference_spacing`, `max_references`, `padding`, `max_frequency` | settings of the PSPI depth migration of the `[[seismic]]` tables with `depth_migration = true`, one table (needs `[synthetic]`; all optional): `depth_step` (m; default a quarter of the shortest wavelength, Vmin/(4 fmax), rounded down to the mm), `depth` (m below the datum; default the deepest basement plus the wavelet), `velocity_scale` (migration velocity / true velocity, default 1), `reference_spacing` (relative velocity step between the reference velocities, default 0.05), `max_references` (most reference velocities in a depth step, 1–64, default 8), `padding` (extra zero traces, a fraction of the section, 0–4, default 0.25), `max_frequency` (Hz; default where the Ricker spectrum falls to 10⁻³ of its peak, about 3.2 f) |
| `[[well]]` `name`, `x`, `y`, `file` | a synthetic well log at the node nearest to `x`, `y` (m from the grid origin; required), one table each (needs `[synthetic]`): `name` (required), `file` (`.las`, in the folder of the result; default `<name>.las`) |
| `[provenance]` `basement`, `channel`, `turbidity_current`, `growth`, `pelagic`, `bedrock_unit` | provenance tracking, one table (section 4o): the names of the sources (letters, digits and `_`, at most 24; the same name in two places is one source). `basement` (default `"basement"`) the basement, the initial deposits and what is eroded from them; `channel` one name, or one per channel source (all `[[channel]]` groups, in file order; default `channel1`, `channel2`, ...); `growth` one name, or one per `[[growth]]` group (default `"growth"`); `pelagic` (default `"pelagic"`) the pelagic and hemipelagic rain; `bedrock_unit` one name, or one per `[[bedrock_unit]]` (default the `basement` name; a unit with its own name needs its own `fractions`). Not with `continue_from` |
| `[[facies]]` `name`, `water_depth`, `sediments`, `fraction`, `thickness`, `net` | facies classification, one table per class, in order (section 4p): `name` (required; no spaces, commas or slashes), `water_depth` `[min, max]` (m below sea level at the end of the step; negative above it), `sediments` and `fraction` `[min, max]` (part of the deposit made of those grain classes, 1 = SED1, ...; given together), `thickness` `[min, max]` (m, the deposit of the step), `net = true` (a net, reservoir facies; default false). A rule not given always holds; the first class whose rules hold is taken |
| `[[tectonics]]` `factor`, `map`, `time_curve` | vertical uplift / subsidence |
| `[[fault]]` | a kinematic fault (section 4) |
| `[flexure]` `elastic_thickness`, `mantle_density`, `sediment_density`, `water_density`, `tectonic_density`, `youngs_modulus`, `poisson_ratio` | flexural isostasy, one table (section 4b); `elastic_thickness` Te (m) is required, 0 for local (Airy) isostasy. Defaults: 3300, 2300 and 1030 kg/m³, 0 (structural uplift is no load), 7·10¹⁰ Pa, 0.25. With `[compaction]` the deposits weigh what their grains and pore water do, and `sediment_density` is only that of the rock lost |
| `[stream_power]` `erodibility`, `m`, `n`, `runoff`, `transport`, `sediment_erodibility`, `plume_length`, `rain_gradient`, `wind_azimuth`, `windward_factor` | stream-power erosion of the land, one table (section 4c); `erodibility` (above 0) is required. Defaults: m 0.5, n 1, runoff 0.5 m/a, transport 10⁶, sediment_erodibility 1, plume_length 2000 m; orographic rain off (0) |
| `[[bedrock_unit]]` `base`, `erodibility`, `fractions` | a unit of the rock under the deposits, one table per unit (section 4l): `base` (m, a number or a map; required) its base in the frame of the rock, `erodibility` (0 or more; required) the factor on the `[stream_power]` erodibility where it crops out, `fractions` (one per sediment, default the `[sediments]` `base_fractions`) what it sheds when eroded |
| `[hillslope]` `diffusivity`, `critical_slope` | hillslope diffusion of the land, one table (section 4d): `diffusivity` (m²/ka, required), `critical_slope` (m/m; 0 or absent: linear) |
| `[slope_failure]` `critical_angle`, `runout_angle`, `fine_diameter`, `turbidite_angle`, `bedrock`, `submarine_only` | slope failure, one table (section 4e): `critical_angle` (degrees, one per sediment, required), `runout_angle` (degrees, default 2), `fine_diameter` (mm; finer grains run on as turbidity currents; 0, the default: none), `turbidite_angle` (degrees, default 0.5), `bedrock` (the basement may fail too; default false), `submarine_only` (default false) |
| `[tide]` `range`, `factor`, `critical_velocity`, `period`, `open_depth`, `excursion`, `time_curve` | tides, one table (section 4g): `range` (tidal range, m; required, 0: off), `factor` (erosion rate scale, m/ka, required), `critical_velocity` (m/s, one per sediment, required), `period` (h, default 12.42), `open_depth` (the open sea is deeper than this below the mean sea level, m, default 10), `excursion` (tidal excursion, m, default 2000), `time_curve` (factor of the range vs time) |
| `[pelagic]` `rate`, `composition`, `hemipelagic`, `hemipelagic_composition`, `shore_length`, `min_depth`, `full_depth`, `carbonate`, `lysocline`, `ccd`, `time_curve` | pelagic and hemipelagic rain, one table (section 4h): `rate` (pelagic rain, m/ka) and/or `hemipelagic` (rain at the shore, m/ka), one of them required; `composition` (parts of each sediment in the pelagic rain, required), `hemipelagic_composition` (default: `composition`), `shore_length` (m, default 20000), `min_depth` (m, default 0), `full_depth` (m, default 100), `carbonate` (sediments that dissolve, 1 = SED1), `lysocline` (m; 0, the default: `ccd`), `ccd` (m; 0, the default: no dissolution), `time_curve` (factor of the rates vs time) |
| `[organic]` `productivity`, `productivity_map`, `burial_max`, `burial_rate`, `anoxic_efficiency`, `omz_top`, `omz_bottom`, `stagnant_depth`, `dry_density`, `time_curve` | organic matter (TOC), one table (section 4i): `productivity` (primary production, gC/m2/a, required), `productivity_map` (factor of it, a map: `map("file.grid", "NAME")`), `burial_max` (oxic burial at fast deposition, default 0.6), `burial_rate` (cm/ka of half `burial_max`, default 30), `anoxic_efficiency` (burial without oxygen, default 0.3), `omz_top`, `omz_bottom` (oxygen-minimum zone, m of water; 0, the default: none), `stagnant_depth` (m of water below the sill that hold no oxygen; 0, the default: no stagnation), `dry_density` (kg/m3, default 1600), `time_curve` (factor of the productivity vs time) |
| `[salt]` `thickness`, `roof`, `viscosity`, `load_spread`, `salt_density`, `overburden_density`, `water_density` | salt flow, one table (section 4j): `thickness` (salt thickness, m, a number or a map; required), `roof` (overburden on the salt at the start, m, a number or a map; default 0), `viscosity` (Pa s, default 1e19), `load_spread` (m over which the overburden smooths the head, default 500), `salt_density` (kg/m3, default 2200), `overburden_density` (default 2300; with `[compaction]` only of the `roof`: the deposits of the run weigh what their grains and pore water do), `water_density` (default 1030) |
| `[karst]` `rate`, `soluble`, `cover`, `time_curve` | subaerial exposure and karst, one table (section 4f): `rate` (m of soluble sediment dissolved per ka above the sea, required), `soluble` (the sediments that dissolve, 1 = SED1, required), `cover` (m of insoluble sediment that seals the surface, default 1), `time_curve` (factor of the rate vs time, for the climate) |
| `[cementation]` `from`, `to`, `marine_rate`, `marine_depth`, `marine_max_depth`, `meteoric_rate`, `meteoric_depth`, `time_curve` | early cementation, one table (section 4m): `from` (sediments cemented, 1 = SED1) and `to` (the cemented sediment of each, required), `marine_rate` and `meteoric_rate` (part of the grains cemented per ka, 1/ka; one of them required), `marine_depth` (m below the sea floor, default 1), `marine_max_depth` (m of water at most, default 30), `meteoric_depth` (m below the surface, default 10), `time_curve` (factor of both rates vs time) |
| `[checkpoint]` `every`, `times`, `keep` | checkpoints for a restart, one table (section 4q): `every` (a whole number of steps, 1 or more: after steps n, 2n, ...) and/or `times` (ka: after the step that ends within half a step of each); `keep` `"last"` (default: a new checkpoint removes the one this run wrote before) or `"all"`. One of `every`, `times` is required |
| `[stability]` `height_tolerance`, `wave_height_tolerance`, `diffusion_number`, `cap_factor`, `on_limit` | increments of the schemes, one table (section 4r): `height_tolerance` (m, default 0.01: largest estimated height error of an increment of slope dispersion, above 0 and at most 100), `wave_height_tolerance` (m, default 0.1: the same for the waves), `diffusion_number` (largest diffusion number of an increment of hillslope diffusion, above 0 and at most 0.25; absent: its own count), `cap_factor` (factor on every cap of increments and passes, 1 to 1000, default 1), `on_limit` `"warn"` (default) or `"stop"` (stop the run when a cap cut a call short) |
| `[budget]` `file` | grain-class budget, one table (section 4s): `file` (required) the CSV written in every step, one row per process, of the change of each grain class above the basement; the log ends with the totals |
| `[sequence]` | shoreline trajectory and systems tracts (section 4t): `file` (optional) a CSV written in every step; `still_move` (m, default half a cell side) a shoreline move below which the shoreline counts as still; maps `ACCOMMODATION`, `A_TO_S` and `SYSTEMS_TRACT` in every step and a table at the end of the log |
| `[maps]` `erosion` | `erosion = true` writes `EROSION` and `EXHUMATION` with every step (section 5) |
| `[thermal]` `beta`, `rift_end`, `time_constant`, `e0` | thermal subsidence after rifting, one table (section 4b): `beta` (required) a map of the stretching factor (1 or more), `rift_end` (required) the time stretching ended (ka; before or during the run), `time_constant` (ka, default 62800), `e0` (m; default 3200, or 3200·(ρm − ρw)/ρm with `[flexure]`) |

- **Process groups.** Each `[[name]]` table is one group (one channel group,
  one fault, ...); `factor` is required in each. A single group may be written
  `[name]`. A group with factor 0 is off.
- **Curves and tables** (`*_curve`, `sources`, `trace`): rows
  `[[a, b], [c, d], ...]`, or `{ include = "file.toml" }`, a TOML file holding
  one array key (`examples/*/curves/*.toml` use `curve = [...]`). Curves are
  interpolated linearly and hold their first or last value outside their range.
  The first numbers of the rows of a curve must be in ascending order; the run
  stops with `file:line` if one is smaller than the one before. Two rows with
  the same first number are a step: the first gives the value just before it,
  the second the value at and after it.
- **Maps** (`map`, `base`, `base_fractions` entries, ...): a `.grid` file,
  `{ values = [[...], ...] }`, or points in world coordinates (an
  interpreted horizon: X Y Z, CSV or IRAP, resampled on the grid; section
  3): `"top_reservoir.xyz"` or `{ file = "top.xyz", z_factor = -1 }` for
  depths positive down. All maps must have the size of the bathymetry.
- **Paths** are relative to the current folder (the run folder), or to the run
  file's folder when the environment variable `STDSA_RUN_RELATIVE` is set.
- **Checks.** The run stops with `file:line` and a message on an unknown key,
  a wrong type or value name, a missing `factor`, several bathymetry sources,
  maps of the wrong size, or `.grid` header values that disagree with `[grid]`.

## 2. Maps (`.grid`)

One map per file: an optional header, then `NAME =` and NY rows of NX values,
south row first, values west to east. `!` starts a comment.

```
NX = 35
NY = 35
CELLSIDE = 100          ! optional header: NX, NY, CELLSIDE,
XORIGIN = 0             !   XORIGIN, YORIGIN, ROTATION
BATHYMETRY =
 -40.71 -40.81 ...      ! row iy = 0 (south), 35 values
 -40.30 -40.32 ...
 ...
```

- `NX`/`NY` must match the data.
- For the bathymetry map, a header value that `[grid]` does not give is taken
  from the header; a value `[grid]` does give must be equal. Other maps must
  agree with the grid.
- The name (`BATHYMETRY`, `TECTONICS`, ...) is informative: the TOML key says
  what the map is.
- A map may also be a `.gridb` file holding one grid.
- Groups of a process (`[[dispersion]]`, `[[growth]]`, `[[tectonics]]`)
  that have no `map` are uniform (factor 1) where other groups of the
  same process have one.

The grid has nx (west–east) × ny (south–north) nodes; node (ix, iy) is at
x = ix·cellside, y = iy·cellside in model coordinates.

## 3. Surfaces

**Names.** The first surface of a result is `BATHYMETRY`; the surface at the
end of each step is `SURFACE_<time>`, time in ka:

| Time (ka) | Name |
|---|---|
| −45955 | `SURFACE_N45955` |
| 0 | `SURFACE_0` |
| +100 | `SURFACE_P100` |
| +12.5 | `SURFACE_P12p5` (`p` = decimal point) |

**Forecasting.** Time runs forward: a run from `start` ends at
`start + step_count·step_duration`, and future (positive) times are allowed.
Time curves are not extrapolated, so a forecast needs curve points for the
future.
A process takes the mean of its time curve over the step, so a pulse shorter
than a step counts in full; rivers and lakes as well.

**Import.** Instead of a `.grid` map, `[bathymetry] file` can name a file in
world (e.g. UTM) coordinates:

- an IRAP classic ASCII grid (first number `-996`): the defined nodes (null
  9999900), with the IRAP rotation applied;
- otherwise X Y Z text (also EarthVision `.evg`): the first three numbers of
  each line, separated by blanks, tabs, commas or semicolons; lines starting
  with `#` or `!` and header lines are skipped; |z| ≥ 9999900 is null.

Node (ix, iy) is at x = XORIGIN + (ix·cos r + iy·sin r)·CELLSIDE,
y = YORIGIN + (−ix·sin r + iy·cos r)·CELLSIDE, r = rotation clockwise. Without
`xorigin`/`yorigin` the origin is the lowest grid corner of the data; without
`nx`/`ny` the grid covers the data. The points are resampled by linear
interpolation in their Delaunay triangulation (exact integer geometry, so the
result is the same on every platform). Nodes outside the data take the value
of the nearest point; the log gives their count.

**Horizons and fault traces from an interpretation.** Any map of the run
file (a `[[bedrock_unit]] base`, a `[[tectonics]] map`, `initial_tectonics`,
...) can be such a points file too:

```toml
[[bedrock_unit]]
base = { file = "interpretation/cover_base_depth.xyz", z_factor = -1 }
```

and a fault trace (section 4) can be a line of an interpretation export:

```toml
[[fault]]
trace = { file = "interpretation/faults.csv", name = "F1" }
```

The lines are read from

- a CSV or text file with a header naming the columns: `x` (or `easting`,
  `east`, `x_utm`), `y` (or `northing`, `north`, `y_utm`) and the line
  (`name`, `fault`, `fault_name`, `id`, `line`, `polyline`, `segment`,
  `stick`); the rows of one line follow each other (e.g. a Petrel export
  `Fault,X,Y,Z`);
- otherwise X Y [Z] rows, the lines separated by a blank line, a line
  starting with `>` (GMT; the text after it names the line) or a row
  `999 999` (Petrel and IRAP lines).

`name` is the line's name, or its number from 1 (unnamed lines are named
by their number); it may be left out when the file holds one line. Z is
not used: the trace is where the fault meets the surface. The points are
turned into model coordinates with the grid's origin, rotation and cell
side; the log lists every map and trace imported. The grid must be placed
when they are read: with `[bathymetry]` imported from points as well,
give `xorigin`, `yorigin`, `nx` and `ny` in `[grid]` (a `.grid`
bathymetry gives the size, `[grid]` the origin and rotation). Example:
`59_imported_fault_interpretation`.

## 4. Faults

Each `[[fault]]` table is one fault. Its vertical displacement is added to the
tectonic uplift every step, so faults combine with `[[tectonics]]` groups.

| Key | Meaning | Default |
|---|---|---|
| `factor` | slip rate on the fault plane (m/ka); 0 switches the fault off | required |
| `trace` | surface trace, rows `[x, y]` in m (model coordinates), at least 2 points, or a line of an interpretation file in world coordinates, `{ file = "faults.csv", name = "F1" }` (section 3) | required |
| `type` | `"normal"`, `"reverse"`, `"dextral"`, `"sinistral"`, `"rake"` | normal |
| `rake` | degrees, for type `"rake"`: −90 normal, +90 reverse, 180 dextral, 0 sinistral | 0 |
| `dip` | degrees, 0 < dip < 90 | 60 normal, 45 reverse, 70 strike-slip |
| `hw_side` | 1: hanging wall right of the trace direction (first → last point), −1: left | 1 |
| `strike` | reference strike azimuth (degrees from north) for the slip direction | first → last trace point |
| `hw_decay` | e-folding distance of the hanging-wall motion (m) | 4000 |
| `fw_decay` | e-folding distance of the footwall motion (m) | `hw_decay`/2 (strike-slip: `hw_decay`) |
| `fw_ratio` | footwall / hanging-wall motion (dip-slip part); negative = no footwall motion | 0.25 |
| `taper` | along-strike taper: `"elliptical"`, `"bell"`, `"none"` | elliptical |
| `time_curve` | slip-rate multiplier through time | 1 |
| `link_to` | number of another fault (1, 2, ... in file order) this one hard-links to | none |
| `link_threshold` | accumulated slip (m) of this fault at which it links | 0 |
| `lateral` | `true`: the sediment columns also move horizontally with the fault blocks | false |
| `lateral_decay` | e-folding distance (m) of the lateral motion away from the trace; 0: rigid blocks | 0 |
| `profile` | cross-fault profile: `"decay"`, `"inclined_shear"`, `"trishear"`, `"elastic"`, `"fault_bend"`, `"detachment_fold"` | decay |
| `detachment_depth` | inclined shear: depth (m) of the detachment the listric fault flattens into; fault bend: depth of the lower flat; detachment fold: depth of the detachment | 6000 |
| `flat_depth` | fault bend: depth (m) of the upper flat the ramp climbs onto; 0: the ramp reaches the surface | 0 |
| `fold_width` | detachment fold: half-width (m) of the fold | 2 × `detachment_depth` |
| `shear_angle` | inclined shear: angle of the antithetic shear from horizontal (degrees, up to 90 = vertical) | 60 |
| `tip_depth` | trishear, elastic: depth (m) of the upper tip; 0: the fault reaches the surface | 0 |
| `trishear_angle` | trishear: apex angle of the shear zone in front of the tip (degrees) | 60 |
| `propagation` | trishear, elastic: tip propagation / slip (P/S); the tip rises as the fault slips | 0 |
| `bottom_depth` | elastic: depth (m) of the lower edge of the fault | 10000 |

- The rake gives the horizontal motion of the hanging wall relative to the
  reference strike. On each trace segment the part of it normal to the segment
  gives the vertical motion: throw = opening·tan(dip), shared between hanging
  wall 1/(1+r) and footwall r/(1+r), r = `fw_ratio`. Strike-slip gives
  subsidence at releasing bends (pull-apart) and uplift at restraining bends.
- Motion is interpolated along the trace, decays as exp(−distance/decay) away
  from it and tapers to zero at the tips.
- Overlapping faults add up, so two en-echelon faults make a relay ramp
  between them by themselves (soft linkage).
- Hard linkage: once a fault with `link_to` has slipped `link_threshold` m,
  its trace is joined to that of the other fault: where the two overlap along
  strike, a breaching segment runs across the relay ramp from the tip of one
  to the tip of the other. The joined fault keeps the keys of the linking
  fault (slip rate, time curve, taper over the joined length, ...) and the
  other fault stops. The hanging walls must be on the same side, and neither
  trace may lie wholly inside the other along strike. The log gives the time
  of the link. A longer fault usually slips faster: raise `time_curve` after
  the link (example 26). The accumulated slip is not carried over by
  `continue_from`.
- A run that continues an earlier result needs `TECTONICS` in that result.
- Lateral motion (`lateral = true`): the horizontal motion of the rake
  (heave, opening·slip, and the strike-slip part) moves the sediment
  columns, half of it with the hanging wall and half the other way with the
  footwall, tapered like the vertical motion and decaying with
  `lateral_decay`. Each column carries the motion it has not made yet and
  moves by whole cells once that reaches them, keeping its elevation (the
  vertical motion is then added where it arrives). Where columns converge
  (thrusts, motion decaying away from the fault) a node keeps the column
  arriving closest to it and the others are lost (the hanging wall is not
  stacked over the footwall); a node no column reaches keeps a copy of its
  own (the gap opened by heave at the fault is filled by the stretched
  column there; columns are copied in over the grid edge where a block
  moves in). A column never crosses a lateral fault. Motion below half a
  cell over the run moves nothing: with 100 m cells, a normal fault at 1
  m/ka and 60° dip opens only 50 m in 100 ka. The log budget shows the
  volume moved; the result gets `HORIZON_SHIFT`, `HORIZON_DX` and
  `HORIZON_DY` (section 5). The motion not yet made is not carried over by
  `continue_from`.
- Profiles (`profile`) shape the vertical motion across the fault; all use
  the throw, taper and slip of the decay profile:
  - `"decay"`: hanging wall and footwall motion decay as
    exp(−distance/decay).
  - `"inclined_shear"`: a listric fault, dip `dip` at the surface,
    flattening exponentially into a detachment at `detachment_depth`
    (depth(x) = D (1 − exp(−x tan(dip)/D))); the hanging wall collapses by
    simple shear along lines at `shear_angle`. The shear line through a
    point meets the fault where its slope is s; the ground moves along the
    fault there, and all lines keep the same motion across themselves, so
    the subsidence goes as s / (1 + s t), t = cot(`shear_angle`), relative
    to that at the fault: largest there, fading over about D/tan(dip) (a
    rollover). With `shear_angle` 90 it is
    the decay profile with `hw_decay` = D/tan(dip). The footwall keeps the
    decay profile.
  - `"trishear"`: a fault whose upper tip lies at `tip_depth`, with a
    triangular zone of distributed shear (apex `trishear_angle`, centred on
    the fault) above the tip (linear velocity field); the ground over the
    zone folds (fault-propagation fold) instead of breaking. Outside the
    zone the hanging wall moves rigidly (with the hanging-wall decay) and
    the footwall keeps the decay profile. The trace is where the fault
    would reach the surface; the tip lies `tip_depth`/tan(dip) from it on
    the hanging-wall side.
  - `"elastic"`: the surface displacement of a rectangular dislocation in
    an elastic half-space (Okada 1985, Poisson's ratio 0.25), the fault
    running from `tip_depth` to `bottom_depth` along the trace; with a
    taper the trace is cut into 40 patches, each with the slip of its
    middle. Gives footwall uplift and hanging-wall subsidence from one
    formula; `hw_decay`, `fw_decay` and `fw_ratio` are not used, and the
    lateral motion (with `lateral`) is the elastic one too.
  - `"fault_bend"`: a flat–ramp–flat thrust: the sheet slides along a
    lower flat at `detachment_depth`, up a ramp of dip `dip` and onto an
    upper flat at `flat_depth` (0: the ramp reaches the surface). Ground
    over the ramp rises by sin(dip) per m of slip: on the hanging-wall side
    between the surface ends of the two axial surfaces, at
    `flat_depth`·k and `detachment_depth`·k from the trace, with
    k = cot(dip) + tan(dip/2); elsewhere it does not move vertically. With
    `lateral` the sheet moves 1 m per m of slip on the flats and cos(dip)
    over the ramp, so the uplifted ground is carried off the ramp toward
    the foreland (a flat-crested anticline with a back limb and a forelimb
    that moves forward); with `flat_depth` > 0 the footwall side of the
    trace is part of the moving sheet too.
  - `"detachment_fold"`: a fold over a detachment at `detachment_depth`
    with no fault reaching it: the crest (the trace) rises by
    detachment_depth / `fold_width` per m of shortening (conservation of
    area), falling off as a cosine to nothing at `fold_width` on either
    side. With `lateral` the limbs move toward the crest by half the
    shortening each.
  - `propagation` (trishear, elastic; blind faults): the tip rises by
    P/S × slip × sin(dip) as the fault slips, until it reaches the
    surface. The tip depth is not carried over by `continue_from`.
  - The vertical motion is the same for all layers of a column (a fold
    shows in the growth strata deposited over it), unless
    `[structure] fold_layers = true`: then the faults whose profile
    changes with depth (inclined shear, trishear, fault bend, detachment
    fold) move each buried layer by their displacement at its depth. At
    depth d the fault is the same with its tip, flat and detachment d
    shallower and its trace d/tan(dip) toward the hanging wall (the trace
    of a detachment fold stays); below the detachment nothing moves.
    Displacements are computed every `fold_depth_step` m (default 100) and
    interpolated. Each layer thickens or thins by the difference of the
    displacement at its top and base, and the horizons (`HORIZON_SHIFT`)
    move by the displacement at their depth less that of the surface, so
    the older beds, nearer a blind tip, fold more tightly than the growth
    strata above them.
- Thrust sequence (`[thrust_sequence]`): of the faults listed, one at a
  time slips (the others rest, whatever their `time_curve`; the faults not
  listed slip as usual). With `rule = "slip"` each slips `slip` m in the
  order listed, then the next takes over for the rest of the step (the
  last one goes on); list them
  hinterland to foreland for a forward-breaking sequence, foreland to
  hinterland for break-back, and a fault again later in the list to make
  it slip out of sequence. With `rule = "taper"` the faults are listed
  hinterland to foreland and the wedge grows by its critical taper: the
  crest of a thrust is where its uplift per m of slip is at least half the
  largest, its height the mean surface there. When the slope from the
  highest crest to the crest of the next thrust ahead reaches
  `critical_taper` (degrees), that thrust starts; when the slope from the
  highest crest to the front falls below it (the wedge is eroded or
  subcritical), the thrust behind the front with the lowest crest slips out
  of sequence and thickens the wedge; else the front thrust slips. The log
  reports each change. Not carried over by `continue_from`.
- Thrust stacking (`[structure] stack_thrusts = true`, with `lateral`
  thrusts): a fault with a reverse rake carries its hanging wall over the
  footwall instead of stopping the columns at the trace. The columns that
  cross the trace keep moving with the sheet, so the sheet covers its
  footwall by its heave; each footwall column it covers is buried: its
  sediment thickness (above the basement) is added to `FAULT_BURIED` at
  its node, the repeated section under the sheet. A thrust that does not
  slip is crossed by the columns another fault moves, burying nothing.

Examples: `15_halfgraben_lake` (normal fault), `16_thrustfront_wedge` (thrust
with tectonics), `17_releasing_bend_trough` (dextral fault with a releasing
bend), `26_relay_ramp_rift` (two overlapping faults that link), `28_offset_fan_belt` (dextral
fault moving the columns as rigid blocks), `29_listric_rollover_delta`
(inclined shear), `30_blind_thrust_fold` (trishear with tip propagation),
`31_footwall_uplift_gulf` (elastic dislocation), `32_fault_bend_piggyback`
(fault bend with the sheet moving), `33_detachment_fold_growth` (detachment
fold), `34_thrust_range_foreland` (fault bend eroded by stream power),
`35_thrust_load_foredeep` (fault bend loading a flexed plate),
`37_critical_taper_wedge` (thrust sequence by critical taper),
`38_trishear_folded_layers` (folding of buried layers),
`39_thrust_stack_repeat` (thrust sequence by slip and thrust stacking).

## 4b. Flexure and thermal subsidence

Both lower (or raise) the surface through `TECTONICS`, like `[[tectonics]]`,
after the faults, in the middle of each round of a step; the processes of
the second half of the round see the lowered surface.

- **Flexure.** A thin elastic plate over a fluid mantle carries the change of
  load since the start of the run, q = g (ρs Δh + ρw ΔD + ρt ΔT): Δh is the
  net deposit (the surface less the initial one, so erosion unloads), ΔD the
  change of water depth below the sea level of the step and ΔT the
  structural uplift (tectonics and faults, without the flexure and thermal
  subsidence) with ρt = `tectonic_density` (default 0: no load). With
  `tectonic_density` (about 2600 kg/m³) thrust sheets and folds load the
  plate, which bends down under and in front of them (a flexural foreland
  basin, with a small bulge beyond), and the subsidence of normal faults
  unloads it. With
  `[compaction]` the deposits count by their mass, not by ρs Δh: their
  grains (`grain_density`) and the water in their pores, whose porosity is
  that of the greatest depth each layer has had; the water pressed out
  while a layer compacts is no load any more, its grains stay one. ρs is
  then the density of the rock lost only. The deflection w
  (positive down) solves D ∇⁴w + ρm g w = q with D = E Te³ / (12 (1 − ν²)).
  The flexural parameter α = (4D / (ρm g))^¼ (Te 1 km: about 5 km; 5 km:
  about 18 km; 20 km: about 50 km) sets how far a load is spread; Te = 0
  gives local (Airy) isostasy, w = q / (ρm g). The load beyond the grid does
  not change. The plate is solved on its own grid: the model grid with a
  margin of 4α on each side, cells of at least α/16 and at most 160 nodes a
  side (coarser for a stiff plate under a large model), factorised once.
  The water that
  fills the room made by the bending is a load too: the solution is repeated
  until the plate moves less than 1e-6 m. The log gives D, α and the plate.
- **Thermal subsidence** (uniform stretching): after rifting with stretching
  factor β ended at t0, S(t) = E0 r(β) (1 − exp(−(t − t0) / τ)), with
  r(β) = (β/π) sin(π/β). E0 = 3200 m is the subsidence of a water-filled
  basin; with `[flexure]` the default is that of the bare plate,
  3200 (ρm − ρw)/ρm, since the plate then adds the water and sediment loads
  (with the flexure densities). The rate is at most E0/τ, about 0.035 m/ka
  with flexure: over a run of 100 ka it gives metres, not tens of metres.
- A run with either needs no `[[tectonics]]`; the results write `TECTONICS`
  (minus the sum of the two, plus any other tectonics) and the cumulative
  `FLEX_DEFLECTION` and `THERMAL_SUBS` (m, positive down) of each step.
  `continue_from` carries both on: the flexure of the new run is that of
  the load change since its start, added to the deflection of the result
  (the plate is linear); `rift_end` is an absolute time.

Examples: `27_flexural_sag_delta` (Te 1 km, β 1.2 to 2.2, 2 Myr after
rifting), `35_thrust_load_foredeep` (Te 500 m, a thrust sheet as the load).

## 4c. Stream power

`[stream_power]` erodes the land by rivers that every land node feeds:
rain (`runoff`, m/a) runs off each node above sea level, so the discharge Q
(m³/s) of a node grows with its drainage area. The water runs along the
steepest path; depressions are filled to their spill level for the routing
(the water runs on through lakes, where the load settles), and it drains to
the sea (over the grid edges only if the grid has no sea). Each node is
lowered by the detachment-limited incision E = `erodibility` · Q^m · S^n
(m/ka; S slope), times `sediment_erodibility` where deposits lie on the
basement, solved implicitly down the flow paths (stable for long steps: a
node is not cut below its receiver), and at most to the transport capacity
`transport` · Q · S · time (m³, time in ka) of its load. That holds for sand
of 0.25 mm; a class with diameter d (mm) moves 0.25 / max(d, 0.1) times as
easily (Engelund and Hansen 1967 at the same flow; the limit of 0.1 mm is a
choice), as in sheet flow. The eroded basement
gives the basement fractions. Above its capacity the flow deposits,
coarsest first; at the sea the coarse grains fill the water next to the
entry and the fines spread as a plume (`plume_length`), as in sheet flow.
The step is cut into increments of at most 1 m of erosion or deposition.

Dispersion smooths the valleys away if it is strong on land: the examples
give it a small multiplier above sea level. It is the first process of a pass (from the
source of the sediment to its sink; the second pass runs the other way); the log lists the parameters and the budget the volume brought to the
sea and carried over the grid edges (including the plume).

Orographic rain: the runoff of a land node is multiplied by
(1 + `rain_gradient` · h / 1000) · (1 + `windward_factor` · S), each factor
0 at least, h its height above sea level (m) and S the slope of the ground
along the direction the wind blows to (wind from `wind_azimuth`, degrees
clockwise from north): rain grows by `rain_gradient` per km of height,
slopes facing the wind get more and slopes in their lee less.

Examples: `34_thrust_range_foreland` (a range rising over a thrust ramp,
cut into valleys, its debris building fans and the coast),
`35_thrust_load_foredeep`, `36_orographic_range_rain` (wind from the east:
the windward front is cut faster), `37_critical_taper_wedge`.

## 4d. Hillslope diffusion

`[hillslope]` moves the ground of the land down the slopes by soil creep
and slope wash, apart from the rivers (`[stream_power]`) and from the
dispersion, which also acts under water and is usually kept small on land.
Between a land node and each lower neighbour (four neighbours) the flux per
m of width is q = `diffusivity` · S (m²/ka), or, with `critical_slope` Sc,
q = `diffusivity` · S / (1 − (S/Sc)²): the flux grows fast as the slope
nears Sc (the ratio is held below 0.95), so slopes hardly steepen beyond
it. Ground leaves land nodes only; nodes under the sea receive it and keep
it. The step is split so that the explicit scheme is stable. The ground
taken carries the composition of the eroded layers (the basement supplies
its fractions) and is laid down where it arrives; nothing crosses the grid
edges. It runs after stream power (its row in the volume balance is
`hillslope`). Typical diffusivities are 1 to 50 m²/ka.

Examples: `36_orographic_range_rain`, `37_critical_taper_wedge`.

## 4e. Slope failure

`[slope_failure]` lets ground that is steeper than it can stand fail as
slumps and debris flows, on land and under water. A node fails where the
slope to its lowest neighbour (four neighbours) is above its critical
slope, the mean of tan(`critical_angle`) of the sediments weighted by the
composition of its top layer (sand stands steeper than mud). It loses the
ground above the critical slope, down to its deposits only, or into the
basement too with `bedrock = true` (failures thinner than 1 cm are
ignored). The failed mass runs out along the steepest path while the
ground is steeper than `runout_angle`; where it is gentler, each node is
filled until its slope to its lowest neighbour reaches `runout_angle` and
the rest moves on, so the mass comes to rest as a lobe. With
`fine_diameter` > 0 the grains finer than it run on as a turbidity
current, the same way, down to `turbidite_angle`, and settle as a thin
sheet beyond the lobe. A scar steepens the slope above it, so failure
retreats upslope: the nodes are visited from the highest down, in passes
that repeat until nothing fails (at most 100; the log warns when the limit
is reached). With `submarine_only = true` only nodes under the sea fail.
Nothing crosses the grid edges. It runs after growth in a forward pass
(the log gives the volume moved, the number of node failures and
the part carried on by turbidity currents), and
`SLOPE_FAILURE_MAP` holds the thickness each node lost (< 0, scar) or
gained (> 0, lobe or turbidite) in the step. Subaqueous critical angles
are about 30 to 35 degrees for gravel, 20 to 30 for sand and a few
degrees to about 10 for mud.

```toml
[slope_failure]
critical_angle = [30, 20, 8]  # degrees: gravel, sand, mud
runout_angle = 2              # debris flows stop on gentler ground
fine_diameter = 0.05          # mm: finer grains run on as turbidity currents
turbidite_angle = 0.3
```

Example: `40_fan_delta_collapse`.

## 4f. Subaerial exposure and karst

`[karst]` dissolves the soluble sediments (the carbonates) of the ground
above the sea. The time each node spends above the sea in a step is
measured on the sea-level curve, at 10 levels through the step, so short
lowstands inside a step count. While exposed, the node loses `rate` m of
soluble sediment per ka (times the mean of `time_curve` over the step),
from the top down; the insoluble grains of the dissolved layers stay as a
residue. Insoluble sediment shields what is under it: dissolution stops
at the layer below `cover` m of insoluble sediment, so a clastic cover or
a thick residue (terra rossa) seals the surface. Only deposits dissolve,
not the basement. What is dissolved leaves the model in solution: the
budget row `karst` only lowers. It runs after slope failure, before
cementation (section 4m). `EXPOSURE_MAP` holds the time (ka) each node was
above the sea in the step and `KARST_MAP` the thickness it lost (m).
Karst denudation rates are about 0.01 to 0.1 m/ka, highest in humid
tropical climates.

```toml
[karst]
rate = 0.1      # m of soluble sediment dissolved per ka above the sea
soluble = [4]   # the carbonate
cover = 0.5     # m of insoluble sediment that seals the surface
```

Example: `41_karst_cycle_platform`.

## 4g. Tides

`[tide]` makes tidal currents from the tidal prism, erodes where they
are fast and lets the load settle where the water is quiet. The water
rises and falls by `range` m around the mean sea level every `period` h.
Each node under high water stores a prism, the water it takes between
low and high water. The prisms drain to the open sea (nodes deeper than
`open_depth` below the mean sea level, or else the wet nodes on the grid
edges). Friction holds the flow back: per metre of width it goes as h²
times the slope of the water surface (friction linear in the speed, h the
mean water depth), and what leaves a node is what it stores. This is one
linear system for the water surface (after Rinaldo et al. 1999). The flow
uses the whole width of an estuary and gathers where it is deep. Water
that high water does not join with the open sea has no tide. The peak
velocity is pi/2 times the mean flow over half a period divided by the
mean water depth, at most sqrt(g h); none is modelled in the open sea. Where it is above the
critical velocity uc of a sediment, the grains are eroded at
`factor` × f × (u²/uc² − 1) m/ka (f its fraction in the top layer), but
not below the depth at which the peak flow would just reach uc: the
channels come to fit the prism they carry. The load spreads over the wet
nodes (a diffusion over the tidal `excursion`) and settles where u is
below uc, faster for faster-settling grains: sand stays near the
channels and mud builds the flats up towards high water. Nothing leaves
the model (budget row `tides`, net 0). It runs after the rivers.
`TIDE_VELOCITY_MAP` holds the peak velocity (m/s). Critical velocities
are about 0.2 m/s for mud, 0.3 to 0.5 m/s for sand and 1 m/s or more for
gravel; tidal ranges above 4 m are macrotidal.

```toml
[tide]
range = 4                          # m
factor = 0.02                      # m/ka
critical_velocity = [1.0, 0.35, 0.2]  # m/s: gravel, sand, mud
```

Example: `42_macrotidal_estuary`.

## 4h. Pelagic and hemipelagic rain

`[pelagic]` lays down the background rain of plankton tests and fine
clay from the water column. Under the sea every node gains, per ka,
`rate` m of the `composition` (the pelagic rain) and `hemipelagic` m of
the `hemipelagic_composition` at the shore, falling off as
exp(−distance / `shore_length`) with the distance to the nearest land
(a chamfer distance; with no land in the grid there is no hemipelagic
rain). Both are scaled by the water depth: none above `min_depth`, all
below `full_depth`, linear in between. The `carbonate` sediments of the
rain dissolve on the way down: their part falls linearly from all at the
`lysocline` to none at the `ccd`. Depths are at the mean sea level of the
step, and the rates are multiplied by `time_curve`. It runs after growth
and before slope failure. The rain is a source: the budget row `pelagic`
only gains. `PELAGIC_MAP` holds the thickness laid down in the step (m).
Pelagic rates are about 0.001 to 0.05 m/ka (1 to 50 m/Ma), hemipelagic
rates on continental slopes 0.05 to 0.5 m/ka; the CCD lies at about 4 to
5 km in today's oceans and was shallower in the past.

```toml
[pelagic]
rate = 0.03                   # m/ka
composition = [0, 0.2, 0.8]   # sand, clay, carbonate ooze
hemipelagic = 0.3             # m/ka at the shore
hemipelagic_composition = [0, 1, 0]
shore_length = 2500           # m
min_depth = 20                # m
carbonate = [3]
lysocline = 900               # m
ccd = 1400                    # m
```

Example: `43_pelagic_drape_ccd`.

## 4i. Organic matter (TOC)

`[organic]` gives the organic carbon content (TOC, weight %) of the
sediment laid down in each step, a source-rock indicator. The surface
water fixes `productivity` gC/m2/a (times `productivity_map` and
`time_curve`); the flux that reaches a floor under h m of water is
J = P / (0.0238 h + 0.212) (Suess 1980), and no more than P in water
shallower than about 33 m, where that fit does not hold. The part of it that is buried
depends on the sedimentation rate S of the step (cm/ka) and on the
oxygen of the bottom water: with oxygen it is
`burial_max` · S² / (S² + `burial_rate`²), without it
`anoxic_efficiency` · S / (S + 1), or the oxic part if that is more.
Floors laid down at less than 0.2 cm/ka keep none. The bottom-water
oxygen (0 to 1, `OXYGEN_MAP`) is 0 between `omz_top` and `omz_bottom` m
of water and falls linearly to 0 in water trapped below the spill level
of its basin: none more than `stagnant_depth` m below it. The buried
carbon over the dry mass of the step's net deposit (`dry_density`) is
`TOC_MAP` (0 where nothing was laid down). It runs last in each step and
changes neither the surface nor the columns: the budget row `organic` is
zero. Typical values: open-ocean productivity 50–150, upwelling zones
250–500 gC/m2/a; TOC of oxic shelf muds 0.5–2 %, of anoxic basins 2–15 %.

```toml
[organic]
productivity = 250            # gC/m2/a
stagnant_depth = 100          # m below the sill: anoxic
```

Example: `44_silled_basin_source_rock`.

## 4j. Salt

`[salt]` puts a layer of salt under the model, `thickness` m thick under
`roof` m of overburden (numbers or maps), that flows as a viscous fluid
and moves the ground above it: salt-withdrawal minibasins under the
depocentres and diapirs and salt walls where the roof is thin. The
overburden b (`SALT_ROOF`) is the roof plus the net deposit since the
start of the run. The salt flows along the gradient of its head
φ = z − b + (ρo b + ρw w) / ρs (z the surface, w the water depth) as a
thin layer between fixed walls, q = −(ρs g h³ / 12 μ) ∇φ, with h the salt
thickness (`SALT_THICKNESS`) and μ the `viscosity`; the head at the start
of each step is smoothed over `load_spread` m, the bending strength of the
overburden, so the salt does not gather in bumps narrower than that.
With `[compaction]` the deposits press with their mass (grains and pore
water, section 4b) in place of ρo times their thickness. No
salt crosses the grid edges. The change of h raises or lowers the
surface and the layers above it: it is part of `TECTONICS` and of the
budget row of the structure, and runs after the faults and before the
thermal subsidence (any structure part turns on `TECTONICS`). Under a
sloping floor the salt also flows downslope (gravity spreading). The step
is cut into sub-steps short enough for the thickest salt; when more than
20000 are needed the run stops (raise the viscosity or use
`[time] rounds`). Salt viscosities are about 1e17 to 1e20 Pa s;
young overburden is about as dense as salt (2000–2400 kg/m3), so a thin
roof and the load of the depocentres drive the flow. A run that
continues from a result with salt takes `SALT_THICKNESS` and `SALT_ROOF`
from it.

```toml
[salt]
thickness = "maps/salt.grid"  # m
roof = "maps/roof.grid"       # m of overburden at the start
viscosity = 1e17              # Pa s
load_spread = 500             # m
```

Example: `45_salt_withdrawal_minibasins`.

## 4k. Backstripping

`[backstrip]` (with `[compaction]`) takes the deposits of the run apart
after the last step. For the end of each step k it keeps the layers laid
down up to k (those still in the column at the end; what later erosion
took is lost, as in a well), strips the younger ones off and moves each
layer back up to the surface: it keeps its solid and takes the thickness
the `[compaction]` porosity law gives at its depth at time k
(`BACKSTRIP_THICKNESS`, the decompacted thickness S). With the mean
bulk density ρs of the column (grains of `grain_density` and pore water),
the column is replaced by water in local (Airy) isostasy:

Y = S (ρm − ρs) / (ρm − ρw) + W − ΔSL ρm / (ρm − ρw),

W the water depth at time k as the run had it (sea level less the
surface with its `TECTONICS`; negative on land) and ΔSL the sea-level
change since the start of the run. `BACKSTRIP_SUBSIDENCE` is Y less its
value at the start: the tectonic subsidence since the start (m, positive
down), what the basement would have done with no sediment load and no
sea-level change. It is the water-loaded subsidence: a driving
subsidence T (`[[tectonics]]`, faults, thermal) under local isostasy
gives Y = T ρm / (ρm − ρw), about 1.45 T. With `[flexure]` of an elastic
plate (Te > 0) the load is carried regionally, which a backstrip of each
column on its own does not see; erosion of the basement (an uplifted
footwall, a river valley cut into the upland) unloads the plate without a
record in the deposits. Both are left in `BACKSTRIP_SUBSIDENCE`, as in a
backstrip of real wells. The thickness of each layer is taken back
assuming it swells as it is unloaded, though the forward compaction does
not (`[compaction]`, section 1); with lateral motion of faults each
column is backstripped with the water depths of the nodes it was at.

```toml
[backstrip]
grain_density = 2650   # kg/m3, one value or one per sediment
mantle_density = 3300  # kg/m3
water_density = 1030   # kg/m3
```

Example: `46_backstripped_shelf_margin`.

## 4l. Bedrock units

`[[bedrock_unit]]` tables divide the rock under the deposits (the
basement, layer 0) into units, such as a layer cake of sandstones and
shales or a granite body in schists. Each has a base, a number or a map
(m), in the frame of the rock: the elevation it had at the start of the
run, which uplift and subsidence (`TECTONICS`, faults, flexure) carry with
the rock. At each step, before the transport processes, the unit at a node
is the one with the highest base at or below the top of the rock there
(the surface less the deposits and the `TECTONICS`); where two bases are
equal the first listed wins. Below all bases the rock keeps the
`[sediments]` `base_fractions` (unit 0). A unit sets:

- `erodibility`: the factor on the `[stream_power]` erodibility of the rock
  where it crops out (deposits keep `sediment_erodibility`): above 1 a
  weak rock, below 1 a hard one, 0 a rock rivers do not cut;
- `fractions`: what it sheds when any process erodes it (stream power,
  `[[sheet_flow]]`, tides, slope failure with `bedrock = true`): one value
  per sediment, normalized.

The unit map is written as `BEDROCK_UNIT_MAP` (1, 2, ... in file order, 0
below all). The units are fixed in the rock: lateral motion of faults
does not move them, and the rock under a moved column is the unit at its
new node. Without `[stream_power]` only their fractions are used (a
warning says so).

```toml
[[bedrock_unit]]  # weak shale
base = "maps/shale_base.grid"  # m, at the start of the run
erodibility = 4                # x [stream_power] erodibility
fractions = [0, 0.1, 0.9]      # what it sheds

[[bedrock_unit]]  # hard sandstone below it
base = "maps/sand_base.grid"
erodibility = 0.15
fractions = [0.1, 0.8, 0.1]
```

Example: `47_cuesta_scarp_retreat`.

## 4m. Growth, carbonate factories and cementation

**Growth in place.** Each `[[growth]]` group adds its sediment at
`factor` times the factors below. The thickness of a node follows from the
exact solution of dh/dt for curves of straight pieces, as its depth, the
sea level, `time_curve` and the motion of `[[tectonics]]` change within
the step; the motion of faults, salt and flexure goes on as in the last
step. Growth stops at the sea surface. Where the structure moves after the
other processes, sinking makes no room above the sea until the next step.

*Light.* `light = { extinction = 0.08, surface = 2000, saturation = 200,
tidal_depth = 1 }` (these are the defaults; `light = {}` takes them all):
the factor at depth d (m) is

    tanh((surface / saturation) e^(−extinction d)) · min(1, d / tidal_depth)

(Bosscher and Schlager 1992). `extinction` is the loss of light in the
water (1/m, 0.04 to 0.16 in their data), `surface` the light at the
surface and `saturation` the light the organisms need (µE/m²/s, 50 to
450). Over the last metre below the sea growth fades to 0, as the tides
leave the reef dry for part of the time (an assumption).

*Moving water.* `water_motion = { full_transfer = 25, still_water = 0.05,
roughness = 0.16 }` needs `[[wave]]`. Reef organisms live on matter that
the water brings to them. The speed S at which it reaches a rough bed under
waves is S = u* / (Re^0.2 Sc^0.6), with the friction velocity u* of the
waves (Swart 1974), Re = u* k / ν of the `roughness` k (m) and Sc = 526
(Falter et al. 2004). The factor is still_water + (1 − still_water) ·
min(1, S / full_transfer), S in m/day. That growth follows S in a straight
line is an assumption. The reef slows the waves only if its grains are
rough too: `[sediments]` `roughness`.

*Clear water.* The sediment that is not grown and settles under water in
the step is spread by R − L²∇²R = q, with L the `clarity_distance` and q
the rate at each node (m/ka). It does not pass over land and its amount is
kept. `clarity_curve` turns R into a factor.

Growth is worked out after the waves in each (sub-)step, with the waves
that the bed had before it. Where a reef shelters its lagoon, shorten the
steps or use `[time] rounds` until the result stays the same.

**Factory presets.** `factory` in a `[[growth]]` group gives its
`level_curve` (factor vs elevation above sea level) and `clarity_curve`
(factor vs turbidity, m/ka) for one of the three carbonate factories of
Schlager (2003); what the group gives itself wins. `factor` stays the
group's own (typical maxima: tropical about 1 m/ka, cool-water 0.1-0.3,
mud mound 0.2-0.5). The presets are a starting point; wave energy is not
part of them (`water_motion`, or `orbital_curve` and `energy_curve`, are
left to the run).

| `factory` | Grows | `level_curve` | `clarity_curve` |
|---|---|---|---|
| `"tropical"` | photozoan reefs and shoals: light-dependent | `light` with its defaults: 0.97 at 20 m, 0.72 at 30 m, 0.18 at 50 m | 1 in clear water, 0.2 at 0.1 m/ka, 0 from 0.3 m/ka |
| `"cool_water"` | heterozoan skeletal sand: light-independent | 0.5 at 5 m, 1 from 15 to 40 m, 0.4 at 150 m, 0 below 250 m | 0.3 at 0.5 m/ka, 0 from 1.5 m/ka |
| `"mud_mound"` | microbial micrite: below the agitated water | 0 above 10 m, 1 from 50 to 120 m, 0.5 at 200 m, 0 below 300 m | 0.2 at 0.2 m/ka, 0 from 0.5 m/ka |

Each factory grows its own sediment (`sed_id`); a growth `map` can place
mud mounds on patches.

**Cementation.** `[cementation]` turns the grains of the sediments in
`from` into the cemented sediments in `to` (one each) near the surface:
marine cement in the top `marine_depth` m of the deposits while the water
is at most `marine_max_depth` m deep (where deposition is slow a layer
stays longer in the zone: hardgrounds), meteoric cement in the top
`meteoric_depth` m while the node is above the sea. The time a node spends
in each setting is measured on the sea-level curve (10 levels through the
step); over a time t the part 1 − e^(−r t) of the uncemented grains in the
zone is cemented (r the rate times `time_curve`), a layer partly in the
zone in proportion. Thickness and the surface do not change; the cemented
grains take the properties of their sediment: give it a large diameter so
that transport hardly moves it (a 10 m diameter is 10 000 times harder to
move than 1 mm carbonate sand), a low porosity in `[compaction]`, and list it
in `[karst]` `soluble` or not. It runs after karst. `CEMENT_MAP` holds the
thickness cemented in the step (m); `CEMENT_FRACTION`, written after the
last step, the cemented part of the deposit of each step at the end of
the run.

```toml
[sediments]
diameters = [2, 0.25, 0.02, 1, 1e4]  # mm; SED5: cemented carbonate
base_fractions = [0, 0.3, 0.7, 0, 0]

[[growth]]
factor = 1           # m/ka
sed_id = 4
factory = "tropical"

[cementation]
from = [4]
to = [5]
marine_rate = 0.02   # 1/ka
meteoric_rate = 0.05 # 1/ka
```

Examples: `48_carbonate_factory_ramp`, `49_cemented_platform_top`.

## 4n. Synthetic seismic and wells

`[synthetic]` turns the final sediment columns into velocity and density
after the last step and writes synthetic seismic (`[[seismic]]`, SEG-Y)
and synthetic wells (`[[well]]`, LAS) into the folder of the result
(`src/model/synthetic.cxx`, `src/io/seismic_files.cxx`). It does not
change the run or the result file.

Each layer of a column (one per step) gets:

| Property | From |
|---|---|
| porosity φ | mean over the layer of φ0·e^(−z/c), z the depth below the final surface, φ0 and c the thickness-weighted means of its sediments (`porosity`, `decay_length`, by default those of `[compaction]`; without `decay_length` φ = φ0) |
| matrix velocity Vm, grain density ρm | Vm: harmonic (time-average) mean of the sediments' `matrix_velocity`; ρm: their mean, both weighted by thickness |
| density | ρ = φ ρf + (1 − φ) ρm |
| P-wave velocity | Raymer–Hunt–Gardner V = (1 − φ)² Vm + φ Vf up to φ = 0.37; Wood's suspension 1/(ρV²) = φ/(ρf Vf²) + (1 − φ)/(ρm Vm²) from φ = 0.47; slowness linear in φ in between (Raymer et al. 1980) |

The acoustic impedance is I = ρV and the reflection coefficient at the top
of a layer R = (I_below − I_above)/(I_below + I_above): the sea above the
deposit (on land the first layer itself, no reflection), the basement
(`basement_velocity`, `basement_density`) below it. The two-way time t is
counted from `datum`: `replacement_velocity` above sea level, the fluid
velocity in the water, then the layers (2h/V each). A trace is Σ R·w(t −
t_R) with the zero-phase Ricker wavelet w(s) = (1 − 2(πfs)²)·e^(−(πfs)²)
placed at the exact time of each interface: normal incidence, no
multiples, no transmission loss, no attenuation. Layers thinner than about
a quarter of the wavelength (V/4f) are not resolved, as in real seismic.

```toml
[synthetic]
matrix_velocity = [5500, 5500, 3500]  # m/s: gravel, sand, mud
grain_density = [2650, 2650, 2700]
basement_velocity = 2400
basement_density = 2100
frequency = 250                       # Hz (high-resolution shelf seismic)
sample_interval = 0.25                # ms
well_step = 0.1                       # m

[[seismic]]                           # a west-east line
file = "dip_line.sgy"
y = 5000

[[well]]
name = "W3_slope"
x = 14000
y = 5000
```

**SEG-Y** (revision 1): 3200-byte textual header (40 lines, EBCDIC) with
the wavelet, sampling, datum and the header bytes used; 400-byte binary
header (sample interval in µs, samples per trace, format 5 = IEEE float,
metres); then per trace a 240-byte header and its samples, all
big-endian. Trace header bytes (from 1): 1–8 trace sequence, 9–12 and
189–192 inline = grid row (1 = south), 13–16 and 193–196 crossline = grid
column (1 = west), 21–24 CDP, 45–48 surface elevation (scalar −100 at
69–70), 73–88 and 181–188 world X and Y (`XORIGIN`, `YORIGIN`, `ROTATION`;
scalar −100 at 71–72), 115–118 samples and interval. Any seismic program
(e.g. OpendTect, Python `segyio`) reads it.

**LAS** (2.0): depth below the final surface every `well_step` metres down
to the basement. `~Well` gives `WELL`, `X`, `Y` (world), `BASE` (deposit
thickness, m), `TBASE` (two-way time of the basement, ms), `DATUM` and
`SEA` (final sea level). Curves: `DEPT` (m), `ELEV` (m), `TWT` (ms),
`AGE` (ka, the end of the step that laid the layer down; null for the
layers of a run continued from), `PHI`, `VP` (m/s), `RHOB` (kg/m3), `AI`
(10³ kg/m²/s), `SYN` (the synthetic trace at that time: a well tie), and
`SED1`… (fraction of each sediment), with `[provenance]`
`PROV_<NAME>` (fraction from each source, section 4o) and, with
`[[facies]]`, `FACIES` (the class of the layer, section 4p; `~Well`
then lists the classes as `FAC1`, `FAC2`, ... with their names). Null:
−999.25.

Example: `52_synthetic_seismic_margin`.

**Zero-offset modelling and depth migration.** With `depth_migration =
true` a `[[seismic]]` table also writes, next to its file,
`<name>_zero_offset.sgy`, `<name>_depth.sgy` and `<name>_velocity.sgy`
(`src/model/pspi.cxx`). The section (or volume) is sampled every
`depth_step` metres down from the datum; each depth step of each trace
gets the mean slowness of what lies in it (replacement velocity above
sea level, water, the layers, the basement), so that vertical times are
those of the convolution trace, and the reflectors of the trace are put
at their depths.

- **Zero-offset section** (exploding reflector): at time zero every
  reflector sends up its reflection coefficient times the wavelet; the
  wave field goes up at half the velocity (one-way times are then
  two-way times) and is recorded at the datum. Unlike the convolution
  trace (vertical rays only) it has the diffractions of edges and steep
  flanks and the true time geometry of dipping and curved reflectors.
  Where the layers are flat both are the same.
- **Depth image** (`_depth`): the zero-offset section continued down
  again, with the velocities times `velocity_scale`, and imaged at time
  zero: a reflector comes out at its depth with its reflection
  coefficient as amplitude, the wavelet stretched into depth. Velocity
  pull-ups and push-downs of the time section are gone; with
  `velocity_scale` ≠ 1 the image is too deep (above 1) or too shallow.
- **Velocities** (`_velocity`): the true interval velocity of each depth
  step (m/s), not scaled.

Both directions use **PSPI** (phase shift plus interpolation; Gazdag and
Sguazzero 1984), one frequency at a time, over each depth step dz:

| Step | |
|---|---|
| thin lens | P(x) · e^(∓iω 2 s(x) dz), s(x) the slowness of each trace |
| phase shift | Fourier transform over x (and y); for each reference slowness s_j: e^(∓i (k_z,j − 2ω s_j) dz), k_z,j = √((2ω s_j)² − k²); evanescent waves (k > 2ω s_j) removed; inverse transform |
| interpolation | each trace: linear in slowness between the two references around its own |

The references are spaced evenly in slowness between the least and the
greatest slowness of the depth step, at most `reference_spacing` apart
in relative velocity and at most `max_references` of them (a step with
one velocity needs one: the exact phase shift). The traces are padded
with zero traces to a power of two at least (1 + `padding`) times their
number, and the field is damped in the padding at each step so that
waves leaving the section do not come back in on the other side; the
time axis is padded to a power of two at least twice the trace length.
The wavelet spectrum is that of the Ricker wavelet, (2/√π) f'²/f³
e^(−(f'/f)²); frequencies up to `max_frequency` are used (and below the
Nyquist frequency of `sample_interval`). The traces of the depth files
have `depth` / `depth_step` + 1 samples; their sample interval field
holds `depth_step` in mm (the textual header says so). Limits: one-way
wave equation (no multiples, no turning waves), zero offset, spatial
aliasing where dips are steeper than about asin(V / (4 fmax Δx)) with Δx
the trace spacing (the grid's `cellside` times `every`). The frequencies
run at the same time in an OpenMP build (`-DSTDSA_OPENMP=ON`), with the
same result.

```toml
[depth_migration]          # optional: the defaults suit most runs
velocity_scale = 1

[[seismic]]
file = "dip_line.sgy"
y = 5000
depth_migration = true     # also dip_line_zero_offset.sgy, _depth, _velocity
```

Example: `61_pinnacle_depth_imaging` (velocity pull-up under carbonate
pinnacles in time, flat again in depth; a dip line and a 3-D cube).

## 4o. Provenance

`[provenance]` tags the sediment with where it came from
(`src/model/provenance.cxx`). Every place sediment enters the model is a
source with a name:

| Source | Default name | Sediment |
|---|---|---|
| the basement | `basement` | the basement layer (`base_fractions`), the initial deposits and all that is eroded from them (by any process) |
| each channel source | `channel1`, `channel2`, ... | the sediment of its row of `sources` |
| each source of `[[turbidity_current]]` (key `turbidity_current`) | `turbidity1`, `turbidity2`, ... | the sediment of its row of `sources` |
| each `[[growth]]` group | `growth` | the sediment it grows |
| the pelagic rain | `pelagic` | the pelagic and hemipelagic rain (`[pelagic]`) |
| each `[[bedrock_unit]]` | the basement name | what the unit sheds when eroded (a named unit needs its own `fractions`) |

Sources with the same name are one source: `channel = ["axial",
"footwall", "footwall"]` makes two sources of three channel sources.
Sheet flow, stream power, hillslope diffusion, slope failure, tides and
the other processes have no source of their own: they move what they
take up, with its names.

Each grain class is carried as one copy per source (copy t of class k is
sediment k·g + t of the columns, g the number of sources). The copies of
a class have the same diameter and every setting of the class
(compaction, cementation, critical angles and velocities, synthetic
rock properties, ...); the processes move them together and split them
in proportion, so the run is the run without `[provenance]` to roundoff
(processes that pick channel paths or flow routes from the surface,
sensitive to roundoff, may differ a little in detail).

```toml
[provenance]
basement = "bedrock"                 # the basement and what is eroded
channel = ["axial", "footwall", "footwall", "dipslope"]
```

The result keeps the sediments of the run (`SED1`, ... summed over the
sources) and adds, with every step, `PROV_<NAME>` (the name in capitals):
the part of the deposit of the step (the top layer; where the step left
none, the topmost layer with sediment) that came from the source; the
parts sum to 1. The log lists the sources at the start and, at the end,
the volume (km3) and part of the deposit from each. Synthetic wells log
`PROV_<NAME>` with depth (section 4n), and a `[[measure]]` may count
only some sources (`sources`, section 7).

Example: `53_rift_provenance_fans`.

## 4p. Facies, net-to-gross and net bodies

`[[facies]]` tables class the deposit by user rules
(`src/model/facies.cxx`). At the end of every step the deposit of the
step at each node (all the layers the step added) gets the first class,
in file order, whose rules it meets:

| Rule | Holds when |
|---|---|
| `water_depth = [min, max]` | sea level less the surface at the end of the step (m) is in the range (negative: above sea level) |
| `sediments = [...]`, `fraction = [min, max]` | the part of the deposit made of those grain classes is in the range |
| `thickness = [min, max]` | the deposit of the step (m, as compacted at the end of the step) is in the range |

A class without rules always holds (a catch-all for the last class). A
deposit that meets no class, and a node where the step left none, gets
class 0. The class stays with the layer for the rest of the run: it moves
with the columns (lateral motion of faults), is not changed by later
compaction or partial erosion, and goes when the layer is eroded away.
With `[provenance]` the rules count the grain classes summed over the
sources. Layers of a run continued from are class 0. The classes only
read the run: the result is the run without `[[facies]]` plus the maps
below.

```toml
[[facies]]
name = "shoreface"
water_depth = [0, 10]       # m below sea level
sediments = [1, 2]          # gravel and sand
fraction = [0.5, 1]
net = true                  # a reservoir facies

[[facies]]
name = "offshore_mud"       # no rules: everything else
```

Classes with `net = true` are the net facies. After the last step their
layers are joined into bodies: two net layers touch when they follow each
other in a column (empty layers between them do not part them) or lie in
neighbouring columns (west-east or south-north) and overlap in elevation
(sand against sand across a fault counts). The bodies are ranked by
volume.

Written with every step: `FACIES`, the class of the deposit of the step
(0: none). After the last step: `NET_TO_GROSS` (net thickness / deposit
thickness, 0 where there is no deposit), `NET_THICKNESS` (m),
`CONNECTED_FRACTION` (the part of the net thickness at the node that is
in the largest body; 0 where there is no net) and `NET_BODY` (one grid
per step: the rank of the body of the deposit of the step, 1 the largest;
0 not net). The deposit is everything above the basement, the layers of
a continued run included. The log gives the volume (km3) and part of the
deposit of each class, the net volume and net-to-gross, the number of
bodies (and how many hold 1 % of the net or more) and the volume and part
of the net of the largest. Synthetic wells log `FACIES` with depth
(section 4n).

Example: `54_shoreface_facies_cycles`.

## 4q. Checkpoints and restarts

A `[checkpoint]` table writes the full state of the run at chosen steps,
and `STDSA --restart` continues the run from it
(`src/model/checkpoint.cxx`):

```toml
[checkpoint]
every = 15         # after steps 15, 30, 45, ...
times = [100]      # and after the step that ends at 100 ka
keep = "all"       # "last" (default): only the newest is kept
```

The checkpoint after step k is `<result>_<k>.ckpt` next to the result
(`output/result_15.ckpt` for `output/result.gridb`). It holds the sediment
columns, the surface and every map of the state, and the state each
process carries from step to step: river courses,
fault slip, linkage and the traces of linked faults, thrust sequence,
flexure, salt thickness, horizons, facies classes, budgets, the record
of the explicit schemes (section 4r) and the grain-class constants of the
run. It also holds the length of the result
file written up to it and a hash of those bytes. Writing checkpoints does
not change the result. A checkpoint is about the size of the sediment
columns, so it grows with the steps (17 to 59 MB in example 55). It is
written to a temporary file and renamed, so a stopped run leaves no
broken checkpoint.

```
STDSA --restart output/result_30.ckpt run.toml
```

reads the run file, builds the set-up as a new run would, and checks:

- the run file and `--set` values are the ones that wrote the checkpoint;
  only `[time]` `step_count`, `[checkpoint]` and `output` may differ;
- the run has at least as many steps as the checkpoint;
- the result file starts with the bytes written up to the checkpoint;
- the initial state is the one at the start of the result, which catches
  a changed map or curve file that the run reads;
- the checkpoint is whole (its length and a hash of its content).

Any of these failing stops the run with a message, and nothing is
changed. Otherwise the result file is cut back to the checkpoint and the
run goes on from the next step. The result and the files written after
the run (wells, seismic, exports) are byte for byte those of the run
without a stop. A larger `step_count` continues a finished run, from its
last checkpoint, to a later time: the same as a run with that many steps
from the start. The result file and its checkpoints may be moved together
(`--set output=...` for the new place).

The checkpoint file is binary, little-endian, with a 64-byte header:

| Bytes | Content |
|---|---|
| 8 | `STDSACKP` |
| 4 | version (9; others are refused) |
| 8 | fingerprint of the run file (a hash of its keys and values after `--set`, without `step_count`, `[checkpoint]` and `output`) |
| 4 | step k (int32) |
| 8 | time at the end of step k (ka, float64) |
| 8 | length of the result file at the checkpoint (bytes) |
| 8 | hash of those bytes |
| 8 | length n of the state (bytes) |
| 8 | hash of the state |
| n | the state: named parts, each followed by its values |

The hashes are 64-bit FNV-1a.

Limits: a restart needs the same program build (same compiler and
options), as the binary state is not portable between builds. Input
files are checked only through the initial state they give: a change
that leaves it the same (a curve point after the checkpoint, for
example) is not seen. `--restart` takes one run file, and not with
`--ensemble`.

Example: `55_gulf_rift_checkpoints`; `examples/check_examples.py` lists
the checkpoints of a run and checks their headers.

## 4r. Stability of the explicit schemes

The explicit schemes split each step into increments (sub-steps or
passes) to stay stable. Every run records, per scheme, how many each call
needed and used, and the log ends with a table and warnings
(`src/model/stability.cxx`):

```
Stability of the explicit schemes (...):
  scheme               calls        most   number   limit  capped
  slope dispersion        40          31        -       -       0
  hillslope               40           1    0.008   0.250       0
  tides                   40        2000        -       -       3
  slope dispersion: diffusion solver, largest beta 412.5 (at most 2000), 57 increment(s) tried again, largest estimated error 0.00991 m (height_tolerance 0.01 m)
WARNING: tides: 3 call(s) cut short by the cap of passes (first in step 4); ...
```

- `most`: the most increments (or passes) of one call;
- `number`: for the explicit diffusions, the highest diffusion number
  D·dt/dx² of an increment for the fastest sediment, and `limit` its
  explicit limit: 0.25 for the five-point scheme of hillslope diffusion,
  0.05 for salt (a fifth of it, as the flow is non-linear);
- `capped`: calls that reached the scheme's cap before they were done.
  The caps: hillslope 2000 sub-steps, salt 20000 (above it the run
  stops with an error), sheet flow and stream power 500 increments,
  tides 2000 spreading passes, slope failure 100 passes;
- slope dispersion (diffusion solver, section 4u) and the waves (shoreface
  solver, section 4v) are stable for any increment: their lines give the
  largest beta = dt·max 2ΣD/dx² of an increment (slope dispersion only, at
  most 2000), the increments
  tried again with a shorter dt because their estimated error was above
  `height_tolerance` (`wave_height_tolerance` for the waves), and the
  largest estimated error accepted.

Recording does not change the result. `[stability]` changes the
increments:

```toml
[stability]
height_tolerance = 0.01  # m, slope dispersion
wave_height_tolerance = 0.1  # m, waves
diffusion_number = 0.2   # at most per increment (limit 0.25), hillslope
cap_factor = 15          # on every cap of increments and passes
on_limit = "warn"        # "stop": stop the run when a cap is reached
```

- `height_tolerance` (m, above 0, at most 100, default 0.01): slope
  dispersion takes increments whose estimated height error is at most
  this; a smaller value takes more increments (the error falls
  about as the square of the increment);
- `wave_height_tolerance` (m, above 0, at most 100, default 0.1): the same
  for the waves. Their law is known to a factor of 2 to 5 (Soulsby 1997),
  so they get a wider tolerance; a larger one is faster and less accurate;
- `diffusion_number` (above 0, at most 0.25): hillslope diffusion takes
  at least the increments that keep the number of an increment at most
  this (never fewer than without it). 0.2 keeps a pit or a peak from
  overshooting (the five-point scheme turns a single pit or peak round
  above 1/5);
- `cap_factor` (1 to 1000, default 1): multiplies every cap above;
- `on_limit`: `"warn"` (default) writes the warnings at the end;
  `"stop"` stops the run after the first step in which a cap cut a call
  short, with a message naming the scheme, the step and the cap. The
  steps written stay in the result; STDSA ends with an error. It also
  stops the run when the volumes of a process do not add up: after each
  process the sediment gained and lost is compared with the change of the
  layers and of the surface, and a difference above 1e-9 of the volume
  moved is told in the log. A table of all processes ends the log.

Without the table the run is the same as before, to the byte. The table
is part of the run file checked by a restart (section 4q); the record so
far is kept in the checkpoint. The rivers solve their bed
implicitly and split a call only for accuracy, growth is
an exact solution in pieces (its line gives the most times a piece was
halved), and the tides and slope failure run passes until the load has
settled.

Example: `56_ria_stability_control`.

## 4s. Grain-class budget

The log of every run ends with the volume balance: what each process
brought in, made, carried off the grid, dissolved or changed, and how far
this differs from the change of the layers and of the surface. `[budget]`
adds the budget of each grain class: before and after each process it sums
the volume of every class in the layers of every column above the rock
(thickness × cell area; the copies of a class from different sources,
section 4o, count as the class), and the difference is the change made by
that process, summed over the passes of the step.

```toml
[budget]
file = "output/budget.csv"   # relative to the run file
```

`budget.csv` has a row per step and process that ran in the step:

```
step,time_ka,process,SED1,SED2,SED3,all
1,2,"channels",39883.872,2793567.619,4642677.005,7476128.496
1,2,"waves",0.000,348133.342,522200.027,870333.369
```

`time_ka` is the end of the step, the changes are in m³ (3 decimals),
`all` their sum; process names are quoted (`"tectonics, faults"`). The
log ends with the totals of the run in km³ per process and class, their
sum and the change of the grid between the start and the end, which is
the same.

What a row means: the basement is not reduced by erosion (it is as
thick as needed), so sediment a process takes from it counts as a gain
of the process, and sediment it carries over an open edge as a loss. A
river row is thus its supply plus what it cut from the basement less
what left the grid; waves and dispersion gain what they take from the
old shelf; compaction loses volume (the solid stays, the pores close);
lateral motion of the columns gains or loses what moves over the edges.

The layers read from the result (the surfaces written at the end of
each step times the grain fractions) hold a little less: a node eroded
below its last surface and filled again within one step keeps a layer
that the surfaces do not show (1–2 % in example 58).

Without the table the run is the same as before, to the byte, and the
results are the same with it. The table is part of the run file checked
by a restart (section 4q): a checkpoint written with it keeps the totals,
and the restart keeps the rows of `budget.csv` up to the checkpoint and
writes the rest, the same bytes as the full run. In an ensemble
(section 7) each member writes `budget.csv` in its own folder.

Example: `58_shelf_sediment_budget`.

## 4t. Shoreline trajectory and systems tracts

`[sequence]` measures the shoreline of the whole grid at the start and
at the end of every step and names the systems tract of the step.

```toml
[sequence]
file = "output/sequence.csv"   # optional, relative to the run file
still_move = 50                # m (default: half a cell side)
```

The sea is the water (nodes below sea level) joined, by the four
neighbours of each node, to water at the grid edge; water not joined to
it (a lake, a flooded valley cut off from the sea) counts as land, and
when no water touches the edge all water is sea. The shoreline is the
contour of sea level between the sea and the land (marching squares).
In each step:

- the shoreline move (m, + basinward: regression) is the land gained
  in the step divided by the mean length of the shoreline at the start
  and at the end;
- the relative sea-level change at the shoreline (m) is the change of
  sea level less the mean uplift of the step (the change of
  `TECTONICS`) at the sea nodes next to the land at the start.

The tract of the step follows from both:

| tract | code | when |
|---|---|---|
| FSST (falling-stage) | 1 | relative sea level falls |
| LST (lowstand) | 2 | it rises (or stands) and the shoreline moves basinward by more than `still_move`, after a forced regression |
| TST (transgressive) | 3 | it rises and the shoreline moves landward by more than `still_move` |
| HST (highstand) | 4 | it rises (or stands) and the shoreline moves basinward by more than `still_move`, after a transgression (or at the start) |

and a still shoreline keeps the tract of the step before (HST in the
first step). The rules are those of `strat_analysis.py`, which applies
them to the shoreline along one section. Where the tract changes, the
base of the step is a key surface: BSFR (basal surface of forced
regression) into an FSST; SB (sequence boundary) out of an FSST, with
MRS (maximum regressive surface) when the next tract is a TST; MRS into
a TST otherwise; MFS (maximum flooding surface) out of a TST.

Maps of each step in the result (section 5):

- `ACCOMMODATION`: the accommodation made in the step (m), the change
  of sea level less the uplift of the node;
- `A_TO_S`: the accommodation over the deposit of the step, where the
  step left 1 cm or more (0 elsewhere): above 1 the deposit did not fill
  what was made, below 0 it was built while accommodation was lost;
- `SYSTEMS_TRACT`: the code of the tract (table above) where the step
  left 1 cm or more, 0 elsewhere.

`sequence.csv` has a row per step:

```
step,time_ka,sea_level_m,rel_sea_level_change_m,land_area_km2,shoreline_length_km,shoreline_move_m,tract,key_surface
24,48,-2.000,0.022,84.3200,12.427,-14.8,FSST,
25,50,-2.000,0.022,84.3200,12.496,77.6,LST,SB
```

`time_ka`, `sea_level_m`, the land area and the shoreline length are at
the end of the step; the key surface is at its base (`"SB, MRS"` is
quoted). A step without a shoreline (all land or all sea) has no tract
(`-`, code 0). The log ends with the number of steps and the volume
deposited in each tract and the key surfaces with their times.

The measures do not change the run: the result is the same with
`[sequence]`, plus its maps. The section is part of the run file checked
by a restart (section 4q): the checkpoint keeps the tract so far and the
table, and the restart keeps the rows of `sequence.csv` up to the
checkpoint. In an ensemble (section 7) each member writes its own
`sequence.csv`.

Example: `60_shelf_systems_tracts`.

## 4u. Slope dispersion

`[[dispersion]]` moves sediment down the slope of the surface as a
diffusion of several grain classes (Rivenæs 1992, 1997): the flux of
class k is

    q_k = −P_k D_k ∇h

with P_k the part of class k in the active layer of the bed
(`[sediments] active_layer`) and D_k its diffusivity (m²/ka). The surface changes by the
divergence of the sum of the fluxes; each class leaves the bed in
proportion to its flux and is laid down where the flux converges, so
the mobile classes travel farther and the deposits sort. Where the cover
is thinner than the active layer the rock beneath takes part with its
own diffusivity. No sediment crosses the edges of the grid.

```toml
[[dispersion]]
diffusivity = [405.9, 759.2, 1624]  # m2/ka: gravel, sand, mud
level_curve = { include = "examples/01_scree_apron/curves/disp_level.toml" }
# time_curve = [[0, 1], [500, 0.5]]  # factor vs time (ka)
# map = map("maps/disp.grid", "DISP")   # factor vs position
```

- `diffusivity` (required, at least 0): one value for every class or one
  per class. Each group's value is multiplied by its `level_curve`
  (factor vs elevation relative to sea level, m), `time_curve` (factor
  vs time, ka) and `map`; the groups add up.
- Published ranges (Rivenæs 1997, Table 1, in m²/ka): marine shelves
  and slopes about 10⁵, delta fronts 2·10⁷ to 5·10⁸, alluvial and
  coastal plains 10⁶ to 2·10⁸, hillslopes about 2·10⁴. The examples keep
  smaller strengths (10² to 10⁴ m²/ka at the shelf, times their level
  curves), so that the rivers and the waves keep their part.
- The old key `factor` is refused with a message: give `diffusivity`
  instead.

Each step is solved exactly for the diffusivity of each increment
(an exponential integrator), with a corrector at the middle of the
increment; the increment shrinks or grows so that the estimated height
error stays at most `[stability] height_tolerance` (section 4r; default
0.01 m). The solver is stable for any increment, makes no new highs or
lows, and keeps the volume to rounding. The waves have their own solver
(section 4v).

Example: every example has slope dispersion; `56_ria_stability_control`
sets `height_tolerance`.

## 4v. Waves and longshore currents

Each row of `sources` is one wave condition: waves from an azimuth, with
a significant height Hs in deep water, a peak period and a share of the
time. One wave of height Hrms = Hs/√2 and the peak period stands for the
spectrum (Soulsby 1997, section 4.2). Everything the waves do is the sum
over the conditions, each times its share. The wave field of a step is
computed once, at the bed of the start of the step and the mean sea level
of the step.

| Part | Law |
|---|---|
| linear waves | ω² = g k tanh(k h); group speed c_g = n c; orbital velocity at the bed u_b = ω Hrms / (2 sinh k h) |
| march | the waves cross the grid in straight lines along their direction, line by line; between lines they carry F = E c_g cos α / cos α₀ (E = ρ g Hrms²/8), which falls by the power lost: dF/ds = −(D_b + D_f) |
| refraction | Snell's law against the local depth contours: sin α / c = sin α₀ / c₀, α the angle between the waves and the normal of the contours of the bed smoothed over half a deep-water wavelength. Exact on a plane beach; it does not bend rays around headlands or shoals |
| breaking | Battjes and Janssen (1978): H_m = (0.88/k) tanh(γ k h / 0.88), γ = 0.5 + 0.4 tanh(33 Hrms₀/L₀) (Battjes and Stive 1985), fraction of broken waves Q_b from (1 − Q_b)/ln Q_b = −(Hrms/H_m)², D_b = ¼ Q_b f ρ g H_m² |
| bed friction | D_f = ¼ ρ f_w u_b³ (Lowe et al. 2005); f_w = exp(5.213 (a/k_s)^−0.194 − 5.977), at most 0.30 (Swart 1974), a = u_b T/2π, k_s the roughness of the median grain size of the active layer (`[sediments] roughness`, default 2.5 d) |
| land | the first dry node takes all the energy that reaches it |
| edges | the entering edge gets deep-water waves; the coast is taken to go on beyond the side edges as it is at the edge |
| sediment | each type k moves on its own: q_k = p_k K_k (−∇z + s_k(h) e), p_k its share in the active layer it leaves, e the direction toward the shore (the contour normal; on an almost flat bed blended with the direction of the waves) |
| mobility K_k | Bailard (1981), down-slope terms: K_k = Σ share · ρ c_f [ε_B ⟨\|u\|³⟩/tan² φ + ε_S² ⟨\|u\|⁵⟩/W_k²] / ((ρ_s − ρ) g (1 − p)), c_f = f_w/2, ε_B = 0.21, ε_S = 0.025, tan φ = 0.63, W_k the settling speed, p the porosity at the surface (`[compaction]`, else 0.4). The wave height of the step is held, the orbital velocity follows the depth |
| slope at balance s_k(h) | that of measured beaches (Dean 1987): h = A y^(2/3), s_k = (2/3) A_k^(3/2) h^(−1/2), A_k = 0.067 W_k^0.44 (W_k in cm/s, A in m^(1/3)); the value at 0.25 m for shallower water. 0.25 mm sand: 1.6 % at 2 m and 0.7 % at 10 m of water |
| current | the waves give up momentum (D_b + D_f)/c along their direction; the part along the contours drives a current against bed friction (2/π) ρ c_f u_b V (Longuet-Higgins 1970) and mixing ν = M h (D_b/ρ)^(1/3) (Battjes 1975), solved as a steady system |

Maps of each step: `WAVE_ERG_MAP` (D_b + D_f, W/m²), `WAVE_ERGVX_MAP` and
`WAVE_ERGVY_MAP` (that power along the waves), `WAVE_HEIGHT_MAP` (Hs, m),
`WAVE_ORBITAL_MAP` (u_b, m/s) and, with `[wave_currents]`,
`WAVE_CUR_VX_MAP`, `WAVE_CUR_VY_MAP` (m/s).

Limits: no refraction around headlands or over shoals, no diffraction
(behind an island the waves fade over about one cell), no wave growth by
wind inside the grid. The profile at balance is smooth (no bars, no storm
and fair-weather change); for mud, and below some 10 to 20 m of water, it is
extrapolated from beaches of sand and coarser grains. The longshore current
is a map only: the sand along the coast follows from the waves, below.

Nothing is built above the sea level and no sediment crosses the edges of
the grid. The heights and the shares of the types in the active layer are
solved together, implicitly, in increments that keep the estimated height
error at most `[stability] wave_height_tolerance` and that of the shares at
most 0.1; the volume of each type closes to rounding.

**Sand along the coast.** With the table `[longshore_drift]` the waves also
carry sand and gravel along the coast, so that spits, one-sided deltas and
smooth river mouths can form. It is off without the table.

| Part | Law |
|---|---|
| coast | followed as lines between land and open sea, found anew in each increment; between two nodes it lies where Dean's profile puts it. Lakes and closed lagoons have no drift |
| breaker line | from deep water over straight contours: Snell's law and the energy flux, with H_b = 0.6 h_b. The energy lost before is read from the wave field at the foot of the shoreface |
| transport | van Rijn (2014, eq. 6), kg/s: Q = 0.00018 ρ_s g^0.5 tan(β)^0.4 d^−0.6 H_b^3.1 sin 2α_b, summed over the conditions with their shares of the time; not tuned. It is greatest for waves about 41° off the coast in deep water. Within the paper about 80 % of the measured points lie within a factor of 2 |
| grains | classes of 0.1 mm and coarser, each with its share in the shoreface. Finer grains that a retreat sets free settle in deeper water |
| growth | what comes in minus what goes out moves the whole shoreface, down to `active_depth`, seaward or landward: D_c ∂n/∂t = −∂Q/∂s |
| lee | a stretch behind other land gets no waves of the directions that this land blocks |
| edges | the coast goes on beyond the grid in the direction that it has at the edge: sand comes in and leaves over the edges, and land beyond them shelters like land inside |
| increments | implicit; the coast moves at most half a cell in each |

```toml
[longshore_drift]
# active_depth = 10  # m, above 0: depth to which the shoreface moves with
#                    # the coast. Absent: 9 times the mean height Hs, and at
#                    # least twice the breaker height of the highest waves
# sand_balance = -0.5  # m3 per m of coast and year; negative: a loss.
#                      # Absent: the edges of the grid decide it
```

**Sand balance of the coast.** A coast gives sand to its neighbours or
receives sand from them. In a small grid this decides whether a bar in a
rising sea climbs or moves landward. Without `sand_balance` the edges bring
what the coast has there, and a small bend at an edge can bring sand for the
whole run. With it, 0 included, the sand that comes in over one end of a
coast leaves over the other, and every metre of coast that waves reach gains
or loses the given volume. The shores of closed lagoons take no part; the
sides of an open inlet do. A loss is limited to the sand that is there; the
log tells what was not possible. Give a value that is measured or fitted for
the coast: it sets the speed of a retreating bar. Let the coast meet the
edges of the grid nearly at a right angle: near the edges the wave field is
less exact, and a coast that runs into them at 20° or more changes there by
up to some metres in 100 years.

It needs a `[[wave]]` group that moves sediment and a sediment of at least
0.1 mm. `DRIFT_MAP` gives the net sand carried along the coast (m³ a year,
pores included). The log ends with the sand that came in and left over the
edges and what waits for room at the coast.

**The share of the time matters.** Without the drift, a share only sets how
fast the shoreface reaches its profile. With it, it sets how much sand
travels: waves of 1.5 m that act all of the time carry far more sand than
most coasts receive. Give the shares of the waves that count, and several
directions: with one direction at a steep angle the coast grows ragged (the
log warns). Such coasts are unstable by nature, so the place of a single
spit or bar can change with the smallest change of the start bed.

Limits of the drift: no tidal inlets; no bending of the waves around the tip
of a spit; one profile for the whole shoreface. Keep the waves mostly within
about 40° of straight onto the coast: with waves of 45° and more from both
sides small bumps grow by themselves, and the smallest change of the start
bed changes the result by metres.

**Sand over thin bars.** With the table `[overwash]` storm waves carry sand
from the beach of a thin bar over its top into the water behind it. The bar
is built up above the sea and moves landward as the sea rises; without it a
bar drowns where it stands. It is off without the table.

| Part | Law |
|---|---|
| bar | a stretch of open coast with water within `width` behind it. A mainland coast has no overwash |
| room R | the volume missing behind the coast up to `width`, m³ per m: up to `crest_height` above the sea, rising to it over the first cell |
| amount | q = `rate` · e · min(1, R / V₀), V₀ = 2 m · `width`; e is the part of the wave energy that reaches the stretch. The law of the missing volume follows Nienhuis and Lorenzo-Trueba (2019) |
| cut | the shoreface moves landward with the shape it has, down to the depth of the drift, by as much as the amount needs. Rock is not cut |
| deposit | nearest room first, with the mix of the cut. Grains finer than 0.1 mm settle in deeper water |

```toml
[overwash]
# width = 200        # m: wider bars stay as they are
# crest_height = 2   # m above the sea: height of the top of a bar
# rate = 5           # m3 per m of coast and year: greatest amount
```

The values above are the defaults. `rate` is near the mean of three storm
deposits at Martha's Vineyard, USA (2.4 to 8.5; Carruthers et al. 2013): one
coast, good to a factor of 2 or 3. One rate stands for all storms; it does
not follow from the wave heights. `crest_height` is from Nienhuis and
Lorenzo-Trueba (2019), `width` a common value of such models. The law is not
yet confirmed by an independent coast: in example 63 (Metompkin Island,
Virginia) the bar stands and moves landward about as in nature, but with a
`sand_balance` that is fitted to that coast. A `rate` of 10 in place of 5
changes its way by 2 %.

`OVERWASH_MAP` gives the thickness washed over in each step (m). The log ends
with the volumes and the greatest length of coast that had bars.

**Cells and steps.** Use cells of a quarter to a half of `width`: 50 to 100 m
with the default. How far a bar moves depends on the cells: in a test over 1200
years with the sea rising 3 mm a year some 20 % farther on 100 m cells than on
50 m cells. On cells of 50 m and less small differences along an even coast
grow, so that the coast becomes a little uneven and draws in sand over the
edges; cells of 25 m and less are not reliable for this.
The sea must not rise by more than 0.2 m in a step (the log warns). A thin
bar of the start bed that lies at an angle to the grid should stand at least
0.5 m above the sea; a lower one lets waves through until it is built up.

Limits of the overwash: no breaches and tidal inlets, no dunes and plants, no
single storms. It reaches only `width` far, so it does not fill wide lagoons.

**Mud under waves.** Without further input mud follows a beach profile of its
grain size, as sand does, and can build belts near the beach where real
coasts have a sandy floor. With the table `[wave_mud]` waves keep mud moving
in shallow water, and it comes to rest in deeper or sheltered water.

| Part | Law |
|---|---|
| mud | sediments finer than 0.0625 mm |
| where it rests | where the greatest stress of the mean waves on the bed is at most `critical_stress`. Shelter and the loss of height on the way to the coast count |
| stress | orbital speed of linear waves, with the larger of the smooth friction factor of Soulsby (1997) and the rough one of Swart (1974) |
| fresh mud | the mud of this step and the one before is taken up where it cannot rest |
| older mud | in a bed with at most 30 % mud, the mud of the active layer is taken up. A muddier bed is firm: only waves of `[[wave]]` that press with more than `mud_strength` cut it, until the sand left behind covers it |
| settling | mud spreads through the water (mixing 100 m²/s, settling of flocs 1 mm/s) until it finds room. Over open edges it leaves the grid, over edges with land it does not. Water shallower than 2 cm lets none through |
| no room | mud that finds no place, as in a small lake stirred to its bottom, waits in the water for the next step |

```toml
[wave_mud]
# height = 1.0           # m, mean waves of the coast; absent: mean of [[wave]]
# period = 7             # s
# critical_stress = 0.08 # Pa: mud rests up to this stress
# mud_strength = 1       # Pa: firm mud holds up to this stress
```

Give `height` and `period` if `[[wave]]` has only the waves that move most of
the sand: these are higher than the mean, and mud would then rest too deep.

The limit of 0.08 Pa is a published value (Dunbar and Barrett 2005, as used
by George and Hill 2008) and is not fitted. On the 14 coasts of George and
Hill (2008) the boundary between sand and mud comes out 11 m from the measured
depth (root mean square, without the Nepean): up to 20 m too deep on coasts
with high waves (example 64, the shelf off the Eel River: 71 m, measured
55 m), up to 12 m too shallow on calm ones. `mud_strength`, the
30 %, the mixing and the settling speed are assumptions.

The log ends with the volumes taken up, settled, left over the edges and
waiting; the volume balance counts them.

Limits: no stirring by tides and currents, no mud that flows down the slope
as a dense layer, and no mud carried into lagoons by tides.

**The start surface.** Waves fill a shelf that is shallower than the profile
at balance, and the shoreline then advances by kilometres without a river.
Start from a natural profile (example 05) unless this is wanted.

Examples: 05, 07 (rivers and drift), 22 (spit, current), 63 (overwash), 64 (mud), 08 to 11 (growth only).

## 4w. Rivers and lakes

Each row of `sources` is a river. It runs over the filled surface to the
sea, to lakes or to the open edge, joins an earlier river that it meets,
and keeps its course from step to step until it breaks out.

| Part | Law |
|---|---|
| width, depth, load in flood | sand rivers (geometric mean grain of the sand in the supply below 2 mm): Wilkerson and Parker (2011); gravel rivers: Parker et al. (2007) |
| transport | Engelund and Hansen (1967) for sand, Parker et al. (2007) for gravel, times `flood_share`; each class with the mobility D/d |
| bed | V = τ (load in − load out) for each node of the course, with the slope of the end of the increment (implicit). A rising bed lifts the whole ridge, `ridge_width` river widths wide; a falling bed lowers the river only |
| rock and cemented layers | fall by at most `rock_erodibility` · Q^½ · S (m/ka, Q in m³/s) |
| lakes | a hollow of the filled surface (priority flood, Barnes et al. 2014) deeper than the river; its level is its sill, and falls when the river cuts the sill |
| mouth | each class settles over the water around the mouth: the part 1 − exp(−W Δx²/Q) of the load rests in each node, up to the water level. When the bar is full the river steps forward in its direction |
| breakout | where the river stands `breakout_height` river depths or more above the ground beside its ridge and the way to the side is steeper than the way on (Mohrig et al. 2000; Jobe et al. 2020) |
| mud on land | up to `mud_with_sand` times the sand laid with it (Parker et al. 2008) |

```toml
[[channel]]
flood_share = 0.1       # part of the time in flood, above 0, at most 1
ridge_width = 6         # river widths, at least 1
breakout_height = 0.7   # river depths, above 0
mud_with_sand = 1       # volume of mud per volume of sand laid on land
rock_erodibility = 8    # m/ka per (m3/s)^0.5 and unit slope
# open_edge = "east"    # west, east, south or north; only without a sea
# time_curve = [[0, 1], [50, 2]]    # factor of the sediment vs time (ka)
# water_curve = [[0, 1], [50, 2]]   # factor of the water vs time (ka)
sources = [  # x (m), y (m), water in flood (m3/s), sediment of each type (m3/s)
  [100, 5000, 40, 0, 0.003, 0.003],
]
```

The values above are the defaults. `flood_share` is the median of 201
rivers (5 to 95 %: 0.0064 to 0.73; Hayden et al. 2021), `breakout_height`
the median of measured ridges (10 to 90 %: 0.4 to 1.3; Jobe et al. 2020).
`ridge_width` and `rock_erodibility` are assumed. All of the supply
enters: in a step of length t, exactly t times the supply (the mean of
the curves over the step). Below sea level the start of the course is
the first water; a source under water gives its load to the water at once.
Without a sea the river leaves over `open_edge`, or over the edge with the
lowest mean height. The other edges are closed.

`factor` and `rework_factor` are refused with a message. The
log of a run ends with the sediment the rivers brought, what left the grid
with them, and the number of breakouts.

Limits: one thread of water (no braids, no wandering bends), no flood
plain deposits beyond the ridge, no debris flows, and no tides or waves
in the mouth itself. The number of breakouts on steep fans depends on the
increments.

Examples: `04_birdsfoot_lobes`, `15_halfgraben_lake` (a lake),
`57_deltaic_reservoir_export` (two rivers).

## 4x. Turbidity currents (`[[turbidity_current]]`)

A current is a layer of muddy water that runs down the floor of the sea
because it is heavier than the water around it. The layer has a thickness,
a velocity in two directions and a concentration of each sediment type, all
averaged over its thickness (Parker, Fukushima & Pantin 1986). It mixes with
clear water, rubs on the floor, lays down sediment and takes it up.

| Part | Law |
|---|---|
| start | the speed at which weight balances drag and mixing on the slope below the source (over 5 cells or 1 km) |
| mixing, settling | Parker et al. (1986) |
| erosion of loose grains | Garcia & Parker (1991, 1993), with the friction on the grains alone |
| erosion of a floor with more than 30 % mud | `mud_erosion` · (shear / `mud_strength` − 1) |
| events | in the middle of each `event_period`; up to 10 events of a step are computed as one, and its change of the floor is multiplied |
| long events | computed for 3 times the way to the farthest corner of the grid, then multiplied; `full_duration = true` computes all of it |

```toml
[[turbidity_current]]
event_period = 1      # ka
event_duration = 6    # hours
drag = 0.004          # at least 0.001
mud_strength = 1      # Pa
mud_erosion = 1e-7    # m/s of grains
sources = [  # x (m), y (m), width (m), water (m3/s), sediment of each type (m3/s)
  [3500, 5000, 400, 12000, 0, 60, 60],
]
```

`mud_strength` and `mud_erosion` are assumed; `drag` is the value of Parker
et al. (1986) for sandy canyons. The grains may be at most 10 % of the
current: the laws are for dilute currents. The edges of the grid are open
and land is a wall. A source on land, or in water shallower than the current,
gives no current; the log tells how much sediment did not enter.

The current cuts into the ground below the first surface as into deposits,
except into a `[[bedrock_unit]]` of `erodibility` 0. It does not cut into
layers that are mostly cemented.

The log gives, for each source, the speed and thickness at the start and the
distance in which each type settles, then the volumes of every step, and at the
end what was supplied and what left the grid. Coarse sand falls out at the
source: 0.25 mm sand needs more than about 3 m/s, 0.12 mm sand runs for
kilometres at 2 m/s.

Limits: one layer with the same grains from floor to top, no dense flows at
the floor, no debris flows, no turning by the rotation of the Earth. On a
floor of thick loose sand a current can feed itself and cut far deeper than in
nature.

Multiplying the change of a long event is good where the floor changes little
in one event. Where a current cuts tens of metres into loose ground in a single
event, floors can differ by several metres from the event computed in full:
there use `full_duration = true` (up to 20 times the work).

## 5. Results (`.grid`)

```
TITLE = "..."
SED_DIAMETERS =  20 10 5 1
CELLSIDE = 100
XORIGIN = 0
YORIGIN = 0
ROTATION = 0
[STEPS_BEFORE = 60]             ! with continue_from: steps taken over
                                ! with [[start_layer]]: number of layers
                                ! blank line before each time step
TIME = 0                        ! initial state
SEALEVEL = -50
BATHYMETRY =
  <ny rows of nx values>
SED1 =
  <ny rows of nx values>
SED2 = ...
[TECTONICS = ...]
[FAULT_THROW = ...]             ! models with faults
[FAULT_BURIED = ...]            ! with stack_thrusts (0)
[FLEX_DEFLECTION, THERMAL_SUBS] ! with flexure, thermal subsidence (0)
[SALT_THICKNESS, SALT_ROOF]     ! with salt (m)
[EROSION, EXHUMATION]           ! with [maps] erosion = true (0)

TIME = 20                       ! then once per step
SEALEVEL = ...
SURFACE_P20 = ...
SED1 = ... SEDn = ...
[WAVE_ERG_MAP, WAVE_ERGVX_MAP, WAVE_ERGVY_MAP]               ! with waves: power lost (W/m2) and its vector along the waves
[WAVE_HEIGHT_MAP, WAVE_ORBITAL_MAP]                         ! with waves: Hs (m), orbital velocity at the bed (m/s)
[WAVE_CUR_VX_MAP, WAVE_CUR_VY_MAP]                          ! with wave currents (m/s)
[DRIFT_MAP]                                                 ! with longshore drift (m3 a year)
[OVERWASH_MAP]                                              ! with overwash (m washed over bars)
[SFLOW_DISCHARGE_MAP, SFLOW_DEPTH_MAP]                      ! with sheet flow (m3/s, m)
[TURBIDITY_MAP]                                             ! with a clarity_curve (m/ka)
[PELAGIC_MAP]                                               ! with pelagic rain (m)
[SLOPE_FAILURE_MAP]                                         ! with slope failure (m, - scar, + lobe)
[EXPOSURE_MAP, KARST_MAP]                                   ! with karst (ka above the sea, m dissolved)
[CEMENT_MAP]                                                ! with cementation (m cemented)
[EVENT_SPEED_MAP, EVENT_THICKNESS_MAP]                      ! with turbidity currents: largest speed (m/s) and thickness (m) in the step
[TIDE_VELOCITY_MAP]                                         ! with tides (peak m/s)
[TOC_MAP, OXYGEN_MAP]                                       ! with organic matter (wt %, 0-1)
[BEDROCK_UNIT_MAP]                                          ! with bedrock units (unit at the top of the rock)
[PROV_<NAME>]                                               ! with [provenance], one per source (0-1)
[FACIES]                                                    ! with [[facies]] (class of the deposit, 0 none)
[ACCOMMODATION, A_TO_S, SYSTEMS_TRACT]                      ! with [sequence] (m, ratio, tract code 0-4)
[TECTONICS]                                                 ! when present
[FAULT_THROW = ...]
[FLEX_DEFLECTION = ...]         ! with flexure (m, + down, since the first run)
[THERMAL_SUBS = ...]            ! with thermal subsidence (m, + down)
[SALT_THICKNESS, SALT_ROOF]     ! with salt (m)
[FAULT_BURIED = ...]            ! with stack_thrusts (m)
[EROSION, EXHUMATION]           ! with [maps] erosion = true (m)
[HORIZON_SHIFT = ...]           ! with compaction, lateral motion or fold_layers, last step only
[HORIZON_DX, HORIZON_DY]        ! with lateral motion of faults (m), last step only
[BACKSTRIP_THICKNESS, BACKSTRIP_SUBSIDENCE] ! with [backstrip] (m), last step only
[CEMENT_FRACTION = ...]         ! with [cementation] (0-1), last step only
[NET_TO_GROSS, NET_THICKNESS, CONNECTED_FRACTION] ! with [[facies]] (0-1, m, 0-1), last step only
[NET_BODY = ...]                ! with [[facies]] (body rank per step), last step only
```

- One block per time step; block k is layer k of the stratigraphy. The surface
  is the surface at the end of the step; `SEDi` is the fraction of sediment
  type i in the deposit of that step.
- Grids are written as ny rows, south row first. Several grids under one
  name (`HORIZON_SHIFT`, `CEMENT_FRACTION`, `NET_BODY`, ...) have a blank
  line between them.
- Values have up to 9 significant digits, so reading a text result gives
  the same 32-bit numbers as the binary one. With `output_bits = 64` they
  have as many digits as the 64-bit number needs, at most 17.
- A result that is damaged or incomplete (a cut file, a row of the wrong
  length, text in place of a number) is refused by `continue_from` and by
  the exports, with a message that names the place.
- Surfaces are written without the tectonics: a surface lies at its values
  plus the `TECTONICS` of its step.
- `FAULT_THROW` is the vertical displacement of all faults in that step (m,
  + up; summed over its rounds), already included in `TECTONICS`.
- `FLEX_DEFLECTION` and `THERMAL_SUBS` are the cumulative flexural
  deflection and thermal subsidence (m, positive down) at the end of the
  step, already included in `TECTONICS` (section 4b).
- `BEDROCK_UNIT_MAP` (with `[[bedrock_unit]]`): the unit at the top of
  the rock at the start of the step's transport (1, 2, ... in file order;
  0 below all bases; section 4l).
- `PROV_<NAME>` (with `[provenance]`; one per source, in the order of
  the sources): the part (0 to 1) of the deposit of the step from that
  source; `SED<i>` are summed over the sources (section 4o).
- `FACIES` (with `[[facies]]`): the class (1, 2, ... in file order; 0
  none) of the deposit of the step. After the last step `NET_TO_GROSS`,
  `NET_THICKNESS`, `CONNECTED_FRACTION` (maps) and `NET_BODY` (one grid
  per step, as `CEMENT_FRACTION`): section 4p.
- `ACCOMMODATION`, `A_TO_S` and `SYSTEMS_TRACT` (with `[sequence]`):
  the accommodation made in the step, its ratio to the deposit of the
  step and the systems tract of the step where it left 1 cm or more
  (section 4t).
- `FAULT_BURIED` (with `stack_thrusts`): the sediment thickness (m) of the
  footwall columns buried under thrust sheets since the start of the run,
  at the node where each was covered (section 4).
- `EROSION` and `EXHUMATION` (with `[maps] erosion = true`): the thickness
  (m) the transport processes took off the surface in the step (where they
  lowered it; their net change, so a node eroded and refilled in one step
  counts the net only) and its sum since the start of the run (the
  exhumation: rock and sediment removed). Both move with the columns under
  lateral motion of faults.
- `FAULT_BURIED`, `EROSION` and `EXHUMATION` count from the start of the
  run: `continue_from` does not carry them on.
- With `fold_layers` `HORIZON_SHIFT` also holds how far each horizon moved
  apart from the surface as the faults folded it (section 4).
- `HORIZON_SHIFT` (with compaction; grids, one per time step, written once
  after the last step): how far (m) each surface of the result sank, from
  when it was written to the end of the run, as the sediment below it
  compacted. A horizon at the end of the run lies at its surface plus the
  later `TECTONICS` less its `HORIZON_SHIFT`, then cut by the later
  surfaces. Where erosion cut a surface, its shift stops growing (the later
  surfaces mark the horizon there). The export (section 6) applies it.
  With lateral motion of faults it is also written, as the surface written
  less the horizon that lies at the node at the end of the run (moved
  there with the columns; either sign), so the same rule gives the
  horizons.
- `HORIZON_DX`, `HORIZON_DY` (with lateral motion of faults; written with
  `HORIZON_SHIFT`): how far (m, x east, y north) the deposit of each step
  that lies at a node at the end of the run has moved since it was
  written. Its composition is the `SED<i>` of its step at the node it was
  written at, (ix, iy) less the offset in cells. The export,
  `continue_from` and the example scripts apply it.
- `BACKSTRIP_THICKNESS`, `BACKSTRIP_SUBSIDENCE` (with `[backstrip]`;
  grids, one per time step of the run, the initial block not counted,
  written once after the last step): the decompacted thickness of the
  deposit at the end of each step and the tectonic subsidence since the
  start of the run (m, positive down; section 4k). `continue_from` does
  not carry them on: a continued run backstrips its own steps, with the
  layers of the earlier run in the column.
- `CEMENT_FRACTION` (with `[cementation]`; grids, one per time step of the
  run, the initial block not counted, written once after the last step):
  the cemented part (0 to 1) of what is left of the deposit of each step
  at the end of the run (`SED<i>` gives each layer as it was laid down).
  `continue_from` rebuilds the columns from the `SED<i>` of the result, so
  the cement of earlier steps is not carried on.

### Binary results (`.gridb`)

The same keywords and values as the text result, each value a 32-bit float,
or a 64-bit float with `output_bits = 64`. A `.gridb` result can be used
wherever a `.grid` result can (`continue_from`, maps).

Layout, little-endian:

| Part | Contents |
|---|---|
| header | 8 bytes `SEDGRIDB`, uint32 version: 1 for values of 32 bits, 2 for values of 64 bits |
| record | uint8 kind, uint16 keyword length, keyword bytes, then the data |
| kind 0 | blank line (separates time steps): an empty keyword, no data |
| kind 1 | number: one value |
| kind 2 | vector: uint32 n, n values |
| kind 3 | grid: uint32 nx, ny, then ny rows of nx values (south row first) |
| kind 4 | grids: uint8 as-column, uint32 nx, ny, nz, then nz grids |
| kind 7 | string: uint32 length, bytes |

A run continued from a `.gridb` result and one continued from the text form
of the same result are the same.

## 6. Export for ParaView, NetCDF, reservoir and mapping programs

A result can be exported at the end of a run (`export = ["output/x.pvd", "output/x.nc"]` in the run file). The output name chooses the format (`src/io/result_export.cxx`):

| Name | Contents |
|---|---|
| `x.pvd` | ParaView time series (open `x.pvd` in ParaView). One VTK structured grid per written time step in the folder `x_vts/` (`x_0000.vts`, ...) with the layers deposited until then, the surfaces eroded by the surfaces written up to that step; and one sea-level plane per step (`x_sea_0000.vts`, ...). With `export_every`, every n-th step and the last one |
| `x.vts` | VTK structured grid of the final state (all layers) |
| `x.nc` | NetCDF, classic 64-bit offset format (CDF-2), CF-1.8 attributes; all time steps in one file |

VTK grids (XML, appended raw binary, little-endian):

- Points are the grid nodes in world coordinates (`XORIGIN`, `YORIGIN`, `ROTATION` clockwise, `CELLSIDE`; double precision); the k-th layer of points is surface k (k = 0: bathymetry), eroded by the later surfaces (and lowered by `HORIZON_SHIFT` with compaction; for the state at an earlier step, by the part of the shift that came before it). Point data: `ELEVATION`.
- Cell k lies between surfaces k and k + 1 and holds the layer deposited in step k + 1. Cell data: every per-step map of the result (`SED1`…, `TECTONICS`, `WAVE_*_MAP`, …), each the mean of the four node values; `THICKNESS` (m), `DEPOSITION_TIME` (ka), `LAYER` (1, 2, ...); with sediment fractions, `DOMINANT_SED` (1 = SED1, ...; 0 = none) and `MEAN_DIAMETER` (fraction-weighted mean of `SED_DIAMETERS`, mm). Layers removed by erosion have `THICKNESS` 0 (use a ParaView *Threshold* on `THICKNESS` > 0 to hide them).
- Time step 0 (before the first step) is the bathymetry as one layer of flat cells holding the base fractions.
- Field data: `TIME` (ka) and `SEALEVEL` (m).

NetCDF (`x.nc`), dimensions `x`, `y` (nodes) and `time`:

| Variable | Dimensions | Contents |
|---|---|---|
| `x`, `y` | `x`, `y` | distances along the grid rows/columns from the grid origin (m) |
| `time` | `time` | time of each step (ka) |
| `x_world`, `y_world` | `y, x` | world coordinates of the nodes (m) |
| `sealevel` | `time` | sea level (m) |
| `surface` | `time, y, x` | surface written at the end of the step (step 0: bathymetry), not eroded |
| `horizon` | `time, y, x` | the same surface eroded by all later surfaces and lowered by `HORIZON_SHIFT` (final stratigraphy) |
| `thickness` | `time, y, x` | final thickness of the layer deposited in the step (step 0: 0) |
| `SED1`, …, other maps | `time, y, x` | the per-step maps of the result, unchanged; missing values are NaN (`_FillValue`) |

Global attributes: `title`, `cellside`, `xorigin`, `yorigin`, `rotation`, `sed_diameters`. ParaView opens the file with its *NetCDF Reader* (CF): a 2D grid in grid coordinates with all variables and one time step per step (choose that reader if ParaView offers another one); other programs (Python `xarray`/`netCDF4`/`scipy`, QGIS, ...) read it as well.

### Reservoir and mapping formats (`.grdecl`, `.zmap`, `.cps`, `.csv`, `.xyz`)

These hold the final state: the layers and horizons as they lie at the end
of the run (`src/io/reservoir_export.cxx`). Horizon k is the surface
written at the end of step k (k = 0: the bathymetry), eroded by the later
surfaces and lowered by compaction (`HORIZON_SHIFT`), as in the VTK grids;
layer L lies between horizons L − 1 and L and holds the deposit of step L.
With lateral motion the values of a layer are those of the node it came
from.

| Name | Contents |
|---|---|
| `x.grdecl` | Eclipse corner-point grid (ASCII GRDECL, for Petrel, ResInsight, OPM, Eclipse and other reservoir programs) |
| `x.zmap` | ZMAP+ grid of the top horizon; every horizon in `x_zmap/` (`x_0000.zmap` = bathymetry, ...) |
| `x.cps` | CPS-3 grid of the top horizon; every horizon in `x_cps/` |
| `x.csv` | one row per node and layer: `ix`, `iy`, `x`, `y`, `layer`, `time_ka`, `top`, `base`, `thickness` (m), `porosity` (when known, as `PORO` below), then every map of the step of the layer (`SED1`…, `FACIES`, `PROV_`…, …; empty where missing), and `NET_BODY` with `[[facies]]` |
| `x.xyz` | the horizons as points, one per line: `x y z horizon` (world coordinates, elevation in m, horizon 0 = bathymetry); no header |

Corner-point grid (`x.grdecl`):

- One cell per grid node and layer: `SPECGRID` nx ny nz, I west–east along
  the grid rows, J south–north, K = 1 the layer of the last step (top) down
  to K = nz the layer of the first step. Cells are centred on the nodes:
  the pillars (`COORD`) stand at the cell corners, half a cell from the
  nodes (the grid is one cell side wider and longer than the node grid),
  in world coordinates (`XORIGIN`, `YORIGIN`, `ROTATION`), vertical, from
  the top horizon to the bathymetry (at least 1 m long).
- `ZCORN`: the depth of each horizon at a corner is the mean of the
  horizon at the (up to four) nodes around it, so neighbouring cells share
  their corners and a layer that thins out at a node thins out between the
  cells. Depths are in m below elevation 0, positive down (`MAPUNITS` and
  `GRIDUNIT` METRES), to 1 mm.
- `ACTNUM`: 1 where the layer is 1 cm thick or more at the node, else 0.
  Thin and eroded layers are inactive cells of no thickness; connect the
  layers across them with `PINCH` in the simulation deck.
- Cell properties (0 in inactive cells): `PORO` (when the porosity law is
  known: that of `[synthetic]`, else of `[compaction]`): the mean over the
  layer of φ₀ exp(−z / c), z the depth below the top horizon, φ₀ and c
  weighted by the grain fractions `SED<i>` of the step's deposit (a
  constant φ₀ without decay lengths); `SED1`…`SEDn` (fractions); `DOMSED`
  (1 = SED1, ...) and `MEANDIAM` (mm), as in the VTK grids; `DEPTIME`
  (ka) and `LAYER`; with `[[facies]]`, `FACIES` (class, 1 = the first
  table), `NTG` (1 in the net bodies, 0 elsewhere) and `NETBODY` (rank of
  the body, from `NET_BODY`); with `[provenance]`, `PROV1`… (the part from
  each source; the header comments name them). The header comments also
  give the grain diameters.

ZMAP+ (`x.zmap`): header `@HORIZON_<k> HEADER, GRID, 5`, field width 15,
null value 1.0E+30, 4 decimals; nodes ny (rows) × nx (columns) from
`XORIGIN`, `YORIGIN` to the last node; the values column by column from
the west, each column from the north down, five to a line. CPS-3 (`x.cps`):
`FSASCI`, `FSATTR`, `FSLIMI` (x, y and z limits), `FSNROW` ny nx, `FSXINC`
(cell side), `->HORIZON_<k>`, then the values row by row from the north,
each row from the west. Both are node-registered grids without rotation:
a rotated grid cannot be written to them (use `.xyz` or `.csv`).

The export does not change the result file. It reads the result file just written, so it needs `output`.

## 7. Command line, measures, ensembles and calibration

```
STDSA [--set key=value ...] [--measures file.toml] run.toml [run2.toml ...]
STDSA [--set key=value ...] --restart file.ckpt run.toml
STDSA --ensemble ensemble.toml
```

**`--restart file.ckpt`** continues the run of the run file from a
checkpoint written by its `[checkpoint]` table (section 4q).

**`--set key=value`** changes one value of the run files as they are read,
before they are checked; it can be given any number of times. The key is
the path of the value in the run file: table names and keys separated by
`.`, and elements of arrays and of `[[...]]` tables counted from 1 in
brackets. The value is written as in TOML:

| Setting | Changes |
|---|---|
| `output='runs/a/result.gridb'` | the result file (a TOML literal string: no escapes, also for Windows paths) |
| `tide.range=6` | `range` in `[tide]` |
| `dispersion[1].diffusivity[3]=1600` | the diffusivity of the third grain class in the first `[[dispersion]]` table |
| `channel[1].sources[1][5]=0.05` | the 5th number of the first source of the first channel group (sand supply, m3/s) |
| `time.sealevel_curve[2][2]=-20` | the level of the second point of the sea-level curve |

A key may be new in a table that exists (it is then checked like any key);
tables and elements on the way must exist. The settings are listed at the
start of the run's log.

**`--measures file.toml`** reads the `[[measure]]` tables of the file (other
keys are ignored) and writes their values at the end of each run to
`measures.csv` in the folder of the result (`measure,value` lines; `nan`
where there is nothing to measure) and to the log. Without a result file
they are only in the log:

| Key | Value |
|---|---|
| `name` | name of the measure (no spaces, commas or quotes) |
| `kind` | `thickness` (mean thickness of the deposit over the region, m), `volume` (km3), `fraction` (part of the deposit made of the sediments listed), `net_to_gross` (part of the deposit in layers in which the sediments listed make at least `cutoff`), `elevation` (mean surface, m), `shoreline` (mean distance of the shoreline from the grid origin, km), `thickness_misfit` (root mean square, m, of the deposit thickness of the sediments listed less the map `map`: an observed isopach), `surface_misfit` (root mean square, m, of the surface at the end less the map `map`: an observed horizon) |
| `sediments` | sediments counted (from 1; default all) |
| `sources` | with `[provenance]`: the sources counted, a name or an array of names (default all); with `sediments`, only those sediments from those sources |
| `cutoff` | `net_to_gross`: least part of the sediments listed in a net layer (default 0.5) |
| `from` | `shoreline`: the land side, `"west"` (default), `"east"`, `"south"` or `"north"`; along each row (or column) of the region the shoreline is the first node below sea level coming from that side, and the measure is the mean over the rows that have one |
| `map` | `thickness_misfit`, `surface_misfit`: the map file (`.grid` or `.gridb`, the size of the grid; a map of another size gives `nan`); its path follows the rule of run files |
| `x`, `y` | region, in m from the grid origin (as channel sources): a number (the nearest row or column of nodes) or `[min, max]`; the whole grid when not given |

The deposit is everything above the basement at the end of the run, after
compaction, erosion and the moves of the faults; the sea level is the one
at the end.

**`--ensemble ensemble.toml`** runs a base run file many times, each member
with some of its values changed, collects the measures of every member and
says which values the measures depend on most. Example
(`examples/50_delta_supply_ensemble/ensemble.toml`, shortened):

```toml
run = "examples/50_delta_supply_ensemble/run.toml"  # base run file
output = "examples/50_delta_supply_ensemble/output/ensemble"  # members folder
method = "morris"
trajectories = 8  # 8 x (4 parameters + 1) = 40 members
levels = 4
seed = 50
threads = 4

[[parameter]]
key = "channel[1].sources[1][5]"  # sand supply (m3/s)
min = 0.015
max = 0.07

[[parameter]]
key = "dispersion[1].diffusivity[3]"
min = 325
max = 3250
scale = "log"

[[measure]]
name = "shoreline_km"
kind = "shoreline"
```

| Key | Value |
|---|---|
| `run` | base run file |
| `output` | folder of the members (made if needed) |
| `method` | `latin_hypercube` (default), `grid`, `morris`, `list` or `calibrate` (below) |
| `members` | `latin_hypercube`: number of members (at least 2) |
| `levels` | `grid`: values per parameter (default 3; a `[[parameter]]` may give its own); `morris`: values per parameter on the Morris grid (default 4) |
| `trajectories` | `morris`: number of trajectories (default 10) |
| `seed` | seed of the random numbers (default 1): the same seed gives the same members on every computer |
| `threads` | members run at a time (default 0: one per processor core) |
| `keep_results` | keep the result of each member (default false: only its log and measures) |
| `max_runs` | `calibrate`: most members (default 100) |
| `tolerance` | `calibrate`: stop when the simplex is smaller than this part of each range (default 0.01) |
| `initial_step` | `calibrate`: the first steps from the start, as a part of each range (default 0.25) |
| `[[parameter]]` | `key` (a path as for `--set`), `min` and `max` (all methods but `list`), `scale` (`"linear"`, default, or `"log"`: values spread evenly in log10, `min` > 0), `levels` (`grid`), `values` (`list`), `start` (`calibrate`: the first guess, default the middle of the range) |
| `[[measure]]` | as for `--measures` (at least one) |
| `[[target]]` | `calibrate` (at least one): `measure` (a name of the `[[measure]]` tables), `value` (observed) and `sigma` (its uncertainty, default 1) |

Methods:

- `latin_hypercube`: each parameter's range is cut into `members` equal
  parts with one value in each, and the parts of the parameters are
  paired at random. Sensitivity: the Spearman rank correlation of each
  measure with each parameter (−1 to 1).
- `grid`: every combination of `levels` values per parameter, from `min` to
  `max` (the last parameter changing fastest). Sensitivity as above.
- `morris`: Morris elementary effects. Each trajectory starts at a random
  point of a grid of `levels` values per parameter and changes one
  parameter at a time, in random order, by `levels / (2 (levels − 1))` of
  its range (2/3 for 4 levels); `trajectories × (parameters + 1)` members.
  The elementary effect of a step is the change of the measure divided by
  the change of the parameter as a part of its range. Sensitivity:
  `mu_star` (mean of the absolute effects: how much the measure depends on
  the parameter), `mu` (mean effect, with its sign) and `sigma` (their
  standard deviation: large when the effect depends on the other
  parameters or is not linear), in measure units per whole range.
- `list`: the members take the `values` of the parameters in turn (every
  parameter gives as many). No sensitivity.
- `calibrate`: a Nelder–Mead simplex search for the values that fit the
  targets best. The misfit of a member is the mean over the targets of
  `((measure − value) / sigma)²` (10^30 for a failed member or a `nan`
  measure). The search works with each range scaled to [0, 1] (`log`
  parameters in log10) and stays in it. The first simplex is the start and
  one point `initial_step` away along each parameter. Each iteration then
  runs the reflection, expansion, outside and inside contraction of the
  worst point at once and keeps the one the Nelder–Mead rules take (a
  shrink runs the other points again); a point already run is not run
  again. Because all four run, the search takes the same path at any
  number of `threads`. It stops when every point of the simplex is
  within `tolerance` of the best, or when the next iteration would pass
  `max_runs`. For a misfit map (`thickness_misfit`, `surface_misfit`) the
  target is `value = 0`, with `sigma` the misfit the model can be
  expected to reach.

The values are written with six significant digits and the members run
with exactly those. A parameter that must be a whole number (e.g.
`time.step_count`) is used as the run file uses it (step counts are
rounded to the nearest).

Each member runs as its own STDSA process (the program that runs the
ensemble), with `--set` for its values and its result, and `--measures`
with the ensemble file: `output/member_001/` holds its `run.log` and
`measures.csv` (and `result.gridb` with `keep_results`). Paths in the
ensemble file follow the rule of run files (the current folder, or the
ensemble file's folder with `STDSA_RUN_RELATIVE`); the base run file reads
its own paths as when it runs alone. The base run file is checked with the
values of the first member before any member runs. A failed member is
marked `failed` in `members.csv` and left out of the sensitivity.

Outputs in the `output` folder:

| File | Contents |
|---|---|
| `members.csv` | `member,status,<parameter keys>,<measure names>`: one line per member, its values and measures |
| `sensitivity.csv` | `morris`: `measure,parameter,mu_star,mu,sigma,rank`; `latin_hypercube` and `grid`: `measure,parameter,spearman,rank`; rank 1 is the parameter the measure depends on most |
| `members.csv` (`calibrate`) | `member,status,stage,<parameter keys>,<measure names>,misfit`, in the order run; `stage` is `start`, `reflect`, `expand`, `contract_out`, `contract_in` or `shrink` |
| `best.csv` (`calibrate`) | `kind,name,value,observed,sigma`: the best member (`member`), its misfit (`misfit`), values (`parameter`) and measures (`measure`, with the observed value and sigma of the targets) |

The log of the ensemble lists, for each measure, the parameters from the
most to the least influential; calibrating, the best misfit of each
iteration, the fit of the best member to each target and the command
that runs it.

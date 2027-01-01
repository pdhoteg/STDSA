# STDSA user manual

This manual shows how to build, run and read STDSA models. Each process
and each structural regime is explained with a worked example: a run of
`examples/` that you can start, change and run again. Most take from a second
to a minute and a half.

- Part I covers the ideas and a first run.
- Part II covers the sedimentary processes.
- Part III covers the structural regimes.
- Part IV covers reading, exporting and testing results, ensembles and
  long runs.

Every key is listed in [FILE_FORMATS.md](FILE_FORMATS.md), and this
manual points to its sections (§). The code is described in
[ARCHITECTURE.md](ARCHITECTURE.md).

All commands are run from the repository folder, with the program built
as `build/STDSA` (see the README). The figures and measures use
Python 3 with NumPy and Matplotlib (SciPy for a few of them).

## Contents

**Part I: Getting started**
1. [How STDSA works](#1-how-stdsa-works)
2. [A first run](#2-a-first-run)
3. [Building your own model](#3-building-your-own-model)

**Part II: Sedimentary processes**

4. [Dispersion](#4-dispersion)
5. [Rivers, lakes and turbidity currents](#5-rivers-lakes-and-turbidity-currents)
6. [Waves and longshore currents](#6-waves-and-longshore-currents)
7. [Sheet flow](#7-sheet-flow)
8. [Tides](#8-tides)
9. [Carbonates: growth, factories, karst and cement](#9-carbonates-growth-factories-karst-and-cement)
10. [Pelagic rain and organic matter](#10-pelagic-rain-and-organic-matter)
11. [Eroding land: stream power, hillslopes and bedrock](#11-eroding-land-stream-power-hillslopes-and-bedrock)
12. [Slope failure](#12-slope-failure)
13. [Compaction and backstripping](#13-compaction-and-backstripping)
14. [Sea level](#14-sea-level)

**Part III: Structural regimes**

15. [Faults: the common ideas](#15-faults-the-common-ideas)
16. [Vertical tectonics from maps](#16-vertical-tectonics-from-maps)
17. [Extension](#17-extension)
18. [Strike-slip](#18-strike-slip)
19. [Compression: thrusts and folds](#19-compression-thrusts-and-folds)
20. [Flexure and thermal subsidence](#20-flexure-and-thermal-subsidence)
21. [Salt](#21-salt)
22. [Starting from an interpretation](#22-starting-from-an-interpretation)

**Part IV: Results and workflow**

23. [Reading the results](#23-reading-the-results)
24. [Export to other programs](#24-export-to-other-programs)
25. [Synthetic seismic and wells](#25-synthetic-seismic-and-wells)
26. [Provenance, facies, budget and systems tracts](#26-provenance-facies-budget-and-systems-tracts)
27. [Changing values, ensembles and calibration](#27-changing-values-ensembles-and-calibration)
28. [Long runs: checkpoints and stability](#28-long-runs-checkpoints-and-stability)
29. [Troubleshooting](#29-troubleshooting)
30. [Index of examples by topic](#30-index-of-examples-by-topic)

---

# Part I: Getting started

## 1. How STDSA works

**The grid.** A model is a regular grid of nodes, `nx` west–east by `ny`
south–north, `cellside` metres apart. In model coordinates, node
(ix, iy) is at x = ix · cellside and y = iy · cellside. `[grid]`
`xorigin`, `yorigin` and `rotation` place the grid in the world. The
examples use 160 × 100 nodes; their cells are 100 m (a box of 16 × 10 km), or
200 m, 500 m or 1 km where a larger box is needed. Only example 63 has
another grid: 200 × 80 nodes of 50 m.

**Sediments.** A model has a few sediment types, each given by a grain
diameter (`[sediments] diameters`, mm). Coarse grains move less readily
than fine ones (their transportability follows from the diameter).
Most examples use gravel (2 mm), sand (0.25 mm) and mud (0.02 mm). The
carbonate runs add a fourth type that grows in place. In the run file,
sediments are numbered from 1 (SED1, SED2, ...).

**Columns and layers.** Under every node is a column of layers, each
with its thickness of every sediment. Under the deposits is the rock
(the *basement*), with the composition `base_fractions`. Every time step
adds one layer for the step's deposit, and erosion removes material from
the top. A result therefore holds the full 3-D stratigraphy, and every
step can be read back as a surface.

**The active layer.** A flow exchanges grains with the top of the bed
only: the *active layer*, `[sediments] active_layer` thick (default
0.1 m). Its grains are mixed; a flow takes each type in proportion to
its share there and its transportability, and lays down what it can no
longer carry. So fine grains are winnowed and a coarse lag forms where
the bed erodes, and the layers below keep the composition they were laid
down with. Where the deposits are thinner than the active layer, the rock
shows through in proportion and is eroded as well. A thicker active
layer mixes deeper and sorts less. The results are kept in 32-bit values
by default; `output_bits = 64` writes every value as calculated.

**Time steps.** A run is `step_count` steps of `step_duration` ka. In
each step:
- all processes run over half of the step, from the source of the
  sediment (rivers cutting the land) to its sink (the deep sea);
- the crust moves (tectonics, faults, salt, flexure);
- all processes run over the other half in the opposite order;
- at the end organic matter is set and compaction thins what is buried.

This mirrored order keeps the error of the step small. `[time] rounds = 2`
does all of it twice in a step, each time over half of it, for processes
that depend strongly on each other, such as waves and growing reefs, or a
river mouth and waves (chapter 6).
`python examples/step_error.py 12` shows how much an example changes when
its rounds are doubled.

The surface, the composition and the maps of the step are then written
to the result.

**Process groups.** Each process is written as a table in the run file.
A process that can occur several times with different settings is an
array of tables: `[[channel]]`, `[[growth]]`, `[[fault]]`, ... Each
`[[...]]` table is one *group*. A group's `factor` sets its strength,
and a factor of 0 turns it off. Processes that exist once are single
tables: `[tide]`, `[salt]`, `[flexure]`, ...

**Curves and maps.** Most strengths can be varied:
- through time, with `time_curve` (a factor against time in ka);
- with elevation, with `level_curve` (a factor against elevation
  relative to sea level, m);
- across the grid, with `map` (a factor at each node).

A curve is a list of `[x, value]` points, interpolated linearly and held
constant beyond its ends. It is written inline, or kept in its own file
and read with `{ include = "file.toml" }`. A map is a `.grid` file
(§2), a table of values, or points in world coordinates (§3).

**Explicit schemes.** Diffusion and most transport are explicit: each
step is split into increments small enough to keep them stable. STDSA
records what every scheme needed, and the log ends with a table of it
(chapter 28).

## 2. A first run

Run the river-dominated delta:

```bash
build/STDSA examples/04_birdsfoot_lobes/run.toml
```

The log shows the input as STDSA understood it, one line per step, and
at the end the volume balance, the stability table and the time taken.
The result is `examples/04_birdsfoot_lobes/output/result.gridb`.

Look at it:

```bash
python examples/check_examples.py 04_birdsfoot_lobes
```

This prints measures of the deposit: volume, area, thickness,
composition, the movement of the shoreline and the slope. It also draws
`output/summary.png`, which shows:
- the initial and final surface;
- the deposit thickness and its composition;
- two cross-sections coloured by sediment.

The example's `NOTE.md` names its real analog (the Wax Lake and
Atchafalaya deltas) and says which values to compare.

Now open `examples/04_birdsfoot_lobes/run.toml`:

```toml
[sediments]
diameters = [2, 0.25, 0.02]  # mm
base_fractions = [0, 0.4, 0.6]

[time]
start = 0
step_duration = 0.0009  # ka
step_count = 50  # 0.045 ka in all
sealevel = 0  # m
sealevel_curve = [[0, 0]]  # constant

[[dispersion]]
diffusivity = [162.4, 303.7, 649.8]  # m2/ka, one per grain class
level_curve = { include = "examples/04_birdsfoot_lobes/curves/disp_level.toml" }

[[channel]]  # trunk river
# Wax Lake outlet: 40 % of the Atchafalaya, land gain 1.2 km2/a, sand 18 to
# 38 %; load set to the mud and sand that stay; in flood 4800 m3/s, 2 times
# the mean (assumed)
flood_share = 0.022  # part of the time in flood
sources = [  # x (m), y (m), water in flood (m3/s), sediment of each type (m3/s)
  [100, 5000, 4800, 0, 0.035, 0.085],
]
```

A river enters at the middle of the west edge, with 4800 m³/s of water
in flood and the sand and mud that it lays down as a long-term mean. The
run is short, 45 years, because so large a river fills this small box
fast. Dispersion spreads what it brings. Its `level_curve` makes dispersion ten times stronger at sea
level, where waves and currents work, than on the land or the deep sea
floor.

Change one value without editing the file, and send the result
elsewhere:

```bash
build/STDSA examples/04_birdsfoot_lobes/run.toml \
  --set "channel[1].sources[1][5]=0.02" \
  --set "output='my_runs/less_sand/result.gridb'"
```

With a little less sand, compare the shoreline and the sand
fraction that `check_examples.py` prints with those of the stored run.
`--set` is explained in chapter 27.

## 3. Building your own model

Start from the example closest to your setting (chapter 30), copy its
run file, and change it step by step:

```bash
mkdir -p my_runs
cp examples/10_lagoon_ring/run.toml my_runs/lagoon.toml
```

Change `output` first, so you do not overwrite the example's result.

**Grid and bathymetry.** The starting surface is the bathymetry. It can
be given in any of these ways:
- a `.grid` map: `[bathymetry] file = "maps/bathymetry.grid"`. Its header
  gives `NX`, `NY` and `CELLSIDE`, and its rows run south to north (§2).
- an inclined plane: `plane = { z0 = -10, slope_x = -0.002, slope_y = 0 }`,
  with `[grid] nx`, `ny` and `cellside`.
- a table of values in the run file: `values = [[...], ...]`.
- an interpretation export in world coordinates (X Y Z points, `.evg`,
  IRAP grid). It is resampled on the grid, which is placed by `[grid]`
  `xorigin`, `yorigin`, `rotation` and `cellside`. Use `z_factor = -1`
  for depths that are positive down (§3, chapter 22).

Every other map must have the size of the bathymetry.

**Sediments.** Use as few types as the question needs, since every type
costs time. `base_fractions` gives the composition of the basement, as
one number per type or one map per type. It matters wherever the
basement is eroded.

**Loose ground.** Waves cut rock slowly and loose sediment fast. Where
the coast or the river bed of the start is loose, say so with
`[[start_layer]]` tables, the top layer first:

```toml
[[start_layer]]
thickness = 6            # m, a number or a map
fractions = [0.2, 0.8]   # one per sediment
[[start_layer]]
thickness = 10
fractions = [0.75, 0.25]
```

The layers lie under the start surface, which keeps its height; the
basement begins below them. They count as deposits from before the first
step. The result shows them as blocks before the first step, at times one
step apart that only give their order.

**Time and sea level.** `[time] start` (ka), `step_duration` (ka),
`step_count`, the initial `sealevel` (m) and `sealevel_curve`.
- Shorter steps give more layers and a finer stratigraphy. Results
  depend on the step length, as they do on the grid size.
- Steps of 2–10 ka suit most basin-scale questions.
- Times may run into the future: a run is not tied to the present.

**Output.**
- `output` is the result file: `.gridb` (binary, smaller and faster) or
  `.grid` (text).
- `export` lists files to write after the run (chapter 24).
- `[maps] erosion = true` adds maps of the erosion of every step and of
  the exhumation since the start.

**Splitting and reusing files.**
- `include = "common.toml"` merges another TOML file into the run file.
  Keys already in the run file win.
- A long run can be built in parts: `continue_from = "earlier/result.gridb"`
  starts from the last state of an earlier result. `[grid]`,
  `[bathymetry]` and the sediment types then come from that result; give
  `active_layer`, `roughness` and `settling_velocity` again if you use them.
- Several run files can be given at once (`build/STDSA a.toml b.toml`),
  and they run in turn.

**Paths** are taken from the folder you run in. Set the environment
variable `STDSA_RUN_RELATIVE` to take them from the run file's folder
instead.

**Checks.** A misspelled key, a wrong type, a map of the wrong size or a
missing `factor` stops the run at once, with the file, the line and the
reason. Nothing is silently ignored.

---

# Part II: Sedimentary processes

Each chapter gives:
- what the process does;
- the example that shows it, with the part of its run file;
- what to look at in the result;
- what to try next.

## 4. Dispersion

**What it does.** Dispersion is the diffusion of sediment down slope:
the flux is proportional to the slope, and fine grains move more
readily than coarse ones. It stands for all the small-scale processes
(creep, wash, storms, gravity flows) that smooth the surface and spread
sediment away from where it arrives. Each grain class has its own
diffusivity D_k and moves in proportion to its part in the top of the
bed (Rivenæs 1992, 1997), so the mobile classes travel farther and the
deposits sort down the slope. The step is solved to a height error of
`[stability] height_tolerance` (default 0.01 m, chapter 28).

**Example 04_birdsfoot_lobes** (above):

```toml
[[dispersion]]
diffusivity = [162.4, 303.7, 649.8]  # m2/ka, one per grain class
level_curve = { include = "examples/04_birdsfoot_lobes/curves/disp_level.toml" }
```

with the curve

```toml
# dispersion multiplier vs elevation above sea level (m)
curve = [[-200, 0.5], [-60, 1], [-30, 2], [-15, 4], [-5, 8], [0, 10],
         [5, 2], [20, 1], [100, 1.5], [400, 3]]
```

The diffusivity of each class (m²/ka; gravel, sand, mud) is its value
times the curve's value at the node's elevation; one number instead of
the list gives every class the same. Published values (Rivenæs 1997)
are about 10⁵ m²/ka on marine shelves and slopes, 2·10⁷ to 5·10⁸ on
delta fronts, 10⁶ to 2·10⁸ on alluvial and coastal plains and 2·10⁴ on
hillslopes; the examples use smaller values, so
that the rivers and waves keep their part.
- The peak at sea level makes a delta front and shoreface.
- The low value below 60 m keeps mud on the basin floor.
- Rising values on high ground stand for steeper, faster-eroding slopes.

**Also:**
- `time_curve` changes the strength through time (for the climate);
- `map` changes it from place to place (soft and hard substrates, for
  example);
- several `[[dispersion]]` groups add up.

**Look at:** the shape of the delta front and its slope in the
sections of `summary.png`.

**Try:**
- Double `diffusivity`: the delta is smoother and more lobate, with
  gentler foresets.
- Halve it: the delta is steeper and more digitate.
- Give the mud ten times the diffusivity of the sand: the mud leaves
  the delta front for the basin floor.

## 5. Rivers, lakes and turbidity currents

**What it does.** Rivers enter the grid at sources and run down to the
sea, to lakes or out of the grid. Their width, depth and transport follow
from their water and grain size:
- the bed rises or falls until its slope carries the load, so a river
  cuts down where it has too little sediment and fills up where it has
  too much;
- a rising river builds a ridge, `ridge_width` river widths wide, and
  leaves it for lower ground when it stands `breakout_height` river
  depths above the ground beside it (an avulsion);
- hollows deeper than the river are lakes; the river fills them and runs
  on from their outlet;
- at the mouth sand settles first and builds a bar, mud goes far; when
  the bar is full the river steps forward over it.

**Example 04_birdsfoot_lobes:** one river at x = 100 m, y = 5000 m. A
source row is

```
[x (m), y (m), water in flood (m3/s), SED1, SED2, ... (m3/s)]
```

so a three-sediment model has six numbers per source. The water is that
of the river **in flood**, when it fills its channel, not its yearly mean:
for large steady rivers often 1.5 to 3 times the mean, for others about 4
times, and far more for streams that are dry most of the year. The sediment is the volume laid down, pores
included, as a mean over the whole time; all of it enters the grid. For
a load in tonnes, 1 Mt per year is about 0.020 m³/s (at 1.6 t of grains
in 1 m³ of deposit). `flood_share` is the part of the time that the river
is in flood and moves its bed.

**Water and `flood_share` belong together.** The log prints, for each
river, the part of its flood load (in %) that the supply makes. Set
`flood_share` to its present value times that part: the river then carries
its supply on the slope it has in flood. A larger share leaves the river
short of sediment, and it digs a long straight canal; a smaller one makes
it build a steeper bed. For gravel rivers on a steep plain use the slope
instead: the log also prints the slope that the supply needs.

A group may have several sources, and a
model may have several groups with different settings.

**Choose box and time to fit the river.** A river fills its box in the
time that nature takes. The Mississippi fills a box of 16 km × 10 km and
some 10 m of water in years, not in 100 ka. For a large river take large cells or a short
time; for a long run in a small box take a small stream: a catchment of
A km² that erodes by E mm per year brings about 5·10⁻⁵ · A · E m³/s with
pores. The examples state their river, box and time in their notes, and
say which values are assumed.

**Look at:** the shoreline, avulsions and abandoned ridges in the
thickness maps; sand bars at the mouths. The log ends with the
sediment brought, what left the grid, and the number of breakouts. On steep fans the river
leaves its course nearly every time its bed has risen by a little, so
the number of breakouts there says how fine the increments are, not how
often a real fan shifts its channel.

**Try:**
- Double `flood_share`: the river carries the same load on a gentler
  slope.
- Change `breakout_height` (0.4 to 1.3 in nature) for more or fewer
  avulsions.
- Change `active_layer` in example 62 (a gravel river whose bed grows a lag of
  coarse grains): a thicker layer takes part, and more of the surface is
  armoured.
- Add a second source with a different composition (example 11: a
  river beside a reef; example 53: rift fans).

**Turbidity currents. Example 13_basin_floor_lobes:** a turbidity
current is sea water made heavy by the sediment in it. It runs down the
slope under the clear water, takes up sediment where it is fast and lays
it down where it slows. `[[turbidity_current]]` computes single events:

```toml
[[turbidity_current]]
event_period = 1    # ka
event_duration = 6  # hours
sources = [  # x (m), y (m), width (m), water (m3/s), sediment of each type (m3/s)
  [3500, 5000, 400, 12000, 0, 60, 60],
]
```

One event comes every `event_period` ka and lasts `event_duration`
hours. The source must lie under water, best in a canyon or on the
slope. Its sediment may be at most 10 % of the current; 1 % is a good
start. Sand of 0.25 mm falls out near the source unless the current runs
faster than about 3 m/s, so use fine sand (0.12 mm) to reach the basin
floor.

**Look at:** the clean canyon floor, the stretch without deposit at the
foot of the slope, where the currents pass, and the lobe beyond it, sandy
in the middle and muddy at its edge. Example 14_gullied_slope shows
gullies that stay open while mud settles between them.

**Try:**
- Double the water of the source: the middle of the lobe moves outward by
  about 1 km. Double water and sediment: by about 2 km. The width of the
  source matters little here.
- Change the share of mud: a floor with more than 30 % mud is firm and
  wears slowly, a sandy one is loose.
- Change `active_layer` under `[sediments]` from 0.1 to 0.5 m: the lobe
  should stay nearly the same.

The keys and laws are in section 4x of FILE_FORMATS.md.

## 6. Waves and longshore currents

**What it does.** `[[wave]]` brings waves from the open sea. They shoal,
turn towards the shore, break and rub on the bed; the maps show their
height, their velocity at the bed and the power they lose. The waves also
move sediment across the shore, each grain size towards its own beach
profile: coarse grains keep a steeper shoreface than fine ones
(`move_sediment = false` switches this off).
`[wave_currents]` adds maps of the current that waves drive along the shore
when they break at an angle. `[longshore_drift]` lets the waves carry sand
along the coast, so that spits and one-sided deltas can grow.
`[overwash]` lets storm waves wash sand over thin bars.
`[wave_mud]` keeps mud out of shallow water that waves stir.
Waves, currents and drift need no tuning factor: they follow from the height,
period and direction of the waves and from the grains (FILE_FORMATS section
4v).

**Example 05_cuspate_wavefront** (a wave-dominated delta):

```toml
[[wave]]
sources = [  # azimuth (deg, from), height Hs (m), period (s), share of the time (the rest is calm)
  [120, 1.5, 7, 0.02],
  [90, 2, 7, 0.04],
  [60, 1.5, 7, 0.02],
]

[longshore_drift]

[wave_mud]  # mud rests where the mean waves let it
height = 1.0  # m, mean waves (assumed)
period = 7  # s
```

Waves 2 m high come from the east (azimuth 90°) for 4 % of the time, and
lower ones from either side for 2 % each. The fourth number is the share of
the time; the shares add up to at most 1, and the rest of the time is calm.
With one direction the share can be left out.

**The shares set how much sand travels.** `[longshore_drift]` needs no other
value. Give the waves that move most of the sand their share of the time:
the same waves for most of the year would carry away more sand than a small
river brings. Use several directions; with one direction the coast can
become ragged, and the log warns. Keep a river mouth some kilometres away
from the edges of the grid: a delta that reaches an edge draws sand in over
it. Check the result with steps half as long.

**A river mouth under waves needs short turns.** In each round of a step the
river builds first and the waves work after it. If the river can fill more
than about ten cells of sea in one round, it builds land that the waves would
have carried away: the coast becomes ragged, and too much land forms. Raise
`[time] rounds` until the coast stays the same when you double it. Example 05
needs `rounds = 8` in steps of 50 years, example 07 in steps of 100 years.

**A coast that gains or loses sand.** `sand_balance` in `[longshore_drift]`
gives what the coast gains or, if negative, loses to its neighbours, in m³
per metre of coast and year. The edges of the grid then bring no sand of
their own. For a bar that moves landward over soft ground use it together
with `[[start_layer]]`: over rock the bar finds no new sand and breaks up. A
positive value feeds the coast: example 07 stands for a short piece of a long
coast that gets sand from its neighbours and from the shelf.

**Mud on the shelf.** Add a table `[wave_mud]` if mud should settle only
where waves leave it in peace: below some depth, or in shelter. Give the mean
waves of the coast with `height` and `period`, for they are lower than the
waves that move most of the sand:

```toml
[wave_mud]
height = 1    # m
period = 7    # s
```

Example 64_shelf_mud_boundary shows the rule on the shelf off the Eel River,
California: sand turns to mud at 71 m of water, measured are 55 m.
Examples 05 and 07 use it on coasts with a river.

**Bars in a rising sea.** A thin bar drowns when the sea rises, unless storm
waves wash sand over it. Add an empty table `[overwash]` next to
`[longshore_drift]`: bars narrower than 200 m are then built up to 2 m above
the sea and move landward, with at most 5 m³ per metre of coast and year.
- Use cells of 50 to 100 m and steps in which the sea rises by less than
  0.2 m.
- Keep the waves mostly within about 40° of straight onto the coast.
- The amount is measured on one coast only: try half and twice the `rate`.
- The sand that the coast loses to its neighbours sets how fast the bar moves.
  In example 63_barrier_retreat it moves 3.3 km in 4600 years with a
  `sand_balance` of -0.5 and 1.6 km with 0; its analog, Metompkin Island in
  Virginia, is taken to have moved about 4 km, and at least 2 km. The value is
  fitted to that coast. With too great a loss the bar breaks up.

**The start surface matters.** Waves fill a shelf that is shallower than the
beach profile of its sand, and the shoreline then advances by kilometres
without any river. Example 05 starts from a natural beach profile, so its
coast stays in place far from the river.

**Example 22_longshore_spit:**

```toml
[[wave]]
sources = [  # azimuth (deg, from), height Hs (m), period (s), share of the time (the rest is calm)
  [150, 1.5, 9, 0.01],
  [120, 1.5, 9, 0.025],
  [90, 1.5, 9, 0.01],
  [60, 1.5, 9, 0.005],
]

[wave_currents]
mixing = 0.5  # M of the mixing by breaking (Battjes 1975)

[longshore_drift]
```

Most waves come from the south-east and carry sand along the coast towards
the north. Where the coast steps back, the sand runs on and builds a spit.
The example has no river, and its bed starts from the beach profile of its
sand, so that the straight coasts stay in place.

**Look at:** the wave height (`WAVE_HEIGHT_MAP`), the power lost
(`WAVE_ERG_MAP`), the current maps (`WAVE_CUR_VX_MAP`, `WAVE_CUR_VY_MAP`)
and the sand carried along the coast (`DRIFT_MAP`) of each step. The top of
the spit is flat, at the sea level: nothing is built above it.

**Try:**
- Change the shares of the four directions: more waves from the south make
  the spit grow faster, waves from the north hold it back.
- Leave out `[longshore_drift]`: the corner stays without a spit.
- Change the wave heights.
- Raise `[stability] wave_height_tolerance` to 0.3 for a faster, less
  accurate run.
- Example 07 has mostly oblique waves on a coast with a small river and sand
  from outside.

## 7. Sheet flow

**What it does.** `[[sheet_flow]]` is unconfined flow from rain over
source areas. The water runs downhill, split among the lower neighbours
by slope.
- It carries an amount of sediment set by its discharge and slope,
  eroding below that and depositing above it (coarsest first).
- `sed_factor` holds for sand of 0.25 mm. Grains half as large move twice
  as easily, down to 0.1 mm; gravel of 2 mm moves 8 times less easily.
- At the sea, coarse grains fill the water near the entry up to sea
  level, and fines spread offshore as a plume. `plume_length` is the
  decay length of the finest sediment.

**Example 23_sheetflood_fan_delta:**

```toml
[[sheet_flow]]  # rain over the catchment
factor = 0.07  # water (m3/s) per unit of the source map
sed_factor = 2e+06  # sediment (m3) per m3/s of water, unit slope and ka
plume_length = 2000  # m
map = "examples/23_sheetflood_fan_delta/maps/catchment.grid"
```

The map marks the catchment, and the factor turns it into water. A
gravelly fan delta builds where the flood reaches the sea.

**Look at:** the discharge and flow depth maps (`SFLOW_DISCHARGE_MAP`,
`SFLOW_DEPTH_MAP`) and the grain-size grading from apex to toe.

**Try:** halve `plume_length` to keep the mud nearer the shore.

## 8. Tides

**What it does.** `[tide]` computes the tidal prism of every bay and
estuary: the water that fills and drains it in each tide. Friction
spreads the flow over the width of the estuary, more of it where the water
is deep, and it gives a peak current. Where the
current exceeds a sediment's `critical_velocity`, the bed erodes, until
the channel is deep enough to carry its prism. Sand stays near the
channels, and mud settles on the flats where the current is weak.

**Example 42_macrotidal_estuary:**

```toml
[tide]  # semidiurnal tide
range = 4  # m, tidal range
factor = 0.02  # m/ka, erosion rate scale
critical_velocity = [1, 0.35, 0.2]  # m/s, per sediment
```

A river enters a funnel-shaped bay with a 4 m tide. The estuary
fills with mud flats, and the tides keep channels open at its mouth.

**Look at:** `TIDE_VELOCITY_MAP` (peak m/s) and the channels at the mouth in
the final surface.

**Try:**
- Range 2 m against range 6 m.
- `time_curve` for a changing tidal range.
- Example 56 is a ria with a slow-settling mud (chapter 28).

## 9. Carbonates: growth, factories, karst and cement

**Growth.** `[[growth]]` produces sediment `sed_id` in place at `factor`
m/ka, times its curves:
- `light`: the light law of Bosscher and Schlager (1992), or
  `level_curve`: against elevation relative to sea level (the depth
  window of the factory);
- `water_motion`: moving water feeds the reef, from measurements on reefs
  under waves (format guide, section 4m), or `orbital_curve`: against the
  velocity of the waves at the bed, m/s;
- `energy_curve`: against the power the waves lose, W/m² (only where they
  break);
- `clarity_curve`: against the turbidity from incoming clastics;
- `time_curve` and `map`.

**Example 09_windward_rim:**

```toml
[time]  # (start, steps and sea level as usual)
rounds = 2  # waves and growth meet more often within a step

[sediments]
diameters = [2, 0.25, 0.02, 1]  # mm
roughness = [0, 0, 0, 0.16]  # m, of the reef

[[wave]]
move_sediment = false  # the waves feed growth only
sources = [[90, 2, 10]]

[[growth]]
factor = 0.6  # m/ka
sed_id = 4
light = { extinction = 0.08, surface = 2000, saturation = 200, tidal_depth = 1 }
water_motion = { full_transfer = 25, still_water = 0.05, roughness = 0.16 }
```

The light law gives nearly full growth in the top 20 m, less below, and lets
growth fade over the last metre under the sea. `water_motion` gives 0.05 of
the growth in still water and more where the waves renew the water at the bed.
The rough reef also takes power from the waves, so the margin that meets them
grows to the sea, and the lagoon behind it stays deeper. With more
`rounds` in each step of 2 ka the reef and the waves follow each other more
closely.

**Carbonate factories. Example 48_carbonate_factory_ramp:** each group
has a `factory` that fills in the curves it does not give:

```toml
[[growth]]  # photozoan shoal grains
factor = 1
sed_id = 4
factory = "tropical"
[[growth]]  # heterozoan skeletal sand
factor = 0.2
sed_id = 5
factory = "cool_water"
[[growth]]  # microbial micrite on patches
factor = 0.4
sed_id = 6
factory = "mud_mound"
map = "examples/48_carbonate_factory_ramp/maps/mound_patches.grid"
```

- `tropical`: shallow, light-dependent, stopped by turbid water.
- `cool_water`: grows over a much deeper window.
- `mud_mound`: grows deeper still, here only on the patches of its map.

**Karst. Example 41_karst_cycle_platform:** a platform through
sea-level cycles.

```toml
[karst]  # dissolution when exposed
rate = 0.1  # m of soluble sediment dissolved per ka above the sea
soluble = [4]  # sediments that dissolve
cover = 0.5  # m of insoluble sediment that seals the surface
```

While the platform top is above the sea, the soluble carbonate
dissolves. Half a metre of insoluble cover protects it. The maps
`EXPOSURE_MAP` (ka above the sea in the step) and `KARST_MAP` (m
dissolved) show where.

**Cementation. Example 49_cemented_platform_top:**

```toml
[cementation]  # grains of SED4 become cemented SED5
from = [4]
to = [5]
marine_rate = 0.02  # part cemented per ka on the sea floor
marine_depth = 1  # m below the sea floor
marine_max_depth = 20  # m of water at most
meteoric_rate = 0.05  # part cemented per ka above the sea
meteoric_depth = 10  # m below the surface
```

Cemented grains are a separate sediment type with a very large diameter,
so they hardly move. Hardgrounds and exposed tops resist erosion.
`CEMENT_MAP` gives the cement of each step, and `CEMENT_FRACTION` the
cemented part of each step's deposit after the run.

**Try:**
- Example 10 (atoll on a sinking cone): change the subsidence rate and
  watch the atoll drown.
- Example 12 (pinnacle reefs): change the sea-level rise.
- Example 24 (reef cut by fan deltas): the clarity control.

## 10. Pelagic rain and organic matter

**Pelagic rain.** `[pelagic]` adds a background rain from the water
column:
- `rate`: pelagic rain everywhere (m/ka);
- `hemipelagic`: rain at the shore, fading offshore over `shore_length`.

Both ramp up from `min_depth` to `full_depth` of water. Carbonate
(`carbonate`) dissolves increasingly below the `lysocline` and
completely below the `ccd`.

**Example 43_pelagic_drape_ccd:**

```toml
[pelagic]
rate = 0.03  # m/ka
composition = [0, 0.2, 0.8]
hemipelagic = 0.3  # m/ka at the shore
hemipelagic_composition = [0, 1, 0]
shore_length = 2500  # m
min_depth = 20
full_depth = 100
carbonate = [3]
lysocline = 900
ccd = 1400
```

The drape thins away from the shore. Below 1400 m it has no carbonate,
and starved deep floors carry condensed sections. Here the sediment
types are a sand, a clay and an ooze (example 43's `[sediments]`).

**Organic matter. Example 44_silled_basin_source_rock:**

```toml
[organic]
productivity = 250  # gC/m2/a
stagnant_depth = 100  # m of water trapped below the sill: anoxic
```

The TOC of each step's deposit follows from:
- the surface productivity and the flux that reaches the sea floor;
- the sedimentation rate (fast burial preserves more);
- the bottom-water oxygen.

Water more than `stagnant_depth` below the sill of a closed basin holds
no oxygen. An oxygen-minimum zone can be given with `omz_top` and
`omz_bottom`. The maps are `TOC_MAP` (wt %) and `OXYGEN_MAP` (0–1). The
silled basin floor becomes a source rock, while the open slope stays
lean.

**Try:**
- Remove `stagnant_depth` and compare the TOC.
- Raise `productivity`.

## 11. Eroding land: stream power, hillslopes and bedrock

**Stream power.** `[stream_power]` cuts valleys into rising ground. Rain
(`runoff`) falls on all the land and gathers into rivers. They erode the
bed at a rate of `erodibility` · Q^m · S^n (Q discharge, S slope), and
carry the debris (up to `transport` capacity, for sand of 0.25 mm; finer
grains move more easily, as in sheet flow) to fans, lakes and the sea. Orographic rain can be added:
- `rain_gradient`: more rain with height;
- `wind_azimuth` and `windward_factor`: more rain on slopes facing the
  wind.

**Hillslope diffusion.** `[hillslope]` moves soil down the slopes of the
land, linearly, or non-linearly up to `critical_slope`.

**Example 36_orographic_range_rain:** a thrust lifts a range (chapter
19), which rivers and soil creep wear down:

```toml
[stream_power]
erodibility = 100
m = 0.5
n = 1
runoff = 0.6  # m/a
transport = 1e+08
sediment_erodibility = 2  # deposits erode twice as fast
rain_gradient = 1  # rain doubles every km of height
wind_azimuth = 90  # wind from the east (the sea)
windward_factor = 20

[hillslope]
diffusivity = 20  # m2/ka
critical_slope = 0.6

[maps]
erosion = true
```

The windward (eastern) flank gets more rain, is dissected more deeply
and sheds more sediment than the lee. `EROSION` and `EXHUMATION` show
where the range lost the most.

**Bedrock units. Example 47_cuesta_scarp_retreat:** the rock under the
deposits is split into units, each with its own erodibility and the
sediment it sheds:

```toml
[[bedrock_unit]]  # upper shale: weak
base = "examples/47_cuesta_scarp_retreat/maps/shale_top.grid"
erodibility = 4  # x [stream_power] erodibility
fractions = [0, 0.1, 0.9]
[[bedrock_unit]]  # upper sandstone: hard
base = "examples/47_cuesta_scarp_retreat/maps/sand_upper.grid"
erodibility = 0.15
fractions = [0.1, 0.8, 0.1]
# ... two more units
```

A unit's `base` is its lower surface in the frame of the rock (m), a
number or a map. A unit lies between its base and the base of the unit
listed above it. As the upland rises and erodes:
- hard sandstones hold scarps (cuestas);
- weak shales are stripped from in front of them;
- the scarps retreat down dip.

`BEDROCK_UNIT_MAP` is the geological map of the outcrop.

**Try:**
- Set every `erodibility` to 1: the cuestas vanish.
- `windward_factor = 1` in example 36 for even rain.

## 12. Slope failure

**What it does.** `[slope_failure]` acts where the ground is steeper
than the `critical_angle` of its sediment:
- the slope fails, and the material runs out as a debris flow until the
  ground is gentler than `runout_angle`;
- grains finer than `fine_diameter` run on as turbidity currents to
  `turbidite_angle`.

**Example 40_fan_delta_collapse:** a sheet-flow fan delta builds into a
300 m deep basin:

```toml
[slope_failure]
critical_angle = [30, 20, 8]  # degrees, per sediment
runout_angle = 2
fine_diameter = 0.05  # mm
turbidite_angle = 0.3
```

The sandy delta front fails in every step and feeds a lobe at its foot. `SLOPE_FAILURE_MAP` shows
the scars (negative) and the lobes (positive) of each step.

**Try:**
- Raise the critical angle of sand (20° → 25°): less fails, and the front
  stands steeper.
- `submarine_only = true` to keep the land intact.
- `bedrock = true` to let the basement fail too.

## 13. Compaction and backstripping

**Compaction.** `[compaction]` gives each sediment a surface porosity
and a decay length (φ = φ0 · e^(−z/c)). Buried layers thin as they go
deeper. The surfaces above them sink, and the result records by how
much (`HORIZON_SHIFT`). A layer that erosion brings up keeps its
thickness, and does not compact again until it is buried deeper than ever
before. `grain_density` (default 2650 kg/m3) sets the weight of the
compacting deposits for `[flexure]` and `[salt]`.

**Example 25_compacting_mud_delta:**

```toml
[[tectonics]]
factor = -0.3  # m/ka x map: basinward subsidence
map = "examples/25_compacting_mud_delta/maps/subsidence.grid"

[compaction]
porosity = [0.35, 0.45, 0.75]  # at the surface
decay_length = [2000, 1500, 300]  # m
```

The muddy delta loses thickness as it is buried, most where it is
thickest, and makes room for more sediment. Compare a run with
`--set "compaction.porosity=[0,0,0]"` (no compaction).

**Backstripping. Example 46_backstripped_shelf_margin:**

```toml
[flexure]
elastic_thickness = 0  # local (Airy) isostasy
sediment_density = 1600
[compaction]
porosity = [0.45, 0.55, 0.75]
decay_length = [2000, 1000, 300]
[backstrip]
grain_density = 2650
mantle_density = 3300
water_density = 1030
```

After the run, the deposits of each step are decompacted and replaced
by water. This gives:
- `BACKSTRIP_THICKNESS`: the decompacted thickness of each step;
- `BACKSTRIP_SUBSIDENCE`: the tectonic subsidence through time.

The example's `NOTE.md` compares the recovered tectonic subsidence with
the water-loaded subsidence the run was given (1.45 times its subsidence
map).

## 14. Sea level

`[time] sealevel_curve` is the sea level against time. Every process
that depends on depth follows it: dispersion through its `level_curve`,
waves, growth, karst, pelagic rain and tides.

| Example | Sea level | What forms |
|---|---|---|
| 18_falling_stage_wedge | steady fall of 70 m | forced regression: downstepping, attached shoreface wedges |
| 19_drowning_shoreline | rise | transgression: backstepping shoreline, ravinement |
| 20_cyclothem_stack | repeated cycles | stacked regressive–transgressive cycles |
| 21_incised_valley_fill | fall then rise | a valley cut at lowstand and filled during the rise |

```toml
sealevel_curve = { include = "examples/18_falling_stage_wedge/curves/sealevel.toml" }
# curve = [[0, 0], [100, -70]]
```

**Look at:**
- `python examples/wheeler.py 20_cyclothem_stack` draws the Wheeler
  (time–distance) diagram and the systems tracts along a section;
- `[sequence]` names the tracts in the run itself (chapter 26).

---

# Part III: Structural regimes

## 15. Faults: the common ideas

Every `[[fault]]` is a kinematic fault. Its key settings are:
- `trace`: the line where the fault meets the surface;
- `type`: normal, reverse, dextral, sinistral, or any `rake`;
- `dip`: the dip in degrees;
- `hw_side`: the hanging-wall side;
- `factor`: the slip rate, in m/ka on the fault plane.

Each step its displacement is added to the tectonic uplift.

- **Hanging-wall side.** `hw_side = 1` puts the hanging wall to the
  right of the trace, looking from its first point to its last.
  - A trace drawn south to north with `hw_side = 1` has its hanging wall
    in the east.
  - A trace drawn north to south with `hw_side = 1` has it in the west.
- **Across the fault.** The motion decays with distance:
  - `hw_decay` and `fw_decay` are the decay distances;
  - `fw_ratio` is the footwall motion as a share of the hanging-wall
    motion (negative: the footwall does not move).
- **Along the fault.** The motion tapers to zero at the tips:
  `taper = "elliptical"`, `"bell"`, or `"none"` for a fault that runs
  off the grid.
- **Profile.** `profile` changes the shape across the fault (listric,
  trishear, elastic, fault-bend, detachment fold); see the chapters
  below.
- **Through time.** `time_curve` changes the slip rate through time. A
  curve that is 0 and then 1 starts a fault late.
- **Horizontal motion.** With `lateral = true` the sediment columns also
  move horizontally with the blocks (strike-slip offset, thrust sheets).
- **When faults move.** Faults move in the middle of each round, so
  sediment answers the new relief in the same step. `[time] rounds` splits
  a step into several moves, for fast faults.

`FAULT_THROW` (m) is written with each step.
`python examples/sedfault.py <example>` draws, along each fault:
- the throw and the throw rate;
- the growth strata (expansion index).

## 16. Vertical tectonics from maps

The simplest structure is a map of uplift (positive) or subsidence
(negative), times `factor` (m/ka) and a `time_curve`:

```toml
[[tectonics]]
factor = -0.3  # m/ka x map: basinward subsidence
map = "examples/25_compacting_mud_delta/maps/subsidence.grid"
```

Several groups add up, and they combine with faults. Example 16 uses a
`[[tectonics]]` map for the flexural subsidence in front of a thrust.
Example 47 uses one for the uplift of an eroding upland. `TECTONICS`
in the result is the total so far.

## 17. Extension

**Half-graben. Example 15_halfgraben_lake:**

```toml
[[fault]]
factor = 1.0  # m/ka
type = "normal"
dip = 60
hw_side = 1  # hanging wall east of the trace
hw_decay = 4000
fw_decay = 1500
fw_ratio = 0.2
taper = "elliptical"
trace = [[6000, 0], [6200, 5000], [6000, 10000]]
```

The hanging wall tilts toward the fault and the footwall rises a little.
A lake fills the wedge-shaped depocentre, which is thickest against the
fault at its centre.

**Relay ramp and fault linkage. Example 26_relay_ramp_rift:** two
overlapping faults make a relay ramp between them.

```toml
[[fault]]  # western fault: links to the eastern one
factor = 1
type = "normal"
dip = 60
hw_side = 1
link_to = 2
link_threshold = 40  # m of slip: links at 40 ka
time_curve = [[0, 1], [40, 1], [40.5, 1.6], [100, 1.6]]  # faster once linked
trace = [[5000, 500], [5000, 6500]]
# (hw_decay, fw_decay, fw_ratio, taper as above)

[[fault]]  # eastern fault
factor = 1
type = "normal"
dip = 60
hw_side = 1
trace = [[7000, 4000], [7000, 9500]]
```

Once the western fault has slipped 40 m, it breaks across the ramp and
joins the eastern one, and the longer fault slips faster. A river
enters through the ramp. The log gives the time of the link.
`sedfault.py` shows the throw profile change from two peaks to one.

**Listric fault and rollover. Example 29_listric_rollover_delta:**

```toml
[[fault]]  # listric growth fault
factor = 1.5
type = "normal"
dip = 60
hw_side = 1
fw_ratio = 0.1
taper = "none"
profile = "inclined_shear"
detachment_depth = 3000
shear_angle = 60  # antithetic shear, from horizontal
trace = [[6000, -1000], [6000, 11000]]
```

The fault flattens into a detachment at 3 km. The hanging wall collapses
along antithetic shear lines into a rollover, and a delta thickens over
it (growth strata).

**Footwall uplift. Example 31_footwall_uplift_gulf:** `profile =
"elastic"`, with the fault cutting from the surface to `bottom_depth =
10000` m in an elastic half-space. The footwall rises and the hanging
wall sinks as computed for a dislocation in an elastic half-space, so
the uplifted footwall sheds fans into the gulf.

**Linked faults, long run. Example 55** is a relay rift with flexure and
compaction, run in four restartable parts (chapter 28).

**Try:**
- `[time] rounds = 2` in example 26, to see the error of the step.
- Raise `hw_decay` for a broader hanging-wall syncline.
- `fw_ratio = -1` for a fixed footwall.

## 18. Strike-slip

**Releasing bend. Example 17_releasing_bend_trough:**

```toml
[[fault]]
factor = 1.0
type = "dextral"
dip = 70
strike = 90  # main strands run east
hw_decay = 1500
fw_decay = 1500
taper = "none"
trace = [[-2000, 7000], [6000, 7000], [9000, 3000], [18000, 3000]]
```

The trace steps across between two eastward strands. With dextral motion
along `strike`, the stepping segment opens, so a pull-apart trough sinks
at the bend. A restraining bend (the step the other way) would rise.

**Offset of the deposits. Example 28_offset_fan_belt:**

```toml
[[fault]]
factor = 20  # m/ka
type = "dextral"
dip = 80
hw_side = 1
taper = "none"
lateral = true
lateral_decay = 0  # rigid blocks
trace = [[4500, -1000], [4500, 11000]]
```

With `lateral = true` the columns themselves move with the blocks. Fans
built against the fault are carried away from their feeders, and new
ones grow, so a belt of offset fans forms. `HORIZON_DX` and
`HORIZON_DY` record the lateral motion of each layer.

## 19. Compression: thrusts and folds

**Thrust front and foreland. Example 16_thrustfront_wedge:** a reverse
fault (`dip = 30`, `fw_ratio = -1`, so the foreland stays put). It is
combined with a `[[tectonics]]` map of flexural subsidence in front of
it. A clastic wedge thickens toward the thrust front.

**Fault-propagation fold (trishear). Example 30_blind_thrust_fold:**

```toml
[[fault]]  # blind thrust
factor = 2
type = "reverse"
dip = 30
hw_side = 1
fw_ratio = -1
taper = "elliptical"
profile = "trishear"
tip_depth = 1200  # m below the surface
trishear_angle = 60
propagation = 2
trace = [[9000, 10500], [9000, -500]]
```

The fault does not reach the surface, and the ground above its tip folds
over a triangular shear zone. With `propagation = 2` the tip climbs 2 m
for every metre of slip, so the fold tightens and the fault approaches
the surface. Rivers deflect around the growing anticline.

**Folding the buried layers. Example 38_trishear_folded_layers:** the
same kind of fold, but with

```toml
[structure]
fold_layers = true
fold_depth_step = 10  # m
```

every buried layer moves by the displacement at its own depth. A
carbonate platform built before the fault starts (at 150 ka) is folded
as a whole: limbs dip more than the growth strata above them.
`python examples/structure_analysis.py 38_trishear_folded_layers` gives
the limb dips along a row.

**Fault-bend fold and piggy-back basin. Example 32_fault_bend_piggyback:**

```toml
[[fault]]
factor = 8
type = "reverse"
dip = 25
hw_side = 1
taper = "none"
profile = "fault_bend"
detachment_depth = 2000  # lower flat
flat_depth = 400  # upper flat under the foreland
lateral = true  # the sheet carries its columns
lateral_decay = 0
trace = [[6000, 10500], [6000, -500]]
```

The thrust sheet rides from the lower flat up the ramp onto the upper
flat. It carries a basin on its back, which fills while it moves.

**Detachment fold. Example 33_detachment_fold_growth:** `profile =
"detachment_fold"` with `detachment_depth = 1500` and `fold_width = 3000`
m. A symmetric fold over a weak layer forms, with growth strata thinning
onto its crest.

**Thrust sequences. Examples 37 and 39.**

`[thrust_sequence]` makes one of several faults slip at a time.

Example 37 is a critical-taper wedge:

```toml
[thrust_sequence]
faults = [1, 2, 3]  # hinterland to foreland
rule = "taper"
critical_taper = 3  # degrees
```

The front thrust is active while the wedge is steeper than its critical
taper. Erosion or sedimentation that lowers the taper brings the thrust
in the hinterland back into action (out of sequence).

Example 39 stacks the thrust sheets:

```toml
[thrust_sequence]
faults = [1, 2]
rule = "slip"
slip = 600  # m on each before the next
[structure]
stack_thrusts = true
```

Each sheet slips 600 m, then the next one in front of it takes over
(forward-breaking). With `stack_thrusts = true` (and `lateral` faults)
each sheet is carried over its footwall, and the sediment it buries is
summed in `FAULT_BURIED`. The stratigraphy is then repeated in the
wells.

**Thrust load and foredeep. Example 35_thrust_load_foredeep:** the
thrust sheet itself loads an elastic plate (chapter 20):

```toml
[flexure]
elastic_thickness = 500
tectonic_density = 2600  # the thrust sheet loads the plate
```

A foredeep sinks in front of the range and fills.

**Range and foreland. Example 34** adds stream-power erosion of the
range, and **example 36** orographic rain (chapter 11).

## 20. Flexure and thermal subsidence

**Flexure.** `[flexure]` bends an elastic plate of thickness
`elastic_thickness` (Te, m) under the changing load. The load is the
sediment, the water and, with `tectonic_density` above 0, the uplift of
thrusts and folds. `elastic_thickness = 0` gives local (Airy) isostasy.
`FLEX_DEFLECTION` is the deflection (m, positive down).

**Thermal subsidence. Example 27_flexural_sag_delta:**

```toml
[flexure]
elastic_thickness = 1000  # flexural parameter about 5 km
sediment_density = 2300

[thermal]
beta = "examples/27_flexural_sag_delta/maps/beta.grid"  # stretching factor
rift_end = -2000  # ka: stretching ended 2 Myr before the start
time_constant = 62800  # ka
```

A stretched basin cools and sinks, fastest where `beta` is highest. The
delta that fills it loads the plate and deepens the sag further.
`THERMAL_SUBS` is the thermal part.

**Try:**
- `elastic_thickness = 0`: the load is compensated right under itself.
- `elastic_thickness = 5000`: the plate spreads the load widely.

## 21. Salt

**Example 45_salt_withdrawal_minibasins:**

```toml
[salt]
thickness = "examples/45_salt_withdrawal_minibasins/maps/salt.grid"  # m
roof = "examples/45_salt_withdrawal_minibasins/maps/roof.grid"  # m of overburden at the start
viscosity = 1e+17  # Pa s
load_spread = 500  # m
salt_density = 2200
overburden_density = 2300
```

A viscous salt layer lies under the model. Where the delta loads it, it
flows away toward thin roofs:
- minibasins sink under the depocentres;
- salt rises in walls and diapirs between them.

`SALT_THICKNESS` and `SALT_ROOF` are written every step. `load_spread`
smooths the head over the strength of the overburden. Set it too small
and the salt collapses into single-node diapirs.

**Try:** a lower `viscosity` gives faster withdrawal and deeper
minibasins.

## 22. Starting from an interpretation

**Example 59_imported_fault_interpretation** builds a half-graben on a
UTM grid from interpretation exports:

```toml
[grid]
cellside = 100
xorigin = 612000  # m (UTM) of node (0, 0)
yorigin = 4210000
rotation = 20  # degrees clockwise

[[bedrock_unit]]  # soft pre-rift cover
base = { file = "examples/59_imported_fault_interpretation/interpretation/cover_base_depth.xyz", z_factor = -1 }
erodibility = 4
fractions = [0, 0.2, 0.8]

[[fault]]  # border fault
factor = 0.6
type = "normal"
trace = { file = "examples/59_imported_fault_interpretation/interpretation/faults.csv", name = "F1" }
# ...
[[fault]]  # from fault sticks
trace = { file = "examples/59_imported_fault_interpretation/interpretation/fault_sticks.xyz", name = 1 }
```

- Fault traces come from a CSV of named lines or from fault sticks (a
  stick number). They are given in world coordinates and turned into
  model coordinates by `[grid]`.
- A depth horizon (`z_factor = -1`: positive down) is resampled on the
  grid as the base of a bedrock unit.
- The bathymetry can be imported the same way.

§3 lists the formats.

---

# Part IV: Results and workflow

## 23. Reading the results

A result (`.grid` text or `.gridb` binary) holds:
- the grid;
- the initial state;
- for every step: the time, the sea level, the surface (`SURFACE_P<n>`),
  the composition of the step (`SED1`, ...) and the maps of the
  processes that ran (§5).

The tools in `examples/` read results; each takes an example name or a
result file:

| Script | Gives |
|---|---|
| `check_examples.py` | measures and `summary.png`: surfaces, thickness, composition, two sections; extra figures for the features a run uses (facies, provenance, budget, sequence, ...) |
| `wheeler.py` | Wheeler diagram and systems tracts along a section: `wheeler.py 20_cyclothem_stack`, or `wheeler.py <result.gridb> --section x0 y0 x1 y1 --out <prefix>` |
| `sedfault.py` | throw, throw rate and expansion index along each fault: `sedfault.py 26_relay_ramp_rift` |
| `structure_analysis.py` | limb dips, throw, exhumation and buried strips along a west–east row: `structure_analysis.py 38_trishear_folded_layers` |
| `run_examples.py` | runs several examples at a time (`-j 2`) |

For 3-D viewing, export to ParaView (chapter 24): `.pvd` files step
through the model as it grows.

The **log** of a run ends with:
- the time taken;
- the volume balance (what each process brought, made, carried off the grid
  or dissolved, and whether it adds up);
- the stability table (chapter 28);
- the tables of the features in use: grain-class budget, provenance
  volumes, systems tracts.

Keep it: `build/STDSA run.toml > run.log 2>&1`.

## 24. Export to other programs

`export` lists files written after the run, by extension:

| Extension | For |
|---|---|
| `.pvd` (+ `.vts` per step) | ParaView time series; `export_every = n` keeps every n-th step |
| `.vts` | one ParaView file of the final state |
| `.nc` | NetCDF with all steps |
| `.grdecl` | Eclipse corner-point grid of the final layers: porosity, facies, net, provenance (Petrel, ResInsight, OPM) |
| `.zmap`, `.cps` | ZMAP+ and CPS-3 grids of the horizons |
| `.csv`, `.xyz` | tables of the layers and horizons |

**Example 57_deltaic_reservoir_export:**

```toml
export = [
  "examples/57_deltaic_reservoir_export/output/model.grdecl",
  "examples/57_deltaic_reservoir_export/output/model.zmap",
  "examples/57_deltaic_reservoir_export/output/model.cps",
  "examples/57_deltaic_reservoir_export/output/model.csv",
  "examples/57_deltaic_reservoir_export/output/model.xyz",
]
```

With `[[facies]]`, `[provenance]` and `[compaction]` in the run, the
corner-point grid carries facies, net, source and porosity. §6 gives the
details: the layers that are merged, pinch-outs, and coordinates.

## 25. Synthetic seismic and wells

**Example 52_synthetic_seismic_margin** turns the final deposit into
seismic and well logs:

```toml
[synthetic]
matrix_velocity = [5500, 5500, 3500]  # m/s, per sediment
grain_density = [2650, 2650, 2700]
basement_velocity = 2400
basement_density = 2100
frequency = 250  # Hz, Ricker peak
sample_interval = 0.25  # ms
well_step = 0.1  # m

[[seismic]]  # dip line
file = "dip_line.sgy"
y = 35000
[[seismic]]  # strike line
file = "strike_line.sgy"
x = 57500

[[well]]
name = "W1_shelf"
x = 35000
y = 35000
```

How it is computed:
- Porosity comes from `[compaction]`, or from `porosity` and
  `decay_length` given here.
- Velocity follows the Raymer and Wood rock physics, and density
  follows from the porosity.
- Normal-incidence reflectivity is convolved with a Ricker wavelet.

What it writes:
- SEG-Y lines (one row or column; `[min, max]` for a strip; no `x` or
  `y` for a volume);
- LAS 2.0 logs with porosity, velocity, density, impedance, age,
  lithology and the synthetic trace;
- with `[[facies]]` or `[provenance]` in the run, also facies and source
  logs.

The frequency is high here because the deposit is thin: at most
about 110 m. Use 20–40 Hz to compare with field seismic.

**Depth migration. Example 61_pinnacle_depth_imaging** images carbonate
pinnacles in time and in depth:

```toml
[depth_migration]  # optional; the defaults suit most runs
velocity_scale = 1  # migration velocity / true velocity

[[seismic]]  # dip line through three pinnacles
file = "dip_line.sgy"
y = 5000
depth_migration = true

[[seismic]]  # cube around the middle pinnacle (migrated in 3-D)
file = "cube.sgy"
x = [6000, 9000]
y = [3500, 6500]
depth_migration = true
```

With `depth_migration = true` a `[[seismic]]` table writes three more
files next to its own:
- `<name>_zero_offset.sgy`: the zero-offset time section, modelled as an
  exploding reflector with a one-way wave equation. It has what the
  convolution traces lack: diffractions from edges and steep flanks, and
  the true time geometry of dipping and curved reflectors. Where the
  layers are flat the two are the same.
- `<name>_depth.sgy`: that section migrated to depth with PSPI (phase
  shift plus interpolation), sampled every `depth_step` metres down from
  the datum. Each reflector comes out at its depth, with its reflection
  coefficient as amplitude.
- `<name>_velocity.sgy`: the interval velocity in depth.

What to look for:
- In time, fast reef over slow water pulls the base of each pinnacle up
  by about 60 ms (velocity pull-up). In the depth image the base is flat
  again, within a depth sample or two (3.8 m each) of its true depth.
- Set `velocity_scale = 0.9`: the time files stay the same, and the
  depth image comes out 10 % too shallow (1.1: too deep). This is how a
  wrong velocity model shows in real depth imaging.
- `python examples/check_examples.py 61_pinnacle_depth_imaging` prints
  these checks and draws `output/depth_imaging.png`.

Notes:
- Choose the trace spacing (`cellside` × `every`) small enough for the
  dips you want to image. Dips steeper than about asin(V / (4 fmax Δx))
  are aliased; with 100 m cells and a 30 Hz wavelet that is only a few
  degrees in slow sediment.
- A cube takes much longer than a line: each depth step needs 2-D
  Fourier transforms. In an OpenMP build (`-DSTDSA_OPENMP=ON`) the
  frequencies run in parallel, with the same files.
- The other settings are `depth_step`, `depth`, `reference_spacing`,
  `max_references`, `padding` and `max_frequency` (FILE_FORMATS.md,
  section 4n).

## 26. Provenance, facies, budget and systems tracts

**Provenance. Example 53_rift_provenance_fans:**

```toml
[provenance]
basement = "bedrock"
channel = ["axial", "footwall", "footwall", "dipslope"]  # one per channel source
```

Each sediment is carried as one copy per source. Sources with the same
name are counted together. The result has:
- `PROV_<NAME>` maps (the part of each step's deposit from each source);
- the source volumes in the log;
- source curves in the wells;
- `sources` in `[[measure]]` tables.

Growth, pelagic rain and bedrock units can be named too (§4o).

**Facies. Example 54_shoreface_facies_cycles:** rules taken in order,
the first that holds wins.

```toml
[[facies]]
name = "fluvial_channel"
water_depth = [-1000, 0]  # above sea level
sediments = [1, 2]
fraction = [0.6, 1]
net = true
[[facies]]
name = "floodplain"
water_depth = [-1000, 0]
[[facies]]
name = "shoreface"
water_depth = [0, 10]
sediments = [1, 2]
fraction = [0.5, 1]
net = true
# ... offshore_transition, shelf_sand (thickness = [0.05, 1000]) ...
[[facies]]
name = "offshore_mud"  # everything else
```

The result has:
- `FACIES` for every step;
- after the run: `NET_TO_GROSS`, `NET_THICKNESS`, `NET_BODY` (the
  connected net bodies, ranked by volume) and `CONNECTED_FRACTION` (the
  part of the net in the largest body).

**Grain-class budget. Example 58_shelf_sediment_budget:**

```toml
[budget]
file = "examples/58_shelf_sediment_budget/output/budget.csv"
```

The file has one row per step and process, with the volume of each grain
class added to or taken from the deposit. The log ends with the totals,
which close on the change of the grid.

**Systems tracts. Example 60_shelf_systems_tracts:**

```toml
[sequence]
file = "examples/60_shelf_systems_tracts/output/sequence.csv"
```

Every step:
- the shoreline of the whole grid is measured: land area, length and
  mean move;
- the relative sea-level change at the shoreline is computed (sea level
  less uplift);
- the tract follows from both:
  - FSST: falling relative sea level;
  - TST: rising, with the shore moving landward;
  - LST: rising, with the shore moving basinward after a fall;
  - HST: rising, with the shore moving basinward after a transgression;
- the key surfaces BSFR, SB, MRS and MFS are placed where the tract
  changes.

The maps are `ACCOMMODATION`, `A_TO_S` and `SYSTEMS_TRACT`. The log ends
with a table of the tracts.

## 27. Changing values, ensembles and calibration

**`--set`** changes any value of the run file:
- the key is its path, with tables separated by `.` and array elements
  counted from 1;
- the value is written in TOML, and a string needs quotes inside the
  shell quotes.

```bash
build/STDSA run.toml --set "dispersion[1].diffusivity=500" \
  --set "time.sealevel_curve[2][2]=-20" --set "output='runs/b/result.gridb'"
```

**`--measures file.toml`** writes measures of the result to
`measures.csv`: thickness, volume, fraction, net-to-gross, elevation,
shoreline, or the misfit to an observed isopach or horizon map. Each can
be taken over a region, by sediment and by source (§7).

**Ensembles. Example 50_delta_supply_ensemble:**

```bash
build/STDSA --ensemble examples/50_delta_supply_ensemble/ensemble.toml
```

```toml
run = "examples/50_delta_supply_ensemble/run.toml"
output = "examples/50_delta_supply_ensemble/output/ensemble"
method = "morris"
trajectories = 8  # 8 x (4 + 1) = 40 members
levels = 4
seed = 50
threads = 4

[[parameter]]
key = "channel[1].sources[1][5]"  # sand supply
min = 0.015
max = 0.07
# ... subsidence, sea level, dispersion (scale = "log")

[[measure]]
name = "shoreline_km"
kind = "shoreline"
# ... volume, sand fraction, net-to-gross in a well area, offshore mud
```

The members run `threads` at a time. `members.csv` gets the values and
measures of each member, and `sensitivity.csv` the Morris μ* and σ:
which value moves which measure most. Other methods are:
- `latin_hypercube`;
- `grid`;
- `list` (your own members).

**Calibration. Example 51_delta_calibration:** `method = "calibrate"`
with `[[target]]` tables:

```toml
method = "calibrate"  # Nelder-Mead simplex
max_runs = 120
tolerance = 0.02
initial_step = 0.25

[[target]]
measure = "sand_fraction"
value = 0.33584
sigma = 0.002
[[target]]
measure = "isopach_rms_m"  # thickness_misfit against an observed map
value = 0
sigma = 4.5
```

A simplex search finds the values that bring the measures nearest their
targets (each weighted by 1/σ), running its trial points together.
`best.csv` gets the best fit. The example is a twin experiment: its
observations come from a run with known values, which the calibration
recovers.

## 28. Long runs: checkpoints and stability

**Checkpoints. Example 55_gulf_rift_checkpoints:**

```toml
[checkpoint]
every = 15  # steps: after steps 15, 30, 45 and 60
keep = "all"  # "last" (default): only the newest
```

Each checkpoint (`result_<step>.ckpt`) holds the full state. If a run
stops:

```bash
build/STDSA --restart examples/55_gulf_rift_checkpoints/output/result_30.ckpt \
  examples/55_gulf_rift_checkpoints/run.toml
```

This goes on from step 30, and the result is the same, byte for byte,
as a run without a stop. With a larger `step_count`, a finished run
runs on. A checkpoint refuses a run file whose inputs have changed.

**Stability. Example 56_ria_stability_control:** every run ends with a
table of each scheme. For each it gives:
- the increments it needed and used;
- the largest diffusion number it reached against its limit;
- the calls that a cap cut short.

A warning names the scheme and what to change.

```toml
[stability]
height_tolerance = 0.005  # m, slope dispersion
diffusion_number = 0.2  # at most per increment (limit 0.25)
cap_factor = 15  # on every cap of increments and passes
on_limit = "warn"  # "stop": stop when a cap is reached or volume is lost
```

The snippet is that of example 56. `height_tolerance` is the largest
estimated height error of an increment of slope dispersion (default 0.01 m), `wave_height_tolerance`
the same for the waves (default 0.1 m): a smaller value takes more
increments and is more accurate; the log gives the largest error accepted.
`diffusion_number` adds increments to hillslope
diffusion, which costs time but gives smoother, more accurate results.
`cap_factor` raises the caps that keep runaway cases short.

## 29. Troubleshooting

| Symptom | What to check |
|---|---|
| The run stops at once with `file:line` | a misspelled key, a wrong type, a map of the wrong size, a missing `factor`, a dispersion `factor` (now `diffusivity`); the message says which |
| Checkerboard or spiky surfaces | the stability table at the end of the log: set `[stability] diffusion_number = 0.2` (hillslope) or a smaller `height_tolerance` (dispersion), or reduce the `step_duration` |
| A warning that a cap was reached | raise `[stability] cap_factor`, or reduce the process strength; `on_limit = "stop"` makes it an error |
| Nothing is deposited | the sources are on the grid (x, y in m from node (0, 0)); the sediment supply has one number per sediment type; `factor` is not 0; the curves are not 0 over the elevations of interest |
| A river stops in a hollow | a hollow deeper than the river is a lake, which it fills first; fill the hollow in the start surface if it is not meant |
| Waves do nothing | `move_sediment` is not false; the shares of the time are not tiny; the azimuth is where the waves come *from* (90 = east) |
| A fault moves the wrong side | `hw_side` is relative to the trace direction (chapter 15) |
| Lateral fault motion does nothing | motion under half a cell over the run moves no columns; use a higher rate or smaller cells |
| Different results after a code change | run `ctest` (README): every example must stay byte-identical unless the change is meant to alter results |
| Slow runs | rivers, waves, turbidity currents and dispersion dominate; fewer sediment types, larger cells or longer steps help; an ensemble runs members in parallel (`threads`) |

Two runs of the same input on one computer give the same bytes, on any number
of threads. Another compiler or system has other mathematical functions, so
results can differ there in the last digits, and where rivers choose their own
course also in the place of a channel. The stored results come from macOS.

## 30. Index of examples by topic

| Topic | Examples |
|---|---|
| Dispersion, rivers | 01 scree apron, 02 braided gravel sheet, 03 sinuous floodbelt, 04 bird's-foot lobes, 06 tidal funnel, 62 armoured gravel bed |
| Turbidity currents | 13 basin-floor lobe, 14 gullied slope |
| Waves, longshore currents | 05 cuspate wavefront, 07 strandplain drift, 22 longshore spit, 63 barrier coast in a rising sea, 64 sand and mud on a shelf |
| Sheet flow | 23 sheetflood fan delta, 40 fan-delta collapse |
| Tides | 42 macrotidal estuary, 56 ria stability control |
| Carbonate growth | 08 ooid ramp, 09 windward rim, 10 lagoon ring, 11 reef versus river, 12 pinnacle field, 24 reef gap fans, 48 carbonate factory ramp |
| Karst, cementation | 41 karst cycle platform, 49 cemented platform top |
| Pelagic rain, organic matter | 43 pelagic drape and CCD, 44 silled-basin source rock |
| Eroding land | 34 thrust range and foreland, 36 orographic range rain, 47 cuesta scarp retreat |
| Slope failure | 40 fan-delta collapse |
| Compaction, backstripping | 25 compacting mud delta, 46 backstripped shelf margin |
| Sea level | 18 falling-stage wedge, 19 drowning shoreline, 20 cyclothem stack, 21 incised valley fill, 60 shelf systems tracts |
| Extension | 15 half-graben lake, 26 relay ramp rift, 29 listric rollover delta, 31 footwall uplift gulf, 53 rift provenance fans, 55 gulf rift checkpoints, 59 imported fault interpretation |
| Strike-slip | 17 releasing bend trough, 28 offset fan belt |
| Compression | 16 thrust-front wedge, 30 blind thrust fold, 32 fault-bend piggy-back, 33 detachment fold growth, 34 thrust range and foreland, 35 thrust-load foredeep, 37 critical-taper wedge, 38 trishear folded layers, 39 thrust stack repeat |
| Flexure, thermal subsidence | 27 flexural sag delta, 35 thrust-load foredeep, 46 backstripped shelf margin |
| Salt | 45 salt withdrawal minibasins |
| Ensembles, calibration | 50 delta supply ensemble, 51 delta calibration |
| Synthetic seismic and wells | 52 synthetic seismic margin (wells also in 53, 54, 55), 61 pinnacle depth imaging (zero-offset section and PSPI depth migration) |
| Provenance, facies | 53 rift provenance fans, 54 shoreface facies cycles, 57 deltaic reservoir export |
| Export, budget, import | 57 deltaic reservoir export, 58 shelf sediment budget, 59 imported fault interpretation |
| Checkpoints, stability | 55 gulf rift checkpoints, 56 ria stability control |

Each example folder has a `NOTE.md` with its analog, what to look for
and the measured values. [examples/README.md](../examples/README.md)
lists them all.

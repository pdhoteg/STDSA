# Longshore spit at a coastal corner

**Setting.** Swell mostly from the east-south-east carries sand to the north along a sandy coast; the coast steps back west into a bay north of y = 6 km; no river, 0.6 ka. Waves of 1.5 m from four directions for 5 % of the time. The waves, the slope of the land and the time are assumed.

**Nearest analog.** Sandy Hook, New Jersey.

**What to check.** A free spit grows from the corner to the north, on the line of the southern coast: 2.8 km long after 0.6 ka, about 4.7 m a year (Sandy Hook: 27 m a year, with much sand added by people). It is up to 14.5 m thick, 95 % sand, 200 to 300 m wide, and closes off a bay in its lee. Its top is flat, at the sea level: nothing is built above it, and parts that lie a few millimetres to decimetres lower are drawn as water. About 55 000 m3 of sand a year pass along the southern coast (DRIFT_MAP), which stays within 0.1 km of its start because sand comes in over the south edge as fast. After 0.8 ka the spit would reach the edge of the grid. The current of the waves is in the maps WAVE_CUR_VX_MAP and WAVE_CUR_VY_MAP.

Run (from the repository folder):

```bash
build/STDSA examples/22_longshore_spit/run.toml
```

The result is written to `examples/22_longshore_spit/output/result.gridb`. `python examples/check_examples.py 22_longshore_spit` prints the measures to compare with the analog and draws `examples/22_longshore_spit/output/summary.png`.

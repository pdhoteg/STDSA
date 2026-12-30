# Thrust stack: imbricates carry their hanging wall over the basin fill

**Setting.** Deltas fill a basin for 100 ka; then two emergent thrusts (dip 30, 10 m/ka) break forward one after the other (thrust sequence by slip: 600 m on the western one, then the eastern one); each carries its hanging wall east over the footwall (stack_thrusts), so the basin fill in front of it is overridden and buried under the sheet: a repeated section, summed in FAULT_BURIED.

**Box, time and river.** 16 x 10 km in cells of 100 m, 200 ka. Two catchments of 100 km2, erosion 0.04 mm/a (assumed); in flood 50 times the mean water (assumed).

**Nearest analog.** imbricate thrust stacks with repeated sections, such as the foothills of the Canadian Rockies and the Moine thrust belt (Scotland), at a small scale.

**What to check.** The log lists the thrust sequence and reports when the eastern thrust takes the slip (after 600 m on the western one, at 160 ka). Each sheet moves east over its footwall by its heave: FAULT_BURIED shows a strip east of each trace where the basin fill of the footwall now lies under the sheet, about 0.5 km wide and 23-47 m thick (thicker towards the basin) at x = 6 km, about 0.3 km wide and 29-40 m thick at x = 9 km, about 0.29 km3 in all (structure_analysis.py). Without stack_thrusts the sheet stops at the trace and the overridden columns are lost. With twice the rounds of a step ([time] rounds) the deposit is 5 % smaller.

Run (from the repository folder):

```bash
build/STDSA examples/39_thrust_stack_repeat/run.toml
```

The result is written to `examples/39_thrust_stack_repeat/output/result.gridb`. `python examples/check_examples.py 39_thrust_stack_repeat` prints the measures to compare with the analog and draws `examples/39_thrust_stack_repeat/output/summary.png`.

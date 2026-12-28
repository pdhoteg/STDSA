# Fan-delta collapse: slumps, debris lobes and turbidites

**Setting.** Sheet floods from a steep range build a fan delta over a coast that drops at 20 degrees into a basin 300 m deep; the front fails where it is steeper than its critical angle (30 degrees for gravel, 20 for sand, 8 for mud); the failed mass runs out as debris flows that stop on ground gentler than 2 degrees, and the mud runs on as turbidity currents down to 0.3 degrees.

**Nearest analog.** Fan deltas of the Gulf of Corinth (Greece), whose fronts fail in slumps that feed debris lobes and turbidites on the basin floor.

**What to check.** The front of the fan delta fails in every step: 0.033 km3 in 100 ka (SLOPE_FAILURE_MAP and the line "Slope failure" of the log), 72 % of it opposite the fan (y = 4-6 km). It fails near the top of the front (x = 4.7-4.8 km), at most 3 m at a node in a step, and settles as a lobe up to 18 m thick at its foot (x = 5.4-6.7 km). Without [slope_failure] the sediment stays on the front: up to 67 m thick there against 36 m, and slopes of up to 29 degrees against 24. The coast holds its place at the fan and goes back 0.3 km to the north and south, where no sediment arrives. Little mud (0.002 km3) runs on as turbidity currents, as the deposit is mostly sand and gravel, coarser than the fronts of the analog. The volume that fails depends on the slope of the bed at the start (about half at 18 degrees), so it is no test against nature; a step of 2 ka holds the sum of many failures, not single events.

Run (from the repository folder):

```bash
build/STDSA examples/40_fan_delta_collapse/run.toml
```

The result is written to `examples/40_fan_delta_collapse/output/result.gridb`. `python examples/check_examples.py 40_fan_delta_collapse` prints the measures to compare with the analog and draws `examples/40_fan_delta_collapse/output/summary.png`.

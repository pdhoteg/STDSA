# Basin-floor lobe: sand carried through a canyon

**Setting.** Turbidity currents through a canyon in the slope, one event of 6 hours per ka. Water, sediment and events are assumed.

**Nearest analog.** Navy Fan, California Borderland (small, sand-rich), as a similar setting; no measured value is compared.

**What to check.** The canyon keeps its form and its floor is lowered by less than 1 m, at its mouth by 2 m. The shelf edge beside it, a sharp break at the start, is rounded by slope dispersion: 7 to 10 m lower along the whole coast at x = 4 km. Beyond its mouth the currents pass for about 1.5 km without leaving a deposit, then lay down one lobe: thicker than 5 m over about 5 x 5 km, up to 18 m, 70 % sand in the middle and mud from x = 13 km on. The head of the canyon above the source fills by up to 18 m, because the currents start below it. Source and supply never change, so there is one lobe and no stack of lobes that switch, and no branching channel. With twice the rounds of a step ([time] rounds) the final surface differs by 0.32 m rms.

Run (from the repository folder):

```bash
build/STDSA examples/13_basin_floor_lobes/run.toml
```

The result is written to `examples/13_basin_floor_lobes/output/result.gridb`. `python examples/check_examples.py 13_basin_floor_lobes` prints the measures to compare with the analog and draws `examples/13_basin_floor_lobes/output/summary.png`.

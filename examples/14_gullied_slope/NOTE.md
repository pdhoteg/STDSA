# Gullied slope: open gullies, muddy drape and aprons

**Setting.** Four turbidity currents on the slope, one event of 12 hours per ka, and mud settling from the sea. Water, sediment and events are assumed.

**Nearest analog.** Niger Delta and US Atlantic (New Jersey) continental slopes, as similar settings; no measured value is compared.

**What to check.** Four straight gullies, 9 to 10 m deep with floors 0.5 to 1 km wide, form on an even slope. The currents keep the floors clean and wear them by 1 to 2 m, while 5 to 9 m of mostly mud settle between them: the gullies are more built up than cut. At the foot of the slope four aprons have grown together, up to 42 m thick. The gullies lie where the four sources are; the run does not explain their spacing. With twice the rounds of a step ([time] rounds) the final surface differs by 0.84 m rms.

Run (from the repository folder):

```bash
build/STDSA examples/14_gullied_slope/run.toml
```

The result is written to `examples/14_gullied_slope/output/result.gridb`. `python examples/check_examples.py 14_gullied_slope` prints the measures to compare with the analog and draws `examples/14_gullied_slope/output/summary.png`.

# Bird's-foot lobes: river-dominated delta into calm water

**Setting.** One mud-rich river into a shallow bay, no waves.

**Box, time and river.** 16 x 10 km in cells of 100 m, 0.045 ka. Wax Lake outlet: 40 % of the Atchafalaya, land gain 1.2 km2/a, sand 18 to 38 %; load set to the mud and sand that stay; in flood 4800 m3/s, 2 times the mean (assumed).

**Nearest analog.** Wax Lake and Atchafalaya deltas, Louisiana (shoal-water lobes of the Mississippi delta plain).

**What to check.** The delta builds 3.6 km into the bay in 45 years (mean shoreline from x = 4.2 to 7.9 km), 0.22 km3, 2-3 m thick on average, with an uneven, lobed front; sandy near the river (mud 0.3-0.45), mud 0.7 and more beyond x = 7 km.

Run (from the repository folder):

```bash
build/STDSA examples/04_birdsfoot_lobes/run.toml
```

The result is written to `examples/04_birdsfoot_lobes/output/result.gridb`. `python examples/check_examples.py 04_birdsfoot_lobes` prints the measures to compare with the analog and draws `examples/04_birdsfoot_lobes/output/summary.png`.

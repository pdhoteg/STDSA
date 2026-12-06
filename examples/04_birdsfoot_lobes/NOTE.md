# Bird's-foot lobes: river-dominated delta into calm water

**Setting.** One mud-rich river into a shallow bay, no waves.

**Nearest analog.** Wax Lake and Atchafalaya deltas, Louisiana (shoal-water lobes of the Mississippi delta plain).

**What to check.** Lobate to digitate delta built into water a few m deep, distributary channels with sandy mouth bars, mud between them and offshore, shoreline advancing about 1-3 km.

Run (from the repository folder):

```bash
build/STDSA examples/04_birdsfoot_lobes/run.toml
```

The result is written to `examples/04_birdsfoot_lobes/output/result.gridb`. `python examples/check_examples.py 04_birdsfoot_lobes` prints the measures to compare with the analog and draws `examples/04_birdsfoot_lobes/output/summary.png`.

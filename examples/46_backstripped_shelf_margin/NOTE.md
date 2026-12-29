# Backstripped shelf margin: tectonic subsidence recovered from the deposits

**Setting.** Muddy delta on a margin that sinks basinward (0 to 0.2 m/ka) and sinks further under its own load (local isostasy), its muds compacting, with two 30 m sea-level cycles; after the run the deposits are backstripped.

**Box, time and river.** 80 x 50 km in cells of 500 m, 200 ka. Margin river of 200 m3/s, 1 Mt/a (assumed); in flood 800 m3/s, 4 times the mean (assumed).

**Nearest analog.** backstripping of passive-margin wells, US Atlantic margin (COST B-2) and North Sea.

**What to check.** The margin sinks 0 to 40 m in 200 ka (0.2 m/ka x the subsidence map); backstripping gives it as the water-loaded subsidence, rho_m / (rho_m - rho_w) = 1.45 times more: 0 to 58 m. Over the 1230 km2 under the sea all run long BACKSTRIP_SUBSIDENCE is within 0.05 to 0.2 m RMS of that at 50, 100, 150 and 200 ka (95 % within 0.3 m; at the end max 58.5 against 58.1 m). On the land, where the river builds its plain above the sea and cuts into the upland, the deposits do not record the depth of water and the backstrip is up to 20 m off. The deposit (118 km3, up to 89 m, 59 % mud) bends the margin down by up to 41 m under its own weight (FLEX_DEFLECTION) and compacts: horizons sink by up to 10 m, the 100 ka horizon by 0.8 m on average where the deposit is thicker than 10 m.

Run (from the repository folder):

```bash
build/STDSA examples/46_backstripped_shelf_margin/run.toml
```

The result is written to `examples/46_backstripped_shelf_margin/output/result.gridb`. `python examples/check_examples.py 46_backstripped_shelf_margin` prints the measures to compare with the analog and draws `examples/46_backstripped_shelf_margin/output/summary.png`.

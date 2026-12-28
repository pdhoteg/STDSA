# Salt withdrawal minibasins: a delta sinking into salt

**Setting.** Two rivers build a delta over a salt layer 600 m thick; the load of the delta drives the salt away from under it (withdrawal minibasins) toward three spots with a thin roof, which rise as diapirs.

**Box, time and river.** 16 x 10 km in cells of 100 m, 200 ka. Small delta branch of 10 m3/s (assumed); in flood 40 m3/s, 4 times the mean (assumed).

**Nearest analog.** northern Gulf of Mexico salt basin (Pliocene-Pleistocene minibasins); Lower Congo Basin, Angola.

**What to check.** The delta crosses the whole salt basin in 200 ka (3.3 km3, the shoreline 10 km out), and its weight drives the salt (SALT_THICKNESS) from under it toward the three thin-roofed spots, which rise as diapirs by up to 90 m (TECTONICS), while the ground elsewhere sinks by up to 52 m. The delta cannot cover the domes: they stay as round gaps in the deposit, ringed by rim synclines. The fill is thickest over the salt edge (x = 5-6 km), up to 74 m; between x = 5 and 9 km it is 39 m on average, against 26 m (and at most 29 m) without the salt.

Run (from the repository folder):

```bash
build/STDSA examples/45_salt_withdrawal_minibasins/run.toml
```

The result is written to `examples/45_salt_withdrawal_minibasins/output/result.gridb`. `python examples/check_examples.py 45_salt_withdrawal_minibasins` prints the measures to compare with the analog and draws `examples/45_salt_withdrawal_minibasins/output/summary.png`.

# Releasing-bend trough: pull-apart basin on a strike-slip fault

**Setting.** Dextral fault stepping to the right (releasing bend), rivers.

**Box, time and river.** 16 x 10 km in cells of 100 m, 100 ka. Dry catchments of 200 and 100 km2, erosion 0.02 mm/a (assumed); in flood 100 times the mean water (assumed).

**Nearest analog.** Dead Sea basin (Dead Sea Transform); Ridge Basin, California.

**What to check.** A rhomb-shaped trough at the bend, up to 91 m of fill against 0-2 m outside (1.0 km3), with steep margins; the river from the west fills its near end with gravel (0.5) and the far end with sand and mud (gravel 0.1). A lake 5 km long is left at the far end after 100 ka.

Run (from the repository folder):

```bash
build/STDSA examples/17_releasing_bend_trough/run.toml
```

The result is written to `examples/17_releasing_bend_trough/output/result.gridb`. `python examples/check_examples.py 17_releasing_bend_trough` prints the measures to compare with the analog and draws `examples/17_releasing_bend_trough/output/summary.png`.

# Thrust-front wedge: foreland basin in front of a thrust

**Setting.** Reverse fault uplift, flexural subsidence, transverse rivers.

**Box, time and river.** 16 x 10 km in cells of 100 m, 100 ka. Two catchments of 100 km2, erosion 0.1 mm/a (assumed); in flood 50 times the mean water (assumed).

**Nearest analog.** South-Pyrenean foreland (Tremp-Graus basin), Spain.

**What to check.** Coarse fans along the thrust front merge into a sheet up to 37 m thick (3.4 km3), thickest at x = 4-6 km and 24 m thick at the east edge. Gravel is 0.39-0.45 of the deposit out to x = 11 km and vanishes at the east edge, where two thirds are mud. The coast moves 5.1 km east: the rivers fill the basin faster than it sinks.

Run (from the repository folder):

```bash
build/STDSA examples/16_thrustfront_wedge/run.toml
```

The result is written to `examples/16_thrustfront_wedge/output/result.gridb`. `python examples/check_examples.py 16_thrustfront_wedge` prints the measures to compare with the analog and draws `examples/16_thrustfront_wedge/output/summary.png`.

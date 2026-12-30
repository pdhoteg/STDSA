# Falling-stage wedge: forced regression

**Setting.** Sea level falls 70 m in 100 ka.

**Box, time and river.** 80 x 50 km in cells of 500 m, 100 ka. Small coastal river of the Gulf of Lions; all coastal rivers there bring about 5 % of the total; used here: 0.4 Mt/a; in flood 450 m3/s, 10 times the mean (assumed).

**Nearest analog.** Late Pleistocene forced-regressive wedges, Rhone shelf (Gulf of Lions).

**What to check.** Sea level falls 70 m in 100 ka and the shoreline moves 51 km out, first fast over the flat shelf (28 km in 10 ka), then slowly down the slope. The shelf keeps a thin sheet (2-6 m) cut by the river; the falling-stage wedges lie at the shelf edge and slope, 17-25 m thick on average and up to 39 m, 63 % mud (29 km3 in all).

Run (from the repository folder):

```bash
build/STDSA examples/18_falling_stage_wedge/run.toml
```

The result is written to `examples/18_falling_stage_wedge/output/result.gridb`. `python examples/check_examples.py 18_falling_stage_wedge` prints the measures to compare with the analog and draws `examples/18_falling_stage_wedge/output/summary.png`.

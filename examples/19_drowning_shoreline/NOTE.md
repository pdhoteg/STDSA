# Drowning shoreline: transgression

**Setting.** 60 m rise, fast at first, with modest supply.

**Box, time and river.** 80 x 50 km in cells of 500 m, 20 ka. River of Delaware size, 330 m3/s and 1 Mt/a (approximate); sea-level curve shortened from 100 to 20 ka, the length of the real rise; in flood 1300 m3/s, 3.9 times the mean (assumed).

**Nearest analog.** Holocene transgression of the US mid-Atlantic shelf.

**What to check.** Sea level rises 60 m in 20 ka and the shoreline goes back 35 km. The river first builds a lowstand delta up to 38 m thick at x = 55-72 km, which drowns; then it backsteps and leaves 2-4 m of sand and mud on the shelf and a valley fill along its course. In the last 6 ka a new delta keeps the coast near the river in advance of the coast beside it (14 km3 in all).

Run (from the repository folder):

```bash
build/STDSA examples/19_drowning_shoreline/run.toml
```

The result is written to `examples/19_drowning_shoreline/output/result.gridb`. `python examples/check_examples.py 19_drowning_shoreline` prints the measures to compare with the analog and draws `examples/19_drowning_shoreline/output/summary.png`.

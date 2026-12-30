# Strandplain drift: sandy coast with a small river and oblique waves

**Setting.** Small river in the south, oblique swell from the south-east, 6 ka of constant sea level. The waves and the shelf are assumptions: no measurements of the analog were found.

**Box, time and river.** 16 x 10 km in cells of 100 m, 6 ka. Local river (assumed); the Rio Grande de Santiago has about 220 m3/s; in flood 160 m3/s, 4 times the mean (assumed).

**Nearest analog.** Nayarit strandplain, Pacific coast of Mexico.

**What to check.** The coast builds out about 5.5 km on average in 6 ka, 6 to 8 km in the south and the middle and less than 1 km at the north edge, about 1 m a year (the dated ridges of the analog advanced 1.8 to 6 m a year). The deposit (1.2 km3) is half sand, half mud, up to 24 m thick. The longshore current does not carry sediment yet: narrow spikes of the shoreline at old river mouths are not smoothed into the ridges of the real strandplain.

Run (from the repository folder):

```bash
build/STDSA examples/07_strandplain_drift/run.toml
```

The result is written to `examples/07_strandplain_drift/output/result.gridb`. `python examples/check_examples.py 07_strandplain_drift` prints the measures to compare with the analog and draws `examples/07_strandplain_drift/output/summary.png`.

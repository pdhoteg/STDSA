# Strandplain drift: sandy coast with a small river and oblique waves

**Setting.** Small river, swell mostly from the south-east, 3 ka of constant sea level. Waves of 1.5 m from five directions for 16 % of the time carry sand along the coast. The waves and the shelf are assumptions: no measurements of the analog were found.

**Box, time and river.** 16 x 10 km in cells of 100 m, 3 ka. Local river (assumed); the Rio Grande de Santiago has about 220 m3/s; in flood 160 m3/s, 4 times the mean (assumed).

**Nearest analog.** Nayarit strandplain, Pacific coast of Mexico.

**What to check.** The coast builds out 6.1 km on average in 3 ka and stays nearly straight: 5.5 km in the south, 6.7 km in the north. That is 2 m a year, 3 m a year in the first 600 years; the dated ridges of the analog advanced 1.8 to 6 m a year. This is no test: the sand from outside (sand_balance, 20 m3 per m of coast and year) was chosen to give such an advance, as no measured amount was found. It stands for the sand that the real coast gets from its neighbours and from the shelf. Without the river the same supply gives 4.5 km. The deposit (1.09 km3) is 87 % sand and up to 20 m thick; the waves keep mud off the open floor (wave_mud, mean waves of 1 m and 7 s, assumed). Single ridges are narrower than a cell and do not show. The river and the waves take turns 8 times in a step of 100 years ([time] rounds); with 16 or 32 rounds the new land differs by about 1 %, with one round it is 10 % more.

Run (from the repository folder):

```bash
build/STDSA examples/07_strandplain_drift/run.toml
```

The result is written to `examples/07_strandplain_drift/output/result.gridb`. `python examples/check_examples.py 07_strandplain_drift` prints the measures to compare with the analog and draws `examples/07_strandplain_drift/output/summary.png`.

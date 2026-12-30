# Strandplain drift: sandy coast with a small river and oblique waves

**Setting.** Small river, swell mostly from the south-east, 3 ka of constant sea level. Waves of 1.5 m from five directions for 16 % of the time carry sand along the coast. The waves and the shelf are assumptions: no measurements of the analog were found.

**Box, time and river.** 16 x 10 km in cells of 100 m, 3 ka. Local river (assumed); the Rio Grande de Santiago has about 220 m3/s; in flood 160 m3/s, 4 times the mean (assumed).

**Nearest analog.** Nayarit strandplain, Pacific coast of Mexico.

**What to check.** The waves carry the river sand to the north: the coast north of the river mouths builds out 1.5 to 2.5 km in 3 ka, that near the south edge less than 1 km; 1.7 km on average, about 0.6 m a year (the dated ridges of the analog advanced 1.8 to 6 m a year). The new land in the north is a row of ridges with lagoons between them. The deposit (0.44 km3) is 31 % sand and up to 15 m thick. The last river mouth, at y = 2.7 km, still builds a narrow point into the sea, 3.5 km from the first coast. The place of single ridges and mouths depends on the smallest details of the start bed.

Run (from the repository folder):

```bash
build/STDSA examples/07_strandplain_drift/run.toml
```

The result is written to `examples/07_strandplain_drift/output/result.gridb`. `python examples/check_examples.py 07_strandplain_drift` prints the measures to compare with the analog and draws `examples/07_strandplain_drift/output/summary.png`.

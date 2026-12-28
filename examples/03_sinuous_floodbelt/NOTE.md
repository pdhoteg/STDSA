# Sinuous floodbelt: a suspended-load river on a low plain

**Setting.** One mud-rich river, weak reworking, slow subsidence.

**Box, time and river.** 160 x 100 km in cells of 1000 m, 5 ka. Lower Mississippi before the dams: 14 000 m3/s, about 400 Mt/a (approximate); in flood 35000 m3/s, 2.5 times the mean (assumed).

**Nearest analog.** Lower Mississippi alluvial valley, USA.

**What to check.** Belts of the river 20 to 40 km wide, up to 9 m thick near the inflow and 1-5 m farther on, 50 % mud (the river brings up to one part of mud for each part of sand to the land; the rest leaves the plain); the river moved from one belt to the next by a few avulsions. The plain is 160 km long: single meanders are far smaller than a cell of 1 km.

Run (from the repository folder):

```bash
build/STDSA examples/03_sinuous_floodbelt/run.toml
```

The result is written to `examples/03_sinuous_floodbelt/output/result.gridb`. `python examples/check_examples.py 03_sinuous_floodbelt` prints the measures to compare with the analog and draws `examples/03_sinuous_floodbelt/output/summary.png`.

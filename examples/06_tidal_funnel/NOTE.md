# Tidal funnel: tide-influenced delta mouth

**Setting.** A large river builds a muddy delta over a shelf 40 to 45 m deep; strong intertidal dispersion stands for tidal currents. The sea floor follows the depth that the Fly delta builds over (35 to 45 m, Harris et al. 1993).

**Box, time and river.** 160 x 100 km in cells of 1000 m, 1 ka. Fly River: 6 500 m3/s, 85 Mt/a, of which 47 Mt/a (29 to 65) stay in the delta, counted there as 1 m3 of deposit a tonne (Harris et al. 1993); the river brings that part; in flood 8500 m3/s, 1.3 times the mean (assumed).

**Nearest analog.** Fly River delta, Gulf of Papua.

**What to check.** The Fly delta in 1 ka: 47 km3, 80 % mud, up to 41 m thick (about 50 m measured) over 4600 km2 (2200 km2 of delta front and prodelta measured). The shoreline builds out 22 km on average, 18 m a year in the second half; the Fly advances about 6 m a year (Harris et al. 1993). The example is faster: the real delta has currents that spread the mud along the shelf and keep its front under water, and here only dispersion does.

Run (from the repository folder):

```bash
build/STDSA examples/06_tidal_funnel/run.toml
```

The result is written to `examples/06_tidal_funnel/output/result.gridb`. `python examples/check_examples.py 06_tidal_funnel` prints the measures to compare with the analog and draws `examples/06_tidal_funnel/output/summary.png`.

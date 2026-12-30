# Macrotidal estuary: mud flats and tidal channels

**Setting.** A river brings sand and mud to the head of a funnel-shaped estuary with a 4 m tidal range; the tidal prism drains through the estuary, its currents scour the channels where they are faster than the critical velocity of the grains (sand 0.35 m/s, mud 0.2 m/s) and the load settles where the water is quiet.

**Box, time and river.** 80 x 50 km in cells of 500 m, 10 ka. Severn: about 300 to 500 m3/s, river sediment small; used here: 1 Mt/a (assumed); in flood 1200 m3/s, 4 times the mean (assumed).

**Nearest analog.** Severn estuary and Bristol Channel (UK); Cobequid Bay - Salmon River estuary, Bay of Fundy (Canada).

**What to check.** Peak tidal currents (TIDE_VELOCITY_MAP) stay between 1.4 and 2.5 m/s at the fastest node, and the fastest twentieth of the nodes runs above 0.9 to 1.4 m/s; measured spring tides in the Severn reach 1 to 2 m/s, and up to 2.5 m/s in some channels. The estuary fills by 4.5 m on average, three quarters mud, and the coast moves 11 km out. The tides keep channels open at the mouth: 5 m deep at x = 52.5 km, 6 m at 55 km and 8 m at 57.5 km. Further in they fill, where the Severn keeps its channels. A few channels one cell wide run straight along the grid. Without [tide] the estuary fills to sea level, with no channel west of x = 57 km, and the coast moves 14 km out. The tides need up to 16000 passes a call, so [stability] raises their cap; with the default cap they would stop early, with a warning.

Run (from the repository folder):

```bash
build/STDSA examples/42_macrotidal_estuary/run.toml
```

The result is written to `examples/42_macrotidal_estuary/output/result.gridb`. `python examples/check_examples.py 42_macrotidal_estuary` prints the measures to compare with the analog and draws `examples/42_macrotidal_estuary/output/summary.png`.

# Delta calibration: recovering supply, subsidence and sea level

**Setting.** A twin experiment on the base run of example 50: the run with sand supply 0.05 m3/s, subsidence factor -1.5 and sea level -3 m at 7 ka (the truth, made by make_examples.py --truth) gives the observations: the sand fraction of the deposit, the shoreline, an isopach map, the map of the top surface (a seismic horizon) and its mean height; an ensemble file with method calibrate (Nelder-Mead simplex) starts from 0.02 m3/s, -0.5 and +5 m and searches the three values that fit them best.

**Box, time and river.** 80 x 50 km in cells of 500 m, 7 ka. Rhone: about 1700 m3/s and 7.4 Mt/a; in flood 4500 m3/s, 2.6 times the mean (assumed).

**Nearest analog.** Calibration of stratigraphic forward models to wells and seismic horizons (inversion of supply, accommodation and sea level); twin experiments test that the values can be recovered.

**What to check.** members.csv holds the values, measures and misfit of each run in the order run (stage: start, reflect, expand, contract_out, contract_in, shrink), best.csv the best member. From 0.02 m3/s, -0.5 and +5 m (misfit 1124) the search stops after 111 runs at sand supply 0.0500 m3/s, subsidence -1.51 and sea level -3.15 m (truth 0.05, -1.5 and -3), misfit 0.28: the sand fraction (0.3354 against 0.3358), the mean height of the top (-3.88 against -3.86 m) and the shoreline (51.1 against 50.8 km) fit within their sigma, the maps to 3.6 m RMS. The maps cannot fit closer: the lobes of the delta move with any change of the values, so runs with almost the true values differ from the truth by 3 to 5 m in the maps and by up to 4 km in the shoreline. That sets the sigma of these targets, and it limits what can be found: the shoreline moves about 2 km per metre of sea level, so sea level is known to about 1 m. Sand fraction pins the supply, the mean height of the top the subsidence, the shoreline then the sea level. Measures at a single well jump from run to run for the same reason and are not used as targets. About half a minute with 4 runs at a time.

Run (from the repository folder):

```bash
build/STDSA --ensemble examples/51_delta_calibration/ensemble.toml
```

The members are written to `examples/51_delta_calibration/output/ensemble/` (`members.csv`, `sensitivity.csv`). `python examples/check_examples.py 51_delta_calibration` prints the measures to compare with the analog and draws `examples/51_delta_calibration/output/summary.png`.

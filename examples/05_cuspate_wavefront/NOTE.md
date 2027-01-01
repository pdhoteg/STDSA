# Cuspate wavefront: wave-dominated delta

**Setting.** River on a sandy coast with waves from the open sea, 1 ka of constant sea level. The model east is the south-east of the analog. The waves that move most of the sand: 2 m from the front for 4 % of the time and 1.5 m from either side for 2 % each (assumed), periods of 7 s; they carry sand along the coast. The shelf slope is that of the analog; the beach profile above 10 m of water is an assumption.

**Box, time and river.** 16 x 10 km in cells of 100 m, 1 ka. Local river (assumed); the whole Sao Francisco would fill this window in less than 1 ka; in flood 400 m3/s, 4 times the mean (assumed).

**Nearest analog.** Sao Francisco delta, Brazil.

**What to check.** A smooth, pointed delta: the shoreline builds out 0.8 km on average in 1 ka, 1.5 km at the river mouth (y = 5.9 km) and 0.1 to 0.3 km near the edges; 7.6 km2 of new land. Most of it forms in the first 200 years. Then the waves carry nearly all the river sand away to both sides, up to 130 000 m3 a year (DRIFT_MAP), and over the edges of the grid. The delta (0.07 km3 above 12 m of water) is 90 % sand and up to 13 m thick. The waves keep new mud off the open floor down to about 25 m of water (wave_mud, mean waves of 1 m and 7 s, assumed); beyond it lies mud. The river and the waves take turns 8 times in a step of 50 years ([time] rounds). With 16 rounds the new land differs by 2 %. With one round the river builds too far before the waves can move the sand: the coast becomes ragged, with lagoons, and twice as much land forms.

Run (from the repository folder):

```bash
build/STDSA examples/05_cuspate_wavefront/run.toml
```

The result is written to `examples/05_cuspate_wavefront/output/result.gridb`. `python examples/check_examples.py 05_cuspate_wavefront` prints the measures to compare with the analog and draws `examples/05_cuspate_wavefront/output/summary.png`.

# Cuspate wavefront: wave-dominated delta

**Setting.** River on a sandy coast with waves from the open sea, 1 ka of constant sea level. The model east is the south-east of the analog. The waves that move most of the sand: 2 m from the front for 4 % of the time and 1.5 m from either side for 2 % each (assumed), periods of 7 s; they carry sand along the coast. The shelf slope is that of the analog; the beach profile above 10 m of water is an assumption.

**Box, time and river.** 16 x 10 km in cells of 100 m, 1 ka. Local river (assumed); the whole Sao Francisco would fill this window in less than 1 ka; in flood 400 m3/s, 4 times the mean (assumed).

**Nearest analog.** Sao Francisco delta, Brazil.

**What to check.** A pointed delta: the shoreline builds out 2.1 km on average in 1 ka, 3.7 km at the river mouth (y = 4.1 km), 1.1 km near the south edge and 1.9 km near the north edge. Waves carry the river sand to both sides, up to 75 000 m3 a year in the last step (DRIFT_MAP), into ridges with lagoons between them. The lagoons stay open, as waves do not wash over the ridges here. The deposit (0.40 km3) is up to 15 m thick, 35 % sand. The place of single ridges and of the mouth depends on the smallest details of the start bed; the form and the volume do not. The steps of 50 years are needed: with 100 years about a quarter more new land forms.

Run (from the repository folder):

```bash
build/STDSA examples/05_cuspate_wavefront/run.toml
```

The result is written to `examples/05_cuspate_wavefront/output/result.gridb`. `python examples/check_examples.py 05_cuspate_wavefront` prints the measures to compare with the analog and draws `examples/05_cuspate_wavefront/output/summary.png`.

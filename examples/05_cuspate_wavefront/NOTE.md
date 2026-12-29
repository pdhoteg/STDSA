# Cuspate wavefront: wave-dominated delta

**Setting.** River on a sandy coast with waves from the open sea, 8 ka of constant sea level. The model east is the south-east of the analog. Waves: 2 m for 60 % of the time and 1.5 m, more oblique, for 35 %, the middle of reported ranges; periods of 7 s. The shelf slope is that of the analog; the beach profile above 10 m of water is an assumption.

**Box, time and river.** 16 x 10 km in cells of 100 m, 8 ka. Local river (assumed); the whole Sao Francisco would fill this window in less than 1 ka; in flood 80 m3/s, 4 times the mean (assumed).

**Nearest analog.** Sao Francisco delta, Brazil.

**What to check.** One broad cuspate bulge around the river mouth (y = 5 km): the shoreline builds out 4.3 km on average in 8 ka, about 4.5 km from y = 1 to 5 km and 3 to 3.5 km at the south and north edges. The deposit (0.79 km3) is up to 18 m thick, half sand and half mud on land, mud 0.75 and more off the coast. Small spikes of the shoreline are old river mouths.

Run (from the repository folder):

```bash
build/STDSA examples/05_cuspate_wavefront/run.toml
```

The result is written to `examples/05_cuspate_wavefront/output/result.gridb`. `python examples/check_examples.py 05_cuspate_wavefront` prints the measures to compare with the analog and draws `examples/05_cuspate_wavefront/output/summary.png`.

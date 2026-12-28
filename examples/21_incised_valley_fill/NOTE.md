# Incised valley fill: cut at lowstand, filled at rise

**Setting.** A river on low land and an even shelf; the sea falls 120 m in 20 ka, stays low for 5 ka, rises back in 12 ka and stays for 7 ka.

**Box, time and river.** 80 x 50 km in cells of 500 m, 44 ka. Garonne, Dordogne and Isle together: 1.87 Mt/a of suspended load today, about 14 % of it sand; the load along the bed is small; in flood 4500 m3/s (assumed; the Garonne alone has 3400 m3/s every second year).

**Nearest analog.** Gironde estuary incised valley, France.

**What to check.** The river cuts a valley across the coast and the bare shelf while the sea falls: 29 m deep at the first coast, 19 m 10 km and 2 m 30 km further out, and nothing beyond 34 km. Off the Gironde the valley is 25 to 30 m deep near the mouth and ends 50 km offshore (Lericolais et al. 2001). None of the fill is older than the rise; 85 % comes with the rising sea (half sand), the rest with the highstand (a third sand). Two things differ from the analog: the valley is only one river wide (one cell), as the river does not wander, and a delta grows 12 km out from the first coast at the highstand, where the real coast retreats.

Run (from the repository folder):

```bash
build/STDSA examples/21_incised_valley_fill/run.toml
```

The result is written to `examples/21_incised_valley_fill/output/result.gridb`. `python examples/check_examples.py 21_incised_valley_fill` prints the measures to compare with the analog and draws `examples/21_incised_valley_fill/output/summary.png`.

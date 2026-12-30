# Cyclothem stack: highstand and lowstand cycles

**Setting.** Two full 60 m sea-level cycles on a slow rise.

**Box, time and river.** 80 x 50 km in cells of 500 m, 100 ka. River of 200 m3/s, 0.5 Mt/a (assumed; no volume of the Lagniappe delta found); in flood 800 m3/s, 4 times the mean (assumed).

**Nearest analog.** Late Pleistocene shelf-margin deltas of the Gulf of Mexico (Lagniappe delta).

**What to check.** Two falls of sea level, to -57 and -52 m, send the shoreline 48 to 51 km out to the shelf edge and two rises bring it back. The shelf keeps highstand and transgressive layers, 10 m thick near the coast and 3 m in its middle; the lowstand deltas stack at the shelf edge, up to 46 m thick (36 km3 in all, 60 % mud).

Run (from the repository folder):

```bash
build/STDSA examples/20_cyclothem_stack/run.toml
```

The result is written to `examples/20_cyclothem_stack/output/result.gridb`. `python examples/check_examples.py 20_cyclothem_stack` prints the measures to compare with the analog and draws `examples/20_cyclothem_stack/output/summary.png`.

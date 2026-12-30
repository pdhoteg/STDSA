# Reef versus river: mixed carbonate-siliciclastic shelf

**Setting.** River in the south, reef growth suppressed in its turbid plume (growth map).

**Box, time and river.** 80 x 50 km in cells of 500 m, 10 ka. Burdekin: 291 m3/s, today about 4 Mt/a, 5 to 10 times the natural load; used here: about 0.8 Mt/a; in flood 9670 m3/s, 33 times the mean (assumed).

**Nearest analog.** Central Great Barrier Reef shelf (Burdekin River), Australia.

**What to check.** The delta in the south (y < 20 km) builds out 18 km on average over the shelf in 10 ka, with 0.38 of carbonate in the deposit; well north of it (y > 30 km), in clear water, 0.99 of the deposit is carbonate, up to 4.2 m thick and thickest on the middle and outer shelf. The inner shelf there stays under a few metres of water: growth is slow where the waves are weak. The two interfinger along the edge of the delta. River channels switch with small changes, so single heights near the delta vary by many metres from run to run.

Run (from the repository folder):

```bash
build/STDSA examples/11_reef_versus_river/run.toml
```

The result is written to `examples/11_reef_versus_river/output/result.gridb`. `python examples/check_examples.py 11_reef_versus_river` prints the measures to compare with the analog and draws `examples/11_reef_versus_river/output/summary.png`.

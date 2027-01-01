# Barrier coast in a rising sea

**Setting.** A thin sandy bar with a lagoon behind it, 10 km across and 4 km along the coast in cells of 50 m; the sea rises 1.44 mm a year for 4.6 ka, 6.6 m in all, as peat below the lagoon of the analog shows. Storm waves wash sand over the bar. The slope of the ground (1.65 m per km) and the depth of the shoreface (6.5 m) are those of the analog; waves of 0.72 m give this depth. The period, the directions and the share of the time of the waves (10 %) are assumed. Two loose layers lie under the start surface: 6 m of mud with 20 % sand over 20 m with 75 % sand (assumed). The coast loses 0.5 m3 of sand per metre and year to its neighbours. This loss is fitted to the analog, not measured. Mud settles in the lagoon, at most 1.6 mm a year.

**Nearest analog.** Metompkin Island, Virginia, USA (Brenner, thesis, Virginia Coast Reserve).

**What to check.** The bar stands along the whole coast to the end, about 105 m wide and 1.9 m high, and moves 3.3 km landward in 4.6 ka (0.72 m a year). The analog is taken to have moved about 4 km in the same time, and at least 2 km (Brenner). **The loss of sand is fitted to this coast**, so the run shows that the model can reproduce such a bar; it does not confirm the speed. Trial runs: 1.6 km without a loss, 2.6 km with a loss of 0.25; with 0.75 the bar breaks up, as it does without the table [overwash]. Steps half as long or twice the overwash rate change the way by 2 %. Not as in the analog: the lagoon is 0.9 m deep behind the bar (analog: 0.4 m), and there are no tidal inlets. Up to 4.5 m of sediment stays on the shelf seaward of the first shore. OVERWASH_MAP shows the sand washed over in each step. The sea rises 0.07 m in a step; above 0.2 m the log warns.

Run (from the repository folder):

```bash
build/STDSA examples/63_barrier_retreat/run.toml
```

The result is written to `examples/63_barrier_retreat/output/result.gridb`. `python examples/check_examples.py 63_barrier_retreat` prints the measures to compare with the analog and draws `examples/63_barrier_retreat/output/summary.png`.

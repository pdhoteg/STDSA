# Barrier coast in a rising sea

**Setting.** A thin sandy bar with a lagoon behind it; the sea rises 1.44 mm a year for 4.6 ka, 6.6 m in all, as peat below the lagoon of the analog shows. Storm waves wash sand over the bar. The slope of the ground (1.65 m per km) and the depth of the shoreface (6.5 m) are those of the analog; waves of 0.72 m give this depth. The period, the directions and the share of the time of the waves (10 %) and the 30 % sand of the ground are assumed. Mud settles in the lagoon, at most 1.6 mm a year.

**Nearest analog.** Metompkin Island, Virginia, USA (Brenner, thesis, Virginia Coast Reserve).

**What to check.** The bar stands along the whole coast to the end, about 180 m wide and 2 m high, and moves 0.9 to 1.05 km landward in 4.6 ka (0.22 m a year); the shore of the mainland moves 4 km. **This bar is too slow.** The analog is taken to have moved about 4 km in the same time, and at least 2 km (Brenner). Twice the overwash rate changes the way by less than 5 % in trial runs, so the rate is not the cause. Likely causes, not tested one by one: 2 to 5 m of mud and sand stay on the shelf in front of the bar, there are no tidal inlets, and the lagoon gets 2.3 m deep behind the bar (analog: 0.4 m). Without the table [overwash] only narrow, ragged remains of the bar are left at about the sea level. OVERWASH_MAP shows the sand washed over in each step. The sea rises 0.07 m in a step; above 0.2 m the log warns.

Run (from the repository folder):

```bash
build/STDSA examples/63_barrier_retreat/run.toml
```

The result is written to `examples/63_barrier_retreat/output/result.gridb`. `python examples/check_examples.py 63_barrier_retreat` prints the measures to compare with the analog and draws `examples/63_barrier_retreat/output/summary.png`.

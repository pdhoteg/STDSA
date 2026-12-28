# Compacting mud delta: a muddy delta sinking under its own weight

**Setting.** Mud-rich river delta on a slowly subsiding shelf, its muds compacting as they are buried.

**Box, time and river.** 160 x 100 km in cells of 1000 m, 1 ka. Atchafalaya size: 6 000 m3/s, about 60 Mt/a (approximate); in flood 15000 m3/s, 2.5 times the mean (assumed).

**Nearest analog.** Mississippi River delta plain, Louisiana (subsidence by compaction of Holocene muds).

**What to check.** A mud-rich delta (83 % mud, 36 km3 in 1 ka) spreads over the shelf, 3-4 m thick on average and up to 9.1 m, and builds the coast 24 km out. The sand (17 %) stays along the river belts; beyond x = 50 km nearly all is mud. Horizons sink after they form where mud thickens over them, by up to 0.08 m (summary: horizon lowering by compaction): the deposit is thin and only 1 ka old. The volume balance of the run shows compaction taking 0.29 km3, 0.8 % of the deposit.

Run (from the repository folder):

```bash
build/STDSA examples/25_compacting_mud_delta/run.toml
```

The result is written to `examples/25_compacting_mud_delta/output/result.gridb`. `python examples/check_examples.py 25_compacting_mud_delta` prints the measures to compare with the analog and draws `examples/25_compacting_mud_delta/output/summary.png`.

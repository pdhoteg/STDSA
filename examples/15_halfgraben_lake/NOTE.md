# Half-graben lake: rift basin with a fluctuating lake

**Setting.** Normal border fault, lake level swings, axial river and footwall fans.

**Box, time and river.** 16 x 10 km in cells of 100 m, 100 ka. Axial catchment 300 km2, two scarp streams of 40 km2; erosion 0.03 to 0.05 mm/a (assumed); in flood 50 times the mean water (assumed).

**Nearest analog.** Lake Tanganyika and Lake Malawi half-grabens, East African Rift.

**What to check.** A wedge up to 57 m thick against the border fault (x = 6-8 km), thinning to 8-9 m in the middle of the lake (1.2 km3 in all): two coarse fans at the footwall (gravel 0.45 of the deposit) and the finer axial delta from the north (gravel 0.12-0.2, half mud). The lake level swings between 20 and 50 m and floods and bares the floor.

Run (from the repository folder):

```bash
build/STDSA examples/15_halfgraben_lake/run.toml
```

The result is written to `examples/15_halfgraben_lake/output/result.gridb`. `python examples/check_examples.py 15_halfgraben_lake` prints the measures to compare with the analog and draws `examples/15_halfgraben_lake/output/summary.png`.

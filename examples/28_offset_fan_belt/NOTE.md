# Offset fan belt: river fans carried along a strike-slip fault

**Setting.** Two rivers cross a dextral strike-slip fault at the foot of an upland; the eastern block, with the fans built on it, moves south past the western block (20 m/ka, 2 km in 100 ka); the sediment columns move with the blocks.

**Box, time and river.** 16 x 10 km in cells of 100 m, 100 ka. Two dry catchments of 100 km2, erosion 0.02 mm/a (assumed); in flood 100 times the mean water (assumed).

**Nearest analog.** alluvial fans offset along the Dead Sea Transform (Arava valley) and streams offset by the San Andreas fault (Carrizo Plain).

**What to check.** No vertical motion on the straight fault (fault subsidence 0): the blocks only slide, and the log budget shows the lateral motion. Each block carries its columns 1 km, the eastern one south and the western one north: the base is offset by -1 to 1 km in y and none in x, the mid-run layer by half that (summary: lateral offset). The rivers leave the upland at the fault; their fans are dragged south with the eastern block while new fans build at the river exits, so the deposit (0.76 km3) forms a belt along the fault, about 11 m thick at x = 4-6 km, with a seam at the fault; a second belt of 12-18 m lies at the coast, which moves 2.5 km out. Where a block moves in over the grid edge (south-west, north-east) the edge columns are copied in.

Run (from the repository folder):

```bash
build/STDSA examples/28_offset_fan_belt/run.toml
```

The result is written to `examples/28_offset_fan_belt/output/result.gridb`. `python examples/check_examples.py 28_offset_fan_belt` prints the measures to compare with the analog and draws `examples/28_offset_fan_belt/output/summary.png`.

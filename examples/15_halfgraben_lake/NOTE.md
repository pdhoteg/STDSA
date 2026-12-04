# Half-graben lake: rift basin with a fluctuating lake

**Setting.** Normal border fault, lake level swings, axial river and footwall fans.

**Nearest analog.** Lake Tanganyika and Lake Malawi half-grabens, East African Rift.

**What to check.** Wedge-shaped fill thickening toward the border fault, coarse fans at the footwall, axial delta from the north, lake muds in the depocentre; shorelines shift with lake level.

Run (from the repository folder):

```bash
build/STDSA examples/15_halfgraben_lake/run.toml
```

The result is written to `examples/15_halfgraben_lake/output/result.gridb`. `python examples/check_examples.py 15_halfgraben_lake` prints the measures to compare with the analog and draws `examples/15_halfgraben_lake/output/summary.png`.

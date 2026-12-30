# Armoured gravel bed: a thin active layer sorts a gravel-sand river

**Setting.** One gravel-bed river with a mixed load (gravel 8 mm, sand 0.5 mm, silt 0.03 mm) on a steep plain. `[sediments] active_layer = 0.05` m, about twice the coarsest grains, so only a thin top of the bed mixes with the flow. The result is written with `output_bits = 64`.

**Box, time and river.** 16 x 10 km in cells of 100 m, 5 ka. Waimakariri: 120 m3/s mean, 1520 m3/s mean flood, about 250 000 m3/a of gravel; flood share for a bed of 0.5 %.

**Nearest analog.** Downstream fining and surface armour of gravel-bed rivers: Allt Dubhaig, Scotland (Ferguson et al. 1996), and the Canterbury Plains rivers, New Zealand.

**What to check.** The river builds a gravel fan 32 m thick at its apex (1.0 km3 of the 2.2 km3 that it brings; the rest leaves over the east edge) with a slope of 0.5 %. The top of its present and former beds is an armour: nodes with 91 % gravel on average, about a tenth of the surface, while the deposit as a whole holds 66 % gravel, 30 % sand and 5 % mud. Downstream fining is weak: gravel over gravel and sand falls from 0.69 near the apex to 0.66 beyond 10 km, as the ground beside the river gets the load of the river in its proportions. Run it again with `active_layer = 0.5`: more of the bed takes part, the armour is thicker and covers about a quarter of the surface.

Run (from the repository folder):

```bash
build/STDSA examples/62_armoured_gravel_bed/run.toml
```

The result is written to `examples/62_armoured_gravel_bed/output/result.gridb`. `python examples/check_examples.py 62_armoured_gravel_bed` prints the measures and draws `examples/62_armoured_gravel_bed/output/summary.png`.

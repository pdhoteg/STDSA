# Flexural sag delta: a shelf-edge delta loading a cooling rift margin

**Setting.** River delta building over a passive margin 2 Myr after rifting: the stretched lithosphere cools and sinks (stretching factor 1.2 in the west to 2.2 in the east), and a thin elastic plate (Te 1 km) bends under the deposit and the water filling the space.

**Box, time and river.** 160 x 100 km in cells of 1000 m, 200 ka. One branch of a large delta: 400 m3/s, 3 Mt/a (assumed); in flood 1600 m3/s, 4 times the mean (assumed).

**Nearest analog.** post-rift deltas of the Nile and Niger margins, whose thick deltaic wedges are carried by flexural and thermal subsidence.

**What to check.** Thermal subsidence grows eastward with the stretching, from about 1.3 m in the west to about 4.7 m over the most stretched area in 200 ka (summary: thermal subsidence at the end). The delta is large (378 km3, 3 Mt a year for 200 ka) and builds the coast 62 km out. Its load bends the plate down by up to 57 m under the thickest deposit (85 m, near the old coast) over a band wider than the delta, and up by about 1 m beyond it (summary: flexural deflection at the end, positive down): most of the room for the deposit is made by its own weight.

Run (from the repository folder):

```bash
build/STDSA examples/27_flexural_sag_delta/run.toml
```

The result is written to `examples/27_flexural_sag_delta/output/result.gridb`. `python examples/check_examples.py 27_flexural_sag_delta` prints the measures to compare with the analog and draws `examples/27_flexural_sag_delta/output/summary.png`.

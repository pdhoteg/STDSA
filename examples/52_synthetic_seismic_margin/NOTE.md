# Synthetic seismic margin: a shelf-margin delta seen in seismic and wells

**Setting.** Sandy-muddy delta building out over a shelf edge into 90 m of water, on a margin sinking basinward (0 to 0.6 m/ka), through two 60 m sea-level cycles; after the run the deposits are turned into velocity and density, a high-resolution seismic dip line and strike line (SEG-Y) and three wells (LAS).

**Box, time and river.** 80 x 50 km in cells of 500 m, 200 ka. Rhone-shelf river of 200 m3/s, 1 Mt/a (assumed); in flood 800 m3/s, 4 times the mean (assumed).

**Nearest analog.** high-resolution seismic of the Late Quaternary shelf-margin wedges of the Gulf of Lions (Rhone shelf).

**What to check.** The river builds the margin out through both sea-level cycles: 124 km3 of deposit, up to 110 m, 36 % sand and 60 % mud, about 40 m on the shelf and thickest at the shelf edge and on the slope (x = 55-70 km), where the lowstands left two lobes, one in the south, up to 110 m thick, and a lower one in the north, with a low between them near y = 24 km. Where the lobes lie is chance: a start bed moved by a millionth of a metre can change it. The shoreline swings between about x = 18 and 58 km. In seismic.png the dip line shows the sea floor, clinoforms dipping basinward and downlapping onto the basement reflection, and the strike line the two lobes. Rock physics: sediment with much mud and water is about as slow as the water (mean velocities 1478 to 1510 m/s, against 1500 m/s), sandier beds are faster. The wells log 46.8 m of deposit on the shelf (W1_shelf, 43 % sand, in 61.9 ms), 48.2 m at the shelf edge (W2_shelf_edge, 29 % sand, in 64.0 ms) and 75.5 m on the slope (W3_slope, 17 % sand, in 102.2 ms); the last two stand in the northern lobe. The SEG-Y trace at each well matches the SYN log (r = 0.9999); velocity and density made again from the logged porosity and fractions agree within 0.005 %. With the 250 Hz wavelet (about 6 m wavelength in the sediment) beds thinner than a quarter wavelength (about 1.5 m) merge into one loop.

Run (from the repository folder):

```bash
build/STDSA examples/52_synthetic_seismic_margin/run.toml
```

The result is written to `examples/52_synthetic_seismic_margin/output/result.gridb`. `python examples/check_examples.py 52_synthetic_seismic_margin` prints the measures to compare with the analog and draws `examples/52_synthetic_seismic_margin/output/summary.png`.

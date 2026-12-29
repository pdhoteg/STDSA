# Synthetic seismic margin: a shelf-margin delta seen in seismic and wells

**Setting.** Sandy-muddy delta building out over a shelf edge into 90 m of water, on a margin sinking basinward (0 to 0.6 m/ka), through two 60 m sea-level cycles; after the run the deposits are turned into velocity and density, a high-resolution seismic dip line and strike line (SEG-Y) and three wells (LAS).

**Box, time and river.** 80 x 50 km in cells of 500 m, 200 ka. Rhone-shelf river of 200 m3/s, 1 Mt/a (assumed); in flood 800 m3/s, 4 times the mean (assumed).

**Nearest analog.** high-resolution seismic of the Late Quaternary shelf-margin wedges of the Gulf of Lions (Rhone shelf).

**What to check.** The river builds the margin out through both sea-level cycles: 122 km3 of deposit, up to 135 m, 36 % sand and 59 % mud, about 40 m on the shelf and thickest at the shelf edge (x = 55-70 km), where the lowstands left bodies in the middle and the south; the slope north of y = 35 km gets almost nothing. On which side the delta builds out is chance: a start bed moved by a millionth of a metre can change it. The shoreline swings between about x = 18 and 58 km. In seismic.png the dip line shows the sea floor, clinoforms dipping basinward and downlapping onto the basement reflection, and the strike line the bodies, thinning out to the north. Rock physics: sediment with much mud and water is about as slow as the water (mean velocities 1450 to 1509 m/s, against 1500 m/s), sandier beds are faster. The wells log 45.3 m of deposit on the shelf (W1_shelf, 48 % sand, in 60.1 ms), but only 3.0 m of mud at the shelf edge (W2_shelf_edge) and 0.2 m on the slope (W3_slope), as the delta built out south of them. The SEG-Y trace at each well matches the SYN log (r = 0.9999); velocity and density made again from the logged porosity and fractions agree within 0.006 %. With the 250 Hz wavelet (about 6 m wavelength in the sediment) beds thinner than a quarter wavelength (about 1.5 m) merge into one loop.

Run (from the repository folder):

```bash
build/STDSA examples/52_synthetic_seismic_margin/run.toml
```

The result is written to `examples/52_synthetic_seismic_margin/output/result.gridb`. `python examples/check_examples.py 52_synthetic_seismic_margin` prints the measures to compare with the analog and draws `examples/52_synthetic_seismic_margin/output/summary.png`.

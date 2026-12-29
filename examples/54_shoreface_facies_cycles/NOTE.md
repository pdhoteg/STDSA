# Shoreface facies cycles: facies, net-to-gross and sand bodies

**Setting.** A wave-influenced delta on a shelf through two 20 m sea-level cycles; [[facies]] rules (grain fractions, water depth at deposition, bed thickness) class every step's deposit as fluvial channel, floodplain, shoreface, offshore transition, shelf sand or offshore mud; channel, shoreface and shelf sands are net. The result maps net-to-gross and the part of the net in the largest connected sand body; three synthetic wells log the facies.

**Box, time and river.** 80 x 50 km in cells of 500 m, 100 ka. River of 200 m3/s, 0.8 Mt/a (assumed); in flood 800 m3/s, 4 times the mean (assumed).

**Nearest analog.** regressive-transgressive shoreface cycles of the Upper Cretaceous Book Cliffs (Utah, USA) and the Late Quaternary Rhone shelf, where shoreface sands of each cycle are cut off from the next by transgressive mud.

**What to check.** 52 km3 of deposit, up to 45 m, as sea level falls to -15 m and rises to +5 m twice; the shoreline swings between about x = 28 and 54 km. The log gives the volume of each facies: floodplain 25.1 km3 (48 %), fluvial channel 12.6 (24 %), offshore mud 6.2 (12 %), shoreface 5.5 (10 %), offshore transition 3.2 (6 %) and shelf sand 0.02; net 18.2 km3, net-to-gross 0.34. The largest of the 1960 net bodies, 16.9 km3 (93 % of the net), joins the channel sands and the shorefaces. check_examples.py classes the deposits again from the SED maps and water depth (over 99 % agree), finds the net of the step maps within 0.6 % of NET_THICKNESS (beds that are laid down and cut again within a step differ), joins the bodies again and finds the same largest body as NET_BODY in 99.2 % of the layers.

Run (from the repository folder):

```bash
build/STDSA examples/54_shoreface_facies_cycles/run.toml
```

The result is written to `examples/54_shoreface_facies_cycles/output/result.gridb`. `python examples/check_examples.py 54_shoreface_facies_cycles` prints the measures to compare with the analog and draws `examples/54_shoreface_facies_cycles/output/summary.png`.

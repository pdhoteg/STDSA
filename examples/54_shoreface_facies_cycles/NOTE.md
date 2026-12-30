# Shoreface facies cycles: facies, net-to-gross and sand bodies

**Setting.** A wave-influenced delta on a shelf through two 20 m sea-level cycles; [[facies]] rules (grain fractions, water depth at deposition, bed thickness) class every step's deposit as fluvial channel, floodplain, shoreface, offshore transition, shelf sand or offshore mud; channel, shoreface and shelf sands are net. The result maps net-to-gross and the part of the net in the largest connected sand body; three synthetic wells log the facies.

**Box, time and river.** 80 x 50 km in cells of 500 m, 100 ka. River of 200 m3/s, 0.8 Mt/a (assumed); in flood 800 m3/s, 4 times the mean (assumed).

**Nearest analog.** regressive-transgressive shoreface cycles of the Upper Cretaceous Book Cliffs (Utah, USA) and the Late Quaternary Rhone shelf, where shoreface sands of each cycle are cut off from the next by transgressive mud.

**What to check.** 53 km3 of deposit, up to 41 m, as sea level falls to -15 m and rises to +5 m twice; the shoreline swings between about x = 28 and 53 km. The log gives the volume of each facies: floodplain 21.8 km3 (41 %), fluvial channel 13.4 (25 %), offshore mud 7.3 (14 %), shoreface 6.9 (13 %), offshore transition 3.8 (7 %) and shelf sand 0.02; net 20.2 km3, net-to-gross 0.38. The largest of the 1861 net bodies, 19.3 km3 (95 % of the net), joins the channel sands and the shorefaces. check_examples.py classes the deposits again from the SED maps and water depth (over 99 % agree), finds the net of the step maps within 0.6 % of NET_THICKNESS (beds that are laid down and cut again within a step differ), joins the bodies again and finds the same largest body as NET_BODY in 98.8 % of the layers.

Run (from the repository folder):

```bash
build/STDSA examples/54_shoreface_facies_cycles/run.toml
```

The result is written to `examples/54_shoreface_facies_cycles/output/result.gridb`. `python examples/check_examples.py 54_shoreface_facies_cycles` prints the measures to compare with the analog and draws `examples/54_shoreface_facies_cycles/output/summary.png`.

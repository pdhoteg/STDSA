# Shelf systems tracts: shoreline trajectory through a sea-level cycle

**Setting.** A mud-rich river builds a delta into a shallow bay through a stillstand, a 2 m fall, a lowstand, a rise and a second stillstand, on a slowly basinward-subsiding margin; [sequence] measures the shoreline of the whole grid in every step, names the systems tract of the step from the relative sea-level change at the shoreline and the move of the shoreline, and maps the accommodation, A/S and the tract of each layer.

**Box, time and river.** 80 x 50 km in cells of 500 m, 110 ka. River of 40 m3/s, 0.15 Mt/a (assumed); in flood 160 m3/s, 4 times the mean (assumed).

**Nearest analog.** the shoreline-trajectory classes (Helland-Hansen and Martinsen 1996) and systems tracts (Catuneanu 2006) of late Quaternary shelf deltas built through a sea-level cycle, such as the forced-regressive wedges and lowstand deltas of the Rhone and Po shelves.

**What to check.** The log ends with the tracts: HST 35 steps (7.1 km3 deposited), FSST 8 (1.6), LST 8 (1.6) and TST 4 (0.8), and the key surfaces in the order of the cycle: BSFR at 24 ka (sea level starts to fall), SB at 40 ka (the fall ends), MRS at 56 ka (the rise starts) and MFS at 64 ka (the shoreline moves basinward again). The delta builds out during the fall and the lowstand, and the shoreline turns landward as soon as sea level rises. The shoreline moves 21 km out in all. sequence.csv has a row a step; check_examples.py checks that every tract follows the rules from its relative sea-level change and shoreline move (55 of 55), works out the land area of every step again from the result and checks the SYSTEMS_TRACT maps (55 of 55); strat_analysis.py, from the shoreline along the dip section through the river only, picks the same tract in 38 of 55 steps. sequence.png shows sea level, the shoreline and its move in each step coloured by tract, and the dip section with the layers by tract.

Run (from the repository folder):

```bash
build/STDSA examples/60_shelf_systems_tracts/run.toml
```

The result is written to `examples/60_shelf_systems_tracts/output/result.gridb`. `python examples/check_examples.py 60_shelf_systems_tracts` prints the measures to compare with the analog and draws `examples/60_shelf_systems_tracts/output/summary.png`.

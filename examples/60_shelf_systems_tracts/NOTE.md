# Shelf systems tracts: shoreline trajectory through a sea-level cycle

**Setting.** A mud-rich river builds a delta into a shallow bay through a stillstand, a 2 m fall, a lowstand, a rise and a second stillstand, on a slowly basinward-subsiding margin; [sequence] measures the shoreline of the whole grid in every step, names the systems tract of the step from the relative sea-level change at the shoreline and the move of the shoreline, and maps the accommodation, A/S and the tract of each layer.

**Nearest analog.** the shoreline-trajectory classes (Helland-Hansen and Martinsen 1996) and systems tracts (Catuneanu 2006) of late Quaternary shelf deltas built through a sea-level cycle, such as the forced-regressive wedges and lowstand deltas of the Rhone and Po shelves.

**What to check.** The log ends with the tracts: HST 31 steps (0.134 km3 deposited), FSST 12 (0.036), LST 4 (0.013), TST 8 (0.018), and the key surfaces in the order of the cycle: BSFR at 24 ka (sea level starts to fall), SB at 48 ka (the lowstand shoreline moves basinward again: LST), MRS at 56 ka (the rise starts) and MFS at 72 ka (after the flooding the shoreline first moves 52 m basinward). The shoreline advances 0.9 km in the first highstand and 1.9 km in the fall (200-290 m a step), is still during the lowstand, goes back 1.9 km in the 8 ka rise and barely moves in the last 46 ka (0.1 km: the delta fills the flooded bay; a still shoreline keeps the tract). sequence.csv has a row a step; check_examples.py checks that every tract follows the rules from its relative sea-level change and shoreline move (55 of 55), works out the land area of every step again from the result (the same within 0.0001 km2) and checks the SYSTEMS_TRACT maps (55 of 55); strat_analysis.py, from the shoreline along the dip section through the river only, picks the same tract in 36 of 55 steps. Of the deposit left at the end 0.097 km3 is HST, 0.021 FSST, 0.009 LST and 0.010 TST. sequence.png shows sea level, the shoreline and its move in each step coloured by tract, and the dip section with the layers by tract.

Run (from the repository folder):

```bash
build/STDSA examples/60_shelf_systems_tracts/run.toml
```

The result is written to `examples/60_shelf_systems_tracts/output/result.gridb`. `python examples/check_examples.py 60_shelf_systems_tracts` prints the measures to compare with the analog and draws `examples/60_shelf_systems_tracts/output/summary.png`.

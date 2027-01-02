# Scree apron: coalescing alluvial fans at a range front

**Setting.** Ephemeral floods from three canyons, no sea.

**Box, time and river.** 16 x 10 km in cells of 100 m, 100 ka. Three catchments of 60 to 80 km2 (assumed), erosion 0.02 mm/a, just below the published range for small Death Valley fans (0.03 to 0.18); runoff of 0.1 m/a (assumed) is high for a desert; in flood 1000 times the mean water (assumed).

**Nearest analog.** Death Valley range-front fans (e.g. Hanaupah, Badwater), California.

**What to check.** The mountain front of 60 to 80 km2 catchments drops debris where the rivers leave their canyons: fans up to 25 m thick at x = 1.5-3 km, at the foot of the front (0.38 km3 in all), gravel 0.45 of the deposit at the canyon mouths, 0.40 at the toe. The volume left behind depends on the paths the channels happen to take: 0.24 to 0.40 km3 with start beds moved by a millionth of a metre. The large Hanaupah fan of the west side has a catchment of 67 km2, is 9 km long and slopes 9 % at its head and 6 % at its foot (Denny 1965); the small fans of the east side slope 10-44 % (Staley et al. 2006). Here the fans are much shorter, 2 km as a rule and 3 km at most; the ground slopes 9 % at their head, 3 % at x = 2-3 km and under 1 % farther on. Much of the sediment passes on in thin channel belts, because the rivers have no debris flows, which build the steep upper parts of such fans. With twice the rounds of a step ([time] rounds) the deposit is 6 % smaller.

Run (from the repository folder):

```bash
build/STDSA examples/01_scree_apron/run.toml
```

The result is written to `examples/01_scree_apron/output/result.gridb`. `python examples/check_examples.py 01_scree_apron` prints the measures to compare with the analog and draws `examples/01_scree_apron/output/summary.png`.

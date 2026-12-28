# Blind thrust fold: fault-propagation fold with growth strata

**Setting.** A blind thrust (dip 30, tip 1.2 km deep) folds the plain above it by trishear (apex 60 degrees); the tip propagates upward twice as fast as the slip (P/S 2); two rivers from the upland cross the growing fold.

**Box, time and river.** 16 x 10 km in cells of 100 m, 100 ka. Two catchments of 100 km2, erosion 0.04 mm/a (assumed); in flood 50 times the mean water (assumed).

**Nearest analog.** Wheeler Ridge fault-propagation fold (San Joaquin Valley, California) and the growth strata of Sant Llorenc de Morunys (south Pyrenees).

**What to check.** No surface break: the log gives at most 0.35 m of uplift per m of slip. After 200 m of slip the fold crest at x = 7.5 km stands about 70 m higher, the backlimb falls off westward and a forelimb about 2.5 km wide drops to the foreland (west-east section at y = 5 km); the tip rises from 1.2 to 1.0 km, which steepens the forelimb. The fold plunges to the north and south (elliptical taper, south-north section at x = 8 km). The rivers leave a backlimb basin with 5-6 m on average of gravel, sand and mud at x = 2-5 km, cross the fold in a few gaps and spread 7-9 m over the foreland; the crest keeps almost nothing (0.8 km3 in all).

Run (from the repository folder):

```bash
build/STDSA examples/30_blind_thrust_fold/run.toml
```

The result is written to `examples/30_blind_thrust_fold/output/result.gridb`. `python examples/check_examples.py 30_blind_thrust_fold` prints the measures to compare with the analog and draws `examples/30_blind_thrust_fold/output/summary.png`.

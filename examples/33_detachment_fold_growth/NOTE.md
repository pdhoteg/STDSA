# Detachment fold growth strata: a fold rising in a delta front

**Setting.** Shortening of 1 m/ka over a detachment at 1.5 km depth folds the shelf into an anticline 6 km wide that plunges to the north and south; two deltas build out from the west toward and over the growing fold.

**Box, time and river.** 16 x 10 km in cells of 100 m, 100 ka. Two small delta branches of 10 m3/s (assumed); in flood 4 times the mean water (assumed).

**Nearest analog.** growth strata over detachment folds of the Niger Delta toe and of the Zagros (Dezful embayment).

**What to check.** The log gives 0.5 m of crest uplift per m of shortening (1.5 km depth / 3 km half-width) at the fold centre, less toward its ends. The crest rises about 50 m in 100 ka at the centre. The deltas fill the syncline west of it with about 40 m (x = 2-7 km), whose layers thin and onlap onto the rising limb (growth strata, west-east section at y = 5 km); the coast reaches the fold after about 90 ka and stands behind its crest at the end, 9 km out. East of the fold the sea floor keeps almost no deposit (2.6 km3 in all, 62 % mud).

Run (from the repository folder):

```bash
build/STDSA examples/33_detachment_fold_growth/run.toml
```

The result is written to `examples/33_detachment_fold_growth/output/result.gridb`. `python examples/check_examples.py 33_detachment_fold_growth` prints the measures to compare with the analog and draws `examples/33_detachment_fold_growth/output/summary.png`.

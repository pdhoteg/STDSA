# Cemented platform top: hardgrounds and meteoric cement

**Setting.** Carbonate grows on a flat-topped platform under glacial sea-level cycles (20 m swings every 40 ka, rising 10 m in 200 ka), with swell from the east and dispersion shedding the platform sand down its slope; [cementation] turns the carbonate grains (SED4) into cemented grains (SED5, given a diameter of 10 m so that they hardly move): meteoric cement at 0.05 per ka in the top 10 m while the platform is exposed, marine cement at 0.02 per ka in the top 1 m under at most 20 m of water.

**Nearest analog.** Pleistocene of the Bahamas and Florida (meteoric cementation of exposed grainstones, aragonite to calcite below exposure surfaces) and the hardgrounds of shallow Persian Gulf and Bahamian platforms.

**What to check.** CEMENT_MAP gives the thickness cemented in each step: most of it at the lowstands, when the platform top is exposed. CEMENT_FRACTION (written after the last step) gives the cemented part of the deposit of each step at the end: 72 % of the platform deposit (x < 10 km), 25 % at the margin (x = 10-11 km) and under 1 % on the slope (x > 11 km), which stays under water. 2.0 km3 is cemented in all (the line "Cementation" of the log). Run it without [cementation] to see what the cement holds back. With twice the rounds of a step ([time] rounds) the final surface differs by 0.96 m rms.

Run (from the repository folder):

```bash
build/STDSA examples/49_cemented_platform_top/run.toml
```

The result is written to `examples/49_cemented_platform_top/output/result.gridb`. `python examples/check_examples.py 49_cemented_platform_top` prints the measures to compare with the analog and draws `examples/49_cemented_platform_top/output/summary.png`.

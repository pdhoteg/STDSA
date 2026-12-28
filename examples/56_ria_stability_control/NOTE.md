# Ria stability control: steep valley walls and a tide, with the increments that keep the schemes stable

**Setting.** A drowned river valley with steep walls fills with river sand and mud, slope dispersion, soil creep and a 6 m tide that keeps the mud moving (critical velocity 0.07 m/s); [stability] height_tolerance = 0.005 m halves the estimated height error of an increment of slope dispersion (default 0.01 m), diffusion_number = 0.2 takes the increments that keep soil creep at a number of 0.2 (the default keeps the explicit limit 0.25; below 0.2 a pit or a peak does not turn round), and cap_factor = 15 raises the cap of tidal passes from 2000 to 30000; the log ends with a table of what every scheme needed and used.

**Box, time and river.** 16 x 10 km in cells of 100 m, 8 ka. Small river of 20 m3/s, 0.04 Mt/a (assumed); 8 ka instead of 80, the time since the sea rose; in flood 80 m3/s, 4 times the mean (assumed).

**Nearest analog.** the rias of Galicia (NW Spain) and the drowned valleys of south-west England (Fal, Dart).

**What to check.** The run (a few seconds) fills the ria in 8 ka: all of the valley floor that starts below sea level is land at the end, under 16 m of fill on average (up to 23 m), and a small delta builds 1 km out at its mouth. The log ends with the stability table: slope dispersion took at most 7 increments a call, tried 150 again with a shorter one, and kept the estimated error at 0.005 m; the tides needed up to 1920 passes; there is no warning. Delete the [stability] table and dispersion takes 5 increments a call at most, with an error of 0.01 m; the surface differs by 0.09 m on average. To see a cap reached, let the tide carry the mud twice as far: with --set tide.excursion=4000 --set stability.cap_factor=1 the tides stop at 2000 passes in two calls, with mud still moving, and the log warns. Add --set stability.on_limit='"stop"' and the run stops in step 1 with a message naming the scheme, the step and the cap, and STDSA ends with an error (the steps written stay in the result).

Run (from the repository folder):

```bash
build/STDSA examples/56_ria_stability_control/run.toml
```

The result is written to `examples/56_ria_stability_control/output/result.gridb`. `python examples/check_examples.py 56_ria_stability_control` prints the measures to compare with the analog and draws `examples/56_ria_stability_control/output/summary.png`.

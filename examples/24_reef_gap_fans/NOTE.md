# Reef gap fans: fringing reef cut by fan deltas

**Setting.** Arid coast with a steep range, a gravelly piedmont and a shallow reef platform along the shore; two catchments in the range shed sheet floods that build fan deltas at y = 2.5 and 7.5 km; carbonate grows on the platform where the water is clear, less where the fans bring in sediment.

**Nearest analog.** Fringing reefs of the Gulf of Aqaba between Eilat and Nuweiba, with gaps at the wadi fan deltas.

**What to check.** Fan deltas building out at y = 2.5 and 7.5 km, with turbid water off them (TURBIDITY_MAP about 0.13 m/ka, against 0.03 m/ka off the rest of the coast); a belt of carbonate, up to 7.5 m thick at the outer edge of the platform, between and beyond the fans, and a gap about 4 km wide opposite each fan, where fan-delta sand and gravel lie instead. In the first step the reworking of the initial shore makes the water turbid all along the coast, so the reef starts after about 6 ka. How thick the reef gets depends on the sediment of the fans, which is not measured: with half the sed_factor it reaches 22 m. With twice the rounds of a step ([time] rounds) the final surface differs by 0.10 m rms.

Run (from the repository folder):

```bash
build/STDSA examples/24_reef_gap_fans/run.toml
```

The result is written to `examples/24_reef_gap_fans/output/result.gridb`. `python examples/check_examples.py 24_reef_gap_fans` prints the measures to compare with the analog and draws `examples/24_reef_gap_fans/output/summary.png`.

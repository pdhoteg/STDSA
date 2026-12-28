# Relay ramp rift: two overlapping normal faults that link

**Setting.** Two en-echelon normal faults overlapping across a relay ramp; a river enters the rift through the ramp; the faults hard-link through the ramp half way through the run; the faults move at the start of each step, in two sub-steps.

**Box, time and river.** 16 x 10 km in cells of 100 m, 100 ka. Catchments of 150 and 50 km2, erosion 0.1 mm/a; the Gulf of Corinth has 0.18 to 0.55 mm/a; in flood 50 times the mean water (assumed).

**Nearest analog.** relay ramps of the Gulf of Suez rift, Egypt, and of the Gulf of Corinth rift, Greece.

**What to check.** Before linkage (40 ka) two hanging-wall depocentres, about 28 m of subsidence each, are separated by the relay ramp (about 13 m at x = 6.2, y = 5.2 km), which carries the river into the rift; the log reports the link. After it a diagonal breaching fault cuts the ramp and the joined fault subsides along its whole length: at the ramp from 0.33 to about 0.97 m/ka, and its fill thickens from 24 m at the link to 86 m at the end. The summary shows the faulted area growing (fault subsidence first step: max 0.89 m/ka over 53 km2; last step: max 1.05 m/ka over 60 km2) and wedges thickening into the faults (max 103 m). The rivers fill the rift (3.4 km3) and build the coast 6.8 km out. With [time] rounds = 2 the error of the step can be seen (examples/step_error.py).

Run (from the repository folder):

```bash
build/STDSA examples/26_relay_ramp_rift/run.toml
```

The result is written to `examples/26_relay_ramp_rift/output/result.gridb`. `python examples/check_examples.py 26_relay_ramp_rift` prints the measures to compare with the analog and draws `examples/26_relay_ramp_rift/output/summary.png`.

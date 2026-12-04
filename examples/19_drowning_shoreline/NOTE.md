# Drowning shoreline: transgression

**Setting.** 60 m rise, fast at first, with modest supply.

**Nearest analog.** Holocene transgression of the US mid-Atlantic shelf.

**What to check.** Shoreline moves landward, backstepping retrogradational sands, thin transgressive lag and offshore mud drape over the shelf.

Run (from the repository folder):

```bash
build/STDSA examples/19_drowning_shoreline/run.toml
```

The result is written to `examples/19_drowning_shoreline/output/result.gridb`. `python examples/check_examples.py 19_drowning_shoreline` prints the measures to compare with the analog and draws `examples/19_drowning_shoreline/output/summary.png`.

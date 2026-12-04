# Releasing-bend trough: pull-apart basin on a strike-slip fault

**Setting.** Dextral fault stepping to the right (releasing bend), rivers.

**Nearest analog.** Dead Sea basin (Dead Sea Transform); Ridge Basin, California.

**What to check.** Rhomb-shaped depocentre at the bend with steep margins, fill much thicker than outside, depocentre lengthening along strike.

Run (from the repository folder):

```bash
build/STDSA examples/17_releasing_bend_trough/run.toml
```

The result is written to `examples/17_releasing_bend_trough/output/result.gridb`. `python examples/check_examples.py 17_releasing_bend_trough` prints the measures to compare with the analog and draws `examples/17_releasing_bend_trough/output/summary.png`.

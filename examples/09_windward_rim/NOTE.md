# Windward rim: rimmed carbonate shelf with a reef margin

**Setting.** Growth under the light law, faster where the waves renew the water at the bed, a rough reef that takes power from the waves, slow sea-level rise.

**Nearest analog.** Belize barrier reef / Great Bahama Bank margin.

**What to check.** A reef rim at the shelf edge (x = 8.7 km) keeps up with the rise to 0.5 m below the sea; behind it the lagoon lies 5 to 10 m deep (8 m on average), as the reef takes the power of the waves and growth in still water is slow; in front the steep foreslope falls to 250 m within 1.5 km. The waves and the growth run twice forward and twice backward in each step ([time] rounds = 2).

Run (from the repository folder):

```bash
build/STDSA examples/09_windward_rim/run.toml
```

The result is written to `examples/09_windward_rim/output/result.gridb`. `python examples/check_examples.py 09_windward_rim` prints the measures to compare with the analog and draws `examples/09_windward_rim/output/summary.png`.

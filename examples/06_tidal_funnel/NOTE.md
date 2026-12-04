# Tidal funnel: tide-influenced delta mouth

**Setting.** River into a funnel; strong intertidal dispersion stands for tidal currents.

**Nearest analog.** Fly River delta, Gulf of Papua.

**What to check.** Funnel-shaped mouth with elongate sand ridges parallel to flow, wide muddy intertidal flats, shoreline retreats little.

Run (from the repository folder):

```bash
build/STDSA examples/06_tidal_funnel/run.toml
```

The result is written to `examples/06_tidal_funnel/output/result.gridb`. `python examples/check_examples.py 06_tidal_funnel` prints the measures to compare with the analog and draws `examples/06_tidal_funnel/output/summary.png`.

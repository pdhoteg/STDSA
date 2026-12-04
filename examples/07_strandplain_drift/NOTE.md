# Strandplain drift: wave-built shoreface fed by longshore drift

**Setting.** Small river in the south, oblique swell from the south-east.

**Nearest analog.** Nayarit strandplain, Pacific coast of Mexico.

**What to check.** Shoreline prograding 1-3 km, most at the river and tapering downdrift to the north (asymmetric strandplain), sandy shoreface over offshore mud.

Run (from the repository folder):

```bash
build/STDSA examples/07_strandplain_drift/run.toml
```

The result is written to `examples/07_strandplain_drift/output/result.gridb`. `python examples/check_examples.py 07_strandplain_drift` prints the measures to compare with the analog and draws `examples/07_strandplain_drift/output/summary.png`.
